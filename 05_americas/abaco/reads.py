"""Validate the capture assays and evaluate the fixed Abaco comparisons."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile

import numpy as np

from archive import (A, B, C, BASE, END, FOCAL, PAIRS, PEOPLE, START, prepare,
                     read, role, source, write)
from epi_alignments import check_build, compile_counter, stream
from epi_download import check
from fetch import runs
from lineages import paternal
from supplement import eleuthera, within
from model import HISTORIES, emissions, inherited, pair, trio

MODES = (('all', 100), ('tv', 15))


def count(p, cache, out):
    assays = read(out/'assays.tsv')
    libs = {r['person']: r['library'] for r in assays}

    def groups(bam, person):
        check_build(bam)
        rows = bam.header.to_dict()['RG']
        if not rows or any((r['LB'], r['SM']) != (libs[person], person) for r in rows):
            raise ValueError('Unexpected read group in '+person)
        return {r['ID']: 0 for r in rows}

    def verify(r):
        path = cache/r['file']
        check(path, int(r['bytes']), r['md5'])
        return source(path, 'ENA '+r['project']+' '+r['run'])

    start = int(p.bp[p.target].min())-1
    if start+250000 > p.bp[p.target].max():
        raise ValueError('Target too short to recount')

    def capture(person):
        path = cache/(person+'.hg19.bam')
        s = stream(person, path, counter, p, read_groups=groups, extra_windows=((7, start),))
        a, b, other = s.counts.sum(axis=1, dtype=np.int32).T
        depth = a+b
        use = (depth >= 1) & (depth <= 20) & (other == 0)
        for_archive = use & (depth >= 2) & ((a == 0) | (b == 0))
        identity = []
        for k in PEOPLE:
            g = p.g[k]
            joint = for_archive & ((g == 0) | (g == 2))
            same = np.sum((a[joint] > 0) == (g[joint] == 2))
            identity.append(dict(capture=person, archive=k, sites=joint.sum(), same=same,
                                 agreement=f'{same/max(1,joint.sum()):.7f}'))
        qc = dict(person=person, groups=len(s.groups), primary=s.stats[0], filtered=s.stats[1],
                  map_sites=len(p.bp), nonunique=(~p.unique).sum(), raw_bases=s.raw.sum(),
                  filtered_bases=s.counts.sum(), usable=use.sum(), usable_target=(use & p.target).sum(),
                  multiple_target=(use & (depth >= 2) & p.target).sum())
        checks = [dict(person=person, **r) for r in s.checks]
        return qc, checks, identity, np.array([a, b], dtype=np.int16), use

    with ThreadPoolExecutor(max_workers=3) as pool, tempfile.TemporaryDirectory() as tmp:
        files = list(pool.map(verify, runs()))
        write(out/'nuclear_sources.tsv', read(out/'archive_sources.tsv')+files)
        counter = compile_counter(tmp)
        results = list(pool.map(capture, PEOPLE))
    write(out/'quality.tsv', [r[0] for r in results])
    write(out/'recounts.tsv', [r for s in results for r in s[1]])
    write(out/'identity.tsv', [r for s in results for r in s[2]])
    for person, s in zip(PEOPLE, results, strict=True):
        self_row, = [r for r in s[2] if r['archive'] == person]
        if (self_row['sites'] < 5000 or float(self_row['agreement']) < .95 or
                any(float(r['agreement']) >= float(self_row['agreement'])
                    for r in s[2] if r['archive'] != person)):
            raise ValueError('Review assay identity for '+person)
    return {k: (s[3], s[4]) for k, s in zip(PEOPLE, results, strict=True)}


def regions(p):
    yield 'target', 7, START, END
    for i in range(4):
        yield 'block'+str(i+1), 7, START+3*i, START+3*i+3
    for c in range(1, 23):
        if c == 7:
            continue
        cm = p.cm[p.chrom == c]
        for k in range(int(np.ceil(cm.min()/12)), int(np.floor(cm.max()/12))):
            yield 'other', c, k*12, k*12+12


def parts(p, ix, regions):
    chrom, cm = p.chrom[ix], p.cm[ix]
    for name, c, lo, hi in regions:
        yield (dict(region=name, chrom=c, start_cm=f'{lo:.2f}', end_cm=f'{hi:.2f}'),
               np.flatnonzero((chrom == c) & (cm >= lo) & (cm < hi)))


def reference_spans():
    spans = {}
    for r in read(BASE/'evidence.tsv'):
        k = (r['a'], r['b'])
        if r['panel'] != 'all' or k not in FOCAL:
            continue
        spans[k] = []
        for x in r['intervals'].split(','):
            c, lo, hi = x.split(':')
            spans[k].append(('previous', int(c), float(lo), float(hi)))
    return spans


def eligible(mode, n, name):
    if name.startswith('block'):
        return 'NA' if mode == 'tv' else int(n >= 25)
    return int(n >= dict(MODES)[mode])


def score_pairs(p, calls, out):
    rows = []
    plotted = list(regions(p))
    spans = reference_spans()
    for ref, (valid, freq) in p.refs.items():
        for a, b in PAIRS:
            obs = valid & calls[a][1] & calls[b][1]
            focal = (a, b) in FOCAL
            if not focal:
                obs &= p.target
            ix = np.flatnonzero(obs)
            first, second = [calls[k][0][:, ix] for k in (a, b)]
            f = freq[ix]
            scores = pair(inherited(emissions(first), f), inherited(emissions(second), f), f)
            x, y = [r[0]/r.sum(axis=0) for r in (first, second)]
            diff = x*(1-y)+y*(1-x)
            series = list(parts(p, ix, plotted+spans[a, b] if focal else plotted[:1]))
            if focal:
                seen = p.either[ix] & (p.g[a][ix] < 3) & (p.g[b][ix] < 3)
                region, positions = series[0]
                series.append(({**region, 'region': 'unused'}, positions[~seen[positions]]))
            for region, positions in series:
                for mode, _ in MODES:
                    j = positions if mode == 'all' else positions[p.tv[ix[positions]]]
                    n, score = len(j), scores[j].sum()
                    rows.append(dict(ref=ref, a=a, b=b, role=role(a, b), **region, markers=mode,
                                     sites=n, eligible=eligible(mode, n, region['region']),
                                     score=f'{score:.6f}', per100=f'{100*score/n:.6f}' if n else 'NA',
                                     mismatch=f'{diff[j].mean():.6f}' if n else 'NA'))
    write(out/'pair_scores.tsv', rows)


def score_trio(p, calls, out):
    rows = []
    for ref, (valid, freq) in p.refs.items():
        ix = np.flatnonzero(valid & p.target & calls[A][1] & calls[B][1] & calls[C][1])
        scores = trio(*(emissions(calls[k][0][:, ix]) for k in (A, B, C)), freq[ix])
        for region, positions in parts(p, ix, list(regions(p))[:5]):
            for mode, _ in MODES:
                j = positions if mode == 'all' else positions[p.tv[ix[positions]]]
                totals = scores[:, j].sum(axis=1)
                top = [k for k, v in zip(HISTORIES, totals) if v == totals.max()]
                rows.append(dict(ref=ref, **region, markers=mode, sites=len(j),
                                 eligible=eligible(mode, len(j), region['region']),
                                 **{k: f'{v:.6f}' for k, v in zip(HISTORIES, totals, strict=True)},
                                 best=top[0] if len(top) == 1 else 'tie'))
    write(out/'trio.tsv', rows)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ('folder', 'panels', 'out', 'cache'):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    panel = prepare(args.folder, args.panels, args.out)
    calls = count(panel, args.cache, args.out)
    score_pairs(panel, calls, args.out)
    score_trio(panel, calls, args.out)
    eleuthera(panel, args.out)
    within(panel, calls, args.out)
    paternal(args.cache, args.out)
