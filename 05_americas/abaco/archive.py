"""Recover the two frozen search masks, rosters and local comparisons."""
import argparse
import csv
from itertools import combinations
from pathlib import Path
from statistics import median
from types import SimpleNamespace
import sys

import numpy as np

from fetch import HERE, ROOT, RUNS, runs

sys.path.insert(0, str(ROOT / '03_adaptive_kinship'))
from panels import digest, primary_rows, read, write

BASE = HERE.parent / 'continent/outputs'
A, B, C, D, E, F, G = PEOPLE = tuple(r['person'] for r in runs() if r['file'].endswith('.bam'))
FOCAL = ((A, B), (B, C), (A, C))
CONTROLS = ((D, E), (F, G))
PAIRS = tuple(combinations(PEOPLE, 2))
START, END = 122.73, 134.73
ANNO = 'v66.p1_1240K.aadr.PUB.anno'
SNP = 'v66.p1_2M_compatibility.aadr.patch.PUB.snp'
PANEL = 'Americas b85b59a'


def role(a, b):
    if (a, b) in FOCAL:
        return 'Abaco'
    if (a, b) in CONTROLS:
        return 'control'
    return 'cross'


def source(path, label, expected=None):
    row = dict(input_id=path.name, public_source_accession=label,
               size_bytes=path.stat().st_size, sha256=digest(path))
    if expected and any(str(row[k]) != expected[k] for k in ('sha256', 'size_bytes')):
        raise ValueError(f'Input changed: {path.name}')
    return row


def inputs(folder, panels):
    manifest = {r['input_id']: r for r in read(BASE/'inputs.tsv')}
    rows = [source(folder/name, manifest[name]['public_source_accession'], manifest[name])
            for name in (ANNO, SNP)]
    for r in read(BASE/'panels.tsv'):
        if r['panel'] in ('all', 'islands') and r['input_id'] != SNP:
            rows.append(source(panels/r['input_id'], PANEL, r))
    for table in ('inputs', 'panels', 'people', 'evidence', 'families', 'starts', 'setup',
                  'published', 'controls', 'public_sources'):
        rows.append(source(BASE/(table+'.tsv'), PANEL))
    for r in read(BASE/'public_sources.tsv'):
        if r['input_id'].startswith('fernandes.'):
            part = 'SI pp. 22-23, 56 and Table S5' if r['input_id'].endswith('.pdf') else 'Data 1-3, 9, 12, 13'
            rows.append(source(panels.parent/r['input_id'], 'doi:10.1038/s41586-020-03053-2 '+part, r))
    rows.append(source(RUNS, 'ENA PRJEB38555 selection'))
    return rows


def metadata(folder, people, out):
    with (folder/ANNO).open(encoding='utf-8-sig') as f:
        assays = {x[0]: x for x in csv.reader(f, delimiter='\t') if x[2] in PEOPLE}
    if set(assays) != {k+'.AG' for k in PEOPLE} | {C+'.SG'}:
        raise ValueError('Check additional assays')
    rows = []
    for key, x in sorted(assays.items()):
        r = people[x[2]]
        if (x[3], x[15], x[30], x[47]) != (r['skeletal_code'], r['locality'], r['sex'], 'Pass'):
            raise ValueError('Review identity or assessment')
        if x[22] != '1' or x[45] != assays[r['genetic_id']][45] or 'PRJEB38555' not in x[8]:
            raise ValueError('Review archive provenance')
        rows.append(dict(person=x[2], assay=key, discovery=int(key == r['genetic_id']), library=x[45],
                         skeletal_code=x[3], locality=x[15], sex=x[30], mt=x[38], y=x[34],
                         full_date=x[12], year=r['year'], lo=r['lo'], hi=r['hi'], family=x[31],
                         assessment=x[47], warning=x[48], roh_over20_cm=x[32]))
    if len({r['skeletal_code'] for r in rows}) != 7 or len({r['library'] for r in rows}) != 7:
        raise ValueError('Overlapping records')
    write(out/'assays.tsv', rows)
    published = read(BASE/'published.tsv')
    labels = {(r['a'], r['b']): r['labels'] for r in read(BASE/'controls.tsv')}
    records = []
    for a, b in FOCAL + CONTROLS:
        x, y = people[a], people[b]
        dates = [(int(z['lo']), int(z['hi'])) for z in (x, y)]
        links = [r['source']+'='+r['report'] for r in published if {r['a'], r['b']} == {a, b}]
        records.append(dict(a=a, b=b, archive=labels.get((a, b), 'none'),
                            tables=','.join(links) or 'none', direct=int(x['basis'] == y['basis'] == 'direct'),
                            min_gap=max(0, max(l for l, h in dates)-min(h for l, h in dates)),
                            central_gap=abs(float(x['year'])-float(y['year'])),
                            max_gap=max(abs(l-h) for (l, _), (_, h) in (dates, dates[::-1]))))
    write(out/'context.tsv', records)


def targets(snp):
    # Keep original marker indices to identify exactly which pair observations were used.
    with snp.open() as f:
        n = sum(1 for _ in f)
    chrom, bp = np.zeros((2, n), np.int32)
    first, second = np.zeros((2, n), np.uint8)
    cm = np.zeros(n)
    with snp.open() as f:
        for i, line in enumerate(f):
            _, c, gen, pos, a, b = line.split()
            c, pos = int(c), int(float(pos))
            if not 1 <= c <= 22 or (c == 6 and 25000000 <= pos <= 35000000) or (
                    c == 8 and 7000000 <= pos <= 13000000):
                continue
            if a not in ('A', 'C', 'G', 'T') or b not in ('A', 'C', 'G', 'T') or a == b:
                continue
            chrom[i], bp[i], first[i], second[i], cm[i] = c, pos, ord(a), ord(b), float(gen)*100
    ix = np.flatnonzero(chrom)
    ix = ix[np.lexsort((bp[ix], chrom[ix]))]
    chrom, bp, first, second, cm = [v[ix] for v in (chrom, bp, first, second, cm)]
    dup = (np.diff(chrom) == 0) & (np.diff(bp) == 0)
    unique = ~(np.r_[dup, False] | np.r_[False, dup])
    tv = ~np.isin(first.astype(int)+second, [ord('A')+ord('G'), ord('C')+ord('T')])
    return SimpleNamespace(chrom=chrom, bp=bp, cm=cm, first=first, second=second, tv=tv,
                           ix=ix, unique=unique, width=(n+3)//4)


def interval(p, chrom, lo, hi):
    return (p.chrom == chrom) & (p.cm >= lo) & (p.cm < hi)


def masks(p, panel_folder, out):
    lookup = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    evidence = {(r['panel'], r['a'], r['b']): r for r in read(BASE/'evidence.tsv')}
    setup = {r['panel']: r for r in read(BASE/'setup.tsv')}
    audit, retained, by_id = [], {}, {}
    for panel in ('islands', 'all'):
        with np.load(panel_folder/(panel+'.npz'), allow_pickle=False) as data:
            members, keep = primary_rows(read(panel_folder/(panel+'.tsv')), data['genetic_id'])
            mat = data['packed_mat']
            if mat.shape[1] != p.width or str(data['snp_sha256']) != p.snp_hash:
                raise ValueError('Map mismatch')
        n, dose = np.zeros((2, len(p.ix)), np.int32)
        for row, i in zip(members, keep, strict=True):
            g = lookup[mat[i]].ravel()[p.ix]
            n += g != 3
            dose += np.where(g < 3, g, 0)
            k = row['master_id']
            if panel == 'islands':
                if row['genetic_id'] != p.people[k]['genetic_id']:
                    raise ValueError(k)
                by_id[k] = g
            elif k in by_id and not np.array_equal(g, by_id[k]):
                raise ValueError(k)
        freq = dose / (2*np.maximum(n, 1))
        use = (n >= 50) & (2*freq*(1-freq) >= .02)
        if (len(members), use.sum(), (use & p.tv).sum()) != tuple(
                int(setup[panel][f]) for f in ('people', 'markers', 'tv')):
            raise ValueError('Search mask changed')
        retained[panel] = use
        for a, b in FOCAL:
            r = evidence[panel, a, b]
            joint = use & (by_id[a] != 3) & (by_id[b] != 3)
            if (joint.sum(), (joint & p.tv).sum()) != (int(r['overlap']), int(r['tv'])):
                raise ValueError(f'Pair overlap changed: {a}, {b}')
            audit.append(dict(panel=panel, a=a, b=b, overlap=joint.sum(), tv=(joint & p.tv).sum(),
                              unique=(joint & p.unique).sum(), unique_tv=(joint & p.unique & p.tv).sum()))
        print('Recovered', panel, len(members), 'people', use.sum(), 'markers', flush=True)
        del mat
    write(out/'overlap.tsv', audit)
    for key in ('chrom', 'bp', 'first', 'second', 'cm', 'tv', 'ix'):
        setattr(p, key, getattr(p, key)[p.unique])
    p.g = {k: v[p.unique] for k, v in by_id.items()}
    p.islands = retained['islands'][p.unique]
    p.either = p.islands | retained['all'][p.unique]
    p.target = interval(p, 7, START, END)


def reference(p, out):
    fam = {r['master_id']: r['inferred'] for r in read(BASE/'families.tsv') if r['panel'] == 'islands'}
    if set(fam) != set(p.g):
        raise ValueError('Family roster changed')
    excluded = {fam[k] for k in PEOPLE}
    best = {}
    for k in sorted(fam, key=lambda i: (-int(p.people[i]['snps']), i)):
        if fam[k] not in excluded:
            best.setdefault(fam[k], k)
    rows = [dict(person=k, family=fam[k], country=p.people[k]['country'], snps=p.people[k]['snps'],
                 chosen=int(k in best.values()), excluded_family=int(fam[k] in excluded)) for k in sorted(fam)]
    write(out/'references.tsv', rows)
    p.local = [r['person'] for r in rows if r['chosen'] and r['country'] == 'Bahamas']
    p.refs = {}
    for label, ids, floor, minor in (('islands', sorted(best.values()), 20, 2), ('Bahamas', p.local, 8, 1)):
        n, dose = np.zeros((2, len(p.bp)), np.int32)
        for k in ids:
            n += p.g[k] < 3
            dose += np.where(p.g[k] < 3, p.g[k], 0)
        mask = (n >= floor) & (np.minimum(dose, 2*n-dose) >= 2*minor)
        p.refs[label] = (mask, (dose+1)/(2.*n+2))
        print(label, len(ids), 'representatives', mask.sum(), 'usable sites', (mask & p.target).sum(), 'in target')


def mismatch(x, y):
    # Probability of a mismatch when one allele is sampled per person.
    return .5*(x.astype(float)+y-x*y)


def profiles(p, out):
    rows, checks = [], []
    for ref, (mask, freq) in p.refs.items():
        expected = 2*freq*(1-freq)
        for mode, use in (('all', mask), ('tv', mask & p.tv)):
            ratios = {}
            for a, b in PAIRS:
                m = use & (p.g[a] < 3) & (p.g[b] < 3)
                chrom = p.chrom[m]
                n = np.bincount(chrom, minlength=23)
                diff = np.bincount(chrom, mismatch(p.g[a][m], p.g[b][m]), minlength=23)
                exp = np.bincount(chrom, expected[m], minlength=23)
                for v in (n, diff, exp):
                    v[0] = v.sum()
                if (exp == 0).any():
                    raise ValueError('Missing chromosome for identity test')
                ratio = diff/exp
                ratios[a, b] = ratio[0]
                for c in range(23):
                    rows.append(dict(ref=ref, markers=mode, a=a, b=b, role=role(a, b), chrom=c, sites=n[c],
                                     differences=diff[c], expected=f'{exp[c]:.6f}', ratio=f'{ratio[c]:.6f}'))
            bench = median(v for k, v in ratios.items() if role(*k) == 'cross')
            checks.append(dict(ref=ref, markers=mode, lowest=f'{min(ratios.values()):.6f}',
                               first=f'{ratios[D, E]:.6f}', second=f'{ratios[F, G]:.6f}',
                               cross_median=f'{bench:.6f}', passed=int(min(ratios.values()) >= .65 and
                                                                       max(ratios[k] for k in CONTROLS) < bench)))
    write(out/'profiles.tsv', rows)
    write(out/'controls.tsv', checks)
    print('Control checks', checks)
    if not all(r['passed'] for r in checks):
        raise ValueError('Withhold interpretation and review profiles')


def comparisons(p, out):
    rows = []
    for a, b in FOCAL:
        for anchor, partner in ((a, b), (b, a)):
            base = p.target & p.islands & (p.g[a] != 3) & (p.g[b] != 3)
            for k in p.local:
                joint = base & (p.g[k] != 3)
                for mode, mask, minimum in (('all', joint, 100), ('tv', joint & p.tv, 15)):
                    d, e = [mismatch(p.g[anchor][mask], p.g[z][mask]).sum() for z in (partner, k)]
                    rows.append(dict(anchor=anchor, partner=partner, comparator=k, markers=mode, sites=mask.sum(),
                                     eligible=int(mask.sum() >= minimum), partner_diff=d, comparator_diff=e,
                                     result='closer' if e < d else 'tie' if e == d else 'farther'))
    write(out/'matched.tsv', rows)


def prepare(folder, panels, out):
    manifest = inputs(folder, panels)
    write(out/'archive_sources.tsv', manifest)
    people = {r['master_id']: r for r in read(BASE/'people.tsv') if r['region'] == 'islands'}
    metadata(folder, people, out)
    p = targets(folder/SNP)
    p.people, p.snp_hash = people, manifest[1]['sha256']
    masks(p, panels, out)
    reference(p, out)
    profiles(p, out)
    comparisons(p, out)
    return p


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ('folder', 'panels', 'out'):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    prepare(**vars(args))
