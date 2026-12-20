"""Separate checks of the public mitochondrial and Y alignments."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import combinations
from pathlib import Path
from zlib import crc32

import numpy as np
import pysam

from archive import A, B, C, ANNO, BASE, FOCAL, CONTROLS, read, source, write
from epi_download import check
from fetch import MT_RUNS, runs

BASES = 'ACGT'
LENGTH = 16569
INTERIOR = np.arange(576, 16023)
Y_SITES = (('M3', 19096363, 'G', 'A'), ('M907', 21546493, 'G', 'A'))


def accepted(record):
    return not (record.flag & (4 | 256 | 512 | 1024 | 2048)) and 30 <= record.mapping_quality < 255


def bases(record):
    seq, quality = record.query_sequence, record.query_qualities
    if not seq or quality is None:
        return
    for i, j in record.get_aligned_pairs(matches_only=True):
        if 5 <= i < len(seq)-5 and 30 <= quality[i] < 255 and seq[i] in BASES:
            yield j, seq[i]


def check_groups(bam, person, libraries):
    rows = bam.header.to_dict()['RG']
    # Fernandes Data 2 and the archive both place S13736 and S14874 under I13736.
    sample = 'I13736_v39' if person == 'I13736' else person
    if (not bam.check_index() or not rows or
            {r['SM'] for r in rows} != {sample} or {r['LB'] for r in rows} != set(libraries)):
        raise ValueError('Unexpected metadata for '+person)
    return {r['ID']: r['LB'] for r in rows}


def paternal(cache, out):
    assays = {r['person']: r for r in read(out/'assays.tsv')}
    rows = []
    for k in (A, B):
        with pysam.AlignmentFile(str(cache/(k+'.hg19.bam')), 'rb') as f:
            groups = check_groups(f, k, {assays[k]['library']})
            if f.get_reference_length('Y') != 59373566:
                raise ValueError('Check Y coordinates')
            for label, bp, ancestral, derived in Y_SITES:
                counts = Counter()
                for record in f.fetch('Y', bp-1, bp):
                    if not accepted(record):
                        continue
                    if record.get_tag('RG') not in groups:
                        raise ValueError('Unexpected read group')
                    counts.update(base for pos, base in bases(record) if pos == bp-1)
                n = sum(counts.values())
                call = next((x for x in BASES if n >= 3 and 10*counts[x] >= 9*n), 'unresolved')
                rows.append(dict(person=k, marker=label, bp=bp, ancestral=ancestral, derived=derived,
                                 **{x: counts[x] for x in BASES}, depth=n, call=call))
    write(out/'y_sites.tsv', rows)


def consensus(counts, minimum):
    total = counts.sum(axis=1)
    return np.where((total >= minimum) & (10*counts.max(axis=1) >= 9*total), counts.argmax(axis=1), -1)


def mitochondrial(item):
    path, person, libraries, label = item
    split = np.zeros((2, LENGTH, 4), np.int32)
    counts = [Counter(), Counter()]
    with pysam.AlignmentFile(str(path), 'rb') as f:
        groups = check_groups(f, person, libraries)
        if f.references != ('MT',) or f.lengths != (LENGTH,):
            raise ValueError('Expected the 16569-base RSRS reference')
        for r in f.fetch('MT'):
            if not accepted(r):
                continue
            if r.is_paired or r.get_tag('RG') not in groups:
                raise ValueError('Check molecule identity')
            counts[crc32(r.query_name.encode()) % 2].update(bases(r))
    for half, table in enumerate(counts):
        for (pos, base), n in table.items():
            split[half, pos, BASES.index(base)] = n
    x, y = [consensus(half, 4)[INTERIOR] for half in split]
    valid = (x >= 0) & (y >= 0)
    discord = ((x != y) & valid).sum()
    whole = consensus(split.sum(axis=0), 8)
    row = dict(person=person, mt=label, libraries=','.join(sorted(set(groups.values()))),
               called=(whole >= 0).sum(), interior=(whole[INTERIOR] >= 0).sum(),
               split_sites=valid.sum(), split_differences=discord,
               eligible=int(valid.sum() >= 10000 and 1000*discord <= valid.sum()))
    return row, whole


def compare(x, y, selection):
    a, b = x[selection], y[selection]
    joint = (a >= 0) & (b >= 0)
    diff = (a != b) & joint
    tv = diff & ((a % 2) != (b % 2))  # A/G vs C/T
    return int(joint.sum()), int(diff.sum()), int(tv.sum())


def inspect_differences(records, cache, out):
    """Recount the observed Abaco differences by genomic position and read half."""
    calls = {r['person']: x for r, x in records}
    positions = set()
    for a, b in FOCAL:
        x, y = calls[a], calls[b]
        positions.update(np.flatnonzero((x >= 0) & (y >= 0) & (x != y)))
    rows = []
    for person in (A, B, C):
        with pysam.AlignmentFile(str(cache/(person+'.rsrs.bam')), 'rb') as f:
            for j in sorted(map(int, positions)):
                split = [Counter(), Counter()]
                for record in f.fetch('MT', j, j+1):
                    if accepted(record):
                        split[crc32(record.query_name.encode()) % 2].update(
                            base for pos, base in bases(record) if pos == j)
                both = split[0]+split[1]
                n = sum(both.values())
                call = next((x for x in BASES if n >= 8 and 10*both[x] >= 9*n), 'NA')
                original = calls[person][j]
                if call != (BASES[original] if original >= 0 else 'NA'):
                    raise ValueError('Indexed mitochondrial recount disagrees')
                rows.append(dict(person=person, bp=j+1, interior=int(576 <= j < 16023),
                                 call=call, depth=n, support=both[call],
                                 first=split[0][call], first_total=sum(split[0].values()),
                                 second=split[1][call], second_total=sum(split[1].values())))
    write(out/'mt_checks.tsv', rows)


def maternal(folder, cache, out):
    files, jobs = [source(MT_RUNS, 'ENA PRJEB38555 mitochondrial selection')], []
    expected = next(r for r in read(BASE/'inputs.tsv') if r['input_id'] == ANNO)
    source(folder/ANNO, expected['public_source_accession'], expected)
    ids = {r['person'] for r in runs(True)}
    with (folder/ANNO).open(encoding='utf-8-sig') as f:
        assays = {x[2]: x for x in csv.reader(f, delimiter='\t') if x[2] in ids and x[0] == x[2]+'.AG'}
    if len(assays) != 26 or len({x[3] for x in assays.values()}) != 26:
        raise ValueError('Check mitochondrial sample records')
    for r in runs(True):
        path = cache/r['file']
        check(path, int(r['bytes']), r['md5'])
        files.append(source(path, 'ENA '+r['project']+' '+r['run']))
        if path.suffix == '.bam':
            x = assays[r['person']]
            if x[47] != 'Pass' or 'PRJEB38555' not in x[8]:
                raise ValueError(x[0])
            jobs.append((path, x[2], x[45].split(','), x[38]))
    write(out/'mt_sources.tsv', files)
    with ProcessPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(mitochondrial, jobs))
    write(out/'mt_quality.tsv', [r[0] for r in records])
    rows = []
    for (left, x), (right, y) in combinations(records, 2):
        n, diff, tv = compare(x, y, INTERIOR)
        m, total, transversions = compare(x, y, slice(None))
        a, b = left['person'], right['person']
        good = left['eligible'] and right['eligible'] and 10*n >= 9*len(INTERIOR)
        row = dict(a=a, b=b, mt_a=left['mt'], mt_b=right['mt'], eligible=int(good), interior=n,
                   differences=diff, tv=tv, whole=m, whole_differences=total, whole_tv=transversions)
        rows.append(row)
        if (a, b) in FOCAL+CONTROLS:
            print(row, flush=True)
    write(out/'mt_pairs.tsv', rows)
    inspect_differences(records, cache, out)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ('folder', 'cache', 'out'):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    maternal(args.folder, args.cache, args.out)
