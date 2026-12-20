"""Create small tables for interpreting the fixed intervals and matched comparisons."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/'continent/outputs'
OUT = HERE/'outputs'
ABACO = ('I13320', 'I14875', 'I14922')


def read(folder, name):
    with (folder/(name+'.tsv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(folder, name, rows):
    with (folder/(name+'.tsv')).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def grouped(rows, keys):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in keys)].append(r)
    for group, members in groups.items():
        yield dict(zip(keys, group, strict=True)), members


def archive_hits():
    def contains(ranges):
        if ranges == 'none':
            return False
        return any(c == '7' and float(a) <= 122.73 < float(b)
                   for c, a, b in (s.split(':') for s in ranges.split(',')))

    people = {r['master_id']: r for r in read(PREVIOUS, 'people')}
    rows = []
    for r in read(PREVIOUS, 'starts'):
        if r['panel'] not in ('all', 'islands') or not all(contains(r[k]) for k in ('priority', 'density')):
            continue
        a, b = r['a'], r['b']
        rows.append(dict(panel=r['panel'], a=a, b=b, country_a=people[a]['country'],
                         country_b=people[b]['country'], Abaco_pair=int(a in ABACO and b in ABACO)))
    return rows


def local_rank(folder):
    rows = []
    for keys, group in grouped(read(folder, 'matched'), ('anchor', 'partner', 'markers')):
        results = Counter(r['result'] for r in group if r['eligible'] == '1')
        n = sum(results.values())
        rows.append(dict(**keys, eligible=n, closer=results['closer'], tied=results['tie'],
                         farther=results['farther'], thin=len(group)-n, limited=int(n < 19)))
    return rows


def window_comparison(folder):
    rows = []
    for table, key, variable in (('pair_scores', ('ref', 'a', 'b', 'markers'), 'per100'),
                                 ('eleuthera', ('anchor', 'partner', 'markers'), 'advantage'),
                                 ('within', ('ref', 'person', 'markers'), 'mismatch')):
        field = 'region' if table == 'pair_scores' else 'window'
        for k, group in grouped(read(folder, table), key):
            if group[0].get('role', 'Abaco') != 'Abaco':
                continue
            target, = [r for r in group if r[field] == 'target']
            values = [float(r[variable]) for r in group if r[field] == 'other' and r['eligible'] == '1']
            score = target[variable]
            high, low = 'NA', 'NA'
            if target['eligible'] == '1':
                high = sum(x >= float(score) for x in values)
                low = sum(x <= float(score) for x in values)
            rows.append(dict(measure=variable, ref=k.get('ref', 'archive_islands'),
                             a=k.get('a') or k.get('anchor') or k['person'],
                             b=k.get('b') or k.get('partner', 'NA'), markers=k['markers'],
                             sites=target['sites'], eligible=target['eligible'], value=score,
                             others=len(values), median=f'{median(values):.7f}' if values else 'NA',
                             ge=high, le=low))
    return rows


def decisions(folder):
    rows = []
    for keys, group in grouped(read(folder, 'pair_scores'), ('a', 'b')):
        if group[0]['role'] != 'Abaco':
            continue
        for region in ('target', 'unused'):
            row = dict(**keys, region=region)
            for ref in ('islands', 'Bahamas'):
                tests = [r for r in group if r['region'] == region and r['ref'] == ref]
                if len(tests) != 2:
                    raise ValueError('Missing pair test')
                row[ref] = ('thin' if not all(r['eligible'] == '1' for r in tests) else
                            'positive_both' if min(float(r['score']) for r in tests) > 0 else 'no')
            rows.append(row)
    trio = read(folder, 'trio')
    tests = [r for r in trio if r['region'] == 'target']
    leaders = {r['best'] for r in tests}
    result = 'unresolved'
    if len(tests) == 4 and len(leaders) == 1 and 'tie' not in leaders and all(r['eligible'] == '1' for r in tests):
        leader = next(iter(leaders))
        n = sum(r['region'].startswith('block') and r['ref'] == 'islands' and r['markers'] == 'all'
                and r['eligible'] == '1' and r['best'] == leader for r in trio)
        if n >= 3:
            result = leader
    return rows, [dict(a=ABACO[0], b=ABACO[1], c=ABACO[2], decision=result)]


def omit_quarter(folder):
    """Post hoc sensitivity of the ordering to a single 3 cM block."""
    histories = ('independent', 'AB', 'BC', 'AC', 'common', 'different')
    rows = []
    for keys, group in grouped(read(folder, 'trio'), ('ref', 'markers')):
        blocks = [r for r in group if r['region'].startswith('block')]
        for omit in blocks:
            keep = [r for r in blocks if r != omit]
            scores = {k: sum(float(r[k]) for r in keep) for k in histories}
            best, second = sorted(scores, key=scores.get, reverse=True)[:2]
            rows.append(dict(**keys, omit=omit['region'], sites=sum(int(r['sites']) for r in keep),
                             best=best, second=second, gap=f'{scores[best]-scores[second]:.6f}'))
    return rows


def summaries(folder):
    pair, trio = decisions(folder)
    return dict(recurrence=archive_hits(), local_rank=local_rank(folder), windows=window_comparison(folder),
                support=pair, joint=trio, omit_quarter=omit_quarter(folder))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('dest', type=Path, nargs='?', default=OUT)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True, parents=True)
    for table in ('assays', 'context', 'controls', 'eleuthera', 'identity', 'matched', 'mt_checks', 'mt_pairs',
                  'mt_quality', 'overlap', 'pair_scores', 'profiles', 'quality', 'recounts',
                  'references', 'trio', 'within', 'y_sites'):
        write(args.dest, table, read(args.source, table))
    write(args.dest, 'inputs', read(args.source, 'nuclear_sources') + read(args.source, 'mt_sources'))
    for name, records in summaries(args.dest).items():
        write(args.dest, name, records)
