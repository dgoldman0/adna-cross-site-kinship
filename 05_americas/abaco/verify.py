"""Check the Abaco study offline using only the Python standard library."""
from collections import Counter
import hashlib
from itertools import combinations, product
import math
import re
from statistics import median

from fetch import runs
from summarize import ABACO, OUT, PREVIOUS, grouped, read, summaries

PEOPLE = tuple(r['person'] for r in runs() if r['file'].endswith('.bam'))
A, B, C, D, E, F, G = PEOPLE
FOCAL = {(A, B), (B, C), (A, C)}
CONTROLS = {(D, E), (F, G)}
MODES = ('all', 'tv')
REFS = ('islands', 'Bahamas')


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(name):
    return read(OUT, name)


def index(table, *keys):
    data = rows(table)
    lookup = {tuple(r[k] for k in keys): r for r in data}
    check(len(data) == len(lookup), 'Repeated row in '+table)
    return lookup


def files():
    check((A, B, C) == ABACO and (D, E, F, G) == ('I17903', 'I17906', 'I13558', 'I14883'), 'Cohort')
    sources = index('inputs', 'input_id')
    raw = runs()+runs(True)
    check(len(raw) == 66 and sum(int(r['bytes']) for r in raw) == 3261329953, 'Archive sizes')
    for r in raw:
        s = sources[r['file'],]
        check(s['size_bytes'] == r['bytes'] and r['run'] in s['public_source_accession']
              and re.fullmatch('[0-9a-f]{64}', s['sha256']), r['file'])
    archived = {r['input_id']: r for k in ('inputs', 'panels', 'public_sources') for r in read(PREVIOUS, k)}
    for (name,), r in sources.items():
        if name.endswith('.tsv') and name not in ('all.tsv', 'islands.tsv'):
            folder = OUT if name in ('runs.tsv', 'mt_runs.tsv') else PREVIOUS
            data = (folder/name).read_bytes()
            check(hashlib.sha256(data).hexdigest() == r['sha256'] and len(data) == int(r['size_bytes']), name)
        elif name in archived:
            check(all(r[k] == archived[name][k] for k in ('size_bytes', 'sha256')), name)
    check(len(sources) == 86, 'Input manifest')
    check(len({r['sample'] for r in runs()}) == 7, 'Nuclear samples')


def archive():
    people = {r['master_id']: r for r in read(PREVIOUS, 'people') if r['region'] == 'islands'}
    assays = rows('assays')
    check(len(assays) == 8 and {r['person'] for r in assays} == set(PEOPLE), 'Archive assays')
    for k in ('skeletal_code', 'library'):
        check(len({r[k] for r in assays}) == 7, k)
    for r in assays:
        old = people[r['person']]
        check(all(r[k] == old[k] for k in ('skeletal_code', 'sex', 'locality', 'year', 'lo', 'hi')),
              'Assay identity and date')
        check((r['discovery'] == '1') == (r['assay'] == old['genetic_id']), 'Discovery assay')
    check({r['assay'] for r in assays if r['person'] == C} == {C+'.AG', C+'.SG'}, 'Hope Town assays')
    dates = index('context', 'a', 'b')
    for k, gaps in [((A, B), (60, 223, 387)), ((B, C), (0, 70, 222)), ((A, C), (39, 153, 266))]:
        r = dates[k]
        check(r['archive'] == r['tables'] == 'none' and r['direct'] == '1'
              and tuple(float(r[z]) for z in ('min_gap', 'central_gap', 'max_gap')) == gaps, 'Date gaps')
    check(dates[D, E]['tables'] == 'S5=first' and dates[F, G]['tables'] == 'S5=second', 'Controls')
    earlier = {(r['panel'], r['a'], r['b']): r for r in read(PREVIOUS, 'evidence')}
    overlap = index('overlap', 'panel', 'a', 'b')
    check(set(overlap) == {(f, *k) for f in ('islands', 'all') for k in FOCAL}, 'Search comparisons')
    for k, r in overlap.items():
        check(r['overlap'] == r['unique'] == earlier[k]['overlap'] and
              r['tv'] == r['unique_tv'] == earlier[k]['tv'], k)
    refs = index('references', 'person')
    fam = {r['master_id']: r['inferred'] for r in read(PREVIOUS, 'families') if r['panel'] == 'islands'}
    check(len(refs) == len(fam) == 225, 'Island panel')
    blocked = {fam[k] for k in PEOPLE}
    reps = set()
    for j in set(fam.values()) - blocked:
        reps.add(min((k for k in fam if fam[k] == j), key=lambda k: (-int(people[k]['snps']), k)))
    local = {k for k in reps if people[k]['country'] == 'Bahamas'}
    check(reps == {k for (k,), r in refs.items() if r['chosen'] == '1'}
          and len(reps) == 193 and len(local) == 23, 'Family representation')
    matched = index('matched', 'anchor', 'partner', 'comparator', 'markers')
    check(set(matched) == {(x, y, z, m) for x, y, z, m in product(ABACO, ABACO, local, MODES)
                           if x != y}, 'Matched comparison roster')
    for r in matched.values():
        d = float(r['comparator_diff'])-float(r['partner_diff'])
        check(r['result'] == ('closer' if d < 0 else 'tie' if d == 0 else 'farther'), 'Matched difference')
        check((r['eligible'] == '1') == (int(r['sites']) >= (100 if r['markers'] == 'all' else 15)), 'Minimum')
    check(Counter(r['panel'] for r in rows('recurrence')) == {'islands': 14, 'all': 32}, 'Earlier recurrence')
    for r in rows('eleuthera'):
        if r['window'] != 'target':
            continue
        q = matched[r['anchor'], r['partner'], 'PC537', r['markers']]
        check(r['sites'] == q['sites'] and abs(float(r['advantage']) -
              (float(q['partner_diff'])-float(q['comparator_diff']))/int(q['sites'])) < 1e-8, 'Eleuthera')


def controls():
    qc = index('controls', 'ref', 'markers')
    profiles = index('profiles', 'ref', 'markers', 'a', 'b', 'chrom')
    check(len(profiles) == 23*21*4, 'Profile count')
    for ref, mode in product(REFS, MODES):
        values = {}
        for a, b in combinations(PEOPLE, 2):
            rows_c = [profiles[ref, mode, a, b, str(c)] for c in range(23)]
            for key in ('sites', 'differences', 'expected'):
                check(abs(sum(float(r[key]) for r in rows_c[1:])-float(rows_c[0][key])) < .00002, key)
            for r in rows_c:
                check(abs(float(r['differences']) / float(r['expected'])-float(r['ratio'])) < 1e-6, 'Ratio')
            values[a, b] = float(rows_c[0]['ratio'])
        bench = median(v for k, v in values.items() if k not in FOCAL | CONTROLS)
        check(min(values.values()) >= .65 and max(values[k] for k in CONTROLS) < bench, 'Identity/controls')
        check(qc[ref, mode]['passed'] == '1' and abs(bench-float(qc[ref, mode]['cross_median'])) < 2e-6,
              'Cross-group comparison')


def nuclear():
    ids = index('identity', 'capture', 'archive')
    check(len(ids) == 49 and len(rows('quality')) == 7, 'Assay counts')
    recount = index('recounts', 'person', 'chrom')
    for k in PEOPLE:
        v = ids[k, k]
        check(int(v['sites']) >= 5000 and float(v['agreement']) >= .95, k)
        check(all(float(v['agreement']) > float(ids[k, j]['agreement']) for j in PEOPLE if j != k), 'Sample swap')
        for c in ('4', '7', '9', '11', '13'):
            x = recount[k, c]
            check(int(x['end_bp'])-int(x['start_bp']) == 249999 and
                  int(x['raw_bases']) >= int(x['filtered_bases']) > 0, k)
    pairs = rows('pair_scores')
    for r in pairs:
        n = int(r['sites'])
        check(math.isfinite(float(r['score'])) and (not n or (
              0 <= float(r['mismatch']) <= 1 and abs(float(r['per100'])*n/100-float(r['score'])) < .0001)),
              'Pair score')
    check(len([r for r in pairs if r['region'] == 'target']) == 21*4, 'Target scores')
    primary = {(r['ref'], r['a'], r['b'], r['markers']): r for r in pairs if r['region'] == 'target'}
    for ref in REFS:
        positives = {(a, b) for a, b in combinations(PEOPLE, 2) if all(
            primary[ref, a, b, m]['eligible'] == '1' and float(primary[ref, a, b, m]['score']) > 0
            for m in MODES)}
        expected = {(A, B), (D, E), (F, G)} if ref == 'islands' else {(A, B), (B, C), (D, E), (A, F), (B, F)}
        check(positives == expected, 'Both-marker comparisons')
    check(all(float(r['score']) > 0 for r in pairs if r['region'] == 'previous'), 'Wider intervals')
    for keys, g in grouped(pairs, ('ref', 'a', 'b', 'markers')):
        if (keys['a'], keys['b']) not in FOCAL:
            continue
        target, = [r for r in g if r['region'] == 'target']
        unused, = [r for r in g if r['region'] == 'unused']
        blocks = [r for r in g if r['region'].startswith('block')]
        tiles = [r for r in g if r['region'] == 'other']
        check(len(blocks) == 4 and len(tiles) == 251 and all(r['chrom'] != '7' for r in tiles), 'Regions')
        check(int(target['sites']) == sum(int(r['sites']) for r in blocks) >= int(unused['sites']), 'Sites')
        check(abs(float(target['score'])-sum(float(r['score']) for r in blocks)) < 3e-6, 'Score sum')
    histories = ('independent', 'AB', 'BC', 'AC', 'common', 'different')
    check(len(rows('trio')) == 20, 'Complete trio')
    for keys, g in grouped(rows('trio'), ('ref', 'markers')):
        target, = [r for r in g if r['region'] == 'target']
        check(len(g) == 5, 'Trio blocks')
        for key in histories+('sites',):
            check(abs(float(target[key])-sum(float(r[key]) for r in g if r != target)) < 3e-6, key)
        for r in g:
            best = max(float(r[k]) for k in histories)
            leaders = [k for k in histories if float(r[k]) == best]
            check(r['best'] == (leaders[0] if len(leaders) == 1 else 'tie'), 'Trio maximum')
        check(target['best'] == 'different' and target['eligible'] == '1', 'Trio ordering')
        if keys == {'ref': 'islands', 'markers': 'all'}:
            check(sum(r['best'] == 'different' and r['region'] != 'target' and r['eligible'] == '1'
                      for r in g) == 3, 'Block agreement')
        if keys == {'ref': 'islands', 'markers': 'tv'}:
            check(abs(float(target['different'])-float(target['AB'])-.093684) < 1e-6, 'Close ordering')
    for r in [*pairs, *rows('trio')]:
        if r['region'] in ('target', 'unused'):
            check(float(r['start_cm']) == 122.73 and float(r['end_cm']) == 134.73 and r['chrom'] == '7',
                  'Fixed interval')
            check((r['eligible'] == '1') == (int(r['sites']) >= (100 if r['markers'] == 'all' else 15)), 'Sites')


def lineages():
    mt = index('mt_quality', 'person')
    check({k for k, in mt} == {r['person'] for r in runs(True)}, 'Maternal panel')
    check(all(int(r['split_sites']) >= 10000 and int(r['split_differences']) == 0 and
              r['eligible'] == '1' for r in mt.values()), 'Read split')
    pairs = index('mt_pairs', 'a', 'b')
    check(set(pairs) == set(combinations(sorted(k for k, in mt), 2)), 'Maternal comparisons')
    check(sum(r['eligible'] == '1' for r in pairs.values()) == 300, 'Maternal coverage total')
    check({b for (a, b), r in pairs.items() if a == A and r['eligible'] == '1'
           and r['whole_differences'] == '0'} |
          {a for (a, b), r in pairs.items() if b == A and r['eligible'] == '1'
           and r['whole_differences'] == '0'} == {'I13559', 'I13560', 'I13737', 'I14923'},
          'Maternal matches outside the selected trio')
    for (a, b), r in pairs.items():
        check((int(r['interior'])*10 >= 9*15447) == (r['eligible'] == '1'), 'Maternal coverage')
        check(0 <= int(r['tv']) <= int(r['differences']) <= int(r['whole_differences']) <= int(r['whole'])
              and int(r['tv']) <= int(r['whole_tv']) <= int(r['whole_differences']), 'Maternal counts')
    for k in CONTROLS:
        check(pairs[k]['eligible'] == '1' and int(pairs[k]['differences']) > 0, 'Maternal controls')
    checks = index('mt_checks', 'person', 'bp')
    for (k, bp), r in checks.items():
        check(int(r['first_total'])+int(r['second_total']) == int(r['depth'])
              and int(r['first'])+int(r['second']) == int(r['support']), 'Indexed depths')
    for a, b in FOCAL:
        diff = [int(bp) for k, bp in checks if k == a and checks[k, bp]['call'] != checks[b, bp]['call']
                and 'NA' not in (checks[k, bp]['call'], checks[b, bp]['call'])]
        check(len(diff) == int(pairs[a, b]['whole_differences']) and
              sum(577 <= i <= 16023 for i in diff) == int(pairs[a, b]['differences']), 'Maternal differences')
    for k in (A, C):
        for bp in ('200', '10646'):
            r = checks[k, bp]
            check(r['support'] == r['depth'] and min(int(r['first']), int(r['second'])) >= 4, 'B2e difference')
    y = index('y_sites', 'person', 'marker')
    check(set(y) == set(product((A, B), ('M3', 'M907'))), 'Paternal sites')
    for r in y.values():
        n = sum(int(r[x]) for x in 'ACGT')
        call = next((x for x in 'ACGT' if n >= 3 and 10*int(r[x]) >= 9*n), 'unresolved')
        check(r['call'] == call and n == int(r['depth']), 'Paternal depth')


if __name__ == '__main__':
    files()
    archive()
    controls()
    nuclear()
    lineages()
    for name, expected in summaries(OUT).items():
        check(rows(name) == [{k: str(v) for k, v in r.items()} for r in expected], name)
    print('Checked the source manifest, search masks, 22-autosome profiles, controls and 35 read recounts.')
    print('Verified local matches, window summaries, sharing decisions and 325 mitochondrial comparisons.')
