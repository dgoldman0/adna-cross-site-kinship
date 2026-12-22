"""Reconstruct the review set from the original public labels and screening QC."""
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent
V = BASE/'01_viking_age_pilot/outputs'
A = BASE/'03_adaptive_kinship/outputs'
ROSTER = V/'viking_roster.tsv'
TRACTS = V/'c23_eur_calibrated_gp_tracts.tsv'
RUMIN = 'PCA0244-PCA0246'
STRESS = 'PCA0333-PCA0386'
FILES = (ROSTER, TRACTS, V/'c23_eur_calibrated_gp_summary.tsv',
         A/'inputs.tsv', A/'review.tsv', A/'stability/pairs.tsv',
         A/'regional/viking/checks.tsv', A/'viking/sources.tsv',
         A/'viking/memberships.tsv', A/'viking/chromosomes.tsv',
         A.parent/'marker_priority.c', A.parent/'panels.py', A.parent/'study_paths.py',
         ROOT/'DESIGN.md', ROOT/'cohort.py', ROOT/'hmm.cpp', ROOT/'model.py',
         ROOT/'run.py', ROOT/'simulate.py')


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        for row in rows:
            if row.keys() != rows[0].keys():
                raise ValueError('Inconsistent columns')
            w.writerow({k: round(float(v), 9) if isinstance(v, float) else v
                        for k,v in row.items()})


def digest(path):
    h = sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


def ledger():
    rows = read(A/'inputs.tsv')[:4]  # upstream hashes from Study 3
    for path in FILES:
        rows.append(dict(input_id=str(path.relative_to(BASE)),
                         public_source_accession='PRJEB48333 via Study 1' if 'c23_' in path.name
                         else 'study file', size_bytes=path.stat().st_size, sha256=digest(path)))
    return rows


def key(row):
    return tuple(sorted((row['id1'], row['id2'])))


def cohort():
    people = [p for p in read(ROSTER) if p['role']=='PRIMARY']
    ix = {p['master_id']:i for i,p in enumerate(people)}
    if len(ix)!=len(people) or len({p['genetic_id'] for p in people})!=len(people):
        raise ValueError('Duplicate primary')
    labels = defaultdict(set)
    omitted = set()
    for p in people:
        for text in p['aadr_family_rel'].split(','):
            parts = text.strip().split(':')
            if len(parts)!=3 or not parts[0].startswith('1.0d') or not set(parts[1:])<=ix.keys():
                continue
            label, a, b = parts
            pair = '-'.join(sorted((a,b)))
            if label in ('1.0d brothers', '1.0d siblings'):
                labels[pair].add('sib')
            elif re.fullmatch(r'1\.0d (?:(?:father|mother)-(?:daughter|son)|(?:daughter|son)-(?:father|mother))(?:\(orderUnknown\))?', label):
                labels[pair].add('pc')
            else:
                omitted.add(pair)
    labels[RUMIN].add('rumin')
    labels[STRESS].add('mixture')
    review = {key(r):r for r in read(A/'review.tsv') if r['study']=='viking'}
    checks = {key(r):r for r in read(A/'regional/viking/checks.tsv')}
    profiles = {key(r):r for r in read(A/'viking/chromosomes.tsv')}
    result = []
    by_id = {}
    for pair, choices in sorted(labels.items()):
        a,b = pair.split('-')
        i,j = sorted((ix[a],ix[b]))
        x,y = people[i], people[j]
        k = tuple(sorted((x['genetic_id'],y['genetic_id'])))
        r = review[k]
        profile = profiles.get(k, {})
        ratios = [float(profile[f'chr{c}']) for c in range(1,23)
                  if profile.get(f'chr{c}','NA')!='NA']
        code = [s['skeletal_code'].strip() for s in (x,y)]
        why = 'eligible'
        if len(choices)!=1:
            why = 'conflict'
        elif a==b or code[0]==code[1] or any(t in ('','..') for t in code):
            why = 'specimen'
        elif r['status']!='scored':
            why = r['status']
        elif ('check_identity' in (r['call'], *checks.get(k, {}).values())
              or (len(ratios)==22 and max(abs(v-.5) for v in ratios)<.12)):
            why = 'identity'
        label = next(iter(choices)) if len(choices)==1 else 'conflict'
        row = dict(pair=pair, label=label, status=why, component=pair, i=i, j=j,
                   overlap=int(r['overlap']), tv=int(r['tv']), background=r['background'],
                   background_tv=r['background_tv'], call=r['call'], chromosomes=len(ratios),
                   minimum=min(ratios,default='NA'), maximum=max(ratios,default='NA'),
                   lab_only=int(any(t.startswith('no information') for t in code)))
        for n, person in enumerate((x,y),1):
            for name in ('genetic_id','master_id','skeletal_code','sex','locality','mt_haplo','y_haplo'):
                row[name+str(n)] = person[name]
        result.append(row)
        if why=='eligible' and label in ('sib','pc'):
            group = by_id.get(a,{a}) | by_id.get(b,{b})
            by_id.update({t:group for t in group})
    for row in result:
        a = row['pair'].split('-')[0]
        if a in by_id:
            row['component'] = min(by_id[a])
    return result, [dict(pair=k, reason='unspecified_or_malformed') for k in sorted(omitted-labels.keys())]


def intervals():
    return [r for r in read(TRACTS) if r['pair']=='PCA0244 x PCA0246' and float(r['len_cm'])>=8]
