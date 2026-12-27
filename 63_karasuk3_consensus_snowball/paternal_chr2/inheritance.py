"""Infer paternal transmission using the four reported diploid genotypes."""
from itertools import product

import numpy as np

from cohort import DIPLOID, write


def intervals(cm, step):
    """Partition [92,108], placing 104 inside the original closed interval."""
    for left in range(92, 108, step):
        right = left + step
        start = cm > left if left == 104 else cm >= left
        end = cm <= right if right in (104, 108) else cm < right
        yield f"{left}-{right}", start & end


def paternal_calls(father, mother, child):
    """Return dosage 0 or 2, -1 missing, -2 incompatible, -3 ambiguous."""
    lookup = np.full((4, 4, 4), -1, dtype=np.int8)
    alleles = [(0,), (0, 1), (1,)]
    for f, m, c in product(range(3), repeat=3):
        options = {a for a in alleles[f] for b in alleles[m] if a + b == c}
        lookup[f, m, c] = 2 * options.pop() if len(options) == 1 else (-3 if options else -2)
    return lookup[father, mother, child]


def control(family, tv, cm, out):
    father, mother, son1, son2 = family
    checkable = np.isin(mother, [0, 2]) & np.isin(father, [0, 2])
    rows = []
    for child, het in [(DIPLOID[2], son1 == 1), (DIPLOID[3], son2 == 1),
                       ("union", (son1 == 1) | (son2 == 1))]:
        ok = het & checkable
        # The father plays no part in the prediction.
        predicted = 2 - mother[ok]
        match = predicted == father[ok]
        n, m = int(ok.sum()), int(match.sum())
        ntv, mtv = int(tv[ok].sum()), int(match[tv[ok]].sum())
        passed = n >= 100 and ntv >= 20 and m >= .98 * n and mtv >= .95 * ntv
        rows.append(dict(child=child, checks=n, correct=m, tv_checks=ntv, tv_correct=mtv,
                         passed=int(passed)))
    write(out / "controls.tsv", rows)
    strata = []
    for label, region in [("92-108", np.ones_like(tv)), ("96-104", (cm >= 96) & (cm <= 104)),
                          *intervals(cm, 4)]:
        for kind, keep in (("all", region), ("tv", region & tv)):
            eligible = checkable & keep
            single = (son1 == 1) ^ (son2 == 1)
            other = np.where(son1 == 1, son2, son1)
            for status, group in (("both", (son1 == 1) & (son2 == 1)), ("one", single)):
                mask = eligible & group
                bad = mask & (father == mother)
                strata.append(dict(window=label, kind=kind, sons=status, checks=int(mask.sum()),
                                   correct=int((mask & (father != mother)).sum()),
                                   conflicts=int(bad.sum()), other_matches=int((bad & single & (other == father)).sum()),
                                   other_missing=int((bad & single & (other == 3)).sum()),
                                   other_incompatible=int((bad & single & (other == 2 - father)).sum())))
    for kind, col, total in (("all", "correct", "checks"), ("tv", "tv_correct", "tv_checks")):
        subset = [r for r in strata if r["window"] == "92-108" and r["kind"] == kind]
        assert sum(r["correct"] for r in subset) == rows[2][col]
        assert sum(r["checks"] for r in subset) == rows[2][total]
    write(out / "control_review.tsv", strata)
    return all(r["passed"] for r in rows)


def classify(n, discordant):
    if n < 20:
        return "sparse"
    if 20 * discordant < n:
        return "same"
    if 20 * discordant > 19 * n:
        return "different"
    return "mixed"


def infer(data, out):
    f, m, s1, s2 = data["family"]
    cm, tv, bp = data["cm"], data["tv"], data["bp"]
    passed = control(data["family"], tv, cm, out)
    a, b = paternal_calls(f, m, s1), paternal_calls(f, m, s2)
    certain = (a >= 0) & (b >= 0)
    shared = certain & (a == b)
    split = certain & (a != b)
    informative = (f == 1) & np.isin(m, [0, 2])
    for child, observed in ((s1, a), (s2, b)):
        valid = informative & (child < 3)
        predicted = 2 * child[valid].astype(int) - m[valid]
        assert np.array_equal(observed[valid], np.where(np.isin(predicted, [0, 2]), predicted, -2))
    primary = informative & (s1 == 1) & (s2 == 1)
    assert np.all(shared[primary]) and np.array_equal(a[primary], 2 - m[primary])
    assert (data["templates"][:, primary] == 1).all()
    assert np.all((f == 1)[split])
    assert np.all(np.sum([mask for _, mask in intervals(cm, 1)], axis=0) == 1)
    assert np.all(np.sum([mask for _, mask in intervals(cm, 2)], axis=0) == 1)
    core = (cm >= 96) & (cm <= 104)
    assert np.array_equal(core, (bp >= 73193440) & (bp <= 79859819))
    windows = [("92-108", np.ones_like(core)), ("96-104", core),
               *intervals(cm, 4), *intervals(cm, 2), *intervals(cm, 1)]
    rows = []
    availability = []
    for label, region in windows:
        for kind, mask in (("all", region), ("tv", region & tv)):
            info = mask & informative
            same = int((info & shared).sum())
            diff = int((info & split).sum())
            # Descriptive audit after the first comparison. Account for every
            # site in the fixed bins without using outside observations.
            het = mask & (f == 1)
            available = info & (s1 < 3) & (s2 < 3)
            availability.append(dict(
                window=label, kind=kind, father_missing=int((mask & (f == 3)).sum()),
                father_hom=int((mask & np.isin(f, [0, 2])).sum()), father_het=int(het.sum()),
                mother_missing=int((het & (m == 3)).sum()), mother_het=int((het & (m == 1)).sum()),
                mother_hom=int(info.sum()), son_missing=int((info & ~available).sum()),
                incompatible=int((available & ~certain).sum()), different=diff,
                both_hom=int((info & shared & (s1 != 1)).sum()), both_het=int((mask & primary).sum()),
                shared_father_hom=int((mask & shared & (f != 1)).sum()),
                shared_father_het=int((mask & shared & (f == 1)).sum())))
            rows.append(dict(window=label, kind=kind, markers=int(mask.sum()),
                             start_bp=bp[region][0], end_bp=bp[region][-1],
                             missing=int((mask & ((a == -1) | (b == -1))).sum()),
                             incompatible=int((mask & ((a == -2) | (b == -2))).sum()),
                             informative=same + diff, same=same, different=diff,
                             state=classify(same + diff, diff), primary=int((mask & primary).sum()),
                             all_shared=int((mask & shared).sum()), all_split=int((mask & split).sum())))
    write(out / "transmission.tsv", rows)
    write(out / "marker_availability.tsv", availability)
    return passed, dict(primary=primary, shared=shared, split=split, first=a, second=b)
