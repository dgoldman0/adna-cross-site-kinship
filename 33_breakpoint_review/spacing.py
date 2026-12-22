"""Matched age estimators on the same genotypes with and without marker spacing."""
import argparse
from itertools import combinations
import multiprocessing as mp
from pathlib import Path
import sys
from time import monotonic
import numpy as np

from ledger import ROOT, check, plan, save, source
from markers33 import Data, by_bin, pattern, sites, stream, subset_states, table
from carriers import BIN, CELLS, REPS, birth_paths, draw_side, trace

sys.path.insert(0, str(ROOT/"31_inverted_search"))
import clock

OLD_HASH = "8fcd093882661c2867429ddb63c124e2097631abf63f444cec41a7405d2044ea"


def integrated(log_ratio, distance, rates):
    """Marginal log likelihood of n+1 possible intact prefixes, including zero."""
    survival = np.exp(-distance[:, None]*rates)
    mass = -np.diff(survival, axis=0, prepend=1., append=0.)
    logw = np.log(mass, out=np.full_like(mass, -np.inf), where=mass > 0)
    prefixes = np.empty((len(log_ratio), len(distance)+1))
    prefixes[:, 0] = 0
    np.cumsum(log_ratio, axis=1, out=prefixes[:, 1:])
    values = []
    for w in logw.T:
        q = prefixes+w
        peak = q.max(axis=1)
        values.append(peak + np.log(np.exp(q-peak[:, None]).sum(axis=1)))
    return np.column_stack(values)


def check_integral():
    rng = stream("integral")
    for n in (0, 3, 150):
        d = np.sort(rng.integers(0, 2400, n)/100)
        lr = rng.uniform(.75, 1.5, (10, n))
        rates = np.array([.12, .48])
        np.testing.assert_allclose(integrated(np.log(lr), d, rates),
                                   clock.integrate(lr.copy(), d, rates), atol=1e-10, rtol=0)


def compare(calls, f, d, offset):
    n, k, _ = calls.shape
    members, states = subset_states(k)
    bins = np.minimum(CELLS-1, np.floor(d/BIN).astype(int))
    values = by_bin(table(states, f), pattern(calls), bins, CELLS)
    labels, distance, _ = trace(values, members)
    age = np.zeros((n, 2))
    for i, j in combinations(range(k), 2):
        rates = (2*clock.AGES[[0, 2]] + offset[i]+offset[j])/100
        left, right = calls[:, i], calls[:, j]
        log_ratio = np.log(.75+(left == right)*np.where(left, .25/f, .25/(1-f)))
        age += integrated(log_ratio, d, rates)
    return np.column_stack((distance/2, age[:, 0]-age[:, 1])), labels


def choices(d, stress):
    thin = []
    for j, x in enumerate(d):
        if not thin or x-d[thin[-1]] >= .02-1e-9:
            thin.append(j)
    return [ix[::1+stress] for ix in (np.arange(len(d)), np.array(thin, dtype=int))]


def experiment(row):
    key = row["key"]
    members = row["people"].split(",")
    tips = [DATA.people[m] for m in members]
    mid = np.array([(int(t["first"])+int(t["last"]))/2 for t in tips])
    offset = (mid-mid.min())/28
    start = int(row["start"])
    w = DATA.window(members, int(row["chrom"]), start-24, start+32)
    arms = []
    for left, origin in ((True, start), (False, start+8)):
        lo, hi = (origin-24, origin) if left else (origin, origin+24)
        ix = sites(w, len(members), lo, hi, False)
        if left:
            ix = ix[::-1]
        arms.append((w.f[ix], np.abs(w.cm[ix]-origin)))
    output, carrier_rows = [], []
    for stress in (0, 1):
        trials = []
        totals = np.zeros((2, 6), dtype=int)
        for batch in range(4):
            rng = stream(key, "spacing", stress, batch)
            age, path = birth_paths(tips, stress, rng)
            scores = np.zeros((2, 2*REPS, 2))
            counts = [0, 0]
            for f, d in arms:
                calls, cross = draw_side(rng, f, d, age, path, stress)
                for i, chosen in enumerate(choices(d, stress)):
                    score, labels = compare(calls[:, :, chosen], f[chosen], d[chosen], offset)
                    scores[i] += score
                    counts[i] += len(chosen)
                    if batch:
                        alive = cross[:, :, None] > (np.arange(CELLS)+.5)*BIN
                        size = alive.sum(axis=1)
                        target = sum(x.astype(int) << j for j, x in enumerate(alive.transpose(1, 0, 2)))
                        hit = labels == np.where(size >= 2, target, 0)
                        for j, group in enumerate((size >= 2, size < 2, (size >= 2) & (size < len(tips)))):
                            totals[i, 2*j:2*j+2] += [group.sum(), (group & hit).sum()]
            check(np.isfinite(scores).all(), "Nonfinite age scores")
            trials.append(np.round(scores, 9))
        for i, spacing in enumerate(("all", "spaced")):
            cols = "active active_exact inactive inactive_exact subset subset_exact".split()
            carrier_rows.append(dict(key=key, stress=stress, density=spacing,
                                     **dict(zip(cols, totals[i], strict=True))))
            for j, method in enumerate(("nested", "pairwise")):
                cutoff = float(np.round(np.median(trials[0][i, :, j]), 9))
                a = np.concatenate([s[i, :REPS, j] for s in trials[1:]])
                b = np.concatenate([s[i, REPS:, j] for s in trials[1:]])
                output.append(dict(key=key, stress=stress, density=spacing, method=method,
                                   sites=counts[i], threshold=cutoff, per_age=len(a),
                                   young=int((a > cutoff).sum()), young_tied=int((a == cutoff).sum()),
                                   old=int((b < cutoff).sum()), old_tied=int((b == cutoff).sum())))
    return output, carrier_rows


def main():
    global DATA
    start = monotonic()
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "prep", "out"):
        p.add_argument("--"+name, required=True, type=Path)
    p.add_argument("--reverse", action="store_true")
    a = p.parse_args()
    src = source(Path(clock.__file__), "31_inverted_search/clock.py", "adna-cross-site-kinship")
    check(src["sha256"] == OLD_HASH, "Study 31 age model changed")
    check_integral()
    DATA = Data(a.work, a.prep)
    keys, _ = plan()
    a.out.mkdir(parents=True, exist_ok=False)
    save(a.out, "spacing_input", [src])
    rows, bins = [], []
    with mp.get_context("fork").Pool(2 if a.reverse else 4) as pool:
        for n, values in enumerate(pool.imap(experiment, keys[::-1] if a.reverse else keys), 1):
            rows.extend(values[0])
            bins.extend(values[1])
            if n == 1 or n % 12 == 0:
                print("Matched age comparison", n, "of", len(keys), round(monotonic()-start, 2),
                      "seconds", flush=True)
    save(a.out, "spacing", sorted(rows, key=lambda r: tuple(r.values())))
    save(a.out, "spacing_bins", sorted(bins, key=lambda r: tuple(r.values())))


if __name__ == "__main__":
    main()
