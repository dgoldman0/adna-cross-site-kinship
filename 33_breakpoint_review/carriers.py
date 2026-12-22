"""Follow a planted copy outward from a given core and evaluate the inferred carrier sets."""
import numpy as np
from ledger import check
from markers33 import by_bin, pattern, sampled, sites, stream, subset_states, table

BIN = .5
SPAN = 24
CELLS = 48
REPS = 100
METHODS = ("nested", "joint_end", "tv")


def trace(values, sets):
    """Forward and backward max-sums keep tied memberships visible."""
    n, k, m = values.shape
    check(k == len(sets) and not sets[0], "Carrier set order")
    code = np.array([sum(1 << i for i in group) for group in sets])
    loss = (code[:, None] & code) == code
    change = np.where(loss, np.where(np.eye(k, dtype=bool), 0., -4.), -np.inf)
    forward = np.empty_like(values)
    f = np.broadcast_to(change[-1], (n, k)) + values[:, :, 0]
    forward[:, :, 0] = f
    for j in range(1, m):
        f = (f[:, :, None] + change).max(axis=1) + values[:, :, j]
        forward[:, :, j] = f
    optimum = f.max(axis=1)
    back = np.zeros_like(f)
    for j in reversed(range(m)):
        forward[:, :, j] += back
        back = ((back + values[:, :, j])[:, None, :]+change).max(axis=2)
    np.testing.assert_allclose(optimum, back[:, -1], rtol=0, atol=1e-7)
    keep = np.abs(forward - optimum[:, None, None]) <= 1e-8
    check(keep.any(axis=1).all(), "Optimal path missing")
    tie = keep.sum(axis=1) > 1
    chosen = code[keep.argmax(axis=1)]
    chosen[tie] = -1
    # Ambiguous sets get no exact credit. Use the midpoint of the range
    # of supported pair fractions for the distance at an ambiguous bin.
    k0 = len(sets[-1])
    fraction = np.array([len(s)*(len(s)-1)/(k0*(k0-1)) for s in sets])
    low = np.where(keep, fraction[None, :, None], np.inf).min(axis=1)
    high = np.where(keep, fraction[None, :, None], -np.inf).max(axis=1)
    return chosen, (low+high).sum(axis=1)*(BIN/2), optimum


def birth_paths(tips, stress, rng):
    age = np.repeat([6., 24.], REPS)[:, None]
    b = np.column_stack([int(t["first"]) + rng.integers(int(t["years"]), size=len(age))
                         + rng.integers(int(t["ages"]), size=len(age)) for t in tips])
    years = rng.uniform(24., 32., size=age.shape) if stress else 28.
    path = age + (b - b.min(axis=1, keepdims=True))/years
    if stress:
        path[:, :2] -= age/2
    return age, path


def draw_side(rng, f, d, age, path, stress):
    n, k = path.shape
    cross = rng.exponential(100/path)
    if stress:
        cross[:, :2] = np.minimum(cross[:, :2], rng.exponential(200/age))
    size = n, len(f)
    founder = rng.random(size) < f
    calls = []
    for i in range(k):
        inherited = d[None, :] < cross[:, i, None]
        x = np.where(inherited, founder, rng.random(size) < f)
        calls.append(sampled(rng, x, rng.random(size) < f, stress))
    return np.stack(calls, axis=1), cross


def one_side(rng, w, ix, d, age, path, stress):
    k = path.shape[1]
    f = w.f[ix]
    calls, cross = draw_side(rng, f, d, age, path, stress)
    codes = pattern(calls)
    sets, assignments = subset_states(k)
    scores = table(assignments, f)
    bins = np.minimum(CELLS-1, np.floor(d/BIN).astype(int))
    values = by_bin(scores, codes, bins, CELLS)
    tv = by_bin(scores, codes, bins, CELLS, np.flatnonzero(w.tv[ix]))
    at_midpoint = (np.arange(CELLS)+.5)*BIN < cross[:, :, None]
    truth = (at_midpoint * (1 << np.arange(k))[None, :, None]).sum(axis=1)
    truth[at_midpoint.sum(axis=1) < 2] = 0
    # For comparison, a single common endpoint cannot represent a surviving subset.
    results = [trace(values, sets), trace(values[:, [0, -1]], [sets[0], sets[-1]]), trace(tv, sets)]
    return truth, results


def classify(distance, threshold):
    # Compare using exact integer multiples of fractional pair-bin distances,
    # rounded well below a single such step. Split decision ties in half.
    d = np.round(distance, 9)
    value = float(np.round(np.median(d), 9)) if threshold is None else threshold
    return (value, int((d[:REPS] > value).sum()), int((d[:REPS] == value).sum()),
            int((d[REPS:] < value).sum()), int((d[REPS:] == value).sum()))


def recover(key, w, start, tips, stress, phase, limits):
    rng = stream(key, phase, stress, "outward")
    k = len(tips)
    age, path = birth_paths(tips, stress, rng)
    sides = []
    for left in (True, False):
        origin = start if left else start+8
        lo, hi = (origin-SPAN, origin) if left else (origin, origin+SPAN)
        ix = sites(w, k, lo, hi, stress)
        if left:
            ix = ix[::-1]
        sides.append(one_side(rng, w, ix, np.abs(w.cm[ix]-origin), age, path, stress))
    truth = np.concatenate([t for t, result in sides], axis=1)
    active = truth != 0
    subset = active & (truth != (1 << k)-1)
    out = []
    for j, method in enumerate(METHODS):
        fits = np.concatenate([result[j][0] for t, result in sides], axis=1)
        distances = sum(result[j][1] for t, result in sides)/2
        threshold = None if phase == "train" else limits[key, stress, method]
        v, young, ytie, old, otie = classify(distances, threshold)
        hit = fits == truth
        out.append(dict(key=key, stress=stress, method=method, per_age=REPS,
                        active=int(active.sum()), active_exact=int((active & hit).sum()),
                        inactive=int((~active).sum()), inactive_exact=int((~active & hit).sum()),
                        subset=int(subset.sum()), subset_exact=int((subset & hit).sum()),
                        ambiguous=int((fits == -1).sum()), threshold=v,
                        young=young, young_tied=ytie, old=old, old_tied=otie))
    return out
