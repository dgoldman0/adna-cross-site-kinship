"""Conditional age recovery on observed masks. No archaeological genotype enters the clock."""
from hashlib import sha256
from itertools import combinations
import numpy as np

REPS = 500
AGES = np.array([6., 12., 24.])


def stream(key, name):
    seed = sha256(f"31/{name}/{key}".encode()).digest()
    return np.random.default_rng(int.from_bytes(seed[:16], "big"))


def flank(g, cm, members, refs, origin, lower, upper, right, offset):
    """Build distances and call masks independently of the compiled ranking."""
    sites = np.arange(lower, upper)
    if not right:
        sites = sites[::-1]
    dist = np.abs(cm[sites] - origin)
    bank = g[np.ix_(refs, sites)]
    mask = g[np.ix_(members, sites)] < 2
    z, o = (bank == 0).sum(axis=0), (bank == 1).sum(axis=0)
    eligible = (z >= 2) & (o >= 2) & (z + o >= 14) & (mask.sum(axis=0) >= 2)
    selected = []
    for i in np.flatnonzero(eligible):
        if not selected or dist[i] - dist[selected[-1]] >= .02 - 1e-9:
            selected.append(i)
    d = dist[selected]
    f = ((o + .5) / (z + o + 1))[selected]
    mask = mask[:, selected]
    info = 0.
    for a, b in combinations(range(len(members)), 2):
        cm_d = d[mask[a] & mask[b]]
        r = (2 * AGES[[0, 2]] + offset[a] + offset[b]) / 100
        delta = np.exp(-r[0] * cm_d) - np.exp(-r[1] * cm_d)
        info += delta @ delta
    return (d, f, mask), info, np.diff(np.r_[0., d, 24.]).max()


def masks(g, s, members, refs, endpoints, tip, item):
    k = len(members)
    _, start, l, m, n, h = endpoints
    mid = np.array([(int(t["first"]) + int(t["last"])) / 2 for t in tip])
    offset = (mid - mid.min()) / 28
    sides, scores = [], []
    for right, name, origin, lo, hi in [(False, "left", start, l, m), (True, "right", start+8, n, h)]:
        side, score, gap = flank(g, s.cm, members, refs, origin, lo, hi, right, offset)
        np.testing.assert_equal(len(side[0]), int(item[name+"_n"]))
        np.testing.assert_allclose(gap, float(item[name+"_gap"]), atol=.000051)
        sides.append(side)
        scores.append(score)
    info = 4 * np.prod(scores) / (k * sum(scores)) if sum(scores) else 0
    np.testing.assert_allclose(info, float(item["info"]), atol=6e-8)
    return sides, offset


def integrate(lr, dist, rates):
    """Sum over 0..n intact observations. The last mass includes right censoring."""
    survival = np.exp(-dist[:, None] * rates)
    weights = -np.diff(survival, axis=0, prepend=1., append=0.)
    np.cumprod(lr, axis=1, out=lr)
    marginal = weights[0] + lr @ weights[1:]
    if not np.all(np.isfinite(marginal) & (marginal > 0)):
        raise ArithmeticError("Invalid integrated likelihood")
    return np.log(marginal)


def test_integral():
    d = np.array([.1, 2., 3.])
    lr = np.array([[2., .75, .75], [1., 1., 1.]])
    rates = np.array([.12, .24, .48])
    expected = []
    for r in rates:
        a, b, c = np.exp(-d*r)
        expected.append(1-a + 2*(a-b) + 1.5*(b-c) + 1.125*c)
    np.testing.assert_allclose(np.exp(integrate(lr, d, rates)), [expected, np.ones(3)])


def trials(key, tip, sides, offset, stress):
    rng = stream(key, "stress" if stress else "ordinary")
    n, k = len(AGES) * REPS, len(tip)
    age = np.repeat(AGES, REPS)[:, None]
    birth = np.column_stack([int(t["first"]) + rng.integers(int(t["years"]), size=n)
                            + rng.integers(int(t["ages"]), size=n) for t in tip])
    years = rng.uniform(24., 32., (n, 1)) if stress else 28.
    path = age + (birth - birth.min(axis=1, keepdims=True)) / years
    if stress and k >= 3:
        path[:, :2] -= age / 2
    loglik = np.zeros((n, len(AGES)))
    exact = np.zeros_like(loglik)
    for d, f, mask in sides:
        if stress:
            d, f, mask = d[::2], f[::2], mask[:, ::2]
        cross = rng.exponential(100 / path)
        if stress and k >= 3:
            cross[:, :2] = np.minimum(cross[:, :2], rng.exponential(200 / age))
        size = (n, len(d))
        founder = rng.random(size, dtype=np.float32) < f
        calls = []
        for i in range(k):
            inherit = (rng.random(size, dtype=np.float32) < .5) & (d < cross[:, i, None])
            x = np.where(inherit, founder, rng.random(size, dtype=np.float32) < f)
            if stress:
                x ^= rng.random(size, dtype=np.float32) < .01
            calls.append(x)
        for i, j in combinations(range(k), 2):
            rates = (2 * AGES + offset[i] + offset[j]) / 100
            observed = np.minimum(cross[:, i], cross[:, j])
            exact += np.log(rates) - observed[:, None] * rates
            positions = np.flatnonzero(mask[i] & mask[j])
            if not len(positions):
                continue
            a, b = calls[i][:, positions], calls[j][:, positions]
            p = f[positions]
            lr = .75 + (a == b) * np.where(a, .25 / p, .25 / (1-p))
            loglik += integrate(lr, d[positions], rates)
    return loglik, exact


def correct(scores, remote):
    delta = scores[:, 0] - scores[:, remote]
    prediction = delta > 0
    for c in (0, remote):
        sl = slice(REPS*c, REPS*(c+1))
        tie = np.where(delta[sl] == 0)[0] + REPS*c
        prediction[tie[::2]] = True
    return prediction[:REPS], ~prediction[REPS*remote:REPS*(remote+1)]
