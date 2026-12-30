"""Apply ancient masks to synthetic births and measure changes without future births."""
import numpy as np

from communities import PA, PB, SITES, stream
from prepare import pack

LOOKS = np.array([1, 2, 4, 6, 8, 10])
VIEWS = ("census", "exact_dates", "burials", "sparse")
METHODS = ("pattern", "ancestry_pc", "same_markers", "adjusted", "true_ancestry")
MOMENTS = ("two_plus", "complete", "child_pairs", "parent_pairs", "assembled", "lost", "excess", "within", "between")


def template_draw(d, seed):
    rng = stream(seed, 10)
    slots = np.empty(len(d["site"]), int)
    for i, site in enumerate(rng.permutation(4)):
        ix = d["site"] == i
        possible = np.flatnonzero(np.tile(SITES, 20) == site)
        slots[ix] = rng.choice(possible, ix.sum(), replace=False)
    # Draw over the union of the recorded segments, weighted by duration.
    lo, hi = d["intervals"].transpose(2, 0, 1)
    length = hi-lo
    u = rng.random(len(lo))*length.sum(axis=1)
    seg = np.sum(length.cumsum(axis=1) < u[:, None], axis=1)
    row = np.arange(len(lo))
    delta = lo[row, seg] + length[row, seg]*rng.random(len(lo))
    true = slots//80+1
    dates = true - np.rint(delta/25).astype(int)
    return slots, true, dates, rng.permutation(row)


def member_scores(obs, d):
    x = obs[:, d["focal"]]
    code = ((x.astype(int)+1) @ (3**np.arange(8)))
    post = d["lookup"][np.arange(12), code]
    calls = (x >= 0).sum(axis=2)
    simple = (x == d["target"]).sum(axis=2) / np.maximum(calls, 1)
    simple[calls < 2] = np.nan
    return post, simple


def observations(births, d, seed, templates):
    from adaptive_kinship.baselines import PCAModel, project_pca_ridge
    slots, true, dates, priority = templates
    rng = stream(seed, 11)
    ids = np.concatenate([g.families + 40*i for i, g in enumerate(births)])[slots]
    keep = priority[np.unique(ids[priority], return_index=True)[1]]
    g = np.concatenate([b.genotypes for b in births]) & 1
    full = np.concatenate([b.carriage for b in births]).reshape(-1, 12).astype(float)
    ancestry = np.concatenate([b.ancestry for b in births])
    dip = g.sum(axis=1, dtype=np.uint8)
    simple = (1-np.abs(dip[:, d["focal"]]*.5 - d["target"])).mean(axis=2)
    sampled = np.where(rng.integers(0, 2, d["mask"].shape, dtype=np.int8),
                       g[slots, 0], g[slots, 1])
    sampled ^= (rng.random(sampled.shape, dtype=np.float32) < .005)
    sampled[~d["mask"]] = -1
    post, raw = member_scores(sampled, d)
    typed = np.where(sampled < 0, 3, 2*sampled).astype(np.uint8)
    model = PCAModel(d["bg"], d["mu"], d["sd"], d["v"][:, None], None, None, ())
    val = np.vstack((dip, typed))
    pc, coverage = project_pca_ridge(pack(val), np.arange(len(val)), model)
    pc = pc[:, 0]
    used = coverage[len(dip):] >= .10
    actual = np.repeat(np.arange(1, 21), 80)
    yield actual, actual, full, simple, pc[:len(dip)], coverage[:len(dip)], ancestry
    for assign, unique in ((true, False), (dates, False), (dates, True)):
        use = keep[used[keep]] if unique else np.flatnonzero(used)
        yield (true[use], assign[use], post[use], raw[use], pc[len(dip)+use],
               coverage[len(dip)+use], None)


def excess(x):
    """Average unbiased pair covariance per group. Skip no pair within a group."""
    groups = x.reshape(-1, 3, 4)
    a, b = groups[:, :, PA], groups[:, :, PB]
    ok = np.isfinite(a) & np.isfinite(b)
    n = ok.sum(axis=0)
    a, b = np.where(ok, a, 0), np.where(ok, b, 0)
    cov = ((a*b).sum(axis=0) - a.sum(axis=0)*b.sum(axis=0)/np.maximum(n, 1))/np.maximum(n-1, 1)
    return np.where(n >= 8, cov, np.nan).mean(axis=1)


def stats(post, raw, pc, cov, ancestry, use):
    if use.sum() < 8:
        return np.full(len(METHODS), np.nan)
    p = post[use]
    score = pc[use]
    # Fit nuisance terms separately in each window. Keep the original missingness.
    x = np.column_stack((np.ones(len(p)), score, score**2, cov[use]))
    ok = np.isfinite(p)
    y = np.where(ok, p, 0)
    xx = ((x[:, :, None]*x[:, None, :]).reshape(len(p), 16).T @ ok).T.reshape(-1, 4, 4)
    coeff = np.linalg.pinv(xx, rcond=1e-10) @ (x.T @ y).T[:, :, None]
    resid = p - x @ coeff[:, :, 0].T
    return np.array([excess(p).mean(), score.var(ddof=1), excess(raw[use]).mean(),
                     excess(resid).mean(), ancestry[use].var(ddof=1) if ancestry is not None else np.nan])


def contrasts(true, assign, post, raw, pc, coverage, ancestry):
    values = []
    for delay in LOOKS:
        stop = 10 + delay
        eligible = true <= stop
        pre = eligible & (assign >= 7) & (assign <= 10)
        after = eligible & (assign >= max(11, stop-3)) & (assign <= stop)
        def read(where):
            return stats(post, raw, pc, coverage, ancestry, where)
        values.append(np.r_[pre.sum(), after.sum(), read(after)-read(pre)])
    return np.array(values)


def evaluate(births, d, seed, templates):
    counts = np.stack([b.counts for b in births])
    # All sites have 20 births. The covariance of site means is the between-site term.
    y = np.stack([b.carriage for b in births]).astype(float)
    z = y - y.mean(axis=1, keepdims=True)
    joint = (z[:, :, :, PA]*z[:, :, :, PB]).mean(axis=-1).sum(axis=1)/79
    means = z.reshape(20, 2, 4, 10, 3, 4).mean(axis=(1, 3))
    between = 20*(means[..., PA]*means[..., PB]).mean(axis=-1).sum(axis=1)/79
    trace = np.concatenate([counts, np.stack((joint, joint-between, between), axis=-1)], axis=-1)
    scores = np.stack([contrasts(*view) for view in observations(births, d, seed, templates)])
    return trace, scores
