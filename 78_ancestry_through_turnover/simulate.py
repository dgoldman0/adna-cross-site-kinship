"""Generate masked evidence and truth ledgers for a bank of paired histories."""

import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from observations import Bank, sample, time_noise
from sources import four, versions

# A, observed B, D, final C. A rival assignment is an exchange of the two display slots.
CASES = ["through", "broken", "drift", "bypass", "shared", "replacement", "isolated"]
LAYOUT = np.array([[0, 1, 2, k] for k in range(3, 9)] + [[0, 9, 10, 5]])
VIEWS = ["sparse8", "phased8", "sparse5", "census", "one_site", "uneven", "redated", "thinned", "relatives"]
SIZES = [20, 40, 40] + [20] * 6 + [40, 40]
OFF = np.r_[0, np.cumsum(SIZES)]


def split(b):
    pat = b.info["patterns"]

    def ids(k):
        return {b.route.index(v) for v in pat[k]}

    triples = [tuple(map(ids, t)) for t in b.triples]
    assert tuple(b.triples[0]) == (four.ENDPOINTS[0], four.MIDDLES[0], four.ENDPOINTS[1])
    a, m, c = triples[0]
    bychr = {b.info["terms"][b.route[v]]["chrom"]: v for v in a | c}
    for i in (1, 9):
        for j in (10, 16):
            triples.append((a, m | {bychr[i], bychr[j]}, c))
    mat = np.zeros((len(triples) * 2, 3, 2, len(b.route)))
    for i, (a, m, c) in enumerate(triples):
        for j, (u, v) in enumerate([(a, c), (c, a)]):
            for h, (x, y) in enumerate([(u - m, u & m), (u & m, v & m), (v & m, v - m)]):
                assert x and y and not x & y
                mat[i * 2 + j, h, 0, sorted(x)] = 1
                mat[i * 2 + j, h, 1, sorted(y)] = 1
    return mat


def average(x, axis):
    return np.nansum(x, axis) / np.maximum(1, np.isfinite(x).sum(axis))


def associations(raw, post, M):
    # Every row of M designates one of the two prespecified parts.
    mat = M.reshape(-1, M.shape[-1]).T
    n = np.isfinite(post).astype(float) @ mat
    valid = (n >= np.minimum(2, mat.sum(0))).reshape(len(raw), -1, 2).all(2)
    p = ((post >= 0.8).astype(float) @ mat > 0).reshape(len(raw), -1, 2).all(2)
    x = (np.nan_to_num(raw) @ mat / np.maximum(n, 1)).reshape(len(raw), -1, 2)
    x[~valid] = 0
    return x, valid, p


def summarize_parts(obs, sel):
    x, valid, p = obs
    x = x[sel]
    n = valid[sel].sum(0)
    mu = x.sum(0) / np.maximum(n[:, None], 1)
    cov = ((x[:, :, 0] * x[:, :, 1]).sum(0) - n * mu[:, 0] * mu[:, 1]) / np.maximum(1, n - 1)
    return np.column_stack([mu, cov, (p[sel] & valid[sel]).sum(0) / np.maximum(n, 1), n])


def align(y):
    x = y - y.mean(0)
    norm = np.sqrt((x * x).sum(0))
    return x / np.where(norm > 1e-12, norm, np.nan)


def peaks(raw, M):
    # Every definition at every time. Use the B census and each final census.
    p = associations(raw, raw, M)[0].reshape(len(raw), len(M), 3, 2)
    cov = []
    for g in (0, 1, 3, 4):
        y = p[OFF[g] : OFF[g + 1]]
        y = y - y.mean(0)
        cov.append((y[:, :, :, 0] * y[:, :, :, 1]).sum(0) / (len(y) - 1))
    results = []
    for arm in range(2):
        values = np.stack([cov[0], cov[1], cov[arm + 2]], 2)
        peak = (values.argmax(2) == np.arange(3)).all(1) & (values.max(2) > 0).all(1)
        y = raw[OFF[arm + 3] : OFF[arm + 4]]
        ends = M[:, [0, 2]].sum(2)
        score = align(y @ (ends.reshape(-1, len(y[0])).T)).reshape(len(y), len(M), 2)
        corr = (score[:, :, 0] * score[:, :, 1]).sum(0)
        results.append(np.stack([peak, corr], 1))
    return np.stack(results)


def selection(f, r, n):
    out = []
    for i, size in enumerate(SIZES):
        if size == 20:
            sel = sample(r, f[OFF[i] : OFF[i + 1]], n)
        else:
            first = n // 2 + (r.integers(2) if n % 2 else 0)
            sel = np.r_[
                sample(r, f[OFF[i] : OFF[i] + 20], first),
                20 + sample(r, f[OFF[i] + 20 : OFF[i + 1]], n - first),
            ]
        out.append(r.permutation(sel) + OFF[i])
    # Identical selection and coverage across final counterfactuals.
    for i in range(4, 9):
        out[i] = out[3] - OFF[3] + OFF[i]
    return out


def observable(b, x, masked):
    p = b.states(x, masked)
    cv = b.covariates(x, masked)
    mu, sd, reg = b.norm[masked]
    z = (p - mu[: p.shape[1]]) / sd[: p.shape[1]]
    adjusted = z - cv @ reg[:, : p.shape[1]]
    a = x if masked else x.mean(1)
    m = a >= 0
    alleles = np.where(m, (a - b.center) / b.scale, np.nan)
    return alleles, cv, p, z, adjusted


def conventional(b, alleles, pc, z, sel, years):
    # Pooled shared-marker agreement and mean pairing of the same alleles within blocks.
    means = np.array([average(alleles[i], 0) for i in sel])
    state = np.array([average(z[i], 0) for i in sel])
    mu = np.array([pc[i].mean(0) for i in sel])
    bg = b.bg
    focal = b.focal
    linked = np.array([average(alleles[:, v], 1) for v in blocks]).T
    local = np.array([linked[i].mean(0) for i in sel])
    allscores = []
    for a, h in [
        (means, bg),
        (means, focal),
        (means, slice(None)),
        (state, slice(None)),
        (local, slice(None)),
    ]:
        x = a[:, h]
        allscores.extend([x @ x.T / x.shape[1], ((x[:, None] - x) ** 2).mean(2)])
    products = np.stack(allscores, 2)
    # Individual concordance with the two endpoints on background loci.
    g = np.nan_to_num(alleles[:, bg])
    hits = g @ means[:, bg].T
    weight = np.isfinite(alleles[:, bg]).astype(float) @ (means[:, bg] != 0).T
    hits /= np.maximum(1, weight)
    out = []
    for a, l, r, c in LAYOUT:
        pair = []
        for j in [l, r]:
            vals = hits[sel[j]][:, [a, c]]
            both = (vals > np.median(hits[np.r_[sel[l], sel[r]]][:, [a, c]], 0)).all(1).mean()
            dif = np.abs(mu[[a, j, c], :10] - mu[[c, a, j], :10])
            dd = np.abs(years[[a, j, c]] - years[[c, a, j]])
            v = products[[a, j, c], [c, a, j]]
            pair.append(
                np.r_[
                    dd[0],
                    mu[[a, c], 10],
                    dif[0],
                    v[0, :2],
                    dd[1:],
                    mu[j, 10],
                    dif[1:].ravel(),
                    v[1:, :2].ravel(),
                    both,
                    np.mean(vals.prod(1)),
                    vals.min(1).mean(),
                    v[:, 4:6].ravel(),
                    v[:, 2:4].ravel(),
                    v[:, 6:8].ravel(),
                    v[:, 8:].ravel(),
                ]
            )
        out.append(pair)
    return np.array(out)


def collapse(alleles, sel):
    out = []
    for i in sel:
        g = alleles[i][:, bank.bg]
        x = np.nan_to_num(g)
        overlap = np.isfinite(g).astype(float)
        kin = (x @ x.T) / np.maximum(1, overlap @ overlap.T)
        groups = list(range(len(i)))
        for a, b in zip(*np.where(np.triu(kin > 0.15, 1))):
            ga, gb = groups[a], groups[b]
            groups = [ga if j == gb else j for j in groups]
        out.append(i[np.unique(groups, return_index=True)[1]])
    return out


def run(index, diagnostic=None):
    b = bank
    g, f, truth, r = b.simulate(index, gap)
    flip = int(r.integers(2))
    g = g.reshape(-1, 2, b.length)
    f = f.ravel()
    sel = selection(f, r, 8)
    # A uniformly shuffled cemetery assignment avoids a fixed error profile by period.
    sites = r.permutation(4)

    def templates(s):
        return np.concatenate(
            [r.choice(np.flatnonzero(b.d["site"] == sites[k]), n) for k, n in zip(s, SIZES)]
        )

    tmp = templates([0, 1, 2, 3, 3, 3, 3, 3, 3, 1, 2])
    draw = r.integers(2, size=g[:, 0].shape, dtype=np.int8)
    err = r.random(draw.shape, dtype=np.float32) < 0.005
    for a in (draw, err, tmp):
        a[100:220] = np.tile(a[100:120], (6,) + (1,) * (a.ndim - 1))
    obs = np.where(draw, g[:, 0], g[:, 1]) ^ err
    obs[~b.d["mask"][tmp]] = -1
    times = time_noise(r, b.d["intervals"][tmp])
    point = np.array([0, gap, gap, 2 * gap, 2 * gap, 2 * gap, 2 * gap, 2 * gap, 2 * gap, gap, gap]) * 25
    records = []
    parts = []
    sizes = []
    peak = None
    for v in views:
        if v == "phased8":
            feats = observable(b, g, False)
            peak = np.stack([peaks(y, M) for y in feats[3:5]])
        elif v == "sparse8":
            original = feats = observable(b, obs, True)
        elif v == "uneven":
            skew = obs.copy()
            skew[20:60][r.random(skew[20:60].shape) < 0.5] = -1
            feats = observable(b, skew, True)
        else:
            feats = original
        alleles, pc, p, z, adjusted = feats
        if v == "sparse5":
            take = selection(f, r, 5)
        elif v == "census":
            take = [np.arange(i, j) for i, j in zip(OFF, OFF[1:])]
        elif v == "thinned":
            take = collapse(alleles, sel)
        else:
            take = list(sel)
        if v == "one_site":
            take[1] = take[1][take[1] >= 40]
        if v == "relatives":
            counts = np.bincount(f[20:40])
            relatives = np.flatnonzero(f[20:40] == counts.argmax()) + 20
            take[1] = np.r_[
                relatives, r.choice(np.setdiff1d(np.arange(20, 40), relatives), 8 - len(relatives), False)
            ]
        if v == "redated":
            times = time_noise(r, b.d["intervals"][tmp])
        dates = point if v == "phased8" else point + np.array([times[i].mean() for i in take])
        if diagnostic is not None:
            diagnostic(alleles, take, feats)
        records.append(conventional(b, alleles, pc, z, take, dates))
        # Split scores depend only on the sampled people in each population.
        S = []
        for y in [z, adjusted]:
            assoc = associations(y, p, M)
            S.append(np.stack([summarize_parts(assoc, i) for i in take]).reshape(len(take), len(M), 3, 5))
        parts.append(S)
        sizes.append([len(i) for i in take])
    return (np.array(records, dtype="f"), np.array(parts, dtype="f"), truth, peak, np.array(sizes), flip)


def setup(path, name, interval):
    global bank, gap, M, views, blocks
    bank = Bank(path, name)
    gap = interval
    M = split(bank)
    blocks = [ix for m in bank.models[: len(bank.route)] for ix in m.ix]
    views = VIEWS if name == "europe" and gap == 20 else VIEWS[:2]


def main():
    versions()
    path, out = map(Path, sys.argv[1:3])
    workers, start, stop = map(int, sys.argv[3:6])
    out.mkdir(exist_ok=True, parents=True)
    for name in ["europe", "wide"]:
        for interval in [20, 10, 5]:
            if len(sys.argv) > 6 and sys.argv[6] != f"{name}{interval}":
                continue
            t = time.monotonic()
            setup(path, name, interval)
            with mp.get_context("fork").Pool(workers) as pool:
                for i in range(start, stop, 32):
                    last = min(stop, i + 32)
                    vals = pool.map(run, range(i, last))
                    d = {
                        k: np.array(v)
                        for k, v in zip(["base", "parts", "truth", "peak", "sizes", "flip"], zip(*vals))
                    }
                    assert np.isfinite(d["base"]).all() and np.isfinite(d["parts"]).all()
                    np.savez(out / f"{name}{interval}_{i}.npz", **d)
                    if (last - start) % 256 == 0:
                        print("bank", name, interval, last, time.monotonic() - t, flush=True)
            print(
                "elapsed", name, interval, workers, stop - start, round(time.monotonic() - t, 3), flush=True
            )


if __name__ == "__main__":
    main()
