"""Study 81. Assemble candidate networks and measure the same histories by method."""

import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from generate import FIRST, GAPS, SEED, STOP, TEST, array_digest, batches, setup
from simulate import split
from sources import save

CASES = ["turnover", "persistence", "split", "bypass", "absent"]
VIEWS = ["sparse8", "sparse16", "phased16"]
# A row is early or late evidence for each middle node (B), then its outer rival.
# Each candidate path is indexed B,A,C. Columns remain in chronological order.
COLUMNS = {
    "mask": 3,
    "background": 5,
    "alleles": 4,
    "clean": 4,
    "local": 8,
    "means": 6,
    "static": 6,
    "moving": 6,
    "random_static": 6,
    "random_moving": 6,
}
EXTRA = ["means", "static", "moving", "random_static", "random_moving"]


def layout(seed, drift):
    rng = np.random.default_rng([SEED, seed, drift, 2])
    left, right, early, mid, late = [rng.permutation(4) for _ in range(5)]
    # Nodes 0:4 are early, 4:8 late, 8:12 bypass late. Nodes 12:28 are the
    # four possible middle samples for each slot (substitute left/right/both).
    nodes = []
    truths = []
    provinces = []
    for arm in CASES:
        l, r = left.copy(), right.copy()
        c = np.arange(4) + 4
        if arm in ("turnover", "persistence"):
            l[3] += 4
            r[2] += 4
            if arm == "persistence":
                r[:2] += 4
                c[right[:2]] = 8 + l[:2]
        elif arm == "split":
            l[2:] += 4
            r[:2] += 4
        else:
            l += 4
            r += 4
            if arm == "bypass":
                c += 4
        b = 12 + 4 * np.arange(4) + 2 * (l >= 4) + (r >= 4)
        a, b, c = early, b[mid], c[late]
        nodes.append(np.r_[a, b, c])
        # Region IDs 0:8 are left populations, 8:16 are independent right ones.
        end = np.where(c >= 8, c - 8, c + 4)
        links = np.stack([a, end])
        center = np.stack([l[mid], 8 + r[mid]])
        matches = (center[None, :, :, None] == links[:, None, None, :]).any(1)
        truths.append(matches)
        provinces.append((links[:, :, None] // 2 == links[:, None, :] // 2))
    truth = np.array(truths)
    assert truth.sum((1, 2, 3)).tolist() == [6, 6, 4, 0, 0]
    assert truth.max(3).all(1).sum(1).tolist() == [2, 2, 0, 0, 0]
    assert np.array_equal(truth[0], truth[1])
    assert (truth.sum(3) <= 1).all() and (truth.sum(2) <= 1).all()
    return np.array(nodes), truth, np.array(provinces), left, right


def membership(left, right, n):
    # Row numbers of sampled people. The two middle settlements are interleaved.
    ids = np.arange(28 * 16).reshape(28, 16)
    cells = [*ids[:4, :n], *ids[20:, :n]]
    for l, r in zip(left, right):
        for extra_l in [0, 4]:
            for extra_r in [0, 4]:
                cells.append(ids[[4 + l + extra_l, 12 + r + extra_r], : n // 2].T.ravel())
    return np.array(cells)


def average(x, axis):
    return np.nansum(x, axis) / np.maximum(1, np.isfinite(x).sum(axis))


def covariances(z):
    # Center each state using just those people measured for both states.
    m = np.isfinite(z).astype(float)
    x = np.nan_to_num(z)
    n = m.transpose(0, 2, 1) @ m
    sums = x.transpose(0, 2, 1) @ m
    numer = x.transpose(0, 2, 1) @ x - sums * sums.transpose(0, 2, 1) / np.maximum(n, 1)
    return np.where(n >= 3, numer / np.maximum(n - 1, 1), np.nan)


def permute(z, chrom, rng):
    order = rng.random((len(z), z.shape[1], 22)).argsort(axis=1)
    return np.take_along_axis(z, order[:, :, chrom - 1], axis=1)


def basic(means, nodes):
    # Candidate dot products/distances on sites available on both sides.
    # Also give the relative contrast against average observations of the same era.
    values = np.nan_to_num(means)
    mask = np.isfinite(means).astype(float)
    overlap = mask @ mask.T
    cross = values @ values.T
    distance = (values * values) @ mask.T
    dot = cross / np.maximum(1, overlap)
    dist = (distance + distance.T - 2 * cross) / np.maximum(1, overlap)
    b = nodes[:, 4:8][:, None, :, None]
    ends = nodes[:, [range(4), range(8, 12)]][:, :, None, :]
    z = dot[b, ends]
    relative = z - z.mean(-1, keepdims=True) - z.mean(-2, keepdims=True) + z.mean((-2, -1), keepdims=True)
    return [z, dist[b, ends], relative, overlap[b, ends] / means.shape[1]]


def profile(summary, counts, terms):
    # Weighted row means over only the departing, shared or incoming states.
    s = summary @ terms.T
    n = counts @ terms.T
    return np.where(n > 0, s / np.maximum(n, 1), np.nan)


def fingerprints(cov, masks):
    # For a,b,c,d the disjoint parts of the template: ab -> bc -> cd.
    # The fingerprint dimensions correspond to individual states in b or c.
    n, k, _ = cov.shape
    abcd, keep, valid = masks
    avg = profile(np.nan_to_num(cov), np.isfinite(cov).astype(float), abcd.reshape(-1, k))
    avg = avg.reshape(n, k, len(abcd), 4)
    t = np.arange(len(abcd))[:, None, None]
    step = np.arange(2)[None, :, None]
    before = avg[:, keep, t, step]
    after = avg[:, keep, t, step + 2]
    return np.where(valid, before, np.nan), np.where(valid, after, np.nan)


def matrices(M):
    abcd = np.stack([M[:, 0, 0], M[:, 0, 1], M[:, 1, 1], M[:, 2, 1]], 1)
    assert np.array_equal(M[:, 0, 1], M[:, 1, 0]) and np.array_equal(M[:, 1, 1], M[:, 2, 0])
    assert (abcd.sum(1) <= 1).all()
    n = abcd[:, 1:3].sum(-1).astype(int)
    ix = np.argsort(-abcd[:, 1:3], axis=-1, kind="stable")[:, :, : n.max()]
    return abcd, ix, np.arange(n.max()) < n[:, :, None]


def similarity(u, v):
    ok = np.isfinite(u) & np.isfinite(v)
    n = ok.sum(-1)

    # A retained profile needs at least two anchor states.
    def mean(x):
        return np.where(n >= 2, np.where(ok, x, 0).sum(-1) / np.maximum(n, 1), np.nan)

    return np.stack([mean(u * v), mean(-np.abs(u - v))], -1)


def trajectory(nodes, before, after, fixed=False):
    # shape of each arm: population, orientation, adjacent step, retained state.
    vals = []
    for j in [0, 1]:
        outer = nodes[:, j * 8 : j * 8 + 4][:, None, :]
        center = nodes[:, 4:8][:, :, None]
        lo, hi = (outer, center) if j == 0 else (center, outer)

        def compare(x, y):
            return similarity(x[:, :, j, :][lo], y[:, :, j, :][hi])

        if fixed:
            part = (compare(before, before) + compare(after, after)) / 2
        else:
            part = compare(before, after)
        vals.append(part)
    edge = np.stack(vals, 1)
    # Both sides must use the same template in the specified orientation.
    joint = np.minimum(vals[0][:, :, :, None], vals[1][:, :, None, :])

    def summarize(x):
        ok = np.isfinite(x)
        count = ok.sum(-2)
        best = np.where(count, np.where(ok, x, -np.inf).max(-2), 0)
        return np.concatenate([average(x, -2), best, np.nan_to_num(x[..., 0, :])], -1)

    return (
        summarize(edge),
        summarize(joint),
        np.isfinite(edge[..., 0]).sum(-1),
        np.isfinite(joint[..., 0]).sum(-1),
    )


def features(state, alleles, pc, ids, nodes, rng, b, masks, clean, chrom):
    p = state[ids]
    coverage = np.isfinite(alleles).mean(1)[ids].mean(1)
    observed = alleles[ids]
    valid = np.isfinite(observed)
    freq = np.nansum(observed, 1) / np.maximum(1, valid.sum(1))
    freq[~valid.any(1)] = np.nan
    dots = basic(valid.mean(1), nodes)
    features = [dots[1], dots[2], basic(coverage[:, None], nodes)[0]]
    features += basic(freq[:, b.bg], nodes)[:3] + basic(pc[ids].mean(1), nodes)[:2]
    features += basic(freq[:, b.focal], nodes)[:3] + basic(freq, nodes)[2:3]
    mu = average(p, 1)
    mu[~np.isfinite(p).any(1)] = np.nan
    features += basic(freq[:, clean[0]], nodes)[:3] + basic(mu[:, clean[1]], nodes)[2:3]
    block = profile(np.nan_to_num(freq), np.isfinite(freq).astype(float), block_matrix)
    features += basic(block, nodes) + basic(mu, nodes)
    base = np.stack(features, -1)
    # Mean frequency in each half gives a grouping-aware marginal control.
    abcd, _, _ = masks
    part = profile(np.nan_to_num(mu), np.isfinite(mu).astype(float), abcd.reshape(-1, len(chrom)))
    part = part.reshape(len(ids), len(abcd), 4)
    same = np.stack([part[:, :, 0:2], part[:, :, 1:3]], 2)
    other = np.stack([part[:, :, 1:3], part[:, :, 2:4]], 2)
    summaries = [trajectory(nodes, same, other)]
    for x in [p, permute(p, chrom, rng)]:
        before, after = fingerprints(covariances(x), masks)
        summaries.extend([trajectory(nodes, before, after, fixed) for fixed in (True, False)])
    e, j, ne, nj = zip(*summaries)
    edge = np.concatenate([base, *e], -1)
    path = np.concatenate(j, -1)
    assert edge.shape == (5, 2, 4, 4, sum(COLUMNS.values())) and path.shape == (5, 4, 4, 4, 30)
    assert np.isfinite(edge).all() and np.isfinite(path).all()
    counts = np.array([[np.min(v), np.sum(v == 0), np.sum(v), v.size] for v in (*ne, *nj)])
    # The first arm gives each of the 12 displayed communities exactly once.
    seen = p[nodes[0]]
    support = np.stack(
        [np.isfinite(seen).sum((0, 1)), (seen >= 1).sum((0, 1)), (np.nan_to_num(seen).std(1) > 1e-7).sum(0)]
    )
    return edge.astype("f"), path.astype("f"), counts, support, np.stack(ne), np.stack(nj)


def initialize(prep, run):
    global bank, masks, clean, chrom, block_matrix
    bank = b = setup(prep)
    masks = matrices(split(b)[:48])
    terms = [b.info["terms"][k] for k in b.route]
    chrom = np.array([t["chrom"] for t in terms])
    good = np.array([not t["flag"] for t in terms])
    cols = np.unique(np.concatenate([m.cols for m, ok in zip(b.models, good) if ok]))
    clean = (cols, good)
    block_cols = [i for m in b.models[: len(terms)] for i in m.ix]
    block_matrix = np.zeros((len(block_cols), b.length))
    for j, i in enumerate(block_cols):
        block_matrix[j, i] = 1
    groups = []
    for i, (a, m, c) in enumerate(b.triples):
        parts = masks[0][2 * i].astype(bool)
        assert len(np.unique(chrom[parts.any(0)])) == parts.sum()
        groups.append([i, a, m, c, *parts.sum(1), *(parts & good).sum(1), int(not parts[:, ~good].any())])
    save(
        run / "out" / "definitions.tsv",
        "index early middle late a b c d clear_a clear_b clear_c clear_d intact",
        groups,
    )
    save(
        run / "out" / "states.tsv",
        "key chromosome clean aligned total",
        [
            (k, t["chrom"], int(ok), len(m.cols), sum(len(g["cols"]) for g in t["blocks"]))
            for k, t, ok, m in zip(b.route, terms, good, b.models)
        ],
    )
    print("inventory", len(cols), sum(good), len(groups), sum(r[-1] for r in groups), flush=True)


def readouts(g, indices, seed, drift, gap):
    b = bank
    nodes, _, _, left, right = indices
    rng = np.random.default_rng([SEED, seed, drift, gap, 3])
    sites = rng.integers(4, size=28)
    # Pair the masking/error templates between a region and its substitutes.
    slots = np.arange(28)
    slots[8:12] -= 4
    slots[16:20] -= 4
    # Match a counterfactual late cohort to the original outer slot.
    slots[24 + left] = 20 + right
    base = np.array([rng.choice(np.flatnonzero(b.d["site"] == j), 16) for j in sites])
    valid = b.d["mask"][base[slots]].reshape(-1, b.length)
    order = (16 * slots[:, None] + np.arange(16)).ravel()
    x = g.reshape(-1, 2, b.length)
    draw = rng.integers(2, size=valid.shape, dtype="int8")[order]
    error = (rng.random(valid.shape, dtype="f") < 0.005)[order]
    masked = np.where(draw, x[:, 0], x[:, 1]) ^ error
    masked[~valid] = -1
    return x, masked, rng


def measure(g, indices, seed, drift, gap, views):
    b = bank
    nodes, _, _, left, right = indices
    x, masked, rng = readouts(g, indices, seed, drift, gap)
    result = []
    for name in views:
        sparse = name.startswith("sparse")
        n = 8 if name == "sparse8" else 16
        if name != "sparse16":
            obs = masked if sparse else x
            a = obs if sparse else obs.mean(1)
            alleles = np.where(a >= 0, (a - b.center) / b.scale, np.nan)
            pc = b.covariates(obs, sparse)[:, :10]
            mu, sd, _ = b.norm[sparse]
            s = b.states(obs, sparse)
            states = np.clip((s - mu[:25]) / sd[:25], -5, 5)
        ids = membership(left, right, n)
        result.append(features(states, alleles, pc, ids, nodes, rng, b, masks, clean, chrom))
    return result


def job(args):
    seed, drift, genomes = args
    design = layout(seed, drift)
    evidence = []
    for gap, packed in zip(GAPS if drift == 12 else [50], genomes, strict=True):
        g = np.unpackbits(packed, axis=-1, bitorder="little", count=bank.length).view("int8")
        evidence.extend(measure(g, design, seed, drift, gap, VIEWS if drift == 12 else VIEWS[:1]))
    return evidence


def main(prep, run, workers, mode):
    initialize(prep, run)
    plans = {"pilot": [(0, FIRST, 12)], "main": [(FIRST, STOP, 12)], "weak": [(TEST, STOP, 2)]}
    records = []
    with mp.get_context("fork").Pool(workers) as pool:
        for low, high, drift in plans[mode]:
            t = time.monotonic()
            for i, jobs in batches(low, high, drift):
                path = run / f"genomes_{drift}_{i}.npz"
                with np.load(path) as z:
                    genomes = z["data"]
                    redraws = z["redraws"]
                items = pool.map(job, [(*x, g) for x, g in zip(jobs, genomes, strict=True)])
                files = []
                for k, view in enumerate(zip(*items)):
                    name = run / f"obs_{drift}_{i}_{k}.npz"
                    np.savez(
                        name,
                        **{
                            key: np.array(value, dtype="uint8" if key in ("ne", "nj") else None)
                            for key, value in zip(
                                ("edge", "path", "counts", "support", "ne", "nj"), zip(*view)
                            )
                        },
                    )
                    files.append(array_digest(name))
                import hashlib

                records.append(
                    (
                        drift,
                        i,
                        len(jobs),
                        sum(redraws),
                        array_digest(path),
                        hashlib.sha256("".join(files).encode()).hexdigest(),
                    )
                )
                if (i + 16 - low) % 128 == 0:
                    print("measured", i + 16 - low, round(time.monotonic() - t, 2), flush=True)
            print("observations", mode, high - low, workers, round(time.monotonic() - t, 3), flush=True)
    save(
        run / "out" / (mode + "_hashes.tsv"),
        "drift first histories redraws genomes_sha256 observations_sha256",
        records,
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
