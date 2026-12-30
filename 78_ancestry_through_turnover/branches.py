"""Can the two contributing family groups be recovered without family labels?"""

import itertools
import multiprocessing as mp
import sys
import time
from pathlib import Path

import compare
import numpy as np
import simulate as sim
from sources import save, versions

SETS = np.array(
    [a for a in itertools.product([False, True], repeat=8) if sum(a) == 3 or (sum(a) == 4 and a[0])]
)
BAL = SETS[SETS.sum(1) == 4]
assert len(BAL) == 35
METHODS = ["inclusive", "within_person", "balanced", "unequal", "known", "grouped", "omit_5_6"]


def weights(split):
    return split / split.sum(1, keepdims=True) - (~split) / (~split).sum(1, keepdims=True)


def links(g, markers):
    a = g[:, markers]
    good = np.isfinite(a).astype(float)
    x = np.nan_to_num(a)
    n = good @ good.T
    v = x @ x.T / np.maximum(1, n)
    np.fill_diagonal(v, 0)
    return v


def divide(K, sets):
    w = weights(sets)
    # Difference in mean within and between allele agreement, excluding self matches.
    n = sets.sum(1)
    x = sets.astype(float)
    y = 1 - x
    q = (
        ((x @ K) * x).sum(1) / (n * (n - 1))
        + ((y @ K) * y).sum(1) / ((8 - n) * (7 - n))
        - 2 * ((x @ K) * y).sum(1) / (n * (8 - n))
    )
    return w[q.argmax()]


def diagnostics(g, s, feats):
    global extra, success, ablated
    b = sim.bank
    # Shuffle away all original observation positions. Access the answer only for the
    # benchmark using the known split and for the check of partition reconstruction.
    K = [links(g, b.bg[b.d["chrom"][b.bg] % 2 == p]) for p in (0, 1)]
    detected = {}
    for j in (1, 2, 9, 10):
        idx = s[j]
        origin = idx - sim.OFF[j] < 20
        for i, k in enumerate(K):
            m = k[np.ix_(idx, idx)]
            equal = divide(m, BAL)
            detected[j, i] = [equal, divide(m, SETS), weights(origin[None])[0]]
            if j <= 2:
                success.append(int(np.all((equal > 0) == origin) or np.all((equal < 0) == origin)))
    for a, left, right, c in sim.LAYOUT:
        pairs = []
        for j in (left, right):
            v = []
            for i, k in enumerate(K):
                x = k[np.ix_(s[j], s[a])].mean(1)
                y = k[np.ix_(s[j], s[c])].mean(1)
                w = np.array(detected[j, 1 - i])
                v.append([np.mean((x - x.mean()) * (y - y.mean())), *((w @ x) * (w @ y))])
            pairs.append(np.mean(v, 0))
        extra.append(pairs)
    mat = sim.M.copy()
    for i, key in enumerate(b.route):
        if b.info["terms"][key]["chrom"] in [5, 6]:
            mat[..., i] = 0
    z = feats[3]
    stats = sim.associations(z, feats[2], mat)
    item = np.stack([sim.summarize_parts(stats, idx) for idx in s]).reshape(len(s), len(mat), 3, 5)
    item[:, (mat.sum(-1) == 0).any((1, 2)), :, 4] = 0
    ablated = item


def one(i):
    global extra, success
    extra = []
    success = []
    base, parts, truth, peak, sizes, flip = sim.run(i, diagnostic=diagnostics)
    return base[0], parts[0, 0], flip, np.array(extra), success, ablated


def predictions(base, x=None):
    y = base[:, :, :, :51]
    if x is not None:
        y = np.concatenate([y, x], -1)
    beta = compare.model(y[:256, :, :, None, :], np.ones((256, 7, 2, 1)))
    return compare.expit(y @ beta[1:] + beta[0])


def grouped(x, parts):
    g, ok = compare.group_features(parts[:256].astype(float))
    feat = np.concatenate([np.broadcast_to(x[:256, :, :, None, :], g.shape[:-1] + (x.shape[-1],)), g], -1)
    coeff = compare.model(feat, ok)
    result = []
    for i in range(0, len(x), 64):
        g, ok = compare.group_features(parts[i : i + 64].astype(float))
        logits = (x[i : i + 64] @ coeff[1 : x.shape[-1] + 1] + coeff[0])[..., None] + g @ coeff[
            x.shape[-1] + 1 :
        ]
        result.append(np.where(ok, compare.expit(logits), -1).max(-1))
    return np.concatenate(result)


def main():
    versions()
    t = time.monotonic()
    prep, out = map(Path, sys.argv[1:3])
    sim.setup(prep, "europe", 20)
    sim.views = ["sparse8"]
    with mp.get_context("fork").Pool(int(sys.argv[3])) as pool:
        items = pool.map(one, range(40000, 41024), chunksize=4)
    b, p, side, x, success, ablated = map(np.array, zip(*items))
    b = b.astype(float)
    print("simulation", time.monotonic() - t, flush=True)
    X = np.concatenate([b, x[:, :, :, 1:2]], -1)
    prob = [predictions(b)] + [predictions(b, x[:, :, :, j : j + 1]) for j in range(4)]
    # The same ungrouped linked-window information enters both sides of the comparison.
    beta = compare.model(X[:256, :, :, None, :], np.ones((256, 7, 2, 1)))
    prob.insert(3, compare.expit(X @ beta[1:] + beta[0]))
    labels = METHODS[:3] + ["balanced_linked"] + METHODS[3:]
    prob.extend([grouped(X, p), grouped(X, ablated)])
    tab = []
    detail = []
    hit = []
    for k, pr in zip(labels, prob):
        cutoff = np.sort(pr[256:512, 1:].max(2), axis=0)[249].max()
        display = np.where(side[512:, None, None].astype(bool), pr[512:, :, ::-1], pr[512:])
        calls = (display.max(2) > cutoff) & (display[:, :, 0] != display[:, :, 1])
        winner = display.argmax(2)
        correct = calls[:, 0] & (winner[:, 0] == side[512:])
        hit.append(correct)
        tab.append(
            [
                k,
                512,
                round(cutoff, 8),
                correct.sum(),
                calls[:, 0].sum() - correct.sum(),
                *calls[:, 1:].sum(0),
                success[512:].sum(),
                success[512:].size,
            ]
        )
        for j in range(512):
            detail.append(
                [
                    k,
                    j + 40512,
                    side[j + 512],
                    int(correct[j]),
                    int(calls[j, 0] and not correct[j]),
                    "".join(str(int(v)) for v in calls[j, 1:]),
                    *display[j, :2].ravel().round(8),
                ]
            )
    r = np.random.default_rng(78083)
    boot = r.multinomial(512, np.full(512, 1 / 512), 10000)
    for x, y in [("balanced", "inclusive"), ("grouped", "balanced_linked"), ("omit_5_6", "balanced_linked")]:
        d = hit[labels.index(x)].astype(int) - hit[labels.index(y)]
        print(x, y, d.sum(), np.quantile(boot @ d, [0.025, 0.975]) / 512)
    save(
        out / "branches.tsv",
        "method n cutoff correct wrong broken drift bypass shared replacement isolated recovered partitions",
        tab,
    )
    save(
        out / "branch_pairs.tsv",
        "method index slot correct wrong false_bits through0 through1 broken0 broken1",
        detail,
    )
    print("total", time.monotonic() - t)


if __name__ == "__main__":
    main()
