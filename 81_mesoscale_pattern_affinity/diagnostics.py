"""Post-primary checks of cutoff variation, marker budgets and a second cohort of networks."""

import hashlib
import multiprocessing as mp
import sys
import time
from pathlib import Path

import evidence as ev
import generate as gen
import numpy as np
import score as sc
from adaptive_kinship.baselines import fit_logistic_ridge
from generate import FIRST, SEED, STOP, TEST
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from sources import read, save

N = STOP - TEST
BUDGET = ["focal1091", "matched1091", "focal1710", "background1710"]
COMMON = ["background", "alleles", "local", "static", "changing", "permuted"]


def match(out, b):
    maf = np.minimum(b.center, 1 - b.center)
    observed = b.d["mask"].mean(0)
    x = np.column_stack([maf, observed])
    r, c = linear_sum_assignment(cdist(x[b.focal], x[b.bg]))
    a, h = b.focal[r], b.bg[c]
    rest = np.setdiff1d(b.bg, h)
    assert len(a) == len(h) == 1091 and len(rest) == 619
    save(
        out / "match.tsv",
        "focal_col matched_col focal_chr matched_chr maf_gap mask_gap",
        [
            [
                b.d["cols"][i],
                b.d["cols"][j],
                b.d["chrom"][i],
                b.d["chrom"][j],
                round(abs(maf[i] - maf[j]), 9),
                round(abs(observed[i] - observed[j]), 9),
            ]
            for i, j in zip(a, h)
        ],
    )
    return [a, np.sort(h), np.sort(np.r_[a, rest]), b.bg]


def budget(seed, packed):
    g = np.unpackbits(packed, axis=-1, bitorder="little", count=ev.bank.length).view("int8")
    design = ev.layout(seed, 12)
    nodes, _, _, l, r = design
    b = ev.bank
    _, masked, _ = ev.readouts(g, design, seed, 12, 50)
    ids = ev.membership(l, r, 8)
    x = np.where(masked >= 0, (masked - b.center) / b.scale, np.nan)[ids]
    f = ev.average(x, 1)
    f[~np.isfinite(x).any(1)] = np.nan
    panels = np.array([np.stack(ev.basic(f[:, ix], nodes)[:3], -1) for ix in panel_ix], dtype="f")
    return panels, g, design


def fresh(seed):
    data, count = gen.one((seed, 12))
    panels, g, design = budget(seed, data[1])
    e, j, *_ = ev.measure(g, design, seed, 12, 50, ["sparse8"])[0]
    return panels, e, j, count, hashlib.sha256(data.tobytes()).hexdigest()


def evaluate_cohort(prep, root, workers):
    global panel_ix
    ev.initialize(prep, root)
    out = root / "out"
    panel_ix = match(out, ev.bank)
    hashes = []
    with mp.get_context("fork").Pool(workers) as pool:
        start = time.monotonic()
        for i, _ in gen.batches(FIRST, TEST, 12):
            with np.load(root / f"genomes_12_{i}.npz") as z:
                panels = np.stack([budget(i + j, g)[0] for j, g in enumerate(z["data"][:, 1])])
            np.save(root / f"budget_{i}.npy", panels)
        for i, _ in gen.batches(STOP, STOP + N, 12):
            p, e, j, retries, sums = zip(*pool.map(fresh, range(i, i + 16)))
            f = root / f"fresh_{i}.npz"
            np.savez(f, budget=p, edge=e, path=j)
            hashes.append(
                [
                    i,
                    16,
                    sum(retries),
                    hashlib.sha256("".join(sums).encode()).hexdigest(),
                    gen.array_digest(f),
                ]
            )
        print("fresh", workers, time.monotonic() - start, flush=True)
    save(out / "fresh_hashes.tsv", "first seeds redraws genomes_sha256 features_sha256", hashes)


def load_data(root):
    first = sc.load(root, 12, 3)
    training = [np.load(root / f"budget_{i}.npy") for i in range(FIRST, TEST, 16)]
    evals = []
    for i in range(STOP, STOP + N, 16):
        with np.load(root / f"fresh_{i}.npz") as z:
            evals.append([z[k] for k in ("budget", "edge", "path")])
    p, e, j = map(np.concatenate, zip(*evals))
    data = [np.concatenate([a[:N], b]) for a, b in zip(first, (e, j))]
    panels = np.concatenate(training + [p])
    assert np.array_equal(panels[:, 0], data[0][..., 8:11])
    assert np.array_equal(panels[:, 3], data[0][..., 3:6])
    return first, data, panels


def budget_scores(e, y):
    results = []
    for kind, f in zip(
        sc.LEVELS,
        [
            e,
            np.concatenate(
                [
                    np.minimum(e[:, :, 0, :, :, None, :], e[:, :, 1, :, None, :, :]),
                    np.maximum(e[:, :, 0, :, :, None, :], e[:, :, 1, :, None, :, :]),
                ],
                axis=-1,
            ),
        ],
    ):
        labels = y[kind][sc.TRAIN]
        x = f[sc.TRAIN].reshape(labels.size, -1).astype(float)
        fit = fit_logistic_ridge(x, labels.ravel(), np.full(len(x), 1 / np.prod(labels.shape[2:])), lam=1.0)
        beta = fit.beta[1:] / fit.scale
        results.append(f @ beta + (fit.beta[0] - fit.mean @ beta))
    return results


def join(s):
    return np.minimum(s[:, :, 0, :, :, None], s[:, :, 1, :, None, :])


def threshold_diagnostic(out, ref, y, edge):
    # Resample calibration and test seeds separately but use paired indices
    # across models and all five histories.
    rng = np.random.default_rng([SEED, 88])
    ci = rng.integers(384, size=(10000, 384), dtype=np.int32)
    vi = rng.integers(N, size=(10000, N), dtype=np.int32)
    draws, summary, dominant = {}, [], []
    for name, s in ref.items():
        a = np.where(y[sc.CONTROL], -np.inf, s[sc.CONTROL])
        best = a.reshape(384, -1).argmax(1)
        left, right = edge[sc.CONTROL, :, 0, :, :, None], edge[sc.CONTROL, :, 1, :, None, :]
        legs = (left.astype(int) + right).reshape(384, -1)[np.arange(384), best]
        maximum = a.reshape(384, -1).max(1)
        for j, history in enumerate(ev.CASES):
            for k in range(2):
                selected = ((best // 64) == j) & (legs == k)
                dominant.append(
                    [
                        name,
                        history,
                        k,
                        selected.sum(),
                        (selected & (maximum >= np.sort(maximum)[sc.K - 1])).sum(),
                    ]
                )
        cut = np.partition(maximum[ci], sc.K - 1, axis=1)[:, sc.K - 1]
        true = s[sc.EVAL, 0][y[sc.EVAL, 0]].reshape(N, 2)
        draws[name] = (true[vi] > cut[:, None, None]).mean((1, 2))
        summary.append([name, "recall", *np.quantile(draws[name], [0.025, 0.5, 0.975])])
    for name in ("local", "static", "permuted", "alleles"):
        summary.append(
            ["changing", name, *np.quantile(draws["changing"] - draws[name], [0.025, 0.5, 0.975])]
        )
    save(out / "recalibration.tsv", "method comparison low median high", summary)
    save(out / "false_maxima.tsv", "method history true_sides maxima top_nine", dominant)


def replay(name):
    a, w = sc.fit_predict(x, reference, name, kind)
    assert hashlib.sha256(a.tobytes()).hexdigest() == weights[kind, name]["scores_sha256"], (kind, name)
    return a, sc.fit_predict(v, fresh[kind], name, kind, w)[0]


def analyze(root, workers):
    global x, v, reference, kind, weights, fresh
    t = time.monotonic()
    out = root / "out"
    ref, data, p = load_data(root)
    y, pat, _ = map(np.stack, zip(*(sc.truth(i, 12) for i in range(FIRST, STOP + N))))
    fresh = {kind: np.concatenate([a[:N], a[-N:]]) for kind, a in zip(sc.LEVELS, (y, pat))}
    results, comparison = [], []
    projections = {}
    original = {}
    weights = {
        (r["target"], r["method"]): r
        for r in read(out / "scores.tsv")
        if (r["gap"], r["view"], r["drift"]) == ("50", "sparse8", "12")
    }
    for kind, reference in zip(sc.LEVELS, (y[:-N], pat[:-N])):
        x = sc.predictors(ref, kind)
        v = sc.predictors(data, kind)
        with mp.get_context("fork").Pool(min(6, workers)) as pool:
            for name, (a, new) in zip(COMMON, pool.map(replay, COMMON)):
                if kind == "corridor":
                    original[name] = a
                projections[name, kind] = new
        del x, v
    threshold_diagnostic(out, original, pat[:-N], y[:-N])
    for i, name in enumerate(BUDGET):
        panel = np.concatenate([data[0][..., :3], p[:, i]], -1)
        for kind, a in zip(sc.LEVELS, budget_scores(panel, fresh)):
            projections[name, kind] = a
    boot = np.random.default_rng([SEED, 121]).integers(N, size=(10000, N), dtype=np.int32)
    for approach in ("edge", "corridor", "minimum"):
        kind = "edge" if approach == "edge" else "corridor"
        truth = fresh[kind]
        recall = {}
        for name in COMMON + BUDGET:
            s = join(projections[name, "edge"]) if approach == "minimum" else projections[name, kind]
            cut = sc.cutoff(s[sc.CONTROL], truth[sc.CONTROL])
            scores = s[sc.EVAL]
            expected = truth[sc.EVAL]
            calls = scores > cut
            false_seeds = (calls & ~expected).reshape(N, -1).any(1).sum()
            for j, arm in enumerate(ev.CASES):
                positive = expected[:, j]
                hits = (calls[:, j] & positive).reshape(N, -1).sum(1)
                n = positive.sum()
                wrong = (calls[:, j] & ~positive).sum()
                rank = sc.win(scores[:, j], positive, axis=-1 if approach == "edge" else (-2, -1))
                results.append(
                    [
                        approach,
                        name,
                        arm,
                        format(cut, ".15g"),
                        N,
                        n,
                        hits.sum(),
                        wrong,
                        false_seeds,
                        sc.rate(hits.sum(), n),
                        sc.rate(rank.sum(), n),
                    ]
                )
                if j == 0:
                    recall[name] = hits / (n / N)
        for name, other in [
            ("changing", "local"),
            ("changing", "static"),
            ("changing", "permuted"),
            ("focal1091", "matched1091"),
            ("focal1710", "background1710"),
        ]:
            d = recall[name] - recall[other]
            lo, hi = np.quantile(d[boot].mean(1), [0.025, 0.975])
            comparison.append([approach, name, other, d.mean(), lo, hi])
    save(
        out / "fresh.tsv",
        "target method history cutoff seeds true hits wrong any_error_seeds recall forced",
        results,
    )
    save(out / "fresh_comparisons.tsv", "target method baseline gain low high", comparison)
    print("diagnostics", time.monotonic() - t, flush=True)


if __name__ == "__main__":
    prep, root = map(Path, sys.argv[1:3])
    if sys.argv[3] == "measure":
        evaluate_cohort(prep, root, int(sys.argv[4]))
    else:
        from sources import versions

        versions()
        analyze(root, int(sys.argv[4]))
