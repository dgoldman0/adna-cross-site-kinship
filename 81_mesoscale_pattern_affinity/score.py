"""Fit by evidence type. Score every edge and corridor with simultaneous controls."""

import hashlib
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import fit_logistic_ridge
from evidence import CASES, COLUMNS, EXTRA, VIEWS, layout
from generate import CAL, FIRST, GAPS, SEED, STOP, TEST, batches
from sources import save, versions

BG = ["mask", "background"]
LOC = BG + ["alleles", "clean", "local", "means"]
METHODS = {
    "mask": ["mask"],
    "background": BG,
    "alleles": BG + ["alleles"],
    "filtered": BG + ["clean"],
    "local": LOC,
    "static": LOC + ["static"],
    "changing": LOC + ["static", "moving"],
    "permuted": LOC + ["random_static", "random_moving"],
    "organization": ["static", "moving"],
    "moving": ["moving"],
    "fixed_example": LOC + ["static", "moving"],
}
K = 376
N = STOP - TEST
TRAIN = slice(None, CAL - FIRST)
CONTROL = slice(CAL - FIRST, TEST - FIRST)
EVAL = slice(TEST - FIRST, None)
LEVELS = ["edge", "corridor"]


def truth(seed, drift):
    _, edges, province, _, _ = layout(seed, drift)
    paths = edges[:, 0, :, :, None] & edges[:, 1, :, None, :]
    return edges, paths, province


def load(run, drift, k):
    parts = []
    for i, _ in batches(FIRST if drift == 12 else TEST, STOP, drift):
        with np.load(run / f"obs_{drift}_{i}_{k}.npz") as z:
            parts.append([z[t] for t in ("edge", "path", "counts", "support", "ne", "nj")])
    return [np.concatenate(t) for t in zip(*parts)]


def columns(method, kind):
    parts = []
    offsets = {}
    pos = 0
    for k, n in COLUMNS.items():
        offsets[k] = np.arange(pos, pos + n)
        pos += n
    for name in METHODS[method]:
        ix = offsets[name]
        if method == "fixed_example" and name in ("static", "moving"):
            ix = ix[-2:]
        parts.extend(ix)
    cols = np.array(parts)
    if kind == "corridor":
        ix = [
            i
            for name in METHODS[method]
            if name in EXTRA
            for i in range(EXTRA.index(name) * 6, EXTRA.index(name) * 6 + 6)
            if method != "fixed_example" or name == "means" or i % 6 >= 4
        ]
        return np.r_[cols, cols + pos, np.array(ix, int) + 2 * pos]
    return cols


def predictors(data, kind):
    e, j = data[:2]
    if kind == "edge":
        return e
    x = e[:, :, 0, :, :, None, :]
    y = e[:, :, 1, :, None, :, :]
    return np.concatenate([np.minimum(x, y), np.maximum(x, y), j], axis=-1)


def fit_predict(x, y, method, kind, model=None):
    cols = columns(method, kind)
    if model is None:
        rows = x[TRAIN].reshape(-1, x.shape[-1])[:, cols].copy(order="C")
        labels = y[TRAIN].ravel()
        # Equal weight 1 per network, giving each seed weight 5.
        weights = np.full(len(rows), 1 / np.prod(y.shape[2:]))
        f = fit_logistic_ridge(rows, labels, weights, lam=1.0)
        beta = f.beta[1:] / f.scale
        model = np.r_[f.beta[0] - f.mean @ beta, beta]
    # Zero coefficients for omitted measurements give a shared layout for all models.
    w = np.zeros(x.shape[-1])
    w[cols] = model[1:]
    scores = x @ w + model[0]
    assert np.isfinite(scores).all()
    return scores, model


def cutoff(s, y):
    # All wrong candidates in all five alternatives enter one maximum per seed.
    maxima = np.where(y, -np.inf, s).reshape(len(s), -1).max(1)
    assert len(maxima) == 384
    return np.sort(maxima)[K - 1]


def win(scores, good, axis=-1):
    best = (scores == scores.max(axis=axis, keepdims=True)) & np.isfinite(scores)
    return (best & good).sum(axis=axis) / np.maximum(1, best.sum(axis=axis))


def rate(num, den):
    return round(float(num / den), 8) if den else "NA"


def wilson(k, n):
    if not n:
        return ("NA", "NA")
    z = 1.95996398454
    a = k / n + z * z / (2 * n)
    b = z * np.sqrt(k / n * (1 - k / n) / n + z * z / (4 * n * n))
    return (round((a - b) / (1 + z * z / n), 8), round((a + b) / (1 + z * z / n), 8))


def bits(v):
    return [
        format(int(x), "x")
        for x in np.packbits(v.reshape(len(v), -1), axis=1, bitorder="little")
        .copy()
        .view("<u4" if v[0].size == 32 else "<u8")
        .ravel()
    ]


def summarize(info, s, y, cut, province, records, save_calls):
    gap, view, drift, kind, method = info
    call = s > cut
    correct = (call & y).reshape(N, 5, -1).sum(2)
    false = (call & ~y).reshape(N, 5, -1).sum(2)
    total = y.reshape(N, 5, -1).sum(2)
    errors = int((false > 0).any(1).sum())
    records["limits"].append([*info, format(cut, ".15g"), N, errors, rate(errors, N), *wilson(errors, N)])
    if save_calls:
        for arm, t, a in zip(
            CASES, y.transpose(1, 0, *range(2, y.ndim)), call.transpose(1, 0, *range(2, y.ndim))
        ):
            records["calls"].extend(
                [[kind, method, arm, i, b, c] for i, b, c in zip(range(TEST, STOP), bits(t), bits(a))]
            )
    for j, arm in enumerate(CASES):
        hit = correct[:, j]
        missed = total[:, j] - hit
        extra = false[:, j]
        n = int(total[:, j].sum())
        exact = (missed + extra == 0).sum()
        q = int((extra > 0).sum())
        # Choose among four outer populations per connected side or all 16 endpoint
        # pairs per genuinely connected middle. Ties receive fractional credit.
        if kind == "edge":
            rank = win(s[:, j], y[:, j])
            same = np.any(province[:, j, :, None, :, :] & y[:, j, :, :, :, None], axis=-2)
            eligible = (same.sum(-1) == 2) & y[:, j].any(-1)
            paired = win(np.where(same, s[:, j], -np.inf), y[:, j])
            count = int(eligible.sum())
            close = rate((paired * eligible).sum(), count)
            endrank = "NA"
            for side in range(2):
                c = (call[:, j, side] & y[:, j, side]).sum()
                m = y[:, j, side].sum()
                records["sides"].append(
                    [gap, view, drift, method, arm, side, m, c, rate(c, m), rate(rank[:, side].sum(), m)]
                )
        else:
            rank = win(s[:, j], y[:, j], (-2, -1))
            count = 0
            close = "NA"
            # A and C given, recover their middle among all four.
            endrank = rate(win(s[:, j], y[:, j], 1).sum(), n)
        top = win(s[:, j].reshape(N, -1), y[:, j].reshape(N, -1))
        records["performance"].append(
            [
                *info,
                arm,
                N,
                y[:, j].size,
                n,
                int(hit.sum()),
                int(extra.sum()),
                rate(hit.sum(), n),
                rate(hit.sum(), hit.sum() + extra.sum()),
                q,
                int(exact),
                int((hit + extra == 0).sum()),
                rate(rank.sum(), n),
                count,
                close,
                endrank,
                rate(top.sum(), N) if n else "NA",
            ]
        )
    return correct, total, call


def contrasts(scores, info, records, indices):
    for m, a in [
        ("changing", "local"),
        ("changing", "static"),
        ("changing", "permuted"),
        ("changing", "alleles"),
        ("local", "alleles"),
        ("static", "local"),
        ("alleles", "background"),
        ("filtered", "background"),
    ]:
        hits, total, _ = scores[m]
        ref = scores[a][0]
        for j in (0, 1, 2):
            denom = total[0, j]
            if not denom:
                continue
            assert (total[:, j] == denom).all()
            diff = (hits[:, j] - ref[:, j]) / denom
            boot = diff[indices].mean(1)
            lo, hi = np.quantile(boot, [0.025, 0.975])
            records["contrasts"].append(
                [
                    *info,
                    m,
                    a,
                    CASES[j],
                    N,
                    int((diff > 0).sum()),
                    int((diff < 0).sum()),
                    round(diff.mean(), 8),
                    round(lo, 8),
                    round(hi, 8),
                ]
            )
    # Also give intervals for recall, clustered by network.
    for name, (hit, total, _) in scores.items():
        for j in (0, 1, 2):
            if not total[0, j]:
                continue
            y = hit[:, j] / total[:, j]
            lo, hi = np.quantile(y[indices].mean(1), [0.025, 0.975])
            records["intervals"].append(
                [*info, name, CASES[j], round(y.mean(), 8), round(lo, 8), round(hi, 8)]
            )


HEADERS = {
    "performance": "gap view drift target method history seeds candidates true hits wrong recall precision error_seeds exact_networks abstain forced province_pairs province_win known_endpoints best_any",
    "limits": "gap view drift target method logit_cutoff seeds any_error rate low high",
    "sides": "gap view drift method history interval true hits recall forced",
    "contrasts": "gap view drift target method baseline history seeds helped hurt gain low high",
    "intervals": "gap view drift target method history recall low high",
    "calls": "target method history seed truth_hex called_hex",
    "coverage": "gap view drift type feature minimum_orientations unsupported orientations candidates",
    "state_support": "gap view drift state people measured above_one_sd variable_nodes nodes",
    "scores": "gap view drift target method weights_sha256 scores_sha256",
    "decision": "gap view drift target gain lower_gain static_lower shuffled_gain allele_gain errors_ok recall_ok added_value",
}


def evaluate(setting):
    root, k = setting
    gap, view = GAPS[k // 3], VIEWS[k % 3]
    records = {key: [] for key in HEADERS}
    bootstrap = np.random.default_rng([SEED, 19]).integers(N, size=(10000, N), dtype=np.int32)
    frozen = {}
    for drift in [12, 2] if k == 3 else [12]:
        prefix = [gap, view, drift]
        d = load(root, drift, k if drift == 12 else 0)
        start = FIRST if drift == 12 else TEST
        edge, path, province = [np.stack(t) for t in zip(*(truth(i, drift) for i in range(start, STOP)))]
        sl = EVAL if drift == 12 else slice(None)
        counts = d[2][sl]
        for j, name in enumerate(EXTRA * 2):
            records["coverage"].append(
                [*prefix, LEVELS[j // 5], name, counts[:, j, 0].min(), *counts[:, j, 1:].sum(0)]
            )
        for j, (meas, high, var) in enumerate(d[3][sl].sum(0).T):
            records["state_support"].append(
                [*prefix, j, N * 12 * (8 if view == "sparse8" else 16), meas, high, var, N * 12]
            )
        for target, y in zip(LEVELS, (edge, path)):
            x = predictors(d, target)
            recall = {}
            errors = {}
            assert np.isfinite(x).all()
            for method in METHODS:
                key = target, method
                model, cut = frozen.get(key, (None, None))
                s, model = fit_predict(x, y, method, target, model)
                if method in ("moving", "organization"):
                    usable = d[4 if target == "edge" else 5][:, 2] > 0
                    s[~usable] = -np.inf
                if drift == 12:
                    cut = cutoff(s[CONTROL], y[CONTROL])
                    frozen[key] = model, cut
                info = [*prefix, target, method]
                records["scores"].append(
                    [
                        *info,
                        hashlib.sha256(model.tobytes()).hexdigest(),
                        hashlib.sha256(s.tobytes()).hexdigest(),
                    ]
                )
                recall[method] = summarize(
                    info, s[sl], y[sl], cut, province[sl], records, k == 3 and drift == 12
                )
                errors[method] = records["limits"][-1][-3]
            contrasts(recall, [*prefix, target], records, bootstrap)
            gains = {
                v[5]: v[-3:]
                for v in records["contrasts"]
                if v[:4] == [*prefix, target] and v[4] == "changing" and v[6] == "turnover"
            }
            ok = max(errors[m] for m in ("changing", "local", "static", "permuted", "alleles")) <= 0.05
            powerful = recall["changing"][0][:, 0].sum() / recall["changing"][1][:, 0].sum() >= 0.8
            value = ok and gains["local"][0] >= 0.05 and min(gains[m][1] for m in ["local", "static"]) > 0
            value = value and min(gains[m][0] for m in ["permuted", "alleles"]) > 0
            records["decision"].append(
                [
                    *prefix,
                    target,
                    *gains["local"][:2],
                    gains["static"][1],
                    gains["permuted"][0],
                    gains["alleles"][0],
                    int(ok),
                    int(powerful),
                    int(value),
                ]
            )
            del x
    print("completed", gap, view, flush=True)
    return records


def main(root, workers):
    versions()
    t = time.monotonic()
    with mp.get_context("fork").Pool(workers) as pool:
        results = pool.map(evaluate, [(root, i) for i in range(9)])
    for k, header in HEADERS.items():
        save(root / "out" / (k + ".tsv"), header, [row for record in results for row in record[k]])
    print("score", workers, round(time.monotonic() - t, 3), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))
