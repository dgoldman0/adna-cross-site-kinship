"""Score held-out regional connections. Keep all five layouts together per seed."""

import hashlib
import multiprocessing as mp
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import fit_logistic_ridge
from evidence import CASES
from panel import BINS, SEED
from simulate82 import CAL, COLS, FIRST, ORDER, SETTINGS, SETS, STOP, SUPPORT, TEST, TRAIN, VIEWS
from sources import read, save, versions

K = 750
REPS = 4096
M = ["mask", "background", "focal"]
A = ["atlas_mask", "background", "regional"]
B = M + ["within"]
P = B + [d+"_pair" for d in BINS]
F = P + [d+"_higher" for d in BINS]
C = F + [d+"_swap" for d in BINS]
MODELS = {
    "mask": ["mask"], "sites": M, "blocks": B, "pairs": P, "fixed": F, "changing": C,
    **{d: B + [k for k in ORDER if k.startswith(d+"_")] for d in BINS},
    "shuffled": M + ["random_"+k for k in C[len(M):]],
    "phase_control": M + ["flip_"+k for k in C[len(M):]],
    "regional_sites": A, "regional_pairs": A+["atlas"], "regional_shuffle": A+["random_atlas"],
}
COMPARE = [
    ("changing", "sites"), ("changing", "shuffled"), ("changing", "fixed"),
    ("fixed", "pairs"), ("blocks", "sites"), ("pairs", "blocks"),
    ("short", "blocks"), ("middle", "blocks"), ("long", "blocks"),
    ("short", "long"), ("changing", "phase_control"),
    ("regional_pairs", "regional_sites"), ("regional_pairs", "regional_shuffle"),
]
PREFIX = "gap view set "
HEAD = {
    "performance": PREFIX+"target method history seeds candidates true hits wrong recall error_seeds forced province_win",
    "limits": PREFIX+"target method cutoff seeds any_error rate",
    "contrasts": PREFIX+"target method baseline helped hurt gain low high fixed_low fixed_high rank_gain rank_low rank_high",
    "support": PREFIX+"term minimum unsupported shared possible",
    "similarity": PREFIX+"term pairs correct ties win low high",
    "calls": PREFIX+"target method seed truth_hex accepted_hex",
    "positions": "set side middle endpoint turnover split",
    "scores": "gap view method columns coefficients_sha256 scores_sha256",
}


def rate(x, den=1):
    return round(float(x/den), 8) if den else "NA"


def digest(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def win(scores, truth, axes, valid=True):
    best = (scores == np.where(valid, scores, -np.inf).max(axis=axes, keepdims=True)) & valid
    return (best & truth).sum(axis=axes)/np.maximum(1, best.sum(axis=axes))


def bits(x):
    rows = np.packbits(x.reshape(len(x), -1), axis=1, bitorder="little")
    return [bytes(v).hex() for v in rows]


def fit(x, y, keys):
    indices = np.repeat([k for k, _ in COLS], [v for _, v in COLS])
    use = np.isin(indices, keys)
    assert set(indices[use]) == set(keys)
    data = x[:TRAIN].reshape(-1, len(indices))[:, use].copy(order="C")
    model = fit_logistic_ridge(data, y[:TRAIN].ravel(), np.full(len(data), 1/32), lam=1.)
    beta = np.zeros(len(indices))
    beta[use] = model.beta[1:]/model.scale
    intercept = model.beta[0]-model.mean @ beta[use]
    score = x @ beta + intercept
    assert np.isfinite(score).all()
    return score, np.r_[intercept, beta], int(use.sum())


def prepare_boot():
    # Entire calibration and evaluation networks are resampled. Reuse draws for every method.
    rng = np.random.default_rng([SEED, 21])
    c = rng.integers(CAL, size=(REPS, CAL), dtype="i4")
    w = rng.multinomial(TEST, np.full(TEST, 1/TEST), size=REPS).astype(float)
    return c, w


def intervals(x):
    return [rate(t) for t in np.quantile(x, [.025, .975])]


def performance(prefix, kind, model, s, y, prov, cut, records, seed0):
    call = s > cut
    hit = (call & y).reshape(TEST, 5, -1).sum(2)
    err = (call & ~y).reshape(TEST, 5, -1).sum(2)
    total = y.reshape(TEST, 5, -1).sum(2)
    any_err = (err > 0).any(1).sum()
    key = [*prefix, kind, model]
    records["limits"].append([*key, repr(float(cut)), TEST, any_err, rate(any_err, TEST)])
    if prefix[0:2] == [50, "sparse8"] and prefix[2] != "weak":
        records["calls"].extend([*key, seed0+i, t, a]
                                for i, (t, a) in enumerate(zip(bits(y[:, 0]), bits(call[:, 0]))))
    if kind == "edge":
        forced = win(s, y, -1)
        same = np.any(prov[:, :, :, None, :, :] & y[..., None], axis=-2)
        eligible = (same.sum(-1) == 2) & y.any(-1)
        close = win(s, y, -1, same) * eligible
    else:
        forced = win(s, y, (-2, -1))
    forced = forced.reshape(TEST, 5, -1).sum(2)
    for h, name in enumerate(CASES):
        n = int(total[:, h].sum())
        near = rate(close[:, h].sum(), eligible[:, h].sum()) if kind == "edge" else "NA"
        records["performance"].append(
            [*key, name, TEST, y[:, h].size, n, hit[:, h].sum(), err[:, h].sum(),
             rate(hit[:, h].sum(), n), (err[:, h] > 0).sum(), rate(forced[:, h].sum(), n), near])
    assert np.all(total[:, 0] == total[0, 0])
    return hit[:, 0]/total[0, 0], forced[:, 0]/total[0, 0]


def uncertainty(s, y, cut, hits, ranks):
    # The number of hits varies only when the calibration order statistic changes.
    # Evaluate all distinct bootstrapped thresholds once on every turnover network.
    values = s[:, 0][y[:, 0]].reshape(TEST, -1)
    unique, ix = np.unique(cut, return_inverse=True)
    by_threshold = (values[:, :, None] > unique).mean(1).T
    boot = np.einsum("ij,ij->i", by_threshold[ix], weights)/TEST
    return hits, ranks, boot, weights @ hits/TEST, weights @ ranks/TEST


def similarities(prefix, x, y, province, records):
    # One true partner and the one other same-province population, with no fitted weights.
    label = y[:, 0]
    rival = np.any(province[:, 0, :, None, :, :] & label[..., None], axis=-2) & ~label
    assert (rival.sum(-1) == label.sum(-1)).all()
    start = sum(n for _, n in COLS[:5])
    for j, name in enumerate(ORDER):
        a = x[:, 0, ..., start + j*2]
        diff = a[label].reshape(TEST, 6) - a[rival].reshape(TEST, 6)
        p = ((diff > 0) + .5*(diff == 0)).mean(1)
        records["similarity"].append([*prefix, name, diff.size, (diff > 0).sum(), (diff == 0).sum(),
                                      rate(p.mean()), *intervals(weights @ p/TEST)])


def evaluate(k, settings=SETTINGS, contrasts=COMPARE):
    gap, view = settings[k]
    records = defaultdict(list)
    x = data["main"][0][:, k]
    y, prov = data["main"][2:]
    segments = [("main", slice(FIRST, STOP), FIRST)]
    if gap == 50:
        for alt in ("repeat", "weak"):
            xx, _, yy, pp = data[alt]
            segments.append((alt, slice(len(x), len(x)+TEST), SETS[alt][0]))
            x = np.concatenate([x, xx[:, VIEWS.index(view)]])
            y = np.concatenate([y, yy])
            prov = np.concatenate([prov, pp])
    for name, sl, _ in segments:
        prefix = [gap, view, name]
        support = data[name][1][sl if name == "main" else slice(None), k if name == "main" else VIEWS.index(view)]
        assert len(support) == TEST
        for j, term in enumerate(SUPPORT):
            records["support"].append([*prefix, term, support[:, j, 0].min(), *support[:, j, 1:].sum(0)])
        similarities(prefix, x[sl], y[sl], prov[sl], records)
    values = defaultdict(dict)
    for method, keys in MODELS.items():
        if method == "phase_control" and view not in ("phase8", "masked2"):
            continue
        score, beta, ncols = fit(x, y, keys)
        records["scores"].append([gap, view, method, ncols, digest(beta), digest(score)])
        for level in ("edge", "corridor"):
            if level == "edge":
                s, labels = score, y
            else:
                s = np.minimum(score[:, :, 0, :, :, None], score[:, :, 1, :, None, :])
                labels = y[:, :, 0, :, :, None] & y[:, :, 1, :, None, :]
            max_false = np.where(labels[TRAIN:FIRST], -np.inf, s[TRAIN:FIRST]).reshape(CAL, -1).max(1)
            cutoff = np.sort(max_false)[K-1]
            cuts = np.partition(max_false[cal_draws], K-1, axis=1)[:, K-1]
            for name, sl, seed0 in segments:
                prefix = [gap, view, name]
                hit, rank = performance(prefix, level, method, s[sl], labels[sl], prov[sl],
                                        cutoff, records, seed0)
                if method != "mask":
                    values[name, level][method] = uncertainty(s[sl], labels[sl], cuts, hit, rank)
    for (name, level), models in values.items():
        for a, b in contrasts:
            if b not in models:
                continue
            hits, rank, boot, fixed, rank_boot = [u-v for u, v in zip(models[a], models[b])]
            records["contrasts"].append(
                [gap, view, name, level, a, b, (hits > 0).sum(), (hits < 0).sum(), rate(hits.mean()),
                 *intervals(boot), *intervals(fixed), rate(rank.mean()), *intervals(rank_boot)])
    return records


def decisions(root):
    out = root / "out"
    def table(name, keys):
        return {tuple(r[k] for k in keys.split()): r for r in read(out / (name+".tsv"))
                if r["target"] == "corridor" and r["gap"] == "50" and r["view"] == "sparse8"}
    comp = table("contrasts", "set method baseline")
    limits = table("limits", "set method")
    result = []
    for m, b, shuffle in [("changing", "sites", "shuffled"), ("regional_pairs", "regional_sites", "regional_shuffle")]:
        q = comp["main", m, b]
        effect = float(q["gain"]) >= .05 and float(q["low"]) > 0
        errors = all(float(limits[bank, model]["rate"]) <= .05
                     for bank in ("main", "repeat") for model in (m, b))
        replicate = float(comp["repeat", m, b]["gain"]) > 0
        extra = float(comp["main", m, shuffle]["low"]) > 0
        distinct = float(comp["main", m, "fixed"]["low"]) > 0 if m == "changing" else None
        use = effect and errors and replicate and extra
        result.append([m, b, q["gain"], q["low"], q["high"], int(errors), int(replicate), int(extra),
                       int(use), int(use and distinct) if distinct is not None else "NA"])
    save(out / "decision.tsv",
         "model baseline gain low high errors_ok repeated above_shuffle useful changing_contribution", result)


def load(root, name, positions, plan=None):
    from generate import array_digest
    first, last, drift = plan or SETS[name]
    rows = read(root / "out" / f"{name}_hashes.tsv")
    assert [int(r["seed"]) for r in rows] == list(range(first, last))
    arrays = []
    for i, r in enumerate(rows):
        f = root / f"sample_{first+i}.npz"
        assert array_digest(f) == r["evidence_sha256"]
        with np.load(f) as z:
            assert np.isfinite(z["features"]).all()
            arrays.append([z[k] for k in ("features", "counts", "truth", "province")])
    a = [np.stack(v) for v in zip(*arrays)]
    positions0 = a[2][FIRST if name in ("main", "phase") else 0:].sum(0)
    for side, i, j in np.ndindex(2, 4, 4):
        positions.append([name, side, i, j, positions0[0, side, i, j], positions0[2, side, i, j]])
    return a


def main(root, workers):
    global data, cal_draws, weights
    start = time.monotonic()
    versions()
    rows = defaultdict(list)
    data = {name: load(root, name, rows["positions"]) for name in ("main", "repeat", "weak")}
    cal_draws, weights = prepare_boot()
    print("verified and loaded", round(time.monotonic()-start, 2), flush=True)
    with mp.get_context("fork").Pool(workers) as pool:
        for k, r in enumerate(pool.imap(evaluate, range(len(SETTINGS)))):
            for key, batch in r.items():
                rows[key].extend(batch)
            print(SETTINGS[k], round(time.monotonic()-start, 2), flush=True)
    for name, header in HEAD.items():
        save(root / "out" / f"{name}.tsv", header, rows[name])
    decisions(root)
    print("scoring seconds", round(time.monotonic()-start, 3), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))
