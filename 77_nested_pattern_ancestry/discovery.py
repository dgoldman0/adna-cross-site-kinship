"""Internal tuning comparison using only catalog outcomes in the supported period."""

import itertools
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import fit_loco_pca, project_pca_ridge
from adaptive_kinship.packed import load_packed_panel
from observations import Model
from sources import (
    ancient,
    four,
    save,
    script,
    single_draws,
    unpack_dosage,
    versions,
)

coverage = script(80, "coverage")
PENALTIES = [0.1, 1, 10, 100]


def measure(path, panel, out):
    data = json.loads((path / "terms.json").read_text())
    records = json.loads((path / "roster.json").read_text())
    z = dict(np.load(path / "coverage.npz"))
    reps = coverage.representatives(records, "primary")
    sites = coverage.cluster(coverage.geography(reps), 25)
    here = [r for r in reps if r["located"] and r["lo"] // 500 == r["hi"] // 500 == 1]
    avoid = {sites[r["site"]] for r in here if r["role"] == "fit"}
    usable = [r for r in reps if r["located"] and sites[r["site"]] not in avoid]
    cat = np.array([r["i"] for r in usable if r["role"] == "catalog"])
    ref = np.array([r["i"] for r in usable if r["role"] == "reference"])
    trial = [r for r in here if r["i"] in set(cat) and r["reg"] == 0]
    anchors = [
        [r for r in trial if ancient.distance(r["pt"], point) <= 250] for point in [(56, 12.5), (47.5, 19)]
    ]
    assert [len(v) for v in anchors] == [33, 27]
    pat = data["patterns"]
    terms = data["terms"]
    keys = pat[four.GROUP] + sorted(set(pat[four.PARENT]) - set(pat[four.GROUP]))
    chrom = np.array([terms[k]["chrom"] for k in keys])
    assert set(chrom[:4]) == {5, 6, 7, 12}
    packed, roster, tv = load_packed_panel(panel)
    rows = z["rows"]
    assert all(roster[j]["master_id"] == r["mid"] for j, r in zip(rows, records))
    tv_ok = {
        i
        for i, line in enumerate((panel / "markers.snp").open())
        if "".join(sorted(line.split()[4:6])) in ("AC", "GT")
    }
    focal = sorted({v for k in keys for block in terms[k]["blocks"] for v in block["cols"] if v in tv_ok})
    grid = {}
    for k in keys:
        t = terms[k]
        c = t["chrom"]
        cm, cols = tv[c]
        good = np.isin(cols, list(tv_ok)) & (
            (cm < t["blocks"][0]["start"] - 2) | (cm > t["blocks"][-1]["end"] + 2)
        )
        grid[c] = cm[good], cols[good]
    pc = fit_loco_pca(packed, grid, rows[ref], n_components=10, bin_cm=2.0)
    measured = z["markers"][z["markers"][:, 4] == 1]
    reserved = measured[:, 2]
    assert set(measured[:, 0]).isdisjoint(chrom)
    # Read the six outcome chromosomes for discovery training people only.
    ids = np.array([r["i"] for r in trial])
    assert set(ids) <= set(cat)
    d = single_draws(unpack_dosage(packed, rows[ids], reserved)).astype(float)
    area = np.array([sites[r["site"]] for r in trial])
    origin = np.array([[r in group for r in trial] for group in anchors])
    y = np.full((len(d), 3), np.nan)
    for i, x in enumerate(d):
        means = []
        for k in range(2):
            a = d[origin[k] & (area != area[i])]
            n = (a >= 0).sum(0)
            means.append(np.where(n >= 10, (a == 1).sum(0) / np.maximum(n, 1), np.nan))
        p, q = means
        good = (x >= 0) & np.isfinite(p + q)
        if good.sum() < 200 or len(np.unique(measured[good, 0])) < 4:
            continue
        for j, s in enumerate(
            [good, good & np.isin(measured[:, 0], [8, 17, 20]), good & np.isin(measured[:, 0], [13, 19, 21])]
        ):
            denom = ((p[s] - q[s]) ** 2).sum()
            if denom > 0:
                y[i, j] = ((x[s] - (p[s] + q[s]) / 2) * (p[s] - q[s])).sum() / denom
    state = z["called"][ids][:, [list(terms).index(k) for k in keys]]
    eligible = (state[:, :4].sum(1) >= 3) & (state[:, 4:].sum(1) >= 6) & np.isfinite(y).all(1)
    take = ids[eligible]
    area = area[eligible]
    y = y[eligible]
    assert len(take) > 10
    raw = single_draws(unpack_dosage(packed, rows[cat], np.array(focal)))
    model = [Model(terms[k], {v: i for i, v in enumerate(focal)}, raw) for k in keys]
    obs = raw[[list(cat).index(i) for i in take]]
    post = np.column_stack([v.masked(obs) for v in model])
    assert np.array_equal(np.isfinite(post), state[eligible])
    axes, cf = project_pca_ridge(packed, rows[take], pc)
    assay = np.array([records[i]["assay"] for i in take])
    tech = np.column_stack([cf, assay[:, None] == np.unique(assay)[None, :]])
    save(
        out / "training.tsv",
        "bin candidates people sites reference source1 source2 focal background reserved split_correlation",
        [
            [
                500,
                len(ids),
                len(take),
                len(set(area)),
                len(ref),
                33,
                27,
                len(focal),
                len(pc.cols),
                len(reserved),
                round(np.corrcoef(y[:, 1:].T)[0, 1], 7),
            ]
        ],
    )
    save(
        out / "predictors.tsv",
        "kind column",
        [(label, i) for label, idx in [("pc", pc.cols), ("focal", focal)] for i in idx],
    )
    save(out / "training_rows.tsv", "index site", list(zip(take, area)))
    np.savez(
        path / "discovery.npz",
        tech=tech,
        pc=np.c_[axes, axes**2],
        raw=np.where(obs >= 0, obs, np.nan),
        post=post,
        area=area,
        y=y[:, 0],
        chrom=chrom,
    )


def standardize(x):
    n = np.isfinite(x).sum(0)
    mu = np.nansum(x, 0) / np.maximum(n, 1)
    z = np.nan_to_num(x - mu)
    return z / np.maximum(1e-8, np.sqrt((z * z).sum(0) / np.maximum(n, 1)))


def kernel(x):
    z = standardize(x)
    return z @ z.T


def cv(K):
    # Block deletion formula for a kernel ridge smoother with unpenalized intercept.
    centered = K - K.mean(0)[None] - K.mean(1)[:, None] + K.mean()
    ev, q = np.linalg.eigh(centered)
    losses = []
    for lam in PENALTIES:
        R = (q * (lam / (np.maximum(ev, 0) + lam))) @ q.T - 1 / len(q)
        e = R @ y
        losses.append([np.mean(np.linalg.solve(R[np.ix_(idx, idx)], e[idx]) ** 2) for idx in clusters])
    score = np.array(losses).mean(1)
    k = score.argmin()
    return [float(score[k]), PENALTIES[k], losses[k]]


def pieces(subset):
    side = np.isin(np.arange(16), subset)
    within = side[u] & side[v]
    between = side[u] != side[v]

    def mean(idx):
        a = pair[:, idx]
        return np.nansum(a, 1) / np.maximum(1, np.isfinite(a).sum(1))

    return np.column_stack([mean(within), mean(~within & ~between), mean(between)])


def alternative(group):
    score, lam, _ = cv(whole + kernel(pieces(group)))
    fit = np.nanmean(freq[list(group)])
    measure = call[list(group)].mean()
    match = abs(fit - freq[:4].mean()) <= 0.10 and abs(measure - call[:4].mean()) <= 0.10
    return [
        ",".join(map(str, sorted(chrom[list(group)]))),
        int(match),
        round(fit, 7),
        round(measure, 7),
        round(score, 12),
        lam,
    ]


def main():
    global whole, pair, u, v, clusters, y, chrom, freq, call
    versions()
    start = time.monotonic()
    path, panel, out = map(Path, sys.argv[1:4])
    if sys.argv[5] == "prepare":
        measure(path, panel, out)
    z = dict(np.load(path / "discovery.npz"))
    y = z["y"]
    area = z["area"]
    chrom = z["chrom"]
    clusters = [np.flatnonzero(area == k) for k in sorted(set(area))]
    post = z["post"]
    call = np.isfinite(post).mean(0)
    freq = np.nanmean(post, 0)
    a = post - freq
    u, v = np.triu_indices(16, 1)
    pair = a[:, u] * a[:, v]
    prod = np.nansum(pair, 1) / np.maximum(1, np.isfinite(pair).sum(1))
    report = []
    detail = []
    for label in ["adjusted", "raw"]:
        base = kernel(z["tech"])
        if label == "adjusted":
            base += kernel(z["pc"])
        snps = base + kernel(z["raw"]) + kernel(np.isfinite(z["raw"]))
        states = snps + kernel(post) + kernel(np.isfinite(post))
        whole = states + kernel(prod[:, None])
        split = pieces(range(4))
        models = {
            "background": base,
            "mask_only": base + kernel(np.isfinite(z["raw"])),
            "alleles_without_mask": base + kernel(z["raw"]),
            "additive": snps,
            "states": states,
            "whole": whole,
            "nested": whole + kernel(split),
            "interactions": states + kernel(pair),
            "nine": whole + kernel(pieces(np.flatnonzero(np.isin(chrom, list(four.EARLY_NINE))))),
            "within_quartet": states + kernel(split[:, 0:1]),
            "within_rest": states + kernel(split[:, 1:2]),
        }
        results = {k: cv(x) for k, x in models.items()}
        best = min(
            v[0]
            for k, v in results.items()
            if k in ["background", "additive", "states", "whole", "interactions"]
        )
        for k, (score, lam, loss) in results.items():
            report.append([label, k, lam, round(score, 12), round(1 - score / best, 7)])
            detail.extend(
                [label, k, area[idx[0]], len(idx), round(err, 12)] for idx, err in zip(clusters, loss)
            )
        if label == "adjusted":
            with mp.get_context("fork").Pool(int(sys.argv[4])) as pool:
                rows = pool.map(alternative, itertools.combinations(range(16), 4), chunksize=10)
            assert (
                len(rows) == 1820
                and rows[0][0] == "5,6,7,12"
                and abs(rows[0][4] - results["nested"][0]) < 1e-10
            )
            save(out / "quartets.tsv", "chromosomes matched frequency measured mse penalty", rows)
    save(out / "tuning.tsv", "model terms penalty mse relative_gain", report)
    save(out / "site_errors.tsv", "model terms site n mse", detail)
    print("Discovery seconds", time.monotonic() - start, flush=True)


if __name__ == "__main__":
    main()
