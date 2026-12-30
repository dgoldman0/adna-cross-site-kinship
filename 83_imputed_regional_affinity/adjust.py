"""Exploratory observation-first adjustment for differential donor effects."""

import sys
from collections import defaultdict

import numpy as np
from common import CHROMS, REGIONS, SIZE, W, save
from estimate import aggregate, fit, ranking, raw
from features import calls, similarity


def freq(x):
    x = x.reshape(2, 9, SIZE, -1)
    return (x == 1).sum(2) / np.maximum(1, (x >= 0).sum(2))


def count_control(y):
    pools = defaultdict(list)
    for c in CHROMS:
        folder = W / str(c)
        with (
            np.load(W / f"raw{c}.npz") as z,
            np.load(folder / "grid.npz") as g,
            np.load(folder / "truth.npz") as t,
        ):
            keep = z["tv"] & ~np.isin(z["p"], g["p"][t["held"]])
            x = z["x"][:, keep]
            d = z["d"][keep]
        good = (x >= 0).reshape(2, 9, SIZE, -1)[:, :7].sum(2).min((0, 1)) >= 4
        mu = freq(x)[:, :7]
        z = mu - mu.mean(1, keepdims=True)
        prod = z[0, :, None, :] * z[1, None, :, :]
        for k, m in [("target", d == 0), ("near", (d > 0) & (d <= 100))]:
            pools[k].append(prod[:, :, good & m])
    t, n = [np.concatenate(pools[k], axis=2) for k in ("target", "near")]
    rng = np.random.default_rng(83123)
    tests = []
    for i in range(500):
        target = rng.choice(t.shape[2], 4500, replace=False)
        near = rng.choice(n.shape[2], 1500, replace=False)
        base = t[:, :, target[:3000]].sum(2)
        tests.append(
            (
                i,
                *[
                    ranking(x, y).sum()
                    for x in (
                        base,
                        base + t[:, :, target[3000:]].sum(2),
                        base + n[:, :, near].sum(2),
                    )
                ],
            )
        )
    save("matched", "iteration baseline targets nearby", tests)
    print("matched", np.mean(tests, axis=0))


def create(c):
    folder = W / str(c)
    with np.load(folder / "grid.npz") as g, np.load(folder / "truth.npz") as z:
        cm = g["cm"]
        tv = z["tv"] & z["active"] & (cm >= cm.min() + 0.5) & (cm <= cm.max() - 0.5)
        idx = np.flatnonzero(tv)
        minor = np.minimum(g["freq"][tv], 1 - g["freq"][tv])
        x = z["x"][:, tv].reshape(2, 9, SIZE, -1)
        hidden = z["held"][tv]
    v = np.load(folder / "observed.npy")[:, idx].reshape(2, 9, SIZE, -1)
    assert (v[:, :, :, hidden] == -1).all()
    values = {}
    rows = []
    observed = freq(v)
    enough = (v[:, :7] >= 0).sum(2).min((0, 1)) >= 4
    for arm in ("include", "omit", "shuffle", "omit_shuffle"):
        d = calls(c, arm, idx)[0].reshape(2, 9, SIZE, -1)
        m = d.mean(2)
        f = np.where(v < 0, d, v).mean(2)
        assert np.allclose(f[:, :, hidden], m[:, :, hidden])
        for band, mask in [
            ("common", minor >= 0.05),
            ("rare", (minor >= 0.005) & (minor < 0.05)),
        ]:
            good = enough & mask
            values["recorded_" + band] = np.r_[
                good.sum(), similarity(observed[:, :, good], 7).ravel()
            ]
            values[arm + "_covered_" + band] = np.r_[
                good.sum(), similarity(m[:, :, good], 7).ravel()
            ]
            if arm.endswith("shuffle"):
                values[arm + "_imputed_" + band] = np.r_[
                    mask.sum(), similarity(m[:, :, mask], 7).ravel()
                ]
                continue
            h = mask & hidden & ((x[:, :7] >= 0).sum(2).min((0, 1)) >= 4)
            p = freq(x)[:, :7, h]
            u = m[:, :7, h]
            p, u = (a - a.mean(1, keepdims=True) for a in (p, u))
            rows.append(
                (
                    arm,
                    band,
                    int(h.sum()),
                    float(np.sum(p * u)),
                    float(np.sum(p * p)),
                    float(np.sum(u * u)),
                    float(np.sum((p - u) ** 2)),
                )
            )
            for name, a in (("imputed", m), ("filled", f)):
                key = arm + "_" + name + "_" + band
                values[key] = np.r_[mask.sum(), similarity(a[:, :, mask], 7).ravel()]
    np.savez(W / f"adjust{c}.npz", **values)
    save(f"regional_{c}", "arm band hidden cross observed_ss imputed_ss error", rows)


def report(y, rawset):
    with np.load(W / "adjust19.npz") as data:
        keys = data.files
    by = {}
    for c in CHROMS:
        with np.load(W / f"adjust{c}.npz") as z:
            by[c] = dict(z)
    rows, extra, matched, mixed = [], [], [], []
    for excluded in ("none", *CHROMS):
        cs = [c for c in CHROMS if c != excluded]
        scores = {k: aggregate([by[c][k] for c in cs]) for k in keys}
        assert min(n for n, _ in scores.values()) >= 100
        n, near = raw(rawset, 7, "near", cs)
        # Exploratory use of the original rare calls after the frequency-band audit.
        recorded = scores["recorded_rare"][1]
        for source in ("covered", "imputed"):
            base = [
                scores[arm + "_" + source + "_common"][1] for arm in ("include", "omit")
            ]
            for label in ("common", "imputed_rare", "recorded_rare"):
                estimates = []
                for arm, x in zip(("include", "omit"), base):
                    rare = (
                        scores[arm + "_" + source + "_rare"][1]
                        if label == "imputed_rare"
                        else recorded
                    )
                    forecast = fit(y, x) if label == "common" else fit(y, x, rare)
                    estimates.append(forecast)
                    if (
                        label == "recorded_rare"
                        and excluded == "none"
                        and source == "imputed"
                    ):
                        for i, area in enumerate(REGIONS[:7]):
                            extra.append(
                                (
                                    7,
                                    arm + "_hybrid",
                                    area,
                                    ranking(forecast, y)[i].sum(),
                                    ",".join(map(str, forecast[i])),
                                )
                            )
                mixed.append(
                    (
                        excluded,
                        source,
                        label,
                        ranking(estimates[0], y).sum(),
                        ranking(estimates[1], y).sum(),
                        (1 - ranking(*estimates)).sum(),
                    )
                )
        for band in ("common", "rare"):
            count, original = scores["recorded_" + band]
            arms = [
                scores[arm + "_covered_" + band][1]
                for arm in ("include", "omit", "shuffle", "omit_shuffle")
            ]
            matched.append(
                (
                    excluded,
                    band,
                    count,
                    ranking(original, y).sum(),
                    *(ranking(z, y).sum() for z in arms),
                    (1 - ranking(arms[0], arms[1])).sum(),
                )
            )
        if excluded == "none":
            for arm in ("include", "omit", "shuffle", "omit_shuffle"):
                x = scores[arm + "_imputed_common"][1]
                r = scores[arm + "_imputed_rare"][1]
                for name, value in [
                    ("common", x),
                    ("rare", r),
                    ("weighted", fit(y, x, r)),
                ]:
                    for i, area in enumerate(REGIONS[:7]):
                        extra.append(
                            (
                                7,
                                arm + "_" + name,
                                area,
                                ranking(value, y)[i].sum(),
                                ",".join(map(str, value[i])),
                            )
                        )
        for method in ("imputed", "filled"):
            matrix = []
            for arm in ("include", "omit"):
                a, x = scores[arm + "_" + method + "_common"]
                b, r = scores[arm + "_" + method + "_rare"]
                matrix.append(
                    {
                        "common": x,
                        "rare": r,
                        "weighted_common": fit(y, x),
                        "weighted_rare": fit(y, x, r),
                        "pooled": (a * x + b * r) / (a + b),
                        "nearby": (a * x + n * near) / (a + n),
                        "all": (a * x + n * near + b * r) / (a + n + b),
                    }
                )
            for name, u in matrix[0].items():
                v = matrix[1][name]
                rows.append(
                    (
                        excluded,
                        method,
                        name,
                        a,
                        b,
                        n,
                        ranking(u, y).sum(),
                        ranking(v, y).sum(),
                        (1 - ranking(u, v)).sum(),
                        ranking(u, y).size,
                    )
                )
    save(
        "adjustment",
        "omitted method measure common rare nearby include_agree omit_agree reversals comparisons",
        rows,
    )
    save(
        "frequency_bands",
        "omitted band sites recorded include omit shuffle omit_shuffle reversals",
        matched,
    )
    save("mixed", "omitted common_sites model include omit reversals", mixed)
    save("weights", "areas prediction early agree later_scores", extra)
    from common import OUT, read

    combine = [
        (c, *r.values()) for c in CHROMS for r in read(OUT / f"regional_{c}.tsv")
    ]
    save("regional", "chr arm band hidden cross observed_ss imputed_ss error", combine)


if __name__ == "__main__":
    with np.load(W / "raw_scores.npz") as z:
        rs = dict(z)
    _, truth = raw(rs, 7, "all", range(1, 19))
    for arg in sys.argv[1:]:
        if arg == "control":
            count_control(truth)
        elif arg == "combine":
            report(truth, rs)
        else:
            create(int(arg))
