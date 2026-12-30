"""Measure transversion frequencies and phase-dependent within-population covariance."""

import sys

import numpy as np
from common import ARMS, CHROMS, HERE, OUT, REGIONS, SIZE, W, read, save, sha

G = len(REGIONS)
BANDS = {"short": (0.06, 0.44), "long": (1.77, 2.15)}
KINDS = ("common", "rare", "joint")


def similarity(values, n):
    """Return a sum across sites. Rows alternate by area within the two eras."""
    early, late = values.reshape(2, G, -1)[:, :n]
    return (early - early.mean(0)) @ (late - late.mean(0)).T


def raw_scores():
    """Keep the same people across the time split and the chromosome split."""
    output = []
    values = {}
    for c in range(1, 23):
        with np.load(W / f"raw{c}.npz") as z:
            tv = z["tv"]
            d, p = z["d"][tv], z["p"][tv]
            raw = z["x"][:, tv].reshape(2, G, SIZE, -1)
        available = (raw >= 0).sum(2)
        mu = (raw == 1).sum(2) / np.maximum(1, available)
        use = np.ones(len(p), bool)
        if c in CHROMS:
            with (
                np.load(W / str(c) / "truth.npz") as v,
                np.load(W / str(c) / "grid.npz") as g,
            ):
                use &= ~np.isin(p, g["p"][v["held"]])
        for n in (7, 9):
            ok = use & (available[:, :n].min((0, 1)) >= 4)
            for group, mask in [
                ("all", use),
                ("target", d == 0),
                ("near", (d > 0) & (d <= 100)),
                ("far", d > 100),
                ("expanded", d <= 100),
            ]:
                good = mask & ok
                total = int(good.sum())
                result = similarity(mu[:, :, good], n) if total else np.zeros((n, n))
                values[f"{n}_{c}_{group}"] = np.r_[total, result.ravel()]
                output.append(
                    [
                        n,
                        c,
                        group,
                        int((mask & use).sum()),
                        total,
                        int(available[:, :n, good].sum()),
                    ]
                )
    save("coverage", "areas chr set considered eligible observations", output)
    np.savez(W / "raw_scores.npz", **values)


def pairs(cm, freq, window):
    lo, hi = BANDS[window]
    order = np.argsort(cm)
    pos = cm[order]
    aa = np.searchsorted(pos, pos + lo)
    bb = np.searchsorted(pos, pos + hi, side="right")
    l = order[np.repeat(np.arange(len(cm)), bb - aa)]
    r = order[np.concatenate([np.arange(a, b) for a, b in zip(aa, bb)])]
    assert np.all(cm[r] - cm[l] >= lo - 1e-7) and np.all(cm[r] - cm[l] <= hi + 1e-7)
    common = (freq[l] >= 0.05) & (freq[r] >= 0.05)
    return l, r, common


def moments(dosage, orient, l, r):
    """Subtract products between distinct people. The delta term depends on phase."""
    ans = np.empty((2, 2 * G, len(l)))
    for i in range(0, len(l), 1500):
        s = slice(i, i + 1500)
        x = dosage[:, :, l[s]]
        y = dosage[:, :, r[s]]
        # mean within person minus the mean for distinct people
        unphased = ((x * y).mean(1) - x.mean(1) * y.mean(1)) * SIZE / (SIZE - 1)
        ans[0, :, s] = unphased
        ans[1, :, s] = unphased + (orient[:, :, l[s]] * orient[:, :, r[s]]).mean(1) / 4
    return ans


def calls(c, arm, idx):
    count = 2 * G * SIZE
    x, y = np.empty((2, count, len(idx)))
    high = total = 0
    for i in range(count):
        with np.load(W / str(c) / f"{arm}_{i}.npz") as z:
            gp = z["gp"][idx].astype(float)
            gt = z["gt"][idx]
        gp /= gp.sum(1, keepdims=True)
        x[i] = gp[:, 1] / 2 + gp[:, 2]
        y[i] = (gt[:, 0] - gt[:, 1]) * gp[:, 1]
        high += int((gp.max(1) >= 0.99).sum())
        total += len(gp)
    return x, y, high, total


def calibration(dose, x, held, minor, freq, inc, om):
    records = []
    swap = freq > 0.5
    y = np.where(swap, 1 - x, x)
    inputs = {"include": inc, "omit": om}
    delta = np.where(swap, inc - om, om - inc)
    shift = np.where(
        swap, dose["include"] - dose["omit"], dose["omit"] - dose["include"]
    )
    for name, band in [
        ("rare", (minor >= 0.005) & (minor < 0.05)),
        ("common", minor >= 0.05),
        ("ultrarare", minor < 0.005),
    ]:
        for cond, t in [("all", x >= 0), ("minor", y == 1), ("major", y == 0)]:
            m = held[None, :] & band[None, :] & t
            dx = np.broadcast_to(delta, m.shape)[m]
            dy = shift[m]
            obs = y[m]
            for arm in ("include", "omit", "tv"):
                donor = inputs.get(arm, inc)
                marginal = np.broadcast_to(np.where(swap, 1 - donor, donor), m.shape)[m]
                pred = np.where(swap, 1 - dose[arm], dose[arm])[m]
                records.append(
                    (
                        arm,
                        name,
                        cond,
                        len(obs),
                        obs.sum(),
                        pred.sum(),
                        marginal.sum(),
                        ((obs - pred) ** 2).sum(),
                        ((obs - marginal) ** 2).sum(),
                        (dx * dy).sum(),
                        (dx**2).sum(),
                        np.abs(dy).sum(),
                    )
                )
    return records


def chromosome(c):
    folder = W / str(c)
    with np.load(folder / "grid.npz") as z, np.load(folder / "truth.npz") as h:
        cm = z["cm"]
        tv = h["tv"] & h["active"] & (cm >= cm.min() + 0.5) & (cm <= cm.max() - 0.5)
        idx = np.flatnonzero(tv)
        cm = cm[tv]
        x = h["x"][:, tv]
        held = h["held"][tv]
        freq = z["freq"][tv]
        inc = z["inc"][tv]
        om = z["om"][tv]
    raw = np.load(folder / "observed.npy")[:, idx].reshape(2, G, SIZE, -1)
    assert (raw[:, :, :, held] == -1).all()
    avail = (raw >= 0).sum(2)
    rawmu = (raw == 1).sum(2) / np.maximum(1, avail)
    maf = np.minimum(freq, 1 - freq)
    dose, sgn = {}, {}
    checks = []
    for arm in ARMS:
        dose[arm], sgn[arm], high, total = calls(c, arm, idx)
        checks.append([arm, high, total])
    rows = calibration(dose, x, held, maf, freq, inc, om)
    save(
        f"hidden_{c}",
        "arm band observation n minor predicted donor error donor_error projection donor_ss abs_shift",
        rows,
    )
    save(f"gp_{c}", "arm gp99 genotypes", checks)
    values = {}
    detail = []
    keep = np.flatnonzero(maf >= 0.005)
    for window in BANDS:
        l, r, common = pairs(cm[keep], maf[keep], window)
        l, r = keep[l], keep[r]
        stats = {
            arm: moments(
                dose[arm].reshape(2 * G, SIZE, -1),
                sgn[arm].reshape(2 * G, SIZE, -1),
                l,
                r,
            )
            for arm in ARMS
        }
        for kind, mask in zip(KINDS, [common, ~common, np.ones(len(l), bool)]):
            sites = np.unique(np.r_[l[mask], r[mask]])
            for n in (7, 9):
                prefix = f"{n}_{window}_{kind}_"
                ok = sites[
                    avail[
                        :,
                        :n,
                        :,
                    ].min((0, 1))[sites]
                    >= 4
                ]
                detail.append(
                    (
                        n,
                        window,
                        kind,
                        len(sites),
                        int(held[sites].sum()),
                        len(ok),
                        int(mask.sum()),
                    )
                )

                def store(k, v, count, prefix=prefix, n=n):
                    values[prefix + k] = (
                        np.r_[count, similarity(v, n).ravel()]
                        if count
                        else np.zeros(1 + n * n)
                    )

                store("available", rawmu[:, :, ok], len(ok))
                for arm in ARMS:
                    mu = dose[arm].reshape(2, G, SIZE, -1).mean(2)
                    store(arm + "_freq", mu[:, :, sites], len(sites))
                    store(arm + "_matched", mu[:, :, ok], len(ok))
                    store(arm + "_phase", stats[arm][1][:, mask], mask.sum())
                    store(arm + "_unphased", stats[arm][0][:, mask], mask.sum())
                for arm, sham in [("include", "shuffle"), ("omit", "omit_shuffle")]:
                    residual = stats[arm][1][:, mask] - stats[sham][1][:, mask]
                    store(arm + "_residual", residual, mask.sum())
    save(f"pairs_{c}", "areas distance band endpoints hidden accessible pairs", detail)
    np.savez(W / f"metrics{c}.npz", **values)
    print("processed", c, flush=True)


def combine():
    for stem in ("hidden", "pairs", "gp"):
        rows = []
        for c in CHROMS:
            table = read(OUT / f"{stem}_{c}.tsv")
            rows.extend([(c, *row.values()) for row in table])
        save(stem, "chr " + " ".join(table[0]), rows)
    rows = read(OUT / "inputs.tsv")
    for path in [HERE / "SCORING.md"]:
        key = str(path.relative_to(HERE.parent))
        if key not in {r["input"] for r in rows}:
            rows.append({"input": key, "source": "Repository", "sha256": sha(path)})
    save("inputs", "input source sha256", [r.values() for r in rows])


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg == "raw":
            raw_scores()
        elif arg == "combine":
            combine()
        else:
            chromosome(int(arg))
