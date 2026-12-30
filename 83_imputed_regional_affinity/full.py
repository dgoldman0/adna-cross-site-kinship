"""Use existing GLIMPSE2 sequencing products at one end of the regional comparison."""

import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np
from common import CHROMS, HAP, OUT, REGIONS, SIZE, W, read, save, sha
from estimate import fit, ranking
from features import calls, moments, pairs

GROUPS = {
    "north_central": ("denmark", "france", "austria", "slovakia"),
    "mediterranean": ("italy", "montenegro"),
    "levant": ("israel", "lebanon", "syria"),
}


def sample():
    eligible = [r for r in read(OUT / "archive.tsv") if r["status"] == "retained"]
    roster = json.loads((Path(os.environ["PREP"]) / "roster.json").read_text())
    early = [
        r
        for r in read(OUT / "selection.tsv")
        if r["period"] == "0" and r["area"] in REGIONS[:7] and r["status"] == "selected"
    ]
    components = {r["component"] for r in early}
    sites = {r["site"] for r in early}
    people, log = [], []
    for a in eligible:
        r = roster[int(a["roster_index"])]
        t = (r["lo"] + r["hi"]) / 2
        country = r["site"].split("|")[0]
        group = next((k for k, v in GROUPS.items() if country in v), "elsewhere")
        why = (
            "outside"
            if group == "elsewhere" or not 1 <= t <= 1500
            else "component"
            if a["component"] in components
            else "site"
            if r["site"] in sites
            else "selected"
        )
        log.append((a["sample"], group, r["site"], t, why))
        if why == "selected":
            folder = Path(os.environ["ROOT"]) / a["source"]
            people.append(
                (
                    group,
                    folder / "pileups" / (a["sample"] + ".npz"),
                    folder / "checkpoints" / (a["sample"] + ".npz"),
                )
            )
    for g in GROUPS:
        rows = [s for _, k, s, _, w in log if k == g and w == "selected"]
        assert len(rows) >= 5 and len(set(rows)) >= 2
    save("archive_sample", "sample group site midpoint status", log)
    return people


def reference(p, n):
    v = np.array(
        [np.load(file)[f"{key}_{n}"] for _, file, _ in p for key in ("rc", "ac")]
    )
    denom = v[::2].astype(float) + v[1::2]
    return np.where(denom > 0, v[1::2] / np.maximum(1, denom), np.nan)


def cross(early, late):
    return (early - early.mean(0)) @ (late - late.mean(0)).T


def means(x):
    n = np.isfinite(x).sum(0)
    return np.nansum(x, axis=0) / np.maximum(n, 1), n


def observed(a, b, p):
    u = a.reshape(7, SIZE, -1)
    m1, k1 = means(np.moveaxis(u, 1, 0))
    m2, k2 = map(np.stack, zip(*(means(b[[q[0] == g for q in p]]) for g in GROUPS)))
    ok = (k1.min(0) >= 4) & (k2.min(0) >= 3)
    return int(ok.sum()), cross(m1[:, ok], m2[:, ok])


def earlier(people):
    panel = Path(os.environ["PANEL"])
    path = panel / "markers.snp"
    assert sha(path) == next(
        r["sha256"] for r in read(OUT / "inputs.tsv") if r["input"] == "markers.snp"
    )
    alleles = []
    with path.open() as f:
        for line in f:
            s = line.split()
            alleles.append(s[4] + s[5])
    alleles = np.asarray(alleles)
    score = []
    for c in range(1, 19):
        with np.load(W / f"raw{c}.npz") as z:
            x = z["x"][: 7 * SIZE]
            p, ab = z["p"], alleles[z["cols"]]
        with h5py.File(HAP / f"chr{c}.hdf5") as h:
            q = h["variants/POS"][:]
            ref = h["variants/REF"][:].astype(str).ravel()
            alt = h["variants/ALT"][:, 0].astype(str)
        _, i, j = np.intersect1d(p, q, return_indices=True)
        same = ab[i] == np.char.add(alt[j], ref[j])
        flip = ab[i] == np.char.add(ref[j], alt[j])
        ok = same | flip
        x = x[:, i[ok]]
        a = np.where(x < 0, np.nan, np.where(flip[ok], 1 - x, x))
        b = reference(people, c)[:, j[ok]]
        n, z = observed(a, b, people)
        score.append(np.r_[n, z.ravel()])
    np.save(W / "archive_truth.npy", score)
    print("archived scoring sites", int(np.sum(np.array(score)[:, 0])))


def late_stats(people, c, idx, l, r):
    mu = []
    ld = []
    unphased = []
    for group in GROUPS:
        d = []
        s = []
        for g, _, f in people:
            if g != group:
                continue
            with np.load(f) as z:
                gp = z[f"gp_{c}"][idx].astype(float)
                gt = z[f"gt_{c}"][idx]
            gp /= gp.sum(1, keepdims=True)
            d.append(gp[:, 2] + gp[:, 1] / 2)
            s.append((gt[:, 0] - gt[:, 1]) * gp[:, 1])
        d, s = np.stack(d), np.stack(s)
        m = d.mean(0)
        raw = ((d[:, l] * d[:, r]).mean(0) - m[l] * m[r]) * len(d) / (len(d) - 1)
        mu.append(m)
        unphased.append(raw)
        ld.append(raw + (s[:, l] * s[:, r]).mean(0) / 4)
    return np.stack(mu), np.stack(ld), np.stack(unphased)


def chromosome(people, c):
    folder = W / str(c)
    with np.load(folder / "grid.npz") as z, np.load(folder / "truth.npz") as h:
        cm = z["cm"]
        idx = z["idx"]
        maf = np.minimum(z["freq"], 1 - z["freq"])
        tv = (
            h["tv"]
            & h["active"]
            & (cm >= cm.min() + 0.5)
            & (cm <= cm.max() - 0.5)
            & (maf >= 0.05)
        )
    for _, _, f in people:
        with np.load(f) as z:
            tv &= np.isfinite(z[f"gp_{c}"][idx]).all(1) & (z[f"gt_{c}"][idx] >= 0).all(
                1
            )
    j = np.flatnonzero(tv)
    l, r, _ = pairs(cm[j], maf[j], "short")
    sites = np.unique(np.r_[l, r])
    mu, ld, un = late_stats(people, c, idx[j], l, r)
    v = np.load(folder / "observed.npy")[: 7 * SIZE, j[sites]]
    n, raw = observed(
        np.where(v < 0, np.nan, v), reference(people, c)[:, idx[j[sites]]], people
    )
    vals = {"available": (n, raw)}
    for arm in ("include", "omit"):
        x, y, _, _ = calls(c, arm, j)
        unphased, phase = moments(
            x.reshape(18, SIZE, -1), y.reshape(18, SIZE, -1), l, r
        )
        m = x[: 7 * SIZE].reshape(7, SIZE, -1).mean(1)
        vals[arm + "_freq"] = len(sites), cross(m[:, sites], mu[:, sites])
        vals[arm + "_ld"] = len(l), cross(phase[:7], ld)
        vals[arm + "_un"] = len(l), cross(unphased[:7], un)
    return vals


def evaluate(people):
    a = np.load(W / "archive_truth.npy")
    result = [chromosome(people, c) for c in CHROMS]
    scores, output = [], []

    def mean(rows):
        n = int(sum(r[0] for r in rows))
        assert n >= 100
        return n, sum(r[1] for r in rows) / n

    def criterion(rows):
        return mean([(r[0], r[1:].reshape(7, 3)) for r in rows])

    values = {k: mean([r[k] for r in result]) for k in result[0]}
    values.update(all=criterion(a), odd=criterion(a[::2]), even=criterion(a[1::2]))
    y = values["all"][1]
    for arm in ("include", "omit"):
        f = values[arm + "_freq"][1]
        values[arm + "_fitted"] = 0, fit(y, f)
        values[arm + "_linked"] = 0, fit(y, f, values[arm + "_ld"][1])
        values[arm + "_unphased"] = 0, fit(y, f, values[arm + "_un"][1])
    for name, (count, x) in values.items():
        for i, area in enumerate(REGIONS[:7]):
            scores.append((name, count, area, *x[i]))
        if name in ("even", "all"):
            continue
        match = ranking(x, values["even"][1] if name == "odd" else y)
        output.append(
            [
                name,
                "even" if name == "odd" else "all",
                match.sum(),
                match.size,
                match[:, 0].sum(),
                len(match),
            ]
        )
    save("archive_scores", "measure support early " + " ".join(GROUPS), scores)
    save(
        "archive_ranking",
        "measure criterion agree comparisons europe_agree europe_comparisons",
        output,
    )
    print(output)


if __name__ == "__main__":
    p = sample()
    if sys.argv[1] == "earlier":
        earlier(p)
    else:
        evaluate(p)
