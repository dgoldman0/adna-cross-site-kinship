"""Check row order and recalculate the mismatch normalization for Guam and Saipan.

Run on the compute host with the saved public panels. This check uses double
precision matrix sums over the full map, independently of the pilot's C model
and per-chromosome, single-precision sums.
"""
import argparse
from pathlib import Path
import numpy as np

from prepare import SNP, WORK, read, write


def map_masks(path):
    keep, tv = [], []
    with path.open() as f:
        for line in f:
            _, chrom, _, pos, a, b = line.split()
            c, p = int(chrom), int(pos)
            keep.append(1 <= c <= 22 and not (c == 6 and 25_000_000 <= p <= 35_000_000)
                        and not (c == 8 and 7_000_000 <= p <= 13_000_000))
            tv.append(a + b not in ("CT", "TC", "AG", "GA"))
    return np.array(keep), np.array(tv)


def check_rows():
    records = read("pooled/roster.tsv")
    with np.load(WORK / "pooled.npz") as archive:
        assert list(archive["genetic_id"]) == [r["genetic_id"] for r in records]
        joined = archive["packed_mat"]
    for label in ("early", "late"):
        with np.load(WORK / f"{label}.npz") as f:
            packed, ids = f["packed_mat"], f["genetic_id"]
            for r in records:
                if r["period"] == label:
                    i, j = int(r["idx"]), int(r["source_index"])
                    assert r["genetic_id"] == ids[j] and np.array_equal(joined[i], packed[j])
    print("All 303 packed rows match by genetic ID and source position")


def recalculate(g, freq, floor, saved, groups, run, mode):
    mask = (g != 3).astype(float)
    allele = np.where(g == 3, 0., g / 2.)
    overlap = mask @ mask.T
    totals = allele @ mask.T
    mismatch = totals + totals.T - 2 * (allele @ allele.T)
    expected = (mask * (2 * freq * (1 - freq))) @ mask.T
    ratio = np.divide(mismatch, expected, out=np.full_like(expected, np.nan), where=expected > 0)
    use = np.where(overlap >= floor, ratio, np.nan)
    np.fill_diagonal(use, np.nan)
    individual = np.nanmedian(use, axis=1)
    scale = np.outer(individual, individual) / np.nanmedian(individual)
    adjusted = ratio / scale
    marker_key, ratio_key = ("overlap", "Rdc_all") if mode == "all" else ("tv", "Rdc_tv")
    i = np.array([int(p["i"]) for p in saved])
    j = np.array([int(p["j"]) for p in saved])
    assert np.array_equal(overlap[i, j], [int(p[marker_key]) for p in saved])
    error = abs(adjusted[i, j] - [float(p[ratio_key]) for p in saved])
    assert error.max() < 0.00002, error.max()
    for name, (left, right) in groups.items():
        ix = np.ix_(left, right)
        checks = dict(run=run, group=name, markers=mode, comparisons=len(left)*len(right),
                      median_shared=int(np.median(overlap[ix])),
                      median_observed=np.median(mismatch[ix] / overlap[ix]),
                      median_expected=np.median(expected[ix] / overlap[ix]),
                      median_ratio=np.median(ratio[ix]), median_divisor=np.median(scale[ix]),
                      median_adjusted=np.median(adjusted[ix]), max_error_all_scored=error.max())
        yield {k: round(float(v), 8) if isinstance(v, np.floating) else v for k, v in checks.items()}


def run(label, keep, tv):
    folder = "pooled/" if label == "pooled" else ""
    rows = [r for r in read(folder + "roster.tsv") if r["role"] == "PRIMARY"
            and (label == "pooled" or r["period"] == label)]
    scores = [p for p in read(folder + "pairs.tsv") if p["tier"] and p["run"] == label]
    with np.load(WORK / f"{label}.npz") as archive:
        assert list(archive["genetic_id"][:len(rows)]) == [r["genetic_id"] for r in rows]
        data = archive["packed_mat"][:len(rows)]
    codes = np.arange(256)[:, None] // np.array([64, 16, 4, 1]) % 4
    raw = codes.astype("uint8")[data].reshape(len(rows), -1)[:, :len(keep)]
    count = (raw < 3).sum(axis=0)
    freq = np.where(raw < 3, raw, 0).sum(axis=0) / (2*np.maximum(count, 1))
    keep = keep & (count >= 50) & (2 * freq * (1 - freq) >= 0.02)
    saipan = [n for n, r in enumerate(rows) if "Saipan" in r["locality"]]
    groups = {}
    for period in (("late", "early") if label == "pooled" else ("late",)):
        guam = [n for n, r in enumerate(rows) if r["country"] == "Guam" and r["period"] == period]
        groups[period + "_Guam_late_Saipan"] = guam, saipan
    for mode, mask, floor in (("all", keep, 3000), ("tv", keep & tv, 600)):
        yield from recalculate(raw[:, mask], freq[mask], floor, scores, groups, label, mode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    check_rows()
    masks = map_masks(args.folder / SNP)
    records = [row for label in ("late", "pooled") for row in run(label, *masks)]
    write("pooled/mismatch_check.tsv", records)
