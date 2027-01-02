"""Intersect repeated leads and show the historical scores after excluding all three arrays."""

from collections import defaultdict
from itertools import combinations

import numpy as np

from extend import reference
from records_io import RESULT, W, read, save, versions


def keyed(name):
    return {
        (r["window"], r["intermediate"], r["target"]): r for r in read(RESULT / (name + ".tsv"))
    }


def main():
    versions()
    original = keyed("repeated")
    uniform = keyed("union_repeat_controls")
    starts = {r["seed"]: {r["a"], r["b"]} for r in read(W / "starts.tsv")}
    roster = read(RESULT / "roster.tsv")
    ids = {r["id"]: i for i, r in enumerate(roster)}
    raw = np.load(W / "raw.npy", mmap_mode="r")
    f = np.load(W / "freq.npz")
    regions = {r["id"]: list(f["regions"]).index(r["region"]) for r in roster}
    q = f["q"]
    outside = f["valid"] & ~f["three"]
    axis = np.load(W / "axis.npz")
    tv, cm = axis["tv"], axis["cm"]
    pairs = defaultdict(list)
    for w, i, j in sorted(original.keys() | uniform.keys()):
        pairs[w].append((i, j))
    rows = []
    for win in read(RESULT / "windows.tsv"):
        w = win["window"]
        if w not in pairs:
            continue
        lo, mid, hi = map(int, (win[k] for k in ("left", "mid", "right")))
        pos = np.flatnonzero(outside[lo:hi]) + lo
        for i, j in pairs[w]:

            def test(region):
                p = q[region, pos]
                loc = pos[(p >= 0.05) & (p <= 0.95)]
                return reference(
                    raw[loc, ids[i]],
                    raw[loc, ids[j]],
                    q[region, loc],
                    tv[loc],
                    cm[loc],
                    int((loc < mid).sum()),
                )

            key = w, i, j
            a = original.get(key, {})
            b = uniform.get(key, {})
            values = test(0)
            step = int(values[0])
            regional = step == 4 and all(test(k)[0] == 4 for k in {regions[i], regions[j]})
            assert regional == (key in uniform), key
            old_disjoint = int(a.get("disjoint", 0))
            new_disjoint = int(b.get("disjoint", 0))
            # Every originally passing start in a surviving group qualifies on
            # the common mask, where the historical test is identical for all starts.
            support = [starts[s] for s in a["seeds"].split(",")] if a and b else []

            def excluding(letters):
                keep = [pair for pair in support if all(x[0] not in letters for x in pair)]
                return int(any(x.isdisjoint(y) for x, y in combinations(keep, 2)))

            stage = ["sparse", "scores", "halves", "tract", "passed" if regional else "regional"][
                step
            ]
            rows.append(
                dict(
                    window=w,
                    chrom=win["chrom"],
                    start_bp=win["start_bp"],
                    end_bp=win["end_bp"],
                    intermediate=i,
                    target=j,
                    original_starts=a.get("starts", 0),
                    original_disjoint=old_disjoint,
                    uniform_starts=b.get("offered", 0),
                    uniform_disjoint=new_disjoint,
                    stable_disjoint=int(old_disjoint and new_disjoint),
                    without_behar=excluding("AP"),
                    without_bray=excluding("B"),
                    without_gladstein_hammer=excluding("G"),
                    outcome=stage,
                    n=int(values[1]),
                    tv=int(values[2]),
                    z=round(values[3], 7),
                    z_tv=round(values[4], 7),
                    left=round(values[5], 7) if step >= 2 else "NA",
                    right=round(values[6], 7) if step >= 2 else "NA",
                    gain=round(values[7], 7) if step >= 3 else "NA",
                    tv_gain=round(values[8], 7) if step >= 3 else "NA",
                )
            )
    assert len(rows) == len(original.keys() | uniform.keys())
    rows.sort(
        key=lambda r: (
            -r["stable_disjoint"],
            -min(int(r["original_starts"]), int(r["uniform_starts"])),
            r["window"],
            r["intermediate"],
            r["target"],
        )
    )
    save(RESULT / "stability.tsv", rows)
    print("Disjoint modern pairs on both marker sets", sum(r["stable_disjoint"] for r in rows))


if __name__ == "__main__":
    main()
