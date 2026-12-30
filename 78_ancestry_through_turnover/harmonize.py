"""Audit the projections from the frozen profiles onto public phased copies."""

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
from pattern_atlas.adapters import phase3


def main():
    panel, prep, atlas, public, prior, out = map(Path, sys.argv[1:])
    pops, names = phase3.donors(public, atlas / "studies/calibration/inputs.tsv")
    z = np.load(prior / "modern.npz")
    assert names == list(z["names"])
    d = json.loads((prep / "terms.json").read_text())
    parent = d["patterns"]["hpat_e7a7b55f1bc9"]
    routes = {v for t in d["triples"] for k in t for v in d["patterns"][k]}
    target = {i for k in set(parent) | routes for b in d["terms"][k]["blocks"] for i in b["cols"]}
    grid = defaultdict(dict)
    for col, line in enumerate((panel / "markers.snp").open()):
        if col in target:
            rs, chrom, cm, bp, a, b = line.split()
            grid[int(chrom)][int(bp)] = (col, a, b, rs)
    labels = []
    lookup = {i: j for j, i in enumerate(z["cols"])}
    gt = z["gt"]
    for chrom, items in sorted(grid.items()):
        with h5py.File(public / f"ref/chr{chrom}.hdf5") as f:
            pos = f["variants/POS"][:]
            idx = {k: i for i, k in enumerate(f["samples"].asstr()[:])}
            ix = [idx[n] for n in names]
            x = f["calldata/GT"][:]
            for bp, (col, a, b, rs) in items.items():
                j = np.flatnonzero(pos == bp)
                if not len(j):
                    why = "absent"
                elif a + b in ["AT", "TA", "GC", "CG"]:
                    why = "ambiguous"
                else:
                    assert len(j) == 1 and col in lookup
                    t = int(j[0])
                    ref = f["variants/REF"].asstr()[t]
                    alt = f["variants/ALT"].asstr()[t, 0]
                    assert {a, b} == {ref, alt}
                    code = x[t, ix]
                    if a == ref:
                        code = 1 - code
                    assert np.array_equal(gt[lookup[col]], code)
                    why = "aligned"
                assert (why == "aligned") == (col in lookup)
                labels.append([col, rs, chrom, bp, a, b, why])
    assert len(labels) == len(target) == 1403
    with (out / "harmonization.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("column marker chromosome position first second status".split())
        w.writerows(sorted(labels))


if __name__ == "__main__":
    main()
