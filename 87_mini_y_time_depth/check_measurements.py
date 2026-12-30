"""Independently reconstruct estimates and deletion errors from a GEEKOM run."""
from collections import defaultdict
import csv
from pathlib import Path
import sys

import numpy as np


def read(folder, name):
    with (folder / "outputs" / f"{name}.tsv").open() as src:
        return list(csv.DictReader(src, delimiter="\t"))


def check(value, expected):
    if not np.isclose(value, float(expected), atol=2e-10, rtol=1e-9):
        raise ValueError((value, expected))


def audit(folder):
    roster = read(folder, "roster")
    n = len(roster)
    by_key = {(r["key"], r["method"], r["band"]): r for r in read(folder, "markers") if int(r["usable"])}
    expected = len(by_key)
    effects = defaultdict(dict)
    people = defaultdict(dict)
    seen = 0
    for chrom in range(1, 23):
        with np.load(folder / "measurements" / f"chr{chrom:02d}.npz", allow_pickle=False) as blocks:
            for file in blocks.files:
                key, method, band = file.rsplit("_", 2)
                row = by_key.pop((key, method, band))
                block = blocks[file]
                assert block.shape == (int(row["usable"]), 10)
                assert int(row["chrom"]) == chrom
                who = block[:, :4].astype(int)
                x = block[:, 4] - block[:, 5]
                check(x.mean(), row["effect"])
                check(block[:, 9].sum(), row["stable"])
                check(len(set(who[:, [0,2]].ravel())), row["units"])
                # Delete rows directly, including every repeated use of a person.
                contributors = np.unique(who)
                deleted = np.full(n, x.mean())
                for person in contributors:
                    kept = x[(who != person).all(axis=1)]
                    deleted[person] = kept.mean() if len(kept) else np.nan
                if row["min_omit"] != "NA":
                    check(deleted[contributors].min(), row["min_omit"])
                effects[method, band][key] = deleted
                people[method, band][key] = contributors
                seen += len(x)
    assert not by_key
    for r in read(folder, "summary"):
        m, b = r["method"], r["band"]
        vals = effects[m, b]
        methods = [m]
        if r["question"] == "gain":
            vals = {k: effects["pattern", b][k] - a for k, a in vals.items() if k in effects["pattern", b]}
            methods.append("pattern")
        ids = np.unique(np.concatenate([people[mm, b][k] for mm in methods for k in vals]))
        check(len(ids), r["people"])
        leaves = np.nanmean(np.stack(list(vals.values()))[:, ids], axis=0)
        check(leaves.std() * np.sqrt(len(leaves)-1), r["se_person"])
    print(f"Verified {expected} nonempty rows, {seen} usable four-person comparisons, all person omissions.")


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
