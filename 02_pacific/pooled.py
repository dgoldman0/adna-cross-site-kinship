"""Join the two public panels on the same map and run one pooled Stage 2 screen."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from export import export
from prepare import OUT, PILOT, SNP, WORK, digest, read, write
from screen import execute

FLOOR = 50


def combine():
    """Keep source indices for matching. Place the same-person control last."""
    rows = read("roster.tsv")
    data = {}
    for period in ("early", "late"):
        panel = [r for r in rows if r["period"] == period]
        with np.load(WORK / f"{period}.npz") as f:
            ids = list(f["genetic_id"])
            assert ids == [r["genetic_id"] for r in panel]
            assert [int(r["idx"]) for r in panel] == list(range(len(ids)))
            data.update(zip(ids, f["packed_mat"], strict=True))
    rows.sort(key=lambda r: r["role"])
    assert len(rows) == len(data) == 303
    assert len({r["master_id"] for r in rows if r["role"] == "PRIMARY"}) == 302
    assert rows[-1]["master_id"] == "SIG050_053" and rows[-1]["role"] == "SELF_CTRL"
    for i, r in enumerate(rows):
        r["source_index"] = r["idx"]
        r["idx"] = i
    ids = [r["genetic_id"] for r in rows]
    np.savez(WORK / "pooled.npz", genetic_id=ids, packed_mat=np.stack([data[k] for k in ids]))
    return rows


def previous_checks(rows):
    by_id = {r["genetic_id"]: r["idx"] for r in rows}
    by_period = {(r["period"], r["source_index"]): r["idx"] for r in rows}
    pairs = {(by_id[c["id1"]], by_id[c["id2"]]) for c in read("candidates.tsv")}
    assert len(pairs) == 6
    for m in read("model.tsv"):
        if m["run"] in ("early", "late") and "GATE3" in m["tags"]:
            pairs.add(tuple(by_period[m["run"], m[key]] for key in ("i", "j")))
    return sorted(pairs)


def main(snp, pilot, export_only):
    dest = OUT / "pooled"
    dest.mkdir(exist_ok=True)
    if not export_only:
        if digest(snp) != next(r["sha256"] for r in read("inputs.tsv") if r["input_id"] == SNP):
            raise ValueError("SNP map does not match the independent runs")
        rows = combine()
        write("pooled/roster.tsv", rows)
        published = [(p["master1"], p["master2"]) for p in read("published_controls.tsv")]
        execute("pooled", pilot, snp, rows, published, FLOOR, WORK / "pooled.npz", previous_checks(rows))
    rows = read("pooled/roster.tsv")
    results = defaultdict(list)
    export("pooled", rows, results, FLOOR)
    for name in ("candidates", "chromosomes", "tier1_tracts"):
        if not results[name]:
            write(f"pooled/{name}.tsv", [], fields=read(f"{name}.tsv")[0].keys())
    for name, records in results.items():
        if records:
            write(f"pooled/{name}.tsv", records)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, help="public input directory")
    cli.add_argument("--pilot", type=Path, default=PILOT)
    cli.add_argument("--export-only", action="store_true")
    args = cli.parse_args()
    main(args.folder / SNP, args.pilot, args.export_only)
