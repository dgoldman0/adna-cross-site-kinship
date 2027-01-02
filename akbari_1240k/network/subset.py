"""Select the reviewed capture assays on the original grid for tools.merge_panels."""

import argparse
import csv
import shutil
from pathlib import Path

import numpy as np
from adaptive_kinship.bundle import digest, read, read_bundle

ROOT = Path(__file__).resolve().parents[1] / "outputs"


def subset(source, out):
    for file, expected in {
        "bundle.tsv": "0cb9deba1429e78b314551d0f1148dd679ab935f09ed7fda9dcfb8ace7be0c8e",
        "identity_review.tsv": "f2b2def338fb90d2f91f5206b88b8572aff80624192a8f1faf73875b6c1ce4f8",
        "capture.tsv": "b5cc422d1463fa883f0605aae841f02657ec8b55d1465d08ee5b9b7f0c6e0106",
    }.items():
        if digest(ROOT / file) != expected:
            raise ValueError(f"Changed intake {file}")
    original = read_bundle(source)
    if original.digests != {r["name"]: r["sha256"] for r in read(ROOT / "bundle.tsv")}:
        raise ValueError("Changed observed genotype input")
    excluded = {r["capture"] for r in read(ROOT / "identity_review.tsv")}
    keep = []
    rows = []
    for i, (r, c) in enumerate(
        zip(original.rows, read(ROOT / "capture.tsv"), strict=True)
    ):
        if any(
            r[field] != "akbari4:" + c[field] for field in ("genetic_id", "master_id")
        ):
            raise ValueError("Assay or master mismatch")
        if r["genetic_id"] not in excluded:
            keep.append(i)
            rows.append(dict(r, owning_panel="akbari", source_panels="akbari"))
    if (len(keep), len(excluded)) != (9371, 55):
        raise ValueError("Capture count or exclusion changed")
    out.mkdir()
    with (out / "panel.tsv").open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    shutil.copyfile(source / "markers.snp", out / "markers.snp")
    np.savez(
        out / "panel.npz",
        genetic_id=np.array([r["genetic_id"] for r in rows]),
        packed_mat=original.packed[keep],
        snp_sha256=original.digests["markers.snp"],
    )


def verify(source, base, merged):
    full = read_bundle(source)
    old = read_bundle(base)
    result = read_bundle(merged)
    excluded = {r["capture"] for r in read(ROOT / "identity_review.tsv")}
    offset = 0
    for panel in (old, full):
        if panel.digests["markers.snp"] != result.digests["markers.snp"]:
            raise ValueError("Changed marker grid")
        for i, row in enumerate(panel.rows):
            if row["genetic_id"] in excluded:
                continue
            if not row.items() <= result.rows[offset].items() or not np.array_equal(
                panel.packed[i], result.packed[offset]
            ):
                raise ValueError(
                    "Changed genotype or metadata row " + row["genetic_id"]
                )
            offset += 1
    if offset != 23849 or offset != len(result.rows):
        raise ValueError("Wrong number of merged rows")
    print("Verified every packed byte and source field in", offset, "rows")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--verify-against",
        type=Path,
        help="Check a completed merge against the original reference panel",
    )
    a = p.parse_args()
    if a.verify_against:
        verify(a.source, a.verify_against, a.output)
    else:
        subset(a.source, a.output)
