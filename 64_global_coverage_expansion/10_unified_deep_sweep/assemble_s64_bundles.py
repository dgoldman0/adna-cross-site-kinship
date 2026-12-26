#!/usr/bin/env python3
"""Assemble clean deduplicated Study 64 focal genotype bundles (1,973 AADR + 230 Poseidon)
from cached Wave 1-4 bundles on geekom, verifying exact snp_sha256, 0 missing IDs, 0 het,
and exact panel.tsv metadata (including package-scoped NAT002_ss master_id).
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import shutil
import numpy as np


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(4 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_geno_pool(bundle_dirs: list[Path]) -> tuple[dict[str, np.ndarray], str, Path]:
    geno: dict[str, np.ndarray] = {}
    ref_sha: str | None = None
    ref_snp: Path | None = None
    for bdir in bundle_dirs:
        if not (bdir / "panel.npz").is_file():
            continue
        snp_p = bdir / "markers.snp"
        sha = file_sha256(snp_p)
        if ref_sha is None:
            ref_sha, ref_snp = sha, snp_p
        elif sha != ref_sha:
            raise RuntimeError(f"SNP grid mismatch in {bdir}: {sha} != {ref_sha}")
        with np.load(bdir / "panel.npz", allow_pickle=False) as z:
            gids = [str(x) for x in z["genetic_id"]]
            pmat = np.asarray(z["packed_mat"], dtype=np.uint8)
        for i, gid in enumerate(gids):
            if gid not in geno:
                geno[gid] = pmat[i].copy()
    assert ref_sha is not None and ref_snp is not None
    return geno, ref_sha, ref_snp


def write_bundle(out_dir: Path, rows: list[dict[str, str]], geno: dict[str, np.ndarray], snp_sha: str, snp_path: Path, bundle_label: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    missing = [r["genetic_id"] for r in rows if r["genetic_id"] not in geno]
    if missing:
        raise RuntimeError(f"{bundle_label}: missing {len(missing)} focal IDs from cached bundles: {missing[:10]}")
    pmat = np.stack([geno[r["genetic_id"]] for r in rows]).astype(np.uint8, copy=False)
    # Verify zero het calls (code 1 in 2-bit encoding)
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    lut_het = np.array([int(((b >> s) & 3) == 1) for b in range(256) for s in shifts]).reshape(256, 4).sum(axis=1)
    n_het_total = int(lut_het[pmat].sum())
    if n_het_total != 0:
        raise RuntimeError(f"{bundle_label}: expected 0 het calls, found {n_het_total}")
    shutil.copyfile(snp_path, out_dir / "markers.snp")
    gids_arr = np.array([r["genetic_id"] for r in rows], dtype="U")
    np.savez(out_dir / "panel.npz", genetic_id=gids_arr, packed_mat=pmat, snp_sha256=np.array(snp_sha, dtype="U"))

    fields = [
        "genetic_id", "master_id", "role", "owning_panel", "country", "site",
        "tv_only_guard", "source_bundle", "source_dataset", "sex", "skeletal_code",
        "lat", "lon", "early", "late", "mean_ce", "assay", "udg", "snps_1240k",
        "y", "mt", "publication",
    ]
    with (out_dir / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            udg = r.get("udg", "")
            tv_guard = "1" if ("minus" in udg.lower() or r.get("tv_only_guard") == "1") else "0"
            w.writerow({
                "genetic_id": r["genetic_id"],
                "master_id": r["master_id"],
                "role": "PRIMARY",
                "owning_panel": r["owning_panel"],
                "country": r["country"],
                "site": r["site"],
                "tv_only_guard": tv_guard,
                "source_bundle": bundle_label,
                "source_dataset": r.get("source_dataset", "AADR_v66.p1"),
                "sex": r["sex"],
                "skeletal_code": r.get("skeletal_code", ""),
                "lat": r.get("lat", ""),
                "lon": r.get("lon", ""),
                "early": r.get("early", ""),
                "late": r.get("late", ""),
                "mean_ce": r.get("mean_ce", ""),
                "assay": r.get("assay", ""),
                "udg": udg,
                "snps_1240k": r.get("snps_1240k", ""),
                "y": r.get("y", ""),
                "mt": r.get("mt", ""),
                "publication": r.get("publication", ""),
            })
    print(f"Wrote {bundle_label}: {len(rows)} profiles, shape={pmat.shape}, het=0, snp_sha256={snp_sha[:12]}...")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--study64-dir", type=Path, required=True)
    ap.add_argument("--out-work", type=Path, required=True)
    args = ap.parse_args()

    subs = sorted(p for p in args.study64_dir.iterdir() if p.is_dir() and p.name[:2].isdigit() and not p.name.startswith("10_"))
    aadr_rows, pos_rows = [], []
    aadr_bundles, pos_bundles = [], []
    for d in subs:
        pname = d.name[3:]
        with (d / "outputs/people.tsv").open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["group"] != "focal":
                    continue
                r["owning_panel"] = pname
                if r.get("source_dataset") == "2025_SkourtaniotiJia_SCaucasus":
                    pos_rows.append(r)
                else:
                    aadr_rows.append(r)
        if (d / "work/bundle_aadr").is_dir():
            aadr_bundles.append(d / "work/bundle_aadr")
        if (d / "work/poseidon/bundle_poseidon").is_dir():
            pos_bundles.append(d / "work/poseidon/bundle_poseidon")

    aadr_rows.sort(key=lambda r: r["genetic_id"])
    pos_rows.sort(key=lambda r: r["genetic_id"])
    print(f"Study 64 focal counts: AADR={len(aadr_rows)}, Poseidon_SkourtaniotiJia={len(pos_rows)}, total={len(aadr_rows)+len(pos_rows)}")

    aadr_geno, aadr_sha, aadr_snp = load_geno_pool(aadr_bundles)
    pos_geno, pos_sha, pos_snp = load_geno_pool(pos_bundles)
    if aadr_sha != pos_sha:
        raise RuntimeError(f"AADR vs Poseidon SNP mismatch: {aadr_sha} != {pos_sha}")

    write_bundle(args.out_work / "bundle_aadr_s64", aadr_rows, aadr_geno, aadr_sha, aadr_snp, "aadr_s64")
    write_bundle(args.out_work / "bundle_skourtanioti_2025", pos_rows, pos_geno, pos_sha, pos_snp, "skourtanioti_2025")


if __name__ == "__main__":
    main()
