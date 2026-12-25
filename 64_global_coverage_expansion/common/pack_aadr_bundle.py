#!/usr/bin/env python3
"""Stream Study 64 candidate genotypes from public AADR v66.p1 2M.geno.zst into a
pack_panel.py / merge_panels.py-compatible bundle (panel.tsv, markers.snp, panel.npz).

Reuses 02_pacific/prepare.py::stream_aadr on the exact 1,243,531-SNP 2M_compatibility grid
so snp_sha256 matches the 32-panel genetic-networks bundle identically.
Also enforces zero heterozygous calls (pseudo-haploidizing any residual .DG profile only
if explicitly requested; default fails closed if het_profiles > 0).
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import shutil
import sys
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "02_pacific"))
import prepare  # noqa: E402


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path, required=True, help="candidates_pre_dup.tsv")
    ap.add_argument("--aadr-dir", type=Path, required=True, help="Directory with 2M.geno.zst and 2M_compatibility .{ind,snp}")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output bundle directory")
    ap.add_argument("--bundle-name", type=str, required=True)
    ap.add_argument("--owning-panel", type=str, required=True)
    ap.add_argument("--pseudohap-het-seed", type=int, default=None, help="Optional deterministic seed to pseudo-haploidize any diploid .DG het calls")
    args = ap.parse_args()

    t0 = monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    ind_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    snp_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    geno_path = args.aadr_dir / "2M.geno.zst"

    with ind_path.open("r", encoding="utf-8") as f:
        ind_ids = [line.strip().split()[0] for line in f if line.strip()]
    n_ind = len(ind_ids)
    ind_map = {gid: i for i, gid in enumerate(ind_ids)}

    with snp_path.open("r", encoding="utf-8") as f:
        n_snps = sum(1 for _ in f)

    with args.candidates.open("r", encoding="utf-8", newline="") as f:
        cands = list(csv.DictReader(f, delimiter="\t"))

    selected = []
    for r in cands:
        gid = r["genetic_id"]
        if gid not in ind_map:
            raise RuntimeError(f"Candidate {gid} missing from {ind_path}")
        if int(r["aadr_row_idx"]) != ind_map[gid]:
            raise RuntimeError(f"Index mismatch for {gid}: roster={r['aadr_row_idx']} ind={ind_map[gid]}")
        selected.append(dict(genetic_id=gid, source_row=ind_map[gid]))

    print(f"[{monotonic() - t0:.1f}s] Streaming {len(selected)} profiles across {n_snps} SNPs from {geno_path.name}...", flush=True)
    data = prepare.stream_aadr(geno_path, n_ind, n_snps, selected)

    gids = [r["genetic_id"] for r in cands]
    packed = np.stack([data[g] for g in gids]).astype(np.uint8, copy=False)
    snp_hash = file_sha256(snp_path)

    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    lut = ((np.arange(256)[:, None] >> shifts) & 3).astype(np.uint8)
    het_profiles = []
    called_counts = []
    rng = np.random.default_rng(args.pseudohap_het_seed) if args.pseudohap_het_seed is not None else None
    pad = (-n_snps) % 4

    for i, gid in enumerate(gids):
        dec = lut[packed[i]].ravel()[:n_snps]
        het_mask = (dec == 1)
        n_het = int(np.count_nonzero(het_mask))
        if n_het > 0:
            if rng is None:
                het_profiles.append((gid, n_het))
            else:
                print(f"  Pseudo-haploidizing {n_het} het sites in {gid} (seed={args.pseudohap_het_seed})", flush=True)
                dec = dec.copy()
                dec[het_mask] = rng.integers(0, 2, size=n_het, dtype=np.uint8) * 2
                if pad:
                    dec = np.concatenate([dec, np.full(pad, 3, dtype=np.uint8)])
                a4 = dec.reshape(-1, 4)
                packed[i] = (a4[:, 0] << 6) | (a4[:, 1] << 4) | (a4[:, 2] << 2) | a4[:, 3]
                dec = dec[:n_snps]
        called_counts.append(int(np.count_nonzero(dec != 3)))

    if het_profiles:
        raise RuntimeError(f"Found {len(het_profiles)} heterozygous profiles (pass --pseudohap-het-seed or drop .DG): {het_profiles[:10]}")

    out_snp = args.out_dir / "markers.snp"
    if not out_snp.exists() or file_sha256(out_snp) != snp_hash:
        shutil.copyfile(snp_path, out_snp)

    np.savez(
        args.out_dir / "panel.npz",
        genetic_id=np.array(gids, dtype=str),
        packed_mat=packed,
        snp_sha256=np.array(snp_hash, dtype=str),
    )

    panel_fields = [
        "genetic_id", "master_id", "role", "owning_panel", "country", "site",
        "tv_only_guard", "source_bundle", "source_dataset", "poseidon_version",
        "package_version", "sex", "group", "alternative_ids", "skeletal_code",
        "location", "lat", "lon", "date_type", "early", "late", "mean_ce",
        "c14_uncal_bp", "c14_err", "c14_labnr", "date_note", "assay", "udg",
        "library_built", "library_type", "ploidy", "source_material",
        "snps_1240k", "y", "y_source_col", "mt", "contam_summary", "qc_flags",
        "accessions", "publication",
    ]
    with (args.out_dir / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, panel_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in cands:
            w.writerow(dict(
                genetic_id=r["genetic_id"],
                master_id=r["master_id"],
                role="PRIMARY",
                owning_panel=args.owning_panel,
                country=r["country"],
                site=r["site"],
                tv_only_guard=r["tv_only_guard"],
                source_bundle=args.bundle_name,
                source_dataset="AADR_v66.p1",
                poseidon_version="",
                package_version="",
                sex=r["sex"],
                group=r["aadr_group"],
                alternative_ids="",
                skeletal_code=r["skeletal_code"],
                location=r["locality"],
                lat=r["lat"],
                lon=r["lon"],
                date_type="direct" if r["direct"] == "1" else "contextual",
                early=r["early"],
                late=r["late"],
                mean_ce=r["mean_ce"],
                c14_uncal_bp="",
                c14_err="",
                c14_labnr="",
                date_note="",
                assay=r["assay"],
                udg=r["udg"],
                library_built="",
                library_type="",
                ploidy="",
                source_material="",
                snps_1240k=r["snps_1240k"],
                y=r["y"],
                y_source_col="",
                mt=r["mt"],
                contam_summary="",
                qc_flags=r["qc_flags"],
                accessions=r["accession"],
                publication=r["publication"],
            ))

    print(
        f"[{monotonic() - t0:.1f}s] Packed {len(gids)} profiles x {n_snps} SNPs "
        f"(snp_sha256={snp_hash[:12]}..., het_profiles=0, "
        f"called min/med/max={min(called_counts)}/{int(np.median(called_counts))}/{max(called_counts)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
