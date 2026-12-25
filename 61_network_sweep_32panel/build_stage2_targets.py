#!/usr/bin/env python3
"""Assemble prioritized, deduplicated Stage-2 target queue for Study 61 and shard into 4 TSVs."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

TARGETS: list[tuple[str, str, str]] = [
    # Tier A1: Cross-panel seams (Steppe/Kazakh/Berel/Avar/Levant/older panels)
    ("tierA1_xpanel_seam", "AKB001.AG", "AKB003"),
    ("tierA1_xpanel_seam", "BRE012.AG", "BRE013.AG"),
    ("tierA1_xpanel_seam", "A1816.AG", "KUP026.AG"),
    ("tierA1_xpanel_seam", "A1819.AG", "KUP026.AG"),
    ("tierA1_xpanel_seam", "FU-215.SG", "KUP026.AG"),
    ("tierA1_xpanel_seam", "A1816.AG", "LEO139.AG"),
    ("tierA1_xpanel_seam", "I11095.AG", "syr013.SG"),
    ("tierA1_xpanel_seam", "MIT001.AG", "ULN007.AG"),
    ("tierA1_xpanel_seam", "I19117.AG", "I32779.TW"),
    ("tierA1_xpanel_seam", "I19120.AG", "I32779.TW"),
    ("tierA1_xpanel_seam", "BIR002", "DA20.SG"),
    ("tierA1_xpanel_seam", "AKB002", "I6351.AG"),
    ("tierA1_xpanel_seam", "C1709.AG", "I6365.AG"),
    ("tierA1_xpanel_seam", "KBO001.AG", "SHU001.AG"),
    ("tierA1_xpanel_seam", "BB2007.SG", "GD2-4.AG"),
    ("tierA1_xpanel_seam", "A1816.AG", "GD1-1.AG"),
    ("tierA1_xpanel_seam", "I12971.AG", "ULN007.AG"),
    ("tierA1_xpanel_seam", "I12969.AG", "ULN010.AG"),
    # Tier A2: Cross-panel seams involving Studies 58/59/60 (primary + top relaxed)
    ("tierA2_xpanel_58_60", "I5124.AG", "I6412.AG"),
    ("tierA2_xpanel_58_60", "I5124.AG", "KUG007.AG"),
    ("tierA2_xpanel_58_60", "AY2003.AG", "I5124.AG"),
    ("tierA2_xpanel_58_60", "I5104.SG", "VERT030.SG"),
    ("tierA2_xpanel_58_60", "VERT033.SG", "poz177.SG"),
    ("tierA2_xpanel_58_60", "ILK002.AG", "RISE1171.SG"),
    ("tierA2_xpanel_58_60", "MK5014.AG", "TGH016.AG"),
    ("tierA2_xpanel_58_60", "DA191.SG", "RISE479.SG"),
    ("tierA2_xpanel_58_60", "KO1.AG", "NEO502.SG"),
    ("tierA2_xpanel_58_60", "I4112.AG.TW", "KO1.AG"),
    ("tierA2_xpanel_58_60", "I4971.AG", "I5888.AG.TW"),
    ("tierA2_xpanel_58_60", "C4282.AG.SG", "I6561.AG"),
    ("tierA2_xpanel_58_60", "C1662.AG.SG", "I0423.AG"),
    # Tier A3: Norwich (jewish) x NW Europe/Viking/Med + Dual-exact cross-panel checks
    ("tierA3_xpanel_norwich_dual", "SB676.SG", "ST1633.SG"),
    ("tierA3_xpanel_norwich_dual", "SB676.SG", "ST2814.SG"),
    ("tierA3_xpanel_norwich_dual", "SB676.SG", "VK95.SG"),
    ("tierA3_xpanel_norwich_dual", "SB676.SG", "VK102.SG"),
    ("tierA3_xpanel_norwich_dual", "PL064", "SB676.SG"),
    ("tierA3_xpanel_norwich_dual", "SB605.SG", "ST2299.SG"),
    ("tierA3_xpanel_norwich_dual", "LP115_7.TW", "SB676.SG"),
    ("tierA3_xpanel_norwich_dual", "VK148.SG", "VK491.SG"),
    ("tierA3_xpanel_norwich_dual", "Aes12.AG", "MX212.AG"),
    # Tier B: Cross-site unaudited in Studies 58/59/60
    ("tierB_xsite_58_60", "I0803.AG", "I0806.AG"),
    ("tierB_xsite_58_60", "MK5001.AG", "VIN001.AG"),
    ("tierB_xsite_58_60", "MK5001.AG", "VS5001.AG"),
    ("tierB_xsite_58_60", "I0444.AG", "I7479.AG"),
    ("tierB_xsite_58_60", "I6705.AG.TW", "RISE546.TW"),
    ("tierB_xsite_58_60", "AY2003.AG", "I32867.TW"),
    ("tierB_xsite_58_60", "GIN006.AG", "GTK001.AG"),
    ("tierB_xsite_58_60", "I20078.AG", "SA6004.AG"),
    ("tierB_xsite_58_60", "I0244.AG", "ZIM002.AG"),
    ("tierB_xsite_58_60", "I0354.AG", "ZIM002.AG"),
    ("tierB_xsite_58_60", "I6904.AG.TW", "I8457.AG"),
    ("tierB_xsite_58_60", "I11841.AG", "I6904.AG.TW"),
    ("tierB_xsite_58_60", "I0433.AG", "I22204.AG.TW"),
    ("tierB_xsite_58_60", "I22205.AG.TW", "I8287.TW"),
    ("tierB_xsite_58_60", "I6066.SG", "I6405.TW"),
    ("tierB_xsite_58_60", "I23650.AG", "I6109.AG"),
    ("tierB_xsite_58_60", "I20115.AG", "I6110.AG"),
    ("tierB_xsite_58_60", "OST003.AG", "TGM009.AG"),
    ("tierB_xsite_58_60", "OST002.AG", "TGM009.AG"),
    ("tierB_xsite_58_60", "BLR001.AG", "KH150627.SG"),
    ("tierB_xsite_58_60", "BLR001.AG", "KH150422.SG"),
    ("tierB_xsite_58_60", "NEO166.SG", "NEO184.AG.TW"),
    ("tierB_xsite_58_60", "NEO166.SG", "NEO182.AG.TW"),
    ("tierB_xsite_58_60", "I8437.AG", "NEO167.SG"),
    ("tierB_xsite_58_60", "I6916.SG", "NEO88.SG"),
    ("tierB_xsite_58_60", "KUG007.AG", "SNG001.AG"),
    ("tierB_xsite_58_60", "KT6001.AG", "SNG001.AG"),
    ("tierB_xsite_58_60", "I0124.AG", "I6916.SG"),
    # Tier C: Cross-site unaudited in older 29 panels
    ("tierC_xsite_older29", "CGG_2_023678.SG", "CGG_2_023691.SG"),
    ("tierC_xsite_older29", "CGG_2_023691.SG", "CGG_2_023698.SG"),
    ("tierC_xsite_older29", "CGG_2_023691.SG", "CGG_2_023700.SG"),
    ("tierC_xsite_older29", "LWB003.AG", "MBG017.AG"),
    ("tierC_xsite_older29", "CGG_2_107461.SG", "CGG_2_107533.SG"),
    ("tierC_xsite_older29", "CGG_2_106795.SG", "CGG_2_106796_rmContam.SG"),
    ("tierC_xsite_older29", "CGG_2_022099.SG", "CGG_2_022103.SG"),
    ("tierC_xsite_older29", "PCA0012.SG", "PCA0028.SG"),
    ("tierC_xsite_older29", "PCA0011.SG", "PCA0028.SG"),
    ("tierC_xsite_older29", "I3576.AG", "I3583_enhanced.AG"),
    ("tierC_xsite_older29", "I12433.AG", "I18193.AG"),
    ("tierC_xsite_older29", "C1701.AG", "C3349.AG"),
    ("tierC_xsite_older29", "C1235.AG", "C1633.AG"),
    ("tierC_xsite_older29", "C2049.AG", "C3344.AG"),
    ("tierC_xsite_older29", "BDY003.AG", "DA14.AG"),
    ("tierC_xsite_older29", "BIR012.AG", "KBO001.AG"),
    ("tierC_xsite_older29", "I19321.AG", "R11675.SG"),
    ("tierC_xsite_older29", "I19323.AG", "R11536.SG"),
    ("tierC_xsite_older29", "CSK057.AG", "MGS153.AG"),
    ("tierC_xsite_older29", "A1816.AG", "CSPF-114.SG"),
    ("tierC_xsite_older29", "A1802.AG", "A1819.AG"),
    ("tierC_xsite_older29", "A1802.AG", "A1804.AG"),
    ("tierC_xsite_older29", "A1816.AG", "I18743.AG"),
    ("tierC_xsite_older29", "A1801.SG", "LEO022.AG"),
    ("tierC_xsite_older29", "I19117.AG", "I25535.AG"),
    ("tierC_xsite_older29", "I25538.AG", "MS20.SG"),
    ("tierC_xsite_older29", "I19081.AG", "I19105.AG"),
    ("tierC_xsite_older29", "CGG_2_021459.SG", "I19265.AG"),
    ("tierC_xsite_older29", "ATS001.AG", "DA39.SG"),
    ("tierC_xsite_older29", "I13505.AG", "SHU001.AG"),
    ("tierC_xsite_older29", "RISE497.SG", "RISE554_alt.SG"),
    # Tier D1: Within-site component merges & top rescues in Studies 58/59/60
    ("tierD1_wsite_58_60", "Aes10.AG", "Aes23.AG"),
    ("tierD1_wsite_58_60", "Aes1.AG", "Aes12.AG"),
    ("tierD1_wsite_58_60", "Aes18.AG", "Aes4.AG"),
    ("tierD1_wsite_58_60", "Aes17.AG", "Aes18.AG"),
    ("tierD1_wsite_58_60", "Aes5.AG", "Aes8.AG"),
    ("tierD1_wsite_58_60", "Aes13.AG", "Aes17.AG"),
    ("tierD1_wsite_58_60", "Aes11.AG", "Aes23.AG"),
    ("tierD1_wsite_58_60", "I11933.AG", "I21843.AG"),
    ("tierD1_wsite_58_60", "I18695.AG", "I21898.AG"),
    ("tierD1_wsite_58_60", "I18696.AG", "I21826.AG"),
    ("tierD1_wsite_58_60", "I21896.AG", "I5107.SG"),
    ("tierD1_wsite_58_60", "I10010.AG", "I8795.AG"),
    ("tierD1_wsite_58_60", "I7249.SG", "I7278.SG"),
    ("tierD1_wsite_58_60", "I7286.SG", "I7290.AG"),
    ("tierD1_wsite_58_60", "RA58.AG", "RA62.AG"),
    ("tierD1_wsite_58_60", "KH150418.SG", "KH150619.SG"),
    ("tierD1_wsite_58_60", "KH150189_KH150632_KH150636.SG", "KH150627.SG"),
    ("tierD1_wsite_58_60", "I32851.TW", "I32868.TW"),
    ("tierD1_wsite_58_60", "I32851.TW", "I32871.TW"),
    ("tierD1_wsite_58_60", "I6107.SG", "I6408.SG"),
    ("tierD1_wsite_58_60", "I6407.AG", "I6739.AG"),
    ("tierD1_wsite_58_60", "I6402.AG", "I6736.SG"),
    ("tierD1_wsite_58_60", "I6904.AG.TW", "I8446.AG"),
    ("tierD1_wsite_58_60", "I8447.AG", "I8742.AG.TW"),
    ("tierD1_wsite_58_60", "I8448.AG", "I8450.AG"),
    ("tierD1_wsite_58_60", "I11030.AG", "I8448.AG"),
    ("tierD1_wsite_58_60", "I8450.AG", "I8453.AG"),
    ("tierD1_wsite_58_60", "I8450.AG", "I8455.AG"),
    ("tierD1_wsite_58_60", "I8282.TW", "I8286.TW"),
    ("tierD1_wsite_58_60", "I12962.AG", "I8437.AG"),
    ("tierD1_wsite_58_60", "KDC001.AG", "KDC002.AG"),
    ("tierD1_wsite_58_60", "I6910.AG", "I6916.SG"),
    # Tier D2: Within-site component merges & top rescues in older 29 panels
    ("tierD2_wsite_older29", "C3314.AG", "C3315.AG"),
    ("tierD2_wsite_older29", "RKF076.AG", "RKF182.AG"),
    ("tierD2_wsite_older29", "HGC024.AG", "I0073.AG"),
    ("tierD2_wsite_older29", "HGC063.AG", "I0070.AG"),
    ("tierD2_wsite_older29", "ARK-17.SG", "ARK-36.SG"),
    ("tierD2_wsite_older29", "ARK-17.SG", "ARK-29.SG"),
    ("tierD2_wsite_older29", "CGG_2_023676.SG", "CGG_2_023707.SG"),
    ("tierD2_wsite_older29", "CGG_2_022421.SG", "CGG_2_022461.SG"),
    ("tierD2_wsite_older29", "I13833.AG.TW", "I13837.AG"),
    ("tierD2_wsite_older29", "I13833.AG.TW", "I13835.AG"),
    ("tierD2_wsite_older29", "I13833.AG.TW", "I13836.AG.TW"),
    ("tierD2_wsite_older29", "PCA0051.SG", "PCA0059.SG"),
    ("tierD2_wsite_older29", "PCA0007.SG", "PCA0028.SG"),
    ("tierD2_wsite_older29", "I16599.AG", "I16600.AG"),
    ("tierD2_wsite_older29", "I14618.AG", "I14620.AG"),
    ("tierD2_wsite_older29", "I19117.AG", "I19121.AG"),
    ("tierD2_wsite_older29", "RKC022.AG", "RKF150.AG"),
    ("tierD2_wsite_older29", "RKF007.AG", "RKF047.AG"),
    ("tierD2_wsite_older29", "CSK022.AG", "CSK035.AG"),
    ("tierD2_wsite_older29", "I11456.AG", "I8728.AG"),
    ("tierD2_wsite_older29", "NDW067", "NDW084"),
    ("tierD2_wsite_older29", "NDW087", "NDW103"),
    ("tierD2_wsite_older29", "BRC004_Brucken", "BRC025_Brucken"),
    ("tierD2_wsite_older29", "VEM009", "VEM032"),
    ("tierD2_wsite_older29", "SDN030", "SDN032"),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--shards", type=int, default=4)
    args = ap.parse_args()

    with (args.cohort_dir / "panel.tsv").open(encoding="utf-8", newline="") as fh:
        valid_ids = {r["genetic_id"] for r in csv.DictReader(fh, delimiter="\t")}

    # Export identity holds for --exclude-pairs
    holds: list[tuple[str, str]] = []
    for line in (args.cohort_dir / "pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r.get("kind") == "arm" and r.get("evidence") == "hold":
            a, b = sorted((r["a"], r["b"]))
            holds.append((a, b))
    holds = sorted(set(holds))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "exclude_holds.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["a", "b"])
        for a, b in holds:
            w.writerow([a, b])

    seen: set[tuple[str, str]] = set()
    rows: list[tuple[str, str, str]] = []
    for tier, a, b in TARGETS:
        if a not in valid_ids or b not in valid_ids:
            raise ValueError(f"Unknown ID in target ({a}, {b})")
        pa, pb = (a, b) if a < b else (b, a)
        if (pa, pb) in seen:
            continue
        seen.add((pa, pb))
        rows.append((tier, pa, pb))

    with (args.out_dir / "targets_all.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tier", "a", "b"])
        for tier, a, b in rows:
            w.writerow([tier, a, b])

    for k in range(args.shards):
        shard_rows = [rows[i] for i in range(k, len(rows), args.shards)]
        with (args.out_dir / f"targets_s{k}.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["a", "b"])
            for _, a, b in shard_rows:
                w.writerow([a, b])

    print(f"Wrote {len(rows)} unique Stage-2 targets across {args.shards} shards + {len(holds)} held pairs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
