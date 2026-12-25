#!/usr/bin/env python3
"""Build Mendelian-phased 8 cM (4 cM step) Karasuk-3 consensus loci and dated 32-panel wrapper."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scanner-dir", type=Path, required=True, help="Directory containing scan_consensus.py")
    ap.add_argument("--diploid-bundle", type=Path, required=True, help="Packed diploid Karasuk-3 bundle dir")
    ap.add_argument("--partitioned-cohort", type=Path, required=True, help="32-panel partitioned_cohort dir")
    ap.add_argument("--work-dir", type=Path, required=True, help="Output directory for loci and dated wrapper")
    ap.add_argument("--window-cm", type=float, default=8.0, help="Window length in cM")
    ap.add_argument("--step-cm", type=float, default=4.0, help="Window step in cM")
    ap.add_argument("--min-snps", type=int, default=200, help="Minimum autosomal SNPs per window")
    ap.add_argument("--min-inf", type=int, default=20, help="Minimum informative het-parent sites for sibling phasing")
    ap.add_argument("--shared-disc-max", type=float, default=0.05, help="Max sibling discordance to merge into BOTH")
    args = ap.parse_args()

    sys.path.insert(0, str(args.scanner_dir))
    import scan_consensus as sc

    # 1. Symlink-backed target_32panel_dated with complete mean_ce and date_range from panel.jsonl
    dated_dir = args.work_dir / "target_32panel_dated"
    dated_dir.mkdir(parents=True, exist_ok=True)
    for fn in ("panel.npz", "markers.snp"):
        dst = dated_dir / fn
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        dst.symlink_to((args.partitioned_cohort / fn).resolve())

    jsonl_dates: dict[str, tuple[object, str]] = {}
    with (args.partitioned_cohort / "panel.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person":
                jsonl_dates[r["id"]] = (r.get("mean_ce"), str(r.get("date", "")))

    with (args.partitioned_cohort / "panel.tsv").open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        fields = list(rd.fieldnames or [])
        if "date_range" not in fields:
            fields.append("date_range")
        rows = []
        n_filled = 0
        for r in rd:
            gid = r["genetic_id"]
            if gid in jsonl_dates:
                mce, dr = jsonl_dates[gid]
                if not (r.get("mean_ce") or "").strip() and mce is not None:
                    r["mean_ce"] = str(mce)
                r["date_range"] = dr
            else:
                r["date_range"] = ""
            if (r.get("mean_ce") or "").strip():
                n_filled += 1
            rows.append(r)

    with (dated_dir / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"Built {dated_dir}/panel.tsv: {len(rows)} rows, mean_ce populated for {n_filled}/{len(rows)}")

    # 2. Tile Mendelian-phased 8 cM (4 cM step) consensus loci across autosomes 1..22
    dip_bundle = sc.open_packed_bundle(args.diploid_bundle, exclude_regions=True, primary_only=False)
    smap = dip_bundle.smap
    g_all = sc.unpack_subset(dip_bundle.packed_mat, dip_bundle.keep_idx, smap.idx)
    fa = g_all[dip_bundle.id_to_pos["I3950.DG"]]
    mo = g_all[dip_bundle.id_to_pos["I3388.DG"]]
    s1 = g_all[dip_bundle.id_to_pos["I3949.DG"]]
    s2 = g_all[dip_bundle.id_to_pos["I6714.DG"]]

    loci_rows: list[dict[str, object]] = []
    n_pat_both = n_pat_split = n_mat_both = n_mat_split = 0

    for ch in range(1, 23):
        m_ch = smap.chrom == ch
        cm_c = smap.cm[m_ch]
        bp_c = smap.bp[m_ch]
        fa_c, mo_c, s1_c, s2_c = fa[m_ch], mo[m_ch], s1[m_ch], s2[m_ch]
        c_min, c_max = float(cm_c.min()), float(cm_c.max())
        starts = np.arange(int(c_min), c_max - (args.window_cm - 2.0), args.step_cm)
        for w_i, c0 in enumerate(starts):
            c1 = min(c0 + args.window_cm, c_max)
            if c1 - c0 < args.window_cm - 0.5:
                continue
            wm = (cm_c >= c0) & (cm_c <= c1)
            if int(wm.sum()) < args.min_snps:
                continue
            b0, b1 = int(bp_c[wm][0]), int(bp_c[wm][-1])

            pat_inf = wm & (fa_c == 1) & ((mo_c == 0) | (mo_c == 2)) & (s1_c < 3) & (s2_c < 3)
            n_pi = int(pat_inf.sum())
            pat_disc = float((s1_c[pat_inf] != s2_c[pat_inf]).mean()) if n_pi >= args.min_inf else 1.0
            if pat_disc < args.shared_disc_max:
                n_pat_both += 1
                loci_rows.append(
                    dict(
                        locus_id=f"K3_PAT_BOTH_c{ch:02d}_{w_i:02d}",
                        source="karasuk3_pat_both",
                        chrom=ch,
                        start_bp=b0,
                        end_bp=b1,
                        start_cm=round(float(c0), 3),
                        end_cm=round(float(c1), 3),
                        members="I3950.DG,I3949.DG,I6714.DG",
                        locus_date="-2757.0",
                    )
                )
            else:
                n_pat_split += 1
                for suffix, src, mem in [
                    ("S1", "karasuk3_pat_s1", "I3950.DG,I3949.DG"),
                    ("S2", "karasuk3_pat_s2", "I3950.DG,I6714.DG"),
                ]:
                    loci_rows.append(
                        dict(
                            locus_id=f"K3_PAT_{suffix}_c{ch:02d}_{w_i:02d}",
                            source=src,
                            chrom=ch,
                            start_bp=b0,
                            end_bp=b1,
                            start_cm=round(float(c0), 3),
                            end_cm=round(float(c1), 3),
                            members=mem,
                            locus_date="-2757.0",
                        )
                    )

            mat_inf = wm & (mo_c == 1) & ((fa_c == 0) | (fa_c == 2)) & (s1_c < 3) & (s2_c < 3)
            n_mi = int(mat_inf.sum())
            mat_disc = float((s1_c[mat_inf] != s2_c[mat_inf]).mean()) if n_mi >= args.min_inf else 1.0
            if mat_disc < args.shared_disc_max:
                n_mat_both += 1
                loci_rows.append(
                    dict(
                        locus_id=f"K3_MAT_BOTH_c{ch:02d}_{w_i:02d}",
                        source="karasuk3_mat_both",
                        chrom=ch,
                        start_bp=b0,
                        end_bp=b1,
                        start_cm=round(float(c0), 3),
                        end_cm=round(float(c1), 3),
                        members="I3388.DG,I3949.DG,I6714.DG",
                        locus_date="-2700.0",
                    )
                )
            else:
                n_mat_split += 1
                for suffix, src, mem in [
                    ("S1", "karasuk3_mat_s1", "I3388.DG,I3949.DG"),
                    ("S2", "karasuk3_mat_s2", "I3388.DG,I6714.DG"),
                ]:
                    loci_rows.append(
                        dict(
                            locus_id=f"K3_MAT_{suffix}_c{ch:02d}_{w_i:02d}",
                            source=src,
                            chrom=ch,
                            start_bp=b0,
                            end_bp=b1,
                            start_cm=round(float(c0), 3),
                            end_cm=round(float(c1), 3),
                            members=mem,
                            locus_date="-2700.0",
                        )
                    )

    fields_l = ["locus_id", "source", "chrom", "start_bp", "end_bp", "start_cm", "end_cm", "members", "locus_date"]
    sc.write_tsv(args.work_dir / "loci_all22_8cm.tsv", loci_rows, fields_l)
    sc.write_tsv(args.work_dir / "loci_chr1_8cm.tsv", [r for r in loci_rows if r["chrom"] == 1], fields_l)
    print(
        f"Generated {len(loci_rows)} total 8 cM loci across 22 autosomes: "
        f"pat_both={n_pat_both}, pat_split={n_pat_split}, mat_both={n_mat_both}, mat_split={n_mat_split}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
