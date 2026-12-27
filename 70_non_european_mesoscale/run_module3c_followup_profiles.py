#!/usr/bin/env python3
"""Study 70 Module 3C Follow-Up: exact Mb coordinates for ROH blocks + 2 Mb TV-OH profiles
and empirical top-10 global rankings for the 3 strict ROH-anchored ancient-to-modern hits."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from run_modules_0_1_2_4 import load_2m_snp_info, log, write_tsv
from run_module3c_roh_anchored_probes import stream_aadr_uint8


def tv_oh_stats(ga: np.ndarray, gm: np.ndarray, tv: np.ndarray) -> tuple[int, int, float, int, int, float]:
    a_hom = (ga == 0) | (ga == 2)
    m_hom = (gm == 0) | (gm == 2)
    bh = a_hom & m_hom
    oh = bh & (ga != gm)
    n_h = int(bh.sum())
    n_o = int(oh.sum())
    bht = bh & tv
    oht = oh & tv
    n_ht = int(bht.sum())
    n_ot = int(oht.sum())
    return (
        n_h, n_o, 100.0 * n_o / max(1, n_h),
        n_ht, n_ot, 100.0 * n_ot / max(1, n_ht),
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--mod0-qc", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    aux = load_2m_snp_info(args.aadr_snp)
    chrs, cms, bps, tvs = aux["chr"], aux["cm"], aux["bp"], aux["tv"]
    n_snps = aux["n_2m"]

    # 1. Backfill exact Mb coordinates onto module3c_roh_blocks_audited.tsv
    blk_path = args.out_dir / "module3c_roh_blocks_audited.tsv"
    blk_rows = list(csv.DictReader(blk_path.open(encoding="utf-8"), delimiter="\t"))
    for r in blk_rows:
        ch = int(r["chrom"])
        cm0, cm1 = float(r["roh_lo_cm"]), float(r["roh_hi_cm"])
        idx = np.flatnonzero((chrs == ch) & (cms >= cm0) & (cms <= cm1))
        if len(idx) > 0:
            r["roh_lo_mb"] = f"{bps[idx[0]] / 1e6:.2f}"
            r["roh_hi_mb"] = f"{bps[idx[-1]] / 1e6:.2f}"
    write_tsv(blk_path, blk_rows, list(blk_rows[0].keys()))
    log(f"Updated exact Mb coordinates for {len(blk_rows)} ROH blocks in {blk_path.name}.")

    # 2. Stream all 3,143 non-dup moderns + HuaqiaoNL26.AG, HuatuyanNL18.AG.SG, M49.SG, EPS001.AG
    ind_ids = [ln.split()[0] for ln in args.aadr_ind.open(encoding="utf-8") if ln.split()]
    gid_to_idx = {g: i for i, g in enumerate(ind_ids)}
    mod_meta = {}
    mod_ids = []
    with args.mod0_qc.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["is_dup_drop"]) == 1:
                continue
            if r["genetic_id"] in gid_to_idx:
                mod_meta[r["genetic_id"]] = r
                mod_ids.append(r["genetic_id"])

    anc_focus = ["HuaqiaoNL26.AG", "HuatuyanNL18.AG.SG", "M49.SG", "EPS001.AG"]
    want = {gid_to_idx[g]: g for g in set(mod_ids) | set(anc_focus) if g in gid_to_idx}
    log(f"Streaming {len(want)} genomes from 2M.geno.zst for 2 Mb profiles & top-10 global ranks...")
    gm = stream_aadr_uint8(args.aadr_geno, len(ind_ids), n_snps, want)
    G_mod = np.stack([gm[m] for m in mod_ids], axis=0)
    mod_pos = {m: i for i, m in enumerate(mod_ids)}

    ea_mask = np.array([mod_meta[m]["corridor"] == "C_East_SE_Asia" for m in mod_ids])
    am_mask = np.array([mod_meta[m]["corridor"] == "D_Americas_Oceania" and "Australia" not in mod_meta[m]["stratum"]
                        and "PNG" not in mod_meta[m]["stratum"] and "Brunei" not in mod_meta[m]["stratum"]
                        and "Philippines" not in mod_meta[m]["stratum"] and "Maori" not in mod_meta[m]["stratum"]
                        for m in mod_ids])

    # 3. 2 Mb sliding window (1 Mb step) profiles for HuaqiaoNL26 chr20 (0-62 Mb) and EPS001 chr8 (55-105 Mb)
    prof_rows = []
    # HuaqiaoNL26 chr20
    ga = gm["HuaqiaoNL26.AG"]
    for mb0 in range(0, 61, 1):
        mb1 = mb0 + 2
        idx = np.flatnonzero((chrs == 20) & (bps >= mb0 * 1_000_000) & (bps < mb1 * 1_000_000))
        if len(idx) < 50:
            continue
        ga_w = ga[idx]
        tv_w = tvs[idx]
        a_hom = (ga_w == 0) | (ga_w == 2)
        if int((a_hom & tv_w).sum()) < 25:
            continue
        gm_ea = G_mod[ea_mask][:, idx]
        bh = ((gm_ea == 0) | (gm_ea == 2)) & a_hom[None, :]
        oh = bh & (gm_ea != ga_w[None, :])
        n_ht = bh[:, tv_w].sum(axis=1)
        n_ot = oh[:, tv_w].sum(axis=1)
        pct_ea = 100.0 * n_ot / np.maximum(n_ht, 1)

        _, _, _, ht97, ot97, p97 = tv_oh_stats(ga_w, gm["HGDP01197.DG"][idx], tv_w)
        _, _, _, ht96, ot96, p96 = tv_oh_stats(ga_w, gm["HGDP01196.DG"][idx], tv_w)
        _, _, _, ht94, ot94, p94 = tv_oh_stats(ga_w, gm["HGDP01194.DG"][idx], tv_w)
        _, _, _, ht18, ot18, p18 = tv_oh_stats(ga_w, gm["HuatuyanNL18.AG.SG"][idx], tv_w)
        prof_rows.append(dict(
            locus="HuaqiaoNL26_chr20", chrom=20, mb_start=mb0, mb_end=mb1, mb_mid=f"{mb0+1.0:.1f}",
            cm_start=f"{cms[idx[0]]:.2f}", cm_end=f"{cms[idx[-1]]:.2f}",
            n_tv_hom_anc=int((a_hom & tv_w).sum()),
            target1_id="HGDP01197.DG", target1_tv_oh_pct=f"{p97:.3f}", target1_tv_counts=f"{ot97}/{ht97}",
            target2_id="HGDP01196.DG", target2_tv_oh_pct=f"{p96:.3f}", target2_tv_counts=f"{ot96}/{ht96}",
            extra_id="HuatuyanNL18.AG.SG", extra_tv_oh_pct=f"{p18:.3f}", extra_tv_counts=f"{ot18}/{ht18}",
            corr_median_tv_oh_pct=f"{float(np.median(pct_ea)):.3f}",
            corr_p05_tv_oh_pct=f"{float(np.percentile(pct_ea, 5)):.3f}",
            corr_min_tv_oh_pct=f"{float(np.min(pct_ea)):.3f}",
        ))

    # EPS001 chr8 (55-105 Mb)
    ga_e = gm["EPS001.AG"]
    for mb0 in range(55, 105, 1):
        mb1 = mb0 + 2
        idx = np.flatnonzero((chrs == 8) & (bps >= mb0 * 1_000_000) & (bps < mb1 * 1_000_000))
        if len(idx) < 50:
            continue
        ga_w = ga_e[idx]
        tv_w = tvs[idx]
        a_hom = (ga_w == 0) | (ga_w == 2)
        if int((a_hom & tv_w).sum()) < 25:
            continue
        gm_am = G_mod[am_mask][:, idx]
        bh = ((gm_am == 0) | (gm_am == 2)) & a_hom[None, :]
        oh = bh & (gm_am != ga_w[None, :])
        n_ht = bh[:, tv_w].sum(axis=1)
        n_ot = oh[:, tv_w].sum(axis=1)
        pct_am = 100.0 * n_ot / np.maximum(n_ht, 1)

        _, _, _, ht868, ot868, p868 = tv_oh_stats(ga_w, gm["HGDP00868.DG"][idx], tv_w)
        prof_rows.append(dict(
            locus="EPS001_chr8", chrom=8, mb_start=mb0, mb_end=mb1, mb_mid=f"{mb0+1.0:.1f}",
            cm_start=f"{cms[idx[0]]:.2f}", cm_end=f"{cms[idx[-1]]:.2f}",
            n_tv_hom_anc=int((a_hom & tv_w).sum()),
            target1_id="HGDP00868.DG", target1_tv_oh_pct=f"{p868:.3f}", target1_tv_counts=f"{ot868}/{ht868}",
            target2_id="", target2_tv_oh_pct="", target2_tv_counts="",
            extra_id="", extra_tv_oh_pct="", extra_tv_counts="",
            corr_median_tv_oh_pct=f"{float(np.median(pct_am)):.3f}",
            corr_p05_tv_oh_pct=f"{float(np.percentile(pct_am, 5)):.3f}",
            corr_min_tv_oh_pct=f"{float(np.min(pct_am)):.3f}",
        ))

    write_tsv(args.out_dir / "module3c_top_hits_2mb_profiles.tsv", prof_rows, list(prof_rows[0].keys()))
    log(f"Wrote {len(prof_rows)} rows to module3c_top_hits_2mb_profiles.tsv.")

    # 4. Print diagnostic summary: top 10 global moderns + cross-pair check (HGDP01196 x HGDP01197, HuaqiaoNL26 x HuatuyanNL18)
    for label, anc, ch, cm0, cm1 in [
        ("HuaqiaoNL26_chr20_left_10cM", "HuaqiaoNL26.AG", 20, 27.57, 37.57),
        ("HuaqiaoNL26_chr20_right_10cM", "HuaqiaoNL26.AG", 20, 35.57, 45.57),
        ("HuaqiaoNL26_chr20_right_core_16_20Mb", "HuaqiaoNL26.AG", 20, 37.00, 45.70),
        ("EPS001_chr8_8cM", "EPS001.AG", 8, 93.71, 101.71),
    ]:
        idx = np.flatnonzero((chrs == ch) & (cms >= cm0) & (cms <= cm1))
        ga_s = gm[anc][idx]
        tv_s = tvs[idx]
        a_hom = (ga_s == 0) | (ga_s == 2)
        bh = ((G_mod[:, idx] == 0) | (G_mod[:, idx] == 2)) & a_hom[None, :]
        oh = bh & (G_mod[:, idx] != ga_s[None, :])
        n_ht = bh[:, tv_s].sum(axis=1)
        n_ot = oh[:, tv_s].sum(axis=1)
        pct = 100.0 * n_ot / np.maximum(n_ht, 1)
        order = np.argsort(pct)
        log(f"\n=== TOP 8 OF 3,143 GLOBAL MODERNS: {label} (chr{ch}:{bps[idx[0]]/1e6:.2f}-{bps[idx[-1]]/1e6:.2f} Mb) ===")
        for rk, mi in enumerate(order[:8], 1):
            mid = mod_ids[mi]
            log(f"  #{rk:2d} {mid:18s} {mod_meta[mid]['stratum']:24s} TV_OH={n_ot[mi]:3d}/{n_ht[mi]:3d} ({pct[mi]:5.2f}%)")
        if anc == "HuaqiaoNL26.AG":
            _, _, p_all, ht18, ot18, p18 = tv_oh_stats(ga_s, gm["HuatuyanNL18.AG.SG"][idx], tv_s)
            _, _, p_m_all, htm, otm, pm = tv_oh_stats(gm["HGDP01196.DG"][idx], gm["HGDP01197.DG"][idx], tv_s)
            log(f"  [check] HuaqiaoNL26 vs HuatuyanNL18: TV_OH={ot18}/{ht18} ({p18:.2f}%, all={p_all:.2f}%)")
            log(f"  [check] HGDP01196 vs HGDP01197 (two Miao): TV_OH={otm}/{htm} ({pm:.2f}%, all={p_m_all:.2f}%)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
