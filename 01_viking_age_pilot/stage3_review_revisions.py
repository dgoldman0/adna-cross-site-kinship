#!/usr/bin/env python3
"""
Pilot 1 — Reproducible Review Revisions & Extension Analyses:
Implements all tracked corrections and reviewer-extension checks on saved HDF5s,
the public AADR cohort matrix, and targeted PRJEB48333 chromosome X BAM slices (~66 MB total):
  1. Exact diploid Mendelian gene-dropping pedigree posterior (Degrees 3..7 Full & Half +
     assumed parametric background model) with runtime theoretical-mean assertions,
     updating outputs/c1_upgraded_pedigree_posterior.tsv.
  2. Per-segment Mendelian trio-phasing of VK20 x wes056 against mother mbv111 across
     all 13 ancIBD >= 8 cM segments, minor chr3 6.43 cM segment, and genome-wide background,
     writing outputs/k1_trio_phasing_by_segment.tsv.
  3. Exact Stage 2 pair funnel (575,594 cross-site -> 535,547 tested -> 52 Z>=4.43 ->
     43 Z>=4.43 & Z_tv>=2.0 -> 9 dual-_d -> 21 allele-symmetry -> 13 tiered, plus exact
     Bonferroni Z>=5.21 counts), VK20 x wes056 AADR segment-enrichment & null Z-score check,
     and all 6 within-site Rumin pairs (PCA0244, PCA0245, PCA0246, PCA0247),
     writing outputs/stage2_pair_funnel_and_rumin_aadr.tsv.
  4. Direct PRJEB48333 chromosome X raw-read mismatch & library-mixture audit across all 10
     male pairs (222,046 non-PAR 1000G Phase 3 SNPs, AF 0.05-0.95, 88.4-92.4 Mb masked,
     MQ>=30, BQ>=30, 5 bp ends excluded, 5 Mb delete-one block-jackknife SE), 20 Mb bin
     profiles, within-library read discordance, and sequencing-run/flowcell/lane stratification,
     writing outputs/c23_chrx_read_mixture.tsv and outputs/c23_chrx_run_stratified.tsv.
"""
from __future__ import annotations

import csv
import math
import os
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam
from cyvcf2 import VCF

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

BIO_BIN = Path(os.environ.get("BIO_BIN", str(HOME / "tools" / "mamba_bio" / "bin")))
SAMTOOLS = str(BIO_BIN / "samtools")

REF_ROOT = Path(os.environ.get("PUBLIC_REF_ROOT", str(HOME / "shared_public")))
PANEL_DIR = REF_ROOT / "refs" / "1000g_phase3_b37"
SNP_PATH = Path(os.environ["AADR_2M_SNP"])
NPZ_PATH = Path(os.environ.get("VIKING_NPZ", str(WORK / "viking_aadr_2m.npz")))
ROSTER_PATH = OUT / "viking_roster.tsv"

K1_H5 = WORK / "stage3_kindred1" / "ancibd_h5"
TMP_X = WORK / "review_chrx_slices"
TMP_X.mkdir(parents=True, exist_ok=True)

ENA_BASE = "https://ftp.sra.ebi.ac.uk/vol1/run"
POLISH_BAMS = [
    ("PCA0238", f"{ENA_BASE}/ERR717/ERR7179707/PCA0238_merged.bam"),
    ("PCA0244", f"{ENA_BASE}/ERR717/ERR7179711/PCA0244_merged.bam"),
    ("PCA0246", f"{ENA_BASE}/ERR717/ERR7179713/PCA0246_merged.bam"),
    ("PCA0333", f"{ENA_BASE}/ERR717/ERR7179742/PCA0333_merged.bam"),
    ("PCA0386", f"{ENA_BASE}/ERR717/ERR7179770/PCA0386_merged.bam"),
]

AUT_CHR_MORGANS = [
    2.86, 2.69, 2.23, 2.15, 2.04, 1.92, 1.87, 1.68, 1.66, 1.81, 1.58,
    1.75, 1.26, 1.20, 1.42, 1.34, 1.28, 1.18, 1.08, 1.08, 0.63, 0.74,
]


def run_cmd(cmd: list[str]) -> str:
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr[-2000:]}")
    return res.stdout


# ---------------------------------------------------------------------------
# 1. Exact diploid Mendelian gene-dropping pedigree posterior
# ---------------------------------------------------------------------------
def run_gene_drop_pedigree_posterior() -> None:
    print("[1/4] Running exact Mendelian gene-dropping pedigree posterior (10,000 reps/model)...", flush=True)
    k1_tr = pd.read_csv(OUT / "k1_ancibd_tracts.tsv", sep="\t")
    m111 = k1_tr[(k1_tr["dataset"] == "full_23chr_mbv111") & (k1_tr["iid1"] == "VK20") & (k1_tr["iid2"] == "mbv111")].copy()
    m111["chrom"] = m111["chrom"].astype(str)
    m111 = m111[~((m111["chrom"] == "6") & (m111["start_bp"] >= 24_000_000) & (m111["end_bp"] <= 42_000_000))]
    m111 = m111[~((m111["chrom"] == "1") & (m111["start_bp"] >= 118_000_000) & (m111["end_bp"] <= 152_000_000))]

    c1_tr = pd.read_csv(OUT / "c1_ibd_tracts.tsv", sep="\t")
    w56 = c1_tr[(c1_tr["engine"] == "ancIBD_v0.8")].copy()
    w56["chrom"] = w56["chrom"].astype(str)
    w56 = w56[~((w56["chrom"] == "6") & (w56["start_bp"] >= 24_000_000) & (w56["end_bp"] <= 42_000_000))]
    w56 = w56[~((w56["chrom"] == "1") & (w56["start_bp"] >= 170_000_000) & (w56["end_bp"] <= 198_000_000))]

    targets = [
        ("VK20 x mbv111 (clean autosomes)",
         float(m111[m111["len_cm"] >= 8.0]["len_cm"].sum()),
         float(m111[m111["len_cm"] >= 12.0]["len_cm"].sum()),
         int((m111["len_cm"] >= 12.0).sum()),
         float(m111["len_cm"].max())),
        ("VK20 x wes056 (maternal-only clean)",
         float(w56[w56["len_cm"] >= 8.0]["len_cm"].sum()),
         float(w56[w56["len_cm"] >= 12.0]["len_cm"].sum()),
         int((w56["len_cm"] >= 12.0).sum()),
         float(w56["len_cm"].max())),
    ]

    rng = np.random.default_rng(2026)
    n_sim = 10_000
    bw = np.array([28.0, 22.0, 1.3, 9.0])

    def drop_meiosis(h0: list[tuple[float, float, int]], h1: list[tuple[float, float, int]], L: float) -> list[tuple[float, float, int]]:
        k = int(rng.poisson(L))
        cur = int(rng.integers(0, 2))
        if k == 0:
            return h0 if cur == 0 else h1
        cuts = np.sort(rng.uniform(0.0, L, size=k))
        out = []
        a = 0.0
        for b in list(cuts) + [L]:
            src = h0 if cur == 0 else h1
            for s, e, lab in src:
                if e <= a:
                    continue
                if s >= b:
                    break
                ns, ne = max(a, s), min(b, e)
                if out and out[-1][2] == lab and abs(out[-1][1] - ns) < 1e-12:
                    out[-1] = (out[-1][0], ne, lab)
                else:
                    out.append((ns, ne, lab))
            a = b
            cur ^= 1
        return out

    def descend(hap: list[tuple[float, float, int]], steps: int, L: float, fresh_start: int) -> list[tuple[float, float, int]]:
        h = hap
        for s in range(steps):
            h = drop_meiosis(h, [(0.0, L, fresh_start + s)], L)
        return h

    def ibd1_segments_cm(ha: list[tuple[float, float, int]], hb: list[tuple[float, float, int]]) -> list[float]:
        i, j = 0, 0
        segs = []
        cur_s, cur_e = None, None
        while i < len(ha) and j < len(hb):
            sa, ea, la = ha[i]
            sb, eb, lb = hb[j]
            ov_s, ov_e = max(sa, sb), min(ea, eb)
            if ov_e > ov_s and la == lb and la >= 0:
                if cur_e is not None and abs(ov_s - cur_e) < 1e-12:
                    cur_e = ov_e
                else:
                    if cur_s is not None:
                        segs.append((cur_e - cur_s) * 100.0)
                    cur_s, cur_e = ov_s, ov_e
            if ea <= eb:
                i += 1
            else:
                j += 1
        if cur_s is not None:
            segs.append((cur_e - cur_s) * 100.0)
        return segs

    models = [
        ("Degree_3_Full", 3, True, 1, 1),   # full 1st cousins (expected total = 886.3 cM)
        ("Degree_3_Half", 3, False, 0, 1),  # half-avuncular
        ("Degree_4_Full", 4, True, 1, 2),   # full 1C1R (expected total = 443.1 cM)
        ("Degree_4_Half", 4, False, 1, 1),  # half 1st cousins
        ("Degree_5_Full", 5, True, 2, 2),   # full 2nd cousins (expected total = 221.6 cM)
        ("Degree_5_Half", 5, False, 1, 2),  # half 1C1R
        ("Degree_6_Full", 6, True, 2, 3),   # full 2C1R (expected total = 110.8 cM)
        ("Degree_6_Half", 6, False, 2, 2),  # half 2nd cousins
        ("Degree_7_Full", 7, True, 3, 3),   # full 3rd cousins (expected total = 55.4 cM)
        ("Degree_7_Half", 7, False, 2, 3),  # half 2C1R
        ("Assumed_Background_Unrel", 99, False, 0, 0),
    ]
    sim_cache = {}
    for mname, deg, is_full, stA, stB in models:
        s8, s12, n12, mx, stot = np.zeros(n_sim), np.zeros(n_sim), np.zeros(n_sim), np.zeros(n_sim), np.zeros(n_sim)
        if deg < 99:
            for cl in AUT_CHR_MORGANS:
                f0, f1, m0, m1 = [(0.0, cl, 1)], [(0.0, cl, 2)], [(0.0, cl, 3)], [(0.0, cl, 4)]
                for si in range(n_sim):
                    if is_full:
                        sibA_p = drop_meiosis(f0, f1, cl)
                        sibA_m = drop_meiosis(m0, m1, cl)
                        sibB_p = drop_meiosis(f0, f1, cl)
                        sibB_m = drop_meiosis(m0, m1, cl)
                        gA = drop_meiosis(sibA_p, sibA_m, cl)
                        gB = drop_meiosis(sibB_p, sibB_m, cl)
                        hA = descend(gA, stA - 1, cl, -100)
                        hB = descend(gB, stB - 1, cl, -200)
                    else:
                        sibA_p = drop_meiosis(f0, f1, cl)
                        sibB_p = drop_meiosis(f0, f1, cl)
                        sibA_m = [(0.0, cl, -10)]
                        sibB_m = [(0.0, cl, -20)]
                        hA = sibA_p if stA == 0 else descend(drop_meiosis(sibA_p, sibA_m, cl), stA - 1, cl, -100)
                        hB = sibB_p if stB == 0 else descend(drop_meiosis(sibB_p, sibB_m, cl), stB - 1, cl, -200)
                    for seg in ibd1_segments_cm(hA, hB):
                        stot[si] += seg
                        if seg >= 8.0:
                            s8[si] += seg
                            if seg > mx[si]:
                                mx[si] = seg
                        if seg >= 12.0:
                            s12[si] += seg
                            n12[si] += 1
            exp_cm = sum(AUT_CHR_MORGANS) * 100.0 * (2.0 ** (-(deg - 1)))
            obs_mean = float(np.mean(stot))
            assert abs(obs_mean - exp_cm) / exp_cm < 0.03, f"Calibration error {mname}: {obs_mean:.1f} vs {exp_cm:.1f}"
            print(f"  {mname:15s}: sim_mean_tot={obs_mean:6.1f} (theory={exp_cm:6.1f}) | med_ge8={np.median(s8):5.1f} | med_max={np.median(mx):4.1f}", flush=True)
        else:
            k_bg = rng.poisson(0.45, size=n_sim)
            for si in range(n_sim):
                if k_bg[si] > 0:
                    segs = rng.exponential(4.5, size=k_bg[si]) + 8.0
                    s8[si] = segs.sum()
                    mx[si] = segs.max()
                    s12[si] = segs[segs >= 12.0].sum()
                    n12[si] = int((segs >= 12.0).sum())
        sim_cache[mname] = (np.column_stack([s8, s12, n12, mx]), s8, s12, mx)

    out_rows = []
    for tname, obs8, obs12, obsn12, obsmx in targets:
        obs_v = np.array([obs8, obs12, float(obsn12), obsmx])
        liks, tmp = [], []
        for mname, deg, is_full, stA, stB in models:
            mat, s8, s12, mx = sim_cache[mname]
            diff = (mat - obs_v[None, :]) / bw[None, :]
            lk = float(np.mean(np.exp(-0.5 * np.sum(diff * diff, axis=1))))
            liks.append(lk)
            tmp.append({
                "target": tname,
                "obs_sum8_cm": round(obs8, 2),
                "obs_max_cm": round(obsmx, 2),
                "model": mname,
                "sim_med_sum8_cm": round(float(np.median(s8)), 1),
                "sim_p05_p95_sum8": f"{np.percentile(s8, 5):.1f}-{np.percentile(s8, 95):.1f}",
                "sim_med_max_cm": round(float(np.median(mx)), 1),
                "kde_likelihood": lk,
            })
        tot = sum(liks)
        for r, lk in zip(tmp, liks):
            r["posterior_prob"] = round(lk / tot, 4) if tot > 0 else 0.0
            out_rows.append(r)

    pdf = pd.DataFrame(out_rows)
    pdf.to_csv(OUT / "c1_upgraded_pedigree_posterior.tsv", sep="\t", index=False)
    print(pdf[["target", "model", "sim_med_sum8_cm", "posterior_prob"]].to_string(index=False), flush=True)


# ---------------------------------------------------------------------------
# 2. Per-segment Mendelian trio phasing (VK20 x wes056 against mother mbv111)
# ---------------------------------------------------------------------------
def run_trio_phasing_by_segment() -> None:
    print("\n[2/4] Computing per-segment Mendelian trio phasing from saved kindred-1 HDF5s...", flush=True)
    c1_tr = pd.read_csv(OUT / "c1_ibd_tracts.tsv", sep="\t")
    segs = c1_tr[(c1_tr["engine"] == "ancIBD_v0.8") & (
        (c1_tr["len_cm"] >= 8.0) | ((c1_tr["chrom"].astype(str) == "3") & (c1_tr["start_bp"] == 142980807))
    )].copy()
    segs["chrom"] = segs["chrom"].astype(str)

    seg_counts = {}
    for _, r in segs.iterrows():
        key = (r["chrom"], int(r["start_bp"]), int(r["end_bp"]), float(r["len_cm"]))
        seg_counts[key] = [0, 0]  # [paternal, maternal]

    bg_pat, bg_mat = 0, 0
    for ch in range(1, 23):
        ch_s = str(ch)
        with h5py.File(str(K1_H5 / f"full111_ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            af = hf["variants/AF_ALL"][:]
            gt = hf["calldata/GT"][:]  # 0=VK20, 1=wes056, 2=mbv111
            gp = hf["calldata/GP"][:]

        d0 = gt[:, 0, 0] + gt[:, 0, 1]  # VK20
        d1 = gt[:, 1, 0] + gt[:, 1, 1]  # wes056
        d2 = gt[:, 2, 0] + gt[:, 2, 1]  # mbv111
        ok = (
            (af >= 0.05) & (af <= 0.95)
            & (gp[:, 0, :].max(axis=1) >= 0.99)
            & (gp[:, 1, :].max(axis=1) >= 0.99)
            & (gp[:, 2, :].max(axis=1) >= 0.99)
            & ((d2 == 0) | (d2 == 2))
            & (d1 == 1)
            & ((d0 == 0) | (d0 == 2))
        )
        p_ok = pos[ok]
        is_pat = (d0[ok] != d2[ok])  # VK20 carries allele absent from homozygous mother mbv111

        in_any = np.zeros(p_ok.size, dtype=bool)
        for key in list(seg_counts.keys()):
            if key[0] != ch_s:
                continue
            m = (p_ok >= key[1]) & (p_ok <= key[2])
            if key[3] >= 8.0:
                in_any |= m
            seg_counts[key][0] += int(is_pat[m].sum())
            seg_counts[key][1] += int((~is_pat[m]).sum())

        bg_pat += int(is_pat[~in_any].sum())
        bg_mat += int((~is_pat[~in_any]).sum())

    rows = []
    for (ch_s, sb, eb, lcm), (np_, nm_) in sorted(seg_counts.items(), key=lambda x: (int(x[0][0]), x[0][1])):
        tot = np_ + nm_
        pat_frac = np_ / tot if tot > 0 else 0.0
        origin = "paternal" if pat_frac >= 0.80 else ("maternal" if pat_frac <= 0.25 else "ambiguous")
        rows.append({
            "region": f"chr{ch_s}:{sb}-{eb}",
            "chrom": ch_s,
            "start_bp": sb,
            "end_bp": eb,
            "len_cm": round(lcm, 2),
            "n_paternal_sites": np_,
            "n_maternal_sites": nm_,
            "paternal_frac": round(pat_frac, 4),
            "inferred_origin": origin,
        })
    rows.append({
        "region": "GENOME_OUTSIDE_GE8CM_SEGMENTS",
        "chrom": "aut",
        "start_bp": 0,
        "end_bp": 0,
        "len_cm": 0.0,
        "n_paternal_sites": bg_pat,
        "n_maternal_sites": bg_mat,
        "paternal_frac": round(bg_pat / max(1, bg_pat + bg_mat), 4),
        "inferred_origin": "background",
    })
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "k1_trio_phasing_by_segment.tsv", sep="\t", index=False)
    print(df.to_string(index=False), flush=True)


# ---------------------------------------------------------------------------
# 3. Stage 2 pair funnel, AADR VK20 x wes056 segment enrichment, & Rumin 4-way matrix
# ---------------------------------------------------------------------------
def run_aadr_funnel_and_rumin_checks() -> None:
    print("\n[3/4] Running AADR Stage 2 pair funnel, VK20 x wes056 segment test, and Rumin 4-way check...", flush=True)
    roster = []
    with ROSTER_PATH.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["idx"] = int(row["idx"])
            row["lat_f"] = float(row["lat"]) if row["lat"] not in ("", "..", "nan") else float("nan")
            row["lon_f"] = float(row["lon"]) if row["lon"] not in ("", "..", "nan") else float("nan")
            row["loc_norm"] = row["locality"].strip().lower()
            row["is_dmg"] = ("_d." in row["genetic_id"]) or row["genetic_id"].endswith("_d")
            roster.append(row)
    n_ind = len(roster)
    prim_idx = [r["idx"] for r in roster if r["role"] == "PRIMARY"]
    is_prim = np.array([r["role"] == "PRIMARY" for r in roster], dtype=bool)
    gid_to_idx = {r["genetic_id"]: r["idx"] for r in roster}

    aut_idx, aut_chr, aut_bp, aut_cm, aut_tv = [], [], [], [], []
    n_aut_manifest = 0
    with SNP_PATH.open("r", encoding="utf-8") as f:
        for sidx, line in enumerate(f):
            p = line.split()
            if len(p) < 6:
                continue
            c = int(p[1])
            if 1 <= c <= 22:
                n_aut_manifest += 1
                bp = int(float(p[3]))
                if (c == 6 and 25_000_000 <= bp <= 35_000_000) or (c == 8 and 7_000_000 <= bp <= 13_000_000):
                    continue
                aut_idx.append(sidx)
                aut_chr.append(c)
                aut_bp.append(bp)
                aut_cm.append(float(p[2]) * 100.0)
                aut_tv.append((p[4] + p[5]) not in ("AG", "GA", "CT", "TC"))
    n_aut_masked = len(aut_idx)
    aut_idx = np.array(aut_idx, dtype=np.int64)
    aut_chr = np.array(aut_chr, dtype=np.int16)
    aut_bp = np.array(aut_bp, dtype=np.int64)
    aut_cm = np.array(aut_cm, dtype=np.float64)
    aut_tv = np.array(aut_tv, dtype=bool)

    with np.load(str(NPZ_PATH), allow_pickle=True) as z:
        packed = z["packed_mat"]
    rlen = packed.shape[1]
    G_raw = np.empty((n_ind, n_aut_masked), dtype=np.uint8)
    buf = np.empty(rlen * 4, dtype=np.uint8)
    for i in range(n_ind):
        b = packed[i]
        buf[0::4] = (b >> 6) & 3
        buf[1::4] = (b >> 4) & 3
        buf[2::4] = (b >> 2) & 3
        buf[3::4] = b & 3
        G_raw[i] = buf[aut_idx]
    del packed, buf

    Gp = G_raw[prim_idx]
    n_call = (Gp != 3).sum(axis=0)
    alt_cnt = (Gp == 2).sum(axis=0).astype(np.float64) + 0.5 * (Gp == 1).sum(axis=0).astype(np.float64)
    f_raw = np.where(n_call >= 50, alt_cnt / np.maximum(1, n_call), np.nan)
    H_raw = 2.0 * f_raw * (1.0 - f_raw)
    keep = (~np.isnan(H_raw)) & (H_raw >= 0.02)
    G = np.ascontiguousarray(G_raw[:, keep])
    del G_raw, Gp
    aut_chr, aut_bp, aut_cm, aut_tv = aut_chr[keep], aut_bp[keep], aut_cm[keep], aut_tv[keep]
    H_s = H_raw[keep].astype(np.float32)
    n_poly_keep = int(H_s.size)
    n_tv_keep = int(aut_tv.sum())

    # All-pairs R_all, R_tv matching Stage 2 exactly
    ov_all = np.zeros((n_ind, n_ind), dtype=np.float32)
    mis_all = np.zeros((n_ind, n_ind), dtype=np.float32)
    exp_all = np.zeros((n_ind, n_ind), dtype=np.float32)
    ov_tv = np.zeros((n_ind, n_ind), dtype=np.float32)
    mis_tv = np.zeros((n_ind, n_ind), dtype=np.float32)
    exp_tv = np.zeros((n_ind, n_ind), dtype=np.float32)
    for c in range(1, 23):
        pos = np.flatnonzero(aut_chr == c)
        s, e = int(pos[0]), int(pos[-1]) + 1
        Gc, Hc = G[:, s:e], H_s[s:e]
        M = (Gc != 3).astype(np.float32)
        X = np.where(Gc != 3, Gc.astype(np.float32) * 0.5, 0.0).astype(np.float32)
        ov_all += M @ M.T
        sx = X @ M.T
        mc = sx + sx.T - 2.0 * (X @ X.T)
        np.maximum(mc, 0.0, out=mc)
        mis_all += mc
        exp_all += (M * Hc[None, :]) @ M.T

        tvc = aut_tv[s:e]
        Mt, Xt, Ht = M[:, tvc], X[:, tvc], Hc[tvc]
        ov_tv += Mt @ Mt.T
        sxt = Xt @ Mt.T
        mct = sxt + sxt.T - 2.0 * (Xt @ Xt.T)
        np.maximum(mct, 0.0, out=mct)
        mis_tv += mct
        exp_tv += (Mt * Ht[None, :]) @ Mt.T

    with np.errstate(divide="ignore", invalid="ignore"):
        R_all = np.where(exp_all > 0, mis_all / exp_all, np.nan)
        R_tv = np.where(exp_tv > 0, mis_tv / exp_tv, np.nan)

    Ra_tmp = np.where(ov_all >= 3_000, R_all, np.nan)
    Rt_tmp = np.where(ov_tv >= 600, R_tv, np.nan)
    np.fill_diagonal(Ra_tmp, np.nan)
    np.fill_diagonal(Rt_tmp, np.nan)
    ba = np.nanmedian(Ra_tmp[:, is_prim], axis=1).astype(np.float64)
    bt = np.nanmedian(Rt_tmp[:, is_prim], axis=1).astype(np.float64)
    med_ba, med_bt = float(np.nanmedian(ba[is_prim])), float(np.nanmedian(bt[is_prim]))
    ba = np.where(np.isnan(ba), med_ba, ba)
    bt = np.where(np.isnan(bt), med_bt, bt)
    Rdc_all = R_all / ((ba[:, None] * ba[None, :]) / med_ba)
    Rdc_tv = R_tv / ((bt[:, None] * bt[None, :]) / med_bt)

    lats = np.array([r["lat_f"] for r in roster], dtype=np.float64)
    lons = np.array([r["lon_f"] for r in roster], dtype=np.float64)
    rlat, rlon = np.radians(lats), np.radians(lons)
    dlat, dlon = rlat[:, None] - rlat[None, :], rlon[:, None] - rlon[None, :]
    hav = np.sin(dlat / 2.0) ** 2 + np.cos(rlat)[:, None] * np.cos(rlat)[None, :] * np.sin(dlon / 2.0) ** 2
    dist_km = 2.0 * 6371.0 * np.arcsin(np.minimum(1.0, np.sqrt(np.maximum(0.0, hav))))
    loc_arr = np.array([r["loc_norm"] for r in roster], dtype=object)
    cnt_arr = np.array([r["country"] for r in roster], dtype=object)
    is_dmg = np.array([r["is_dmg"] for r in roster], dtype=bool)

    iu, ju = np.triu_indices(n_ind, k=1)
    both_prim = is_prim[iu] & is_prim[ju]
    same_loc = loc_arr[iu] == loc_arr[ju]
    same_cnt = cnt_arr[iu] == cnt_arr[ju]
    d_pair = dist_km[iu, ju]
    is_within = same_loc | (d_pair < 10.0)
    is_xsite = ~is_within
    is_long = is_xsite & ((d_pair >= 150.0) | ((~same_cnt) & ((d_pair >= 50.0) | np.isnan(d_pair))))
    valid_pair = (ov_all[iu, ju] >= 3_000) & (ov_tv[iu, ju] >= 600)

    bg_mask = both_prim & is_long & (ov_all[iu, ju] >= 15_000) & (ov_tv[iu, ju] >= 3_000)
    rdc_med_a = float(np.nanmedian(Rdc_all[iu[bg_mask], ju[bg_mask]]))
    rdc_mad_a = float(np.nanmedian(np.abs(Rdc_all[iu[bg_mask], ju[bg_mask]] - rdc_med_a)))
    rdc_med_t = float(np.nanmedian(Rdc_tv[iu[bg_mask], ju[bg_mask]]))
    rdc_mad_t = float(np.nanmedian(np.abs(Rdc_tv[iu[bg_mask], ju[bg_mask]] - rdc_med_t)))

    xv = np.flatnonzero(both_prim & is_xsite & valid_pair)
    ii_xv, jj_xv = iu[xv], ju[xv]
    bg_samp_a = float(np.nanmedian(0.65 / np.maximum(1.0, exp_all[iu[bg_mask], ju[bg_mask]])))
    bg_samp_t = float(np.nanmedian(0.65 / np.maximum(1.0, exp_tv[iu[bg_mask], ju[bg_mask]])))
    var_bio_a = max(0.0, (1.4826 * rdc_mad_a) ** 2 - bg_samp_a)
    var_bio_t = max(0.0, (1.4826 * rdc_mad_t) ** 2 - bg_samp_t)
    z_a_raw = (rdc_med_a - Rdc_all[ii_xv, jj_xv]) / np.sqrt(0.65 / np.maximum(1.0, exp_all[ii_xv, jj_xv]) + var_bio_a)
    z_t_raw = (rdc_med_t - Rdc_tv[ii_xv, jj_xv]) / np.sqrt(0.65 / np.maximum(1.0, exp_tv[ii_xv, jj_xv]) + var_bio_t)
    bg_xv = is_long[xv] & (ov_all[ii_xv, jj_xv] >= 15_000) & (ov_tv[ii_xv, jj_xv] >= 3_000)
    z_scale_a = float(1.4826 * np.nanmedian(np.abs(z_a_raw[bg_xv] - np.nanmedian(z_a_raw[bg_xv]))))
    z_scale_t = float(1.4826 * np.nanmedian(np.abs(z_t_raw[bg_xv] - np.nanmedian(z_t_raw[bg_xv]))))
    za = z_a_raw / max(0.5, z_scale_a)
    zt = z_t_raw / max(0.5, z_scale_t)
    both_dmg_xv = is_dmg[ii_xv] & is_dmg[jj_xv]
    any_dmg_xv = is_dmg[ii_xv] | is_dmg[jj_xv]

    n_xsite_all = int((both_prim & is_xsite).sum())
    n_xsite_tested = int(xv.size)
    n_z443 = int((za >= 4.43).sum())
    n_z443_zt2 = int(((za >= 4.43) & (zt >= 2.0)).sum())
    n_z443_zt2_bothd = int(((za >= 4.43) & (zt >= 2.0) & both_dmg_xv).sum())
    n_z521_zt2 = int(((za >= 5.21) & (zt >= 2.0)).sum())
    n_left_tail = int((za <= -4.43).sum())

    bonf_df = pd.read_csv(OUT / "bonferroni_cross_site_discoveries.tsv", sep="\t")
    n_tiered = len(bonf_df)
    n_tiered_z521 = int((bonf_df["Z_all"] >= 5.21).sum())
    n_sym_filtered = n_z443_zt2 - n_z443_zt2_bothd - n_tiered

    # AADR segment-enrichment test for VK20 x wes056
    c1_tr = pd.read_csv(OUT / "c1_ibd_tracts.tsv", sep="\t")
    tr13 = c1_tr[(c1_tr["engine"] == "ancIBD_v0.8") & (c1_tr["len_cm"] >= 8.0)].copy()
    in_seg = np.zeros(H_s.size, dtype=bool)
    for _, r in tr13.iterrows():
        in_seg |= (aut_chr == int(r["chrom"])) & (aut_bp >= int(r["start_bp"])) & (aut_bp <= int(r["end_bp"]))

    ivk, iwes = gid_to_idx["VK20.SG"], gid_to_idx["wes056.SG"]
    def seg_ratio(ia: int, ib: int, tv_only: bool = False):
        ga, gb = G[ia], G[ib]
        ok = (ga != 3) & (gb != 3)
        if tv_only:
            ok &= aut_tv
        xa = ga[ok].astype(np.float64) * 0.5
        xb = gb[ok].astype(np.float64) * 0.5
        d = xa + xb - 2.0 * xa * xb
        h = H_s[ok].astype(np.float64)
        ins = in_seg[ok]
        m_in, e_in, n_in = d[ins].sum(), h[ins].sum(), int(ins.sum())
        m_out, e_out, n_out = d[~ins].sum(), h[~ins].sum(), int((~ins).sum())
        r_in = m_in / e_in
        r_out = m_out / e_out
        rat = r_in / r_out
        se = rat * math.sqrt(1.0 / max(1.0, m_in) + 1.0 / max(1.0, m_out))
        return rat, se, n_in, n_out

    rat_all, se_all, n_in_a, n_out_a = seg_ratio(ivk, iwes, False)
    rat_tv, se_tv, n_in_t, n_out_t = seg_ratio(ivk, iwes, True)
    vk_null, wes_null = [], []
    for k in prim_idx:
        if k not in (ivk, iwes):
            r_v, _, ni_v, _ = seg_ratio(ivk, k, False)
            if ni_v >= 1500:
                vk_null.append(r_v)
            r_w, _, ni_w, _ = seg_ratio(iwes, k, False)
            if ni_w >= 1500:
                wes_null.append(r_w)
    vk_null, wes_null = np.array(vk_null), np.array(wes_null)
    z_vs_vk = (rat_all - vk_null.mean()) / vk_null.std()
    z_vs_wes = (rat_all - wes_null.mean()) / wes_null.std()

    rows = [
        {"section": "stage2_snps", "item": "autosomal_manifest_snps", "value": str(n_aut_manifest), "detail": "AADR v66.p1 2M chrs 1-22"},
        {"section": "stage2_snps", "item": "autosomal_masked_snps", "value": str(n_aut_masked), "detail": "MHC chr6:25-35Mb & chr8:7-13Mb removed"},
        {"section": "stage2_snps", "item": "retained_polymorphic_snps", "value": str(n_poly_keep), "detail": f"n_call>=50 & H_s>=0.02 (TV={n_tv_keep})"},
        {"section": "stage2_funnel", "item": "cross_site_pairs_total", "value": str(n_xsite_all), "detail": "1,090 primary genomes, distinct sites >=10 km"},
        {"section": "stage2_funnel", "item": "cross_site_pairs_tested", "value": str(n_xsite_tested), "detail": "ov_all>=3,000 & ov_tv>=600"},
        {"section": "stage2_funnel", "item": "baseline_distant_pairs", "value": str(int(bg_mask.sum())), "detail": f"distant Z_all SD={float(np.nanstd(za[bg_xv])):.3f}"},
        {"section": "stage2_funnel", "item": "left_tail_Z_le_neg4.43", "value": str(n_left_tail), "detail": "expected ~2.5 under N(0,1)"},
        {"section": "stage2_funnel", "item": "right_tail_Z_ge_4.43", "value": str(n_z443), "detail": "one-sided p=4.7e-6 screening cutoff"},
        {"section": "stage2_funnel", "item": "Z_ge_4.43_and_Ztv_ge_2.0", "value": str(n_z443_zt2), "detail": f"dual-_d={n_z443_zt2_bothd}, allele_sym_or_single_d_filtered={n_sym_filtered}, tiered={n_tiered}"},
        {"section": "stage2_funnel", "item": "exact_bonf_Z_ge_5.21_and_Ztv_ge_2.0", "value": str(n_z521_zt2), "detail": f"alpha=0.05/535547; tiered_clearing_5.21={n_tiered_z521} (5/5 Tier1 + 3 Tier2)"},
        {"section": "aadr_vk20_wes056", "item": "segment_ratio_all", "value": f"{rat_all:.4f} +/- {se_all:.4f}", "detail": f"n_in={n_in_a}, n_out={n_out_a}; Z_vs_VK20_null({len(vk_null)})={z_vs_vk:.2f}, Z_vs_wes056_null({len(wes_null)})={z_vs_wes:.2f}"},
        {"section": "aadr_vk20_wes056", "item": "segment_ratio_tv", "value": f"{rat_tv:.4f} +/- {se_tv:.4f}", "detail": f"n_in={n_in_t}, n_out={n_out_t}"},
    ]

    # Within-site Rumin 4-individual matrix (PCA0244, PCA0245, PCA0246, PCA0247)
    rumin_ids = ["PCA0244.SG", "PCA0245.SG", "PCA0246.SG", "PCA0247.SG"]
    for a_i in range(len(rumin_ids)):
        for b_i in range(a_i + 1, len(rumin_ids)):
            ga_id, gb_id = rumin_ids[a_i], rumin_ids[b_i]
            if ga_id not in gid_to_idx or gb_id not in gid_to_idx:
                continue
            ia, ib = gid_to_idx[ga_id], gid_to_idx[gb_id]
            rdc = float(Rdc_all[ia, ib])
            rdct = float(Rdc_tv[ia, ib])
            ov = int(ov_all[ia, ib])
            ovt = int(ov_tv[ia, ib])
            se_c = rdc / math.sqrt(max(1.0, float(mis_all[ia, ib])))
            rows.append({
                "section": "rumin_within_site",
                "item": f"{ga_id[:-3]} x {gb_id[:-3]}",
                "value": f"{rdc:.4f} +/- {se_c:.4f}",
                "detail": f"ov_all={ov}, Rdc_tv={rdct:.4f} (ov_tv={ovt})",
            })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT / "stage2_pair_funnel_and_rumin_aadr.tsv", sep="\t", index=False)
    print(out_df.to_string(index=False), flush=True)


# ---------------------------------------------------------------------------
# 4. Direct PRJEB48333 chromosome X raw-read mixture & run-stratified test
# ---------------------------------------------------------------------------
def run_polish_chrx_read_mixture() -> None:
    print("\n[4/4] Fetching PRJEB48333 chrX slices (~66 MB total) and running male X read-mixture test...", flush=True)
    slice_bams = {}
    for sid, url in POLISH_BAMS:
        bai_p = TMP_X / f"{sid}.bam.bai"
        dst = TMP_X / f"{sid}.chrX.bam"
        dst_bai = Path(str(dst) + ".bai")
        if not (dst.exists() and dst_bai.exists() and dst.stat().st_size > 500_000):
            cx = "chrX"
            for attempt in range(1, 6):
                if dst.exists():
                    dst.unlink()
                if dst_bai.exists():
                    dst_bai.unlink()
                if attempt > 1 or not (bai_p.exists() and bai_p.stat().st_size > 50_000):
                    if bai_p.exists():
                        bai_p.unlink()
                    run_cmd(["curl", "-sL", "--retry", "5", "--retry-delay", "3", "--retry-all-errors", "-o", str(bai_p), url + ".bai"])
                try:
                    hdr = run_cmd([SAMTOOLS, "view", "-H", url])
                    cx = "chrX" if "SN:chrX\t" in hdr else "X"
                    run_cmd([SAMTOOLS, "view", "-b", "-@", "2", "-o", str(dst), "-X", url, str(bai_p), cx])
                    run_cmd([SAMTOOLS, "index", str(dst)])
                    print(f"  Fetched {dst.name} ({dst.stat().st_size / 1e6:.1f} MB) on attempt {attempt}", flush=True)
                    break
                except RuntimeError as exc:
                    print(f"  {sid} chrX attempt {attempt}/5 failed: {str(exc).splitlines()[-1]}", flush=True)
                    if bai_p.exists():
                        bai_p.unlink()
                    if attempt == 5:
                        raise
                    time.sleep(4 * attempt)
        slice_bams[sid] = dst

    # Load 1000G Phase 3 non-PAR biallelic chrX SNPs (AF 0.05-0.95, 2,699,521-154,931,043, excluding 88.4-92.4 Mb)
    ref_vcf = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
    sites_pos, sites_ref, sites_alt, sites_h, sites_tv = [], [], [], [], []
    pos_to_sidx = {}
    for v in ref_vcf("X:2699521-154931043"):
        if len(v.ALT) != 1:
            continue
        p = v.POS
        if 88_400_000 <= p <= 92_400_000:
            continue
        ac, an = v.INFO.get("AC"), v.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if not (0.05 <= af <= 0.95):
            continue
        rb, ab = v.REF, v.ALT[0]
        idx = len(sites_pos)
        pos_to_sidx[p - 1] = idx
        sites_pos.append(p)
        sites_ref.append(rb)
        sites_alt.append(ab)
        sites_h.append(2.0 * af * (1.0 - af))
        sites_tv.append((rb + ab) not in ("AG", "GA", "CT", "TC"))
    ref_vcf.close()
    n_sites = len(sites_pos)
    sites_pos = np.array(sites_pos, dtype=np.int64)
    sites_h = np.array(sites_h, dtype=np.float64)
    sites_tv = np.array(sites_tv, dtype=bool)
    print(f"  Loaded {n_sites:,} non-PAR chrX SNPs ({int(sites_tv.sum()):,} TV)", flush=True)

    sids = [s for s, _ in POLISH_BAMS]
    ref_cnt = {s: np.zeros(n_sites, dtype=np.uint16) for s in sids}
    alt_cnt = {s: np.zeros(n_sites, dtype=np.uint16) for s in sids}
    run_counts_all = {s: Counter() for s in sids}
    # For PCA0386, also store per-run ref/alt counts at covered sites
    pca386_runs = defaultdict(lambda: [np.zeros(n_sites, dtype=np.uint16), np.zeros(n_sites, dtype=np.uint16)])

    for sid in sids:
        with pysam.AlignmentFile(str(slice_bams[sid]), "rb") as bf:
            cx = "chrX" if "chrX" in bf.references else "X"
            for r in bf.fetch(cx):
                if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 30:
                    continue
                qname = r.query_name or ""
                parts = qname.split(":")
                run_key = ":".join(parts[:4]) if len(parts) >= 4 else parts[0]
                run_counts_all[sid][run_key] += 1
                seq = r.query_sequence
                quals = r.query_qualities
                if seq is None or quals is None:
                    continue
                rlen_q = len(seq)
                if rlen_q <= 10:
                    continue
                for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                    if qpos < 5 or qpos >= rlen_q - 5:
                        continue
                    if quals[qpos] < 30:
                        continue
                    si = pos_to_sidx.get(rpos)
                    if si is None:
                        continue
                    b = seq[qpos].upper()
                    if b == sites_ref[si]:
                        ref_cnt[sid][si] += 1
                        if sid == "PCA0386":
                            pca386_runs[run_key][0][si] += 1
                    elif b == sites_alt[si]:
                        alt_cnt[sid][si] += 1
                        if sid == "PCA0386":
                            pca386_runs[run_key][1][si] += 1

    def pair_chrx_stat(r1: np.ndarray, a1: np.ndarray, r2: np.ndarray, a2: np.ndarray, mask: np.ndarray | None = None):
        n1 = r1.astype(np.float64) + a1.astype(np.float64)
        n2 = r2.astype(np.float64) + a2.astype(np.float64)
        ok = (n1 >= 1) & (n2 >= 1)
        if mask is not None:
            ok &= mask
        if int(ok.sum()) == 0:
            return float("nan"), float("nan"), 0
        p1 = a1[ok] / n1[ok]
        p2 = a2[ok] / n2[ok]
        d = p1 * (1.0 - p2) + (1.0 - p1) * p2
        h = sites_h[ok]
        est = float(d.sum() / h.sum())
        # Delete-one 5 Mb block jackknife SE
        blks = sites_pos[ok] // 5_000_000
        ublks = np.unique(blks)
        if ublks.size < 3:
            return est, float("nan"), int(ok.sum())
        sd_tot, sh_tot = float(d.sum()), float(h.sum())
        jk = []
        for bk in ublks:
            mb = (blks == bk)
            sh_b = sh_tot - float(h[mb].sum())
            if sh_b > 0:
                jk.append((sd_tot - float(d[mb].sum())) / sh_b)
        jk = np.array(jk)
        nb = jk.size
        se = float(math.sqrt(((nb - 1.0) / nb) * np.sum((jk - jk.mean()) ** 2)))
        return est, se, int(ok.sum())

    mix_rows = []
    # All 10 male pairs
    for i in range(len(sids)):
        for j in range(i + 1, len(sids)):
            s1, s2 = sids[i], sids[j]
            ea, sea, na = pair_chrx_stat(ref_cnt[s1], alt_cnt[s1], ref_cnt[s2], alt_cnt[s2])
            et, set_, nt = pair_chrx_stat(ref_cnt[s1], alt_cnt[s1], ref_cnt[s2], alt_cnt[s2], sites_tv)
            mix_rows.append({
                "check_type": "pairwise_chrX_mismatch",
                "target": f"{s1} x {s2}",
                "n_sites_all": na,
                "stat_all": round(ea, 4),
                "se_all": round(sea, 4),
                "n_sites_tv": nt,
                "stat_tv": round(et, 4),
                "se_tv": round(set_, 4),
                "detail": "5Mb block-jackknife SE",
            })

    # Within-library X-chromosome read discordance (2c(1-c) of unrelated level)
    for s in sids:
        rc, ac = ref_cnt[s].astype(np.float64), alt_cnt[s].astype(np.float64)
        tot = rc + ac
        ok = tot >= 2
        d = (2.0 * rc[ok] * ac[ok]) / (tot[ok] * (tot[ok] - 1.0))
        h = sites_h[ok]
        est = float(d.sum() / h.sum())
        blks = sites_pos[ok] // 5_000_000
        ublks = np.unique(blks)
        sd_tot, sh_tot = float(d.sum()), float(h.sum())
        jk = np.array([(sd_tot - float(d[blks == bk].sum())) / (sh_tot - float(h[blks == bk].sum())) for bk in ublks if (sh_tot - float(h[blks == bk].sum())) > 0])
        se = float(math.sqrt(((jk.size - 1.0) / jk.size) * np.sum((jk - jk.mean()) ** 2))) if jk.size >= 3 else float("nan")
        mix_rows.append({
            "check_type": "within_library_chrX_discordance",
            "target": s,
            "n_sites_all": int(ok.sum()),
            "stat_all": round(est, 4),
            "se_all": round(se, 4),
            "n_sites_tv": int((ok & sites_tv).sum()),
            "stat_tv": round(float((d[sites_tv[ok]].sum() / h[sites_tv[ok]].sum())) if (ok & sites_tv).sum() > 0 else float("nan"), 4),
            "se_tv": float("nan"),
            "detail": "normalized by sum 2p(1-p); ~2c(1-c)*unrelated",
        })

    # 20 Mb bin profiles for PCA0333 x PCA0386 and PCA0244 x PCA0246
    for s1, s2 in [("PCA0333", "PCA0386"), ("PCA0244", "PCA0246")]:
        for b0 in range(0, 160, 20):
            bm = (sites_pos >= b0 * 1_000_000) & (sites_pos < (b0 + 20) * 1_000_000)
            ea, sea, na = pair_chrx_stat(ref_cnt[s1], alt_cnt[s1], ref_cnt[s2], alt_cnt[s2], bm)
            if na >= 20:
                mix_rows.append({
                    "check_type": "chrX_20Mb_bin",
                    "target": f"{s1} x {s2} [{b0}-{b0+20}Mb]",
                    "n_sites_all": na,
                    "stat_all": round(ea, 4),
                    "se_all": round(sea, 4) if not math.isnan(sea) else float("nan"),
                    "n_sites_tv": 0,
                    "stat_tv": float("nan"),
                    "se_tv": float("nan"),
                    "detail": "20 Mb genomic bin",
                })

    mix_df = pd.DataFrame(mix_rows)
    mix_df.to_csv(OUT / "c23_chrx_read_mixture.tsv", sep="\t", index=False)
    print(mix_df[mix_df["check_type"] != "chrX_20Mb_bin"].to_string(index=False), flush=True)

    # Sequencing-run stratification for PCA0386 + flowcell inventory across all 5 libraries
    run_rows = []
    for rkey, (rc, ac) in sorted(pca386_runs.items(), key=lambda x: -int((x[1][0] + x[1][1]).sum())):
        n_cov = int(((rc + ac) >= 1).sum())
        if n_cov < 50:
            continue
        e333, se333, n333 = pair_chrx_stat(rc, ac, ref_cnt["PCA0333"], alt_cnt["PCA0333"])
        e244, se244, n244 = pair_chrx_stat(rc, ac, ref_cnt["PCA0244"], alt_cnt["PCA0244"])
        run_rows.append({
            "section": "PCA0386_run_stratum",
            "sample_id": "PCA0386",
            "run_group": rkey,
            "n_chrX_reads": run_counts_all["PCA0386"][rkey],
            "n_sites_vs_PCA0333": n333,
            "mismatch_vs_PCA0333": round(e333, 4),
            "se_vs_PCA0333": round(se333, 4) if not math.isnan(se333) else float("nan"),
            "n_sites_vs_PCA0244": n244,
            "mismatch_vs_PCA0244": round(e244, 4),
            "se_vs_PCA0244": round(se244, 4) if not math.isnan(se244) else float("nan"),
        })
    for sid in sids:
        for rkey, cnt in run_counts_all[sid].most_common(6):
            if cnt < 100:
                continue
            run_rows.append({
                "section": "library_flowcell_lane",
                "sample_id": sid,
                "run_group": rkey,
                "n_chrX_reads": cnt,
                "n_sites_vs_PCA0333": 0,
                "mismatch_vs_PCA0333": float("nan"),
                "se_vs_PCA0333": float("nan"),
                "n_sites_vs_PCA0244": 0,
                "mismatch_vs_PCA0244": float("nan"),
                "se_vs_PCA0244": float("nan"),
            })
    run_df = pd.DataFrame(run_rows)
    run_df.to_csv(OUT / "c23_chrx_run_stratified.tsv", sep="\t", index=False)
    print("\n=== SEQUENCING RUN / FLOWCELL AUDIT ===", flush=True)
    print(run_df.to_string(index=False), flush=True)

    # Clean up temporary chrX slices immediately
    shutil.rmtree(TMP_X, ignore_errors=True)
    print(f"  Cleaned temporary slice dir {TMP_X}.", flush=True)


def main() -> None:
    import sys
    t0 = time.time()
    if "--only-chrx" not in sys.argv:
        run_gene_drop_pedigree_posterior()
        run_trio_phasing_by_segment()
        run_aadr_funnel_and_rumin_checks()
    run_polish_chrx_read_mixture()
    print(f"\nCompleted all review-revision tracked checks in {(time.time() - t0) / 60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
