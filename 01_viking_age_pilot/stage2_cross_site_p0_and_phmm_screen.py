#!/usr/bin/env python3
"""
Pilot 1 (Viking-Age Cross-Site Kinship Screen) — Stage 2 (v6 Calibrated Engine, ~65s):
Ascertainment-invariant, double-centered, LD-thinned, posterior-stitched, allele-symmetry-verified
cross-site kinship & IBD1 screen across AADR v66.p1 2M pseudo-haploid genotypes.

Key safeguards & gates:
  1. Per-SNP heterozygosity H_s = 2*f_s*(1-f_s) >= 0.02 across PRIMARY individuals (MHC &
     chr8p23 masked) eliminates 1240K/Twist/2M-shotgun ascertainment bias.
  2. Double-centered mismatch ratios Rdc(i,j) = R(i,j) / (b[i]*b[j]/med) neutralize individual
     reference/damage bias (e.g., PMDtools _d.SG libraries) and ROH/drift shifts.
  3. Comprehensive multi-regime candidate queueing (~2,000 cross-site pairs, ~20s in C):
       - TRIG_ZDC: all clean pairs with Z_all >= 3.0 & Rdc_tv <= 0.94
       - TRIG_LOWR: all clean pairs with Rdc_all <= 0.92 & Rdc_tv <= 0.93 (ultra-low-cov kin)
       - TRIG_CHRDROP: top 1,200 pairs by drift-immune 3-chr drop score (3rd-5th deg IBD)
  4. C-accelerated LD-thinned (>=0.035 cM) per-SNP-H_s 2-state pseudo-haploid IBD1 HMM with
     p85-clamped (>=0.95*es) background & <=2.0 cM posterior stitching on ALL SNPs and TV-only.
  5. Physics-based allele-symmetry forensic check (k1_alt AND k1_ref computed both genome-wide
     and strictly inside called IBD1 tracts) eliminates reference-bias (k1_alt <= 0) and
     PMDtools alt-bias (k1_ref <= 0) artifacts.
  6. Dual empirical negative-control gates:
       - Gate 3a: 200 random distant pairs (ov_all >= 10k, >= 1,000 km)
       - Gate 3b: 200 random distant low-coverage pairs (3k <= ov_all < 12k, >= 1,000 km)
"""
from __future__ import annotations

import csv
import ctypes
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

NPZ_PATH = Path(os.environ.get("VIKING_NPZ", str(WORK / "viking_aadr_2m.npz")))
ROSTER_PATH = Path(os.environ.get("VIKING_ROSTER", str(OUT / "viking_roster.tsv")))
SNP_PATH = Path(os.environ["AADR_2M_SNP"])

MIN_HS = 0.02
LD_THIN_CM_ALL = 0.035
LD_THIN_CM_TV = 0.035
STITCH_GAP_CM = 2.0

C_HMM_SRC = r"""
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

double phmm_chr_hs(
    int n,
    const double *cm,
    const float *d,
    const float *hs,
    double scale,
    double lam01,
    double lam10,
    double pi1,
    float *post1_out
) {
    if (n <= 0) return 0.0;

    double *a0 = (double *)malloc((size_t)n * sizeof(double));
    double *a1 = (double *)malloc((size_t)n * sizeof(double));
    double *em0_arr = (double *)malloc((size_t)n * sizeof(double));
    double *em1_arr = (double *)malloc((size_t)n * sizeof(double));
    if (!a0 || !a1 || !em0_arr || !em1_arr) {
        free(a0); free(a1); free(em0_arr); free(em1_arr);
        return 0.0;
    }

    double ll_ibd0 = 0.0;
    double ll_hmm = 0.0;

    for (int i = 0; i < n; ++i) {
        double e0 = scale * (double)hs[i];
        if (e0 < 0.005) e0 = 0.005;
        if (e0 > 0.495) e0 = 0.495;
        double e1 = 0.75 * e0;

        float di = d[i];
        double em0, em1;
        if (di > 0.75f) {
            em0 = log(e0);
            em1 = log(e1);
        } else if (di < 0.25f) {
            em0 = log(1.0 - e0);
            em1 = log(1.0 - e1);
        } else {
            em0 = 0.5 * (log(e0) + log(1.0 - e0));
            em1 = 0.5 * (log(e1) + log(1.0 - e1));
        }
        em0_arr[i] = em0;
        em1_arr[i] = em1;
        ll_ibd0 += em0;

        if (i == 0) {
            double p0 = log(1.0 - pi1) + em0;
            double p1 = log(pi1) + em1;
            double mx = (p0 > p1) ? p0 : p1;
            double s0 = exp(p0 - mx), s1 = exp(p1 - mx);
            double z = s0 + s1;
            a0[0] = s0 / z;
            a1[0] = s1 / z;
            ll_hmm += mx + log(z);
        } else {
            double dm = (cm[i] - cm[i - 1]) * 0.01;
            if (dm < 1e-6) dm = 1e-6;
            if (dm > 0.5) dm = 0.5;
            double t01 = 1.0 - exp(-lam01 * dm);
            double t10 = 1.0 - exp(-lam10 * dm);
            if (t01 < 1e-12) t01 = 1e-12;
            if (t10 < 1e-12) t10 = 1e-12;
            double t00 = 1.0 - t01;
            double t11 = 1.0 - t10;

            double f0 = a0[i - 1] * t00 + a1[i - 1] * t10;
            double f1 = a0[i - 1] * t01 + a1[i - 1] * t11;
            double lp0 = log(f0) + em0;
            double lp1 = log(f1) + em1;
            double mx = (lp0 > lp1) ? lp0 : lp1;
            double s0 = exp(lp0 - mx), s1 = exp(lp1 - mx);
            double z = s0 + s1;
            a0[i] = s0 / z;
            a1[i] = s1 / z;
            ll_hmm += mx + log(z);
        }
    }

    double b0 = 1.0, b1 = 1.0;
    post1_out[n - 1] = (float)a1[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        double dm = (cm[i + 1] - cm[i]) * 0.01;
        if (dm < 1e-6) dm = 1e-6;
        if (dm > 0.5) dm = 0.5;
        double t01 = 1.0 - exp(-lam01 * dm);
        double t10 = 1.0 - exp(-lam10 * dm);
        if (t01 < 1e-12) t01 = 1e-12;
        if (t10 < 1e-12) t10 = 1e-12;
        double t00 = 1.0 - t01;
        double t11 = 1.0 - t10;

        double em0 = em0_arr[i + 1], em1 = em1_arr[i + 1];
        double mx = (em0 > em1) ? em0 : em1;
        double e0v = exp(em0 - mx), e1v = exp(em1 - mx);

        double nb0 = t00 * e0v * b0 + t01 * e1v * b1;
        double nb1 = t10 * e0v * b0 + t11 * e1v * b1;
        double bz = nb0 + nb1;
        if (bz > 0.0) { b0 = nb0 / bz; b1 = nb1 / bz; }
        double p0 = a0[i] * b0;
        double p1 = a1[i] * b1;
        double pz = p0 + p1;
        post1_out[i] = (pz > 0.0) ? (float)(p1 / pz) : 0.0f;
    }

    free(a0); free(a1); free(em0_arr); free(em1_arr);
    return ll_hmm - ll_ibd0;
}

int greedy_thin_cm(int n, const double *cm, double min_gap_cm, int *keep_idx_out) {
    if (n <= 0) return 0;
    int m = 0;
    double last = -1e9;
    for (int i = 0; i < n; ++i) {
        if (cm[i] - last >= min_gap_cm) {
            keep_idx_out[m++] = i;
            last = cm[i];
        }
    }
    return m;
}
"""


def compile_hmm() -> ctypes.CDLL:
    c_path = WORK / "phmm_chr_v6.c"
    so_path = WORK / "libphmm_chr_v6.so"
    c_path.write_text(C_HMM_SRC)
    subprocess.run(["gcc", "-O3", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    lib = ctypes.CDLL(str(so_path))
    lib.phmm_chr_hs.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_float),
    ]
    lib.phmm_chr_hs.restype = ctypes.c_double
    lib.greedy_thin_cm.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.greedy_thin_cm.restype = ctypes.c_int
    return lib


def norm_loc(s: str) -> str:
    return "".join(ch for ch in s.lower().split("(")[0] if ch.isalnum())


def parse_aadr_rel_pairs(roster: list[dict]) -> set[tuple[str, str]]:
    pairs = set()
    mid_set = {r["master_id"] for r in roster}
    gid_base_to_mid = {r["genetic_id"].split(".")[0]: r["master_id"] for r in roster}
    for r in roster:
        fam = r["aadr_family_rel"]
        if not fam or fam in ("..", "n/a", "n/a (no relatives detected)"):
            continue
        m_self = r["master_id"]
        for tok in fam.replace(",", " ").replace(";", " ").split():
            parts = tok.split(":")
            ids = []
            for p in parts:
                p_clean = p.strip().strip("()")
                if p_clean in mid_set:
                    ids.append(p_clean)
                elif p_clean in gid_base_to_mid:
                    ids.append(gid_base_to_mid[p_clean])
            if len(ids) >= 2:
                for a in range(len(ids)):
                    for b in range(a + 1, len(ids)):
                        if ids[a] != ids[b]:
                            pairs.add(tuple(sorted((ids[a], ids[b]))))
            elif len(ids) == 1 and ids[0] != m_self:
                pairs.add(tuple(sorted((m_self, ids[0]))))
    return pairs


def alt_ref_k1(ga: np.ndarray, gb: np.ndarray, f: np.ndarray) -> tuple[float, float]:
    """Compute k1 independently from alt/alt (2,2) and ref/ref (0,0) excess sharing."""
    denom = float(np.sum(f * (1.0 - f)))
    if denom < 1e-6:
        return 0.0, 0.0
    k1_alt = 2.0 * (float(np.sum((ga == 2) & (gb == 2))) - float(np.sum(f * f))) / denom
    k1_ref = 2.0 * (float(np.sum((ga == 0) & (gb == 0))) - float(np.sum((1.0 - f) * (1.0 - f)))) / denom
    return k1_alt, k1_ref


def extract_stitched_tracts(
    c: int,
    mode: str,
    cm_c: np.ndarray,
    d_c: np.ndarray,
    ga_c: np.ndarray,
    gb_c: np.ndarray,
    f_c: np.ndarray,
    hs_c: np.ndarray,
    post1: np.ndarray,
    sc: float,
    min_cm: float,
    min_snps: int,
    min_llr: float,
    stitch_gap: float = STITCH_GAP_CM,
) -> list[dict]:
    n = cm_c.size
    raw_runs: list[tuple[int, int]] = []
    in_run = False
    rs = 0
    for k in range(n + 1):
        st = (post1[k] >= 0.50) if k < n else False
        if st and not in_run:
            in_run = True
            rs = k
        elif (not st) and in_run:
            in_run = False
            raw_runs.append((rs, k - 1))
    if not raw_runs:
        return []

    merged: list[tuple[int, int]] = [raw_runs[0]]
    for rs, re in raw_runs[1:]:
        prs, pre = merged[-1]
        if float(cm_c[rs] - cm_c[pre]) <= stitch_gap:
            merged[-1] = (prs, re)
        else:
            merged.append((rs, re))

    e0_v = np.clip(sc * hs_c.astype(np.float64), 0.005, 0.495)
    e1_v = 0.75 * e0_v
    tracts = []
    for rs, re in merged:
        length = float(cm_c[re] - cm_c[rs])
        ns = re - rs + 1
        if length < min_cm or ns < min_snps:
            continue
        seg_d = d_c[rs : re + 1].astype(np.float64)
        seg_e0 = e0_v[rs : re + 1]
        seg_e1 = e1_v[rs : re + 1]
        obs_r = float(seg_d.sum() / max(1e-6, seg_e0.sum()))
        t_llr = float(
            np.sum(
                seg_d * (np.log(seg_e1) - np.log(seg_e0))
                + (1.0 - seg_d) * (np.log(1.0 - seg_e1) - np.log(1.0 - seg_e0))
            )
        )
        mean_p1 = float(post1[rs : re + 1].mean())
        k1a, k1r = alt_ref_k1(ga_c[rs : re + 1], gb_c[rs : re + 1], f_c[rs : re + 1])
        if t_llr >= min_llr and mean_p1 >= 0.65:
            tracts.append({
                "mode": mode,
                "chrom": c,
                "start_cm": round(float(cm_c[rs]), 2),
                "end_cm": round(float(cm_c[re]), 2),
                "len_cm": round(length, 2),
                "n_snps": ns,
                "obs_R": round(obs_r, 4),
                "k1_alt": round(k1a, 3),
                "k1_ref": round(k1r, 3),
                "scale_bg": round(sc, 4),
                "tract_llr": round(t_llr, 2),
                "mean_post1": round(mean_p1, 4),
            })
    return tracts


def run_pair_hmm(
    lib: ctypes.CDLL,
    gi: np.ndarray,
    gj: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    cm_arr: np.ndarray,
    f_arr: np.ndarray,
    hs_arr: np.ndarray,
    is_tv: np.ndarray,
    scale_all: float,
    scale_tv: float,
    ov_tv_total: int,
    lam01: float = 0.35,
    lam10: float = 3.5,
    pi1: float = 0.04,
) -> tuple[dict, list[dict]]:
    # Coverage-adaptive TV tract SNP minimum (keeps >=14 for high cov, relaxes down to 6 for ultra-low cov)
    min_snps_tv = max(6, min(14, int(ov_tv_total // 400)))
    res = {}
    all_tracts = []

    # Genome-wide alt/ref k1 on all & TV
    m_all = (gi != 3) & (gj != 3)
    k1a_gw_all, k1r_gw_all = alt_ref_k1(gi[m_all], gj[m_all], f_arr[m_all])
    m_tv = m_all & is_tv
    k1a_gw_tv, k1r_gw_tv = alt_ref_k1(gi[m_tv], gj[m_tv], f_arr[m_tv])
    res["k1_alt_gw_all"] = round(k1a_gw_all, 4)
    res["k1_ref_gw_all"] = round(k1r_gw_all, 4)
    res["k1_alt_gw_tv"] = round(k1a_gw_tv, 4)
    res["k1_ref_gw_tv"] = round(k1r_gw_tv, 4)

    for mode, tv_only, sc, thin_cm, min_cm, min_snps, min_llr in [
        ("all", False, scale_all, LD_THIN_CM_ALL, 12.0, 30, 5.0),
        ("tv", True, scale_tv, LD_THIN_CM_TV, 12.0, min_snps_tv, 3.0),
    ]:
        total_llr = 0.0
        total_ibd_cm = 0.0
        max_tract_cm = 0.0
        n_tracts = 0
        n_tracts_20 = 0
        post_ibd_cm = 0.0
        chr_ibd_fracs = []
        tracts_mode = []
        # Accumulate pooled alt/ref k1 across called tracts
        tr_ga, tr_gb, tr_f = [], [], []

        for c, s, e in chr_slices:
            a = gi[s:e]
            b = gj[s:e]
            mask = (a != 3) & (b != 3)
            if tv_only:
                mask &= is_tv[s:e]
            idx = np.flatnonzero(mask)
            n0 = int(idx.size)
            if n0 < 15:
                continue
            cm_full = np.ascontiguousarray(cm_arr[s:e][idx], dtype=np.float64)
            keep_buf = np.empty(n0, dtype=np.int32)
            n = int(
                lib.greedy_thin_cm(
                    n0,
                    cm_full.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    float(thin_cm),
                    keep_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                )
            )
            if n < 15:
                continue
            kidx = idx[keep_buf[:n]]
            cm_c = np.ascontiguousarray(cm_arr[s:e][kidx], dtype=np.float64)
            f_c = f_arr[s:e][kidx]
            hs_c = np.ascontiguousarray(hs_arr[s:e][kidx], dtype=np.float32)
            ga_c = a[kidx]
            gb_c = b[kidx]
            xa = ga_c.astype(np.float32) * 0.5
            xb = gb_c.astype(np.float32) * 0.5
            d_c = np.ascontiguousarray(xa + xb - 2.0 * xa * xb, dtype=np.float32)

            post1 = np.empty(n, dtype=np.float32)
            llr_c = float(
                lib.phmm_chr_hs(
                    n,
                    cm_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    d_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    hs_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    float(sc),
                    float(lam01),
                    float(lam10),
                    float(pi1),
                    post1.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                )
            )
            total_llr += llr_c
            if n > 1:
                dcm = np.diff(cm_c)
                chr_len = float(cm_c[-1] - cm_c[0])
                p_mid = 0.5 * (post1[:-1] + post1[1:])
                p_cm = float(np.sum(dcm * p_mid))
                post_ibd_cm += p_cm
                if chr_len >= 20.0:
                    chr_ibd_fracs.append(p_cm / chr_len)

            trs = extract_stitched_tracts(
                c, mode, cm_c, d_c, ga_c, gb_c, f_c, hs_c, post1, sc, min_cm, min_snps, min_llr
            )
            for tr in trs:
                n_tracts += 1
                if tr["len_cm"] >= 20.0:
                    n_tracts_20 += 1
                total_ibd_cm += tr["len_cm"]
                if tr["len_cm"] > max_tract_cm:
                    max_tract_cm = tr["len_cm"]
                tracts_mode.append(tr)
                in_tr = (cm_c >= tr["start_cm"] - 1e-6) & (cm_c <= tr["end_cm"] + 1e-6)
                tr_ga.append(ga_c[in_tr])
                tr_gb.append(gb_c[in_tr])
                tr_f.append(f_c[in_tr])

        if tr_ga:
            tk1a, tk1r = alt_ref_k1(np.concatenate(tr_ga), np.concatenate(tr_gb), np.concatenate(tr_f))
        else:
            tk1a, tk1r = 0.0, 0.0

        res[f"llr_{mode}"] = round(total_llr, 2)
        res[f"ibd_cm_{mode}"] = round(total_ibd_cm, 2)
        res[f"post_cm_{mode}"] = round(post_ibd_cm, 2)
        res[f"max_tract_{mode}"] = round(max_tract_cm, 2)
        res[f"n_tracts_{mode}"] = n_tracts
        res[f"n_tracts20_{mode}"] = n_tracts_20
        res[f"tract_k1_alt_{mode}"] = round(tk1a, 3)
        res[f"tract_k1_ref_{mode}"] = round(tk1r, 3)
        if mode == "all":
            res["min_chr_post1"] = round(min(chr_ibd_fracs), 4) if chr_ibd_fracs else 0.0
            res["max_chr_post1"] = round(max(chr_ibd_fracs), 4) if chr_ibd_fracs else 0.0
            res["n_chr_hi_post1"] = sum(1 for x in chr_ibd_fracs if x >= 0.35)
            res["n_chr_lo_post1"] = sum(1 for x in chr_ibd_fracs if x <= 0.10)
        all_tracts.extend(tracts_mode)
    return res, all_tracts


def main() -> None:
    t0 = time.time()
    print("=== Pilot 1 Stage 2 (v5 Definitive): Viking-Age Cross-Site Kinship Screen ===", flush=True)

    roster = []
    with ROSTER_PATH.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["idx"] = int(row["idx"])
            row["snps_1240k"] = int(row["snps_1240k"])
            row["date_ce"] = float(row["date_ce"])
            try:
                row["lat_f"] = float(row["lat"])
            except Exception:
                row["lat_f"] = float("nan")
            try:
                row["lon_f"] = float(row["lon"])
            except Exception:
                row["lon_f"] = float("nan")
            row["loc_norm"] = norm_loc(row["locality"])
            row["is_dmg_restricted"] = "_d." in row["genetic_id"] or row["genetic_id"].endswith("_d")
            roster.append(row)
    n_ind = len(roster)
    prim_idx = [r["idx"] for r in roster if r["role"] == "PRIMARY"]
    self_idx = [r["idx"] for r in roster if r["role"] == "SELF_CTRL"]
    print(f"Loaded roster: {n_ind} rows ({len(prim_idx)} PRIMARY + {len(self_idx)} SELF_CTRL)", flush=True)

    aut_idx, aut_chr, aut_cm, aut_tv = [], [], [], []
    n_masked_ld = 0
    with SNP_PATH.open("r", encoding="utf-8") as f:
        for sidx, line in enumerate(f):
            p = line.split()
            if len(p) < 6:
                continue
            c = int(p[1])
            if 1 <= c <= 22:
                bp = int(float(p[3]))
                if (c == 6 and 25_000_000 <= bp <= 35_000_000) or (c == 8 and 7_000_000 <= bp <= 13_000_000):
                    n_masked_ld += 1
                    continue
                aut_idx.append(sidx)
                aut_chr.append(c)
                aut_cm.append(float(p[2]) * 100.0)
                aut_tv.append((p[4] + p[5]) not in ("AG", "GA", "CT", "TC"))
    aut_idx = np.array(aut_idx, dtype=np.int64)
    aut_chr = np.array(aut_chr, dtype=np.int16)
    aut_cm = np.array(aut_cm, dtype=np.float64)
    aut_tv = np.array(aut_tv, dtype=bool)
    n_aut_raw = aut_idx.size

    with np.load(str(NPZ_PATH), allow_pickle=True) as z:
        packed = z["packed_mat"]
        gids_npz = [str(x) for x in z["genetic_id"]]
    assert len(gids_npz) == n_ind and all(gids_npz[i] == roster[i]["genetic_id"] for i in range(n_ind))

    rlen = packed.shape[1]
    G_raw = np.empty((n_ind, n_aut_raw), dtype=np.uint8)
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
    keep_snp = (~np.isnan(H_raw)) & (H_raw >= MIN_HS)

    G = np.ascontiguousarray(G_raw[:, keep_snp])
    del G_raw, Gp
    aut_chr = aut_chr[keep_snp]
    aut_cm = aut_cm[keep_snp]
    aut_tv = aut_tv[keep_snp]
    f_s = f_raw[keep_snp].astype(np.float64)
    H_s = H_raw[keep_snp].astype(np.float32)
    print(f"Retained polymorphic SNPs (H_s>={MIN_HS}, MHC/8p23 masked): {H_s.size:,} (TV: {int(aut_tv.sum()):,}) in {time.time() - t0:.1f}s", flush=True)

    chr_slices = []
    for c in range(1, 23):
        pos = np.flatnonzero(aut_chr == c)
        assert pos.size > 0 and pos[-1] - pos[0] + 1 == pos.size
        chr_slices.append((c, int(pos[0]), int(pos[-1]) + 1))

    # Exact all-pairs R_all, R_tv, and 22-chr R_chr
    t1 = time.time()
    ov_all = np.zeros((n_ind, n_ind), dtype=np.float32)
    mis_all = np.zeros((n_ind, n_ind), dtype=np.float32)
    exp_all = np.zeros((n_ind, n_ind), dtype=np.float32)
    ov_tv = np.zeros((n_ind, n_ind), dtype=np.float32)
    mis_tv = np.zeros((n_ind, n_ind), dtype=np.float32)
    exp_tv = np.zeros((n_ind, n_ind), dtype=np.float32)
    R_chr = np.full((22, n_ind, n_ind), np.nan, dtype=np.float32)
    exp_chr = np.zeros((22, n_ind, n_ind), dtype=np.float32)

    for ci, (c, s, e) in enumerate(chr_slices):
        Gc = G[:, s:e]
        Hc = H_s[s:e]
        M = (Gc != 3).astype(np.float32)
        X = np.where(Gc != 3, Gc.astype(np.float32) * 0.5, 0.0).astype(np.float32)
        ov_c = M @ M.T
        sx_c = X @ M.T
        mis_c = sx_c + sx_c.T - 2.0 * (X @ X.T)
        np.maximum(mis_c, 0.0, out=mis_c)
        exp_c = (M * Hc[None, :]) @ M.T
        ov_all += ov_c
        mis_all += mis_c
        exp_all += exp_c
        exp_chr[ci] = exp_c
        with np.errstate(divide="ignore", invalid="ignore"):
            R_chr[ci] = np.where(exp_c >= 30.0, mis_c / exp_c, np.nan)

        tv_c = aut_tv[s:e]
        Mt, Xt, Ht = M[:, tv_c], X[:, tv_c], Hc[tv_c]
        ov_ct = Mt @ Mt.T
        sx_ct = Xt @ Mt.T
        mis_ct = sx_ct + sx_ct.T - 2.0 * (Xt @ Xt.T)
        np.maximum(mis_ct, 0.0, out=mis_ct)
        exp_ct = (Mt * Ht[None, :]) @ Mt.T
        ov_tv += ov_ct
        mis_tv += mis_ct
        exp_tv += exp_ct

    with np.errstate(divide="ignore", invalid="ignore"):
        R_all = np.where(exp_all > 0, mis_all / exp_all, np.nan)
        R_tv = np.where(exp_tv > 0, mis_tv / exp_tv, np.nan)
    print(f"Computed exact all/TV + 22-chr R matrices in {time.time() - t1:.1f}s.", flush=True)

    # Double-centering
    is_prim = np.array([r["role"] == "PRIMARY" for r in roster], dtype=bool)
    Ra_tmp = np.where(ov_all >= 3_000, R_all, np.nan)
    Rt_tmp = np.where(ov_tv >= 600, R_tv, np.nan)
    np.fill_diagonal(Ra_tmp, np.nan)
    np.fill_diagonal(Rt_tmp, np.nan)
    ba = np.nanmedian(Ra_tmp[:, is_prim], axis=1).astype(np.float64)
    bt = np.nanmedian(Rt_tmp[:, is_prim], axis=1).astype(np.float64)
    med_ba = float(np.nanmedian(ba[is_prim]))
    med_bt = float(np.nanmedian(bt[is_prim]))
    ba = np.where(np.isnan(ba), med_ba, ba)
    bt = np.where(np.isnan(bt), med_bt, bt)
    del Ra_tmp, Rt_tmp

    exp_scale_a = (ba[:, None] * ba[None, :]) / med_ba
    exp_scale_t = (bt[:, None] * bt[None, :]) / med_bt
    Rdc_all = R_all / exp_scale_a
    Rdc_tv = R_tv / exp_scale_t

    lats = np.array([r["lat_f"] for r in roster], dtype=np.float64)
    lons = np.array([r["lon_f"] for r in roster], dtype=np.float64)
    rlat, rlon = np.radians(lats), np.radians(lons)
    dlat, dlon = rlat[:, None] - rlat[None, :], rlon[:, None] - rlon[None, :]
    hav = np.sin(dlat / 2.0) ** 2 + np.cos(rlat)[:, None] * np.cos(rlat)[None, :] * np.sin(dlon / 2.0) ** 2
    dist_km = 2.0 * 6371.0 * np.arcsin(np.minimum(1.0, np.sqrt(np.maximum(0.0, hav))))

    loc_arr = np.array([r["loc_norm"] for r in roster], dtype=object)
    cnt_arr = np.array([r["country"] for r in roster], dtype=object)
    is_dmg = np.array([r["is_dmg_restricted"] for r in roster], dtype=bool)

    iu, ju = np.triu_indices(n_ind, k=1)
    both_prim = is_prim[iu] & is_prim[ju]
    same_loc = loc_arr[iu] == loc_arr[ju]
    same_cnt = cnt_arr[iu] == cnt_arr[ju]
    d_pair = dist_km[iu, ju]
    is_within = same_loc | (d_pair < 10.0)
    is_long = (~is_within) & ((d_pair >= 150.0) | ((~same_cnt) & ((d_pair >= 50.0) | np.isnan(d_pair))))
    is_xsite = ~is_within

    bg_mask = both_prim & is_long & (ov_all[iu, ju] >= 15_000) & (ov_tv[iu, ju] >= 3_000)
    rdc_med_a = float(np.nanmedian(Rdc_all[iu[bg_mask], ju[bg_mask]]))
    rdc_mad_a = float(np.nanmedian(np.abs(Rdc_all[iu[bg_mask], ju[bg_mask]] - rdc_med_a)))
    rdc_med_t = float(np.nanmedian(Rdc_tv[iu[bg_mask], ju[bg_mask]]))
    rdc_mad_t = float(np.nanmedian(np.abs(Rdc_tv[iu[bg_mask], ju[bg_mask]] - rdc_med_t)))
    print(f"Double-centered unrelated baseline: Rdc_all={rdc_med_a:.5f} (MAD={rdc_mad_a:.5f}), Rdc_tv={rdc_med_t:.5f} (MAD={rdc_mad_t:.5f})", flush=True)

    # Empirically calibrated variance-stabilized Z_all & Z_tv (remove double-counted sampling variance & rescale to unit distant MAD)
    valid_pair = (ov_all[iu, ju] >= 3_000) & (ov_tv[iu, ju] >= 600)
    xsite_valid_k = np.flatnonzero(both_prim & is_xsite & valid_pair)
    ii_xv, jj_xv = iu[xsite_valid_k], ju[xsite_valid_k]
    rdca_xv = Rdc_all[ii_xv, jj_xv]
    rdct_xv = Rdc_tv[ii_xv, jj_xv]
    bg_samp_a = float(np.nanmedian(0.65 / np.maximum(1.0, exp_all[iu[bg_mask], ju[bg_mask]])))
    bg_samp_t = float(np.nanmedian(0.65 / np.maximum(1.0, exp_tv[iu[bg_mask], ju[bg_mask]])))
    var_bio_a = max(0.0, (1.4826 * rdc_mad_a) ** 2 - bg_samp_a)
    var_bio_t = max(0.0, (1.4826 * rdc_mad_t) ** 2 - bg_samp_t)
    raw_se_a_xv = np.sqrt(0.65 / np.maximum(1.0, exp_all[ii_xv, jj_xv]) + var_bio_a)
    raw_se_t_xv = np.sqrt(0.65 / np.maximum(1.0, exp_tv[ii_xv, jj_xv]) + var_bio_t)
    z_a_raw = (rdc_med_a - rdca_xv) / raw_se_a_xv
    z_t_raw = (rdc_med_t - rdct_xv) / raw_se_t_xv
    # Normalize Z scale strictly to empirical distant-pair unit MAD so Z ~ N(0,1)
    bg_xv_mask = is_long[xsite_valid_k] & (ov_all[ii_xv, jj_xv] >= 15_000) & (ov_tv[ii_xv, jj_xv] >= 3_000)
    z_scale_a = float(1.4826 * np.nanmedian(np.abs(z_a_raw[bg_xv_mask] - np.nanmedian(z_a_raw[bg_xv_mask]))))
    z_scale_t = float(1.4826 * np.nanmedian(np.abs(z_t_raw[bg_xv_mask] - np.nanmedian(z_t_raw[bg_xv_mask]))))
    z_a_xv = z_a_raw / max(0.5, z_scale_a)
    z_t_xv = z_t_raw / max(0.5, z_scale_t)
    print(f"Empirical Z calibration: z_scale_a={z_scale_a:.4f}, z_scale_t={z_scale_t:.4f} (post-scale distant Z_all SD={float(np.nanstd(z_a_xv[bg_xv_mask])):.3f})", flush=True)
    both_dmg_xv = is_dmg[ii_xv] & is_dmg[jj_xv]

    chr_drop_score_xv = np.zeros(xsite_valid_k.size, dtype=np.float32)
    chunk = 50_000
    for start in range(0, xsite_valid_k.size, chunk):
        end = min(start + chunk, xsite_valid_k.size)
        ii, jj = ii_xv[start:end], jj_xv[start:end]
        rc = R_chr[:, ii, jj]
        ec = exp_chr[:, ii, jj]
        hi = np.nanpercentile(rc, 75, axis=0)
        hi = np.where(np.isnan(hi), med_ba, hi)
        rel = rc / hi[None, :]
        se = np.sqrt(0.70 / np.maximum(1.0, ec))
        z_drop = np.where((ec >= 50.0) & (~np.isnan(rel)), (1.0 - rel) / np.maximum(se, 1e-4), 0.0)
        z_part = np.partition(z_drop, -3, axis=0)[-3:, :]
        chr_drop_score_xv[start:end] = np.sum(np.maximum(0.0, z_part), axis=0)

    # Queue comprehensive candidate set + Gates 1, 2, 3a, 3b
    aadr_fam_pairs = parse_aadr_rel_pairs(roster)
    to_score: dict[tuple[int, int], set[str]] = {}

    def add_pair(i: int, j: int, tag: str) -> None:
        a, b = (i, j) if i < j else (j, i)
        if (a, b) not in to_score:
            to_score[(a, b)] = set()
        to_score[(a, b)].add(tag)

    mid_to_prim = {r["master_id"]: r["idx"] for r in roster if r["role"] == "PRIMARY"}
    for s_i in self_idx:
        p_i = mid_to_prim.get(roster[s_i]["master_id"])
        if p_i is not None:
            add_pair(p_i, s_i, "GATE1_SELF")

    for ma, mb in sorted(aadr_fam_pairs):
        ia, ib = mid_to_prim.get(ma), mid_to_prim.get(mb)
        if ia is not None and ib is not None and ov_all[ia, ib] >= 3_000 and ov_tv[ia, ib] >= 600:
            add_pair(ia, ib, "GATE2_AADR_KIN")

    # Trigger 0 (Exhaustive Bonferroni guarantee): ALL clean cross-site pairs with Z_all >= 4.0!
    elig_bonf = np.flatnonzero((z_a_xv >= 4.0) & (~both_dmg_xv))
    print(f"  TRIG_BONF (ALL clean Z_all>=4.0): {elig_bonf.size}", flush=True)
    for pos in elig_bonf:
        add_pair(int(ii_xv[pos]), int(jj_xv[pos]), "TRIG_BONF")

    # Trigger 1: Strong Z_all >= 3.0 AND replicated TV drop (Rdc_tv <= 0.945 & Z_tv >= 1.8)
    elig_z = np.flatnonzero((z_a_xv >= 3.0) & (z_t_xv >= 1.8) & (rdct_xv <= 0.945) & (~both_dmg_xv))
    sel_z = elig_z[np.argsort(-z_a_xv[elig_z])[:500]]
    print(f"  TRIG_ZDC (Z_all>=3.0, Z_tv>=1.8, Rdc_tv<=0.945, clean): {sel_z.size}", flush=True)
    for pos in sel_z:
        add_pair(int(ii_xv[pos]), int(jj_xv[pos]), "TRIG_ZDC")

    # Trigger 2: Low Rdc on BOTH all & TV (Rdc_all<=0.92 & Rdc_tv<=0.93, catches ultra-low-cov kin!)
    elig_lowr = np.flatnonzero((rdca_xv <= 0.92) & (rdct_xv <= 0.93) & (~both_dmg_xv))
    sel_lowr = elig_lowr[np.argsort(np.maximum(rdca_xv[elig_lowr], rdct_xv[elig_lowr]))[:300]]
    print(f"  TRIG_LOWR (RdcA<=0.92 & RdcT<=0.93, clean): {sel_lowr.size}", flush=True)
    for pos in sel_lowr:
        add_pair(int(ii_xv[pos]), int(jj_xv[pos]), "TRIG_LOWR")

    # Trigger 3: Drift-immune 3-chromosome drop score (top 1,200 pairs with score>=5.5 & RdcT<=0.985)
    elig_drop = np.flatnonzero((chr_drop_score_xv >= 5.5) & (rdct_xv <= 0.985) & (~both_dmg_xv))
    sel_drop = elig_drop[np.argsort(-chr_drop_score_xv[elig_drop])[:1200]]
    print(f"  TRIG_CHRDROP (score>=5.5 & RdcT<=0.985, top<=1200): {sel_drop.size}", flush=True)
    for pos in sel_drop:
        add_pair(int(ii_xv[pos]), int(jj_xv[pos]), "TRIG_CHRDROP")

    # Gate 3a: 200 random distant pairs (ov_all >= 10k, >= 1,000 km)
    rng = np.random.default_rng(42)
    neg_hi = np.flatnonzero(
        both_prim & is_long & (~same_cnt) & (d_pair >= 1000.0)
        & (ov_all[iu, ju] >= 10_000) & (ov_tv[iu, ju] >= 2_000)
        & (~(is_dmg[iu] & is_dmg[ju]))
    )
    for k in rng.choice(neg_hi, size=min(200, neg_hi.size), replace=False):
        add_pair(int(iu[k]), int(ju[k]), "GATE3A_NEG_HI")

    # Gate 3b: 200 random distant LOW-COVERAGE pairs (3k <= ov_all < 12k, >= 1,000 km)
    neg_lo = np.flatnonzero(
        both_prim & is_long & (~same_cnt) & (d_pair >= 1000.0)
        & (ov_all[iu, ju] >= 3_000) & (ov_all[iu, ju] < 12_000) & (ov_tv[iu, ju] >= 600)
        & (~(is_dmg[iu] & is_dmg[ju]))
    )
    for k in rng.choice(neg_lo, size=min(200, neg_lo.size), replace=False):
        add_pair(int(iu[k]), int(ju[k]), "GATE3B_NEG_LO")

    # Gate 3c: 200 random SAME-COUNTRY cross-site pairs (ov_all >= 10k, testing regional ancestry specificity)
    neg_sc = np.flatnonzero(
        both_prim & is_xsite & same_cnt & (d_pair >= 20.0)
        & (ov_all[iu, ju] >= 10_000) & (ov_tv[iu, ju] >= 2_000)
        & (~(is_dmg[iu] & is_dmg[ju]))
    )
    for k in rng.choice(neg_sc, size=min(200, neg_sc.size), replace=False):
        add_pair(int(iu[k]), int(ju[k]), "GATE3C_NEG_SAME_COUNTRY")

    print(f"Total unique pairs queued for LD-thinned C HMM: {len(to_score)}", flush=True)

    lib = compile_hmm()
    t2 = time.time()
    scored_rows = []
    cand_tracts_all = []

    for (i, j), tags in sorted(to_score.items()):
        ri, rj = roster[i], roster[j]
        ova, ovt = int(ov_all[i, j]), int(ov_tv[i, j])
        ra, rt = float(R_all[i, j]), float(R_tv[i, j])
        rdca, rdct = float(Rdc_all[i, j]), float(Rdc_tv[i, j])
        es_a, es_t = float(exp_scale_a[i, j]), float(exp_scale_t[i, j])
        za = (rdc_med_a - rdca) / (math.sqrt(0.65 / max(1.0, float(exp_all[i, j])) + var_bio_a) * max(0.5, z_scale_a))
        zt = (rdc_med_t - rdct) / (math.sqrt(0.65 / max(1.0, float(exp_tv[i, j])) + var_bio_t) * max(0.5, z_scale_t))

        rc_ij = R_chr[:, i, j]
        valid_c = rc_ij[~np.isnan(rc_ij)]
        p85_r = float(np.percentile(valid_c, 85)) if valid_c.size >= 8 else es_a
        sc_all = float(np.clip(p85_r, 0.95 * es_a, 1.15 * es_a))
        sc_tv = float(np.clip(es_t * (sc_all / es_a), 0.95 * es_t, 1.15 * es_t))

        hres, tracts = run_pair_hmm(lib, G[i], G[j], chr_slices, aut_cm, f_s, H_s, aut_tv, sc_all, sc_tv, ovt)

        dk = float(dist_km[i, j])
        same_l = ri["loc_norm"] == rj["loc_norm"]
        if ri["master_id"] == rj["master_id"]:
            geo_cat = "same_individual"
        elif same_l or (not math.isnan(dk) and dk < 10.0):
            geo_cat = "within_site"
        elif (not math.isnan(dk) and dk >= 150.0) or (ri["country"] != rj["country"] and (math.isnan(dk) or dk >= 50.0)):
            geo_cat = "long_range_cross_site"
        else:
            geo_cat = "regional_cross_site"

        in_aadr = tuple(sorted((ri["master_id"], rj["master_id"]))) in aadr_fam_pairs
        xstudy = ri["pub"] != rj["pub"]
        sub600k = min(ri["snps_1240k"], rj["snps_1240k"]) < 600_000
        both_dmg = ri["is_dmg_restricted"] and rj["is_dmg_restricted"]
        any_dmg = ri["is_dmg_restricted"] or rj["is_dmg_restricted"]

        # Allele-symmetry check: true IBD shares BOTH alt/alt and ref/ref excess (tract-level >=0.15 required for Tier 1 HMM)
        sym_tract_all = (hres["tract_k1_alt_all"] >= 0.15 and hres["tract_k1_ref_all"] >= 0.15)
        k1a_g, k1r_g = hres["k1_alt_gw_all"], hres["k1_ref_gw_all"]
        sym_gw_ok = (k1a_g > 0.0 and k1r_g > 0.0)

        dup_flag = (
            geo_cat != "same_individual"
            and rdct < 0.62
            and hres["min_chr_post1"] > 0.75
            and hres["n_chr_lo_post1"] == 0
            and ri["sex"] == rj["sex"]
            and (ri["mt_haplo"] == rj["mt_haplo"] or ri["mt_haplo"] in ("..", "") or rj["mt_haplo"] in ("..", ""))
        )

        # Family-wise Bonferroni threshold across 535,547 cross-site tests (alpha=0.05 -> Z=4.43)
        bonf_pass = (
            (za >= 4.43)
            and (zt >= 2.0)
            and sym_gw_ok
            and (hres["k1_alt_gw_tv"] > 0.0 and hres["k1_ref_gw_tv"] > 0.0)
            and (not any_dmg)
        )
        # Tier 1 (Bonferroni + HMM-confirmed 1st-4th deg kin, symmetric alt/ref, TV-replicated)
        tier1 = (
            bonf_pass
            and (
                (hres["ibd_cm_all"] >= 80.0 and hres["llr_all"] >= 10.0 and hres["llr_tv"] >= 3.5 and hres["ibd_cm_tv"] >= 25.0 and sym_tract_all)
                or (hres["ibd_cm_all"] >= 50.0 and hres["max_tract_all"] >= 20.0 and hres["max_tract_tv"] >= 15.0 and hres["llr_all"] >= 8.0 and hres["llr_tv"] >= 3.5 and sym_tract_all)
                or (hres["ibd_cm_all"] >= 25.0 and hres["ibd_cm_tv"] >= 50.0 and hres["llr_all"] >= 5.5 and hres["llr_tv"] >= 8.0 and sym_tract_all)
            )
        )
        # Tier 2 (Bonferroni-significant cross-site kin / localized IBD where coverage or 4th-5th-deg tract length limits multi-tract TV HMM)
        tier2 = (not tier1) and bonf_pass
        # Gate 2 known-kin recall check (within-site pairs don't incur 535k cross-site Bonferroni penalty)
        gate2_pass = (
            tier1 or tier2
            or (hres["ibd_cm_all"] >= 50.0 and hres["llr_all"] >= 8.0 and hres["llr_tv"] >= 2.0 and sym_tract_all)
            or (ova < 12_000 and za >= 4.0 and zt >= 1.8 and rdca <= 0.90 and sym_gw_ok)
        )
        call_tier = "TIER1_BONF_HMM" if tier1 else ("TIER2_BONF_KIN" if tier2 else "NONE")
        pass_discovery = call_tier != "NONE"

        chr_sd = round(float(np.nanstd(rc_ij / es_a)), 4) if valid_c.size >= 8 else 0.0
        chr_min = round(float(np.nanmin(rc_ij / es_a)), 4) if valid_c.size >= 8 else 1.0
        chr_max = round(float(np.nanmax(rc_ij / es_a)), 4) if valid_c.size >= 8 else 1.0

        rec = {
            "id1": ri["genetic_id"],
            "id2": rj["genetic_id"],
            "master1": ri["master_id"],
            "master2": rj["master_id"],
            "sex1": ri["sex"],
            "sex2": rj["sex"],
            "pub1": ri["pub"],
            "pub2": rj["pub"],
            "country1": ri["country"],
            "country2": rj["country"],
            "loc1": ri["locality"],
            "loc2": rj["locality"],
            "date1_ce": ri["date_ce"],
            "date2_ce": rj["date_ce"],
            "snps1": ri["snps_1240k"],
            "snps2": rj["snps_1240k"],
            "sub600k": sub600k,
            "any_dmg_d": any_dmg,
            "y1": ri["y_haplo"],
            "y2": rj["y_haplo"],
            "mt1": ri["mt_haplo"],
            "mt2": rj["mt_haplo"],
            "dist_km": round(dk, 1) if not math.isnan(dk) else -1.0,
            "geo_cat": geo_cat,
            "cross_study": xstudy,
            "in_aadr_fam": in_aadr,
            "tags": ",".join(sorted(tags)),
            "ov_all": ova,
            "ov_tv": ovt,
            "Rdc_all": round(rdca, 4),
            "Rdc_tv": round(rdct, 4),
            "Z_all": round(za, 2),
            "Z_tv": round(zt, 2),
            "chr_R_min": chr_min,
            "chr_R_max": chr_max,
            "chr_R_sd": chr_sd,
            "sym_tract_all": sym_tract_all,
            "dup_skeleton_flag": dup_flag,
            "call_tier": call_tier,
            "pass_discovery": pass_discovery,
            "gate2_pass": gate2_pass,
            **hres,
        }
        scored_rows.append(rec)
        if pass_discovery and geo_cat in ("regional_cross_site", "long_range_cross_site"):
            for tr in tracts:
                cand_tracts_all.append({
                    "id1": ri["genetic_id"],
                    "id2": rj["genetic_id"],
                    "call_tier": call_tier,
                    "country1": ri["country"],
                    "country2": rj["country"],
                    "dist_km": rec["dist_km"],
                    **tr,
                })

    print(f"Completed LD-thinned C HMM across {len(scored_rows)} pairs in {time.time() - t2:.1f}s.", flush=True)

    g1 = [r for r in scored_rows if "GATE1_SELF" in r["tags"]]
    g2 = [r for r in scored_rows if "GATE2_AADR_KIN" in r["tags"]]
    g3a = [r for r in scored_rows if "GATE3A_NEG_HI" in r["tags"]]
    g3b = [r for r in scored_rows if "GATE3B_NEG_LO" in r["tags"]]
    g3c = [r for r in scored_rows if "GATE3C_NEG_SAME_COUNTRY" in r["tags"]]

    xsite_hits = [
        r for r in scored_rows
        if r["geo_cat"] in ("regional_cross_site", "long_range_cross_site") and r["pass_discovery"]
    ]
    xsite_hits.sort(key=lambda r: (-r["Z_all"], -r["llr_all"]))

    xsite_scored = [
        r for r in scored_rows
        if r["geo_cat"] in ("regional_cross_site", "long_range_cross_site")
        and any(t in r["tags"] for t in ("TRIG_BONF", "TRIG_ZDC", "TRIG_LOWR", "TRIG_CHRDROP", "GATE2_AADR_KIN"))
    ]
    xsite_scored.sort(key=lambda r: (-int(r["pass_discovery"]), -r["Z_all"], -r["llr_all"]))

    # Export 22-chromosome normalized R profiles for all Bonferroni cross-site hits
    id2idx = {r["genetic_id"]: r["idx"] for r in roster}
    chr_prof_rows = []
    for r in xsite_hits:
        ii, jj = id2idx[r["id1"]], id2idx[r["id2"]]
        es_a = float(exp_scale_a[ii, jj])
        for ci in range(22):
            val = R_chr[ci, ii, jj]
            chr_prof_rows.append({
                "pair": f"{r['id1']} x {r['id2']}",
                "id1": r["id1"],
                "id2": r["id2"],
                "call_tier": r["call_tier"],
                "chrom": ci + 1,
                "R_chr_norm": round(float(val / es_a), 4) if not np.isnan(val) else "",
                "exp_mis_chr": round(float(exp_chr[ci, ii, jj]), 1),
            })

    g1_med_a = float(np.median([r["Rdc_all"] for r in g1])) if g1 else float("nan")
    g1_med_t = float(np.median([r["Rdc_tv"] for r in g1])) if g1 else float("nan")
    g2_rec = sum(1 for r in g2 if r["gate2_pass"])
    g2_hi = [r for r in g2 if r["ov_all"] >= 10_000]
    g2_hi_rec = sum(1 for r in g2_hi if r["gate2_pass"])
    g3a_fp = sum(1 for r in g3a if r["pass_discovery"])
    g3b_fp = sum(1 for r in g3b if r["pass_discovery"])
    g3c_fp = sum(1 for r in g3c if r["pass_discovery"])

    gates = [
        ("Gate1_self_duplicates", f"n={len(g1)}", f"med_Rdc_all={g1_med_a:.4f}, med_Rdc_tv={g1_med_t:.4f}", "PASS" if (0.46 <= g1_med_t <= 0.56) else "CHECK"),
        ("Gate2_aadr_known_kin_recall", f"{g2_rec}/{len(g2)}", f"all={100.0 * g2_rec / max(1, len(g2)):.1f}%; ov>=10k: {g2_hi_rec}/{len(g2_hi)} ({100.0 * g2_hi_rec / max(1, len(g2_hi)):.1f}%)", "PASS" if (g2_hi_rec / max(1, len(g2_hi)) >= 0.90) else "CHECK"),
        ("Gate3a_neg_ctrl_hi_fpr", f"{g3a_fp}/{len(g3a)}", f"FPR={100.0 * g3a_fp / max(1, len(g3a)):.2f}%, max_Z_all={max((r['Z_all'] for r in g3a), default=0):.2f}, max_llr_all={max((r['llr_all'] for r in g3a), default=0):.2f}", "PASS" if (g3a_fp / max(1, len(g3a)) <= 0.01) else "CHECK"),
        ("Gate3b_neg_ctrl_lowcov_fpr", f"{g3b_fp}/{len(g3b)}", f"FPR={100.0 * g3b_fp / max(1, len(g3b)):.2f}%, max_Z_all={max((r['Z_all'] for r in g3b), default=0):.2f}, max_llr_all={max((r['llr_all'] for r in g3b), default=0):.2f}", "PASS" if (g3b_fp / max(1, len(g3b)) <= 0.01) else "CHECK"),
        ("Gate3c_neg_ctrl_same_country_fpr", f"{g3c_fp}/{len(g3c)}", f"FPR={100.0 * g3c_fp / max(1, len(g3c)):.2f}%, max_Z_all={max((r['Z_all'] for r in g3c), default=0):.2f}, max_llr_all={max((r['llr_all'] for r in g3c), default=0):.2f}", "PASS" if (g3c_fp / max(1, len(g3c)) <= 0.015) else "CHECK"),
        ("Stage2_bonferroni_xsite_hits", f"n={len(xsite_hits)}", f"tier1_hmm={sum(r['call_tier']=='TIER1_BONF_HMM' for r in xsite_hits)}, tier2_kin={sum(r['call_tier']=='TIER2_BONF_KIN' for r in xsite_hits)}, sub600k={sum(r['sub600k'] for r in xsite_hits)}, cross_study={sum(r['cross_study'] for r in xsite_hits)}, dup_flag={sum(r['dup_skeleton_flag'] for r in xsite_hits)}", "INFO"),
    ]

    def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
        if not rows and fieldnames is None:
            path.write_text("")
            return
        fns = fieldnames or list(rows[0].keys())
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fns, delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow(r)

    write_tsv(OUT / "qc_gates.tsv", [{"gate": a, "metric": b, "detail": c, "status": d} for a, b, c, d in gates], ["gate", "metric", "detail", "status"])
    write_tsv(OUT / "self_and_known_controls.tsv", g1 + g2)
    write_tsv(OUT / "negative_control_null.tsv", g3a + g3b + g3c)
    write_tsv(OUT / "bonferroni_cross_site_discoveries.tsv", xsite_hits)
    write_tsv(OUT / "chromosome_profiles_top_hits.tsv", chr_prof_rows)
    write_tsv(OUT / "cross_site_candidates.tsv", xsite_scored[:400])
    write_tsv(OUT / "cross_site_candidate_tracts.tsv", cand_tracts_all)

    print("\n=== STAGE 2 (v6: exact 0.75*e0 IBD1 HMM + unit-SD Z) QC GATES ===", flush=True)
    for a, b, c, d in gates:
        print(f"  [{d}] {a}: {b} | {c}", flush=True)

    print(f"\n=== VERIFIED CROSS-SITE DISCOVERY HITS ({len(xsite_hits)} total passing Gate 4 + Allele Symmetry) ===", flush=True)
    for r in xsite_hits:
        print(
            f"  [{r['call_tier']:15s}] {r['id1']:15s} x {r['id2']:15s} | {r['country1'][:8]:8s}-{r['country2'][:8]:8s} "
            f"| {r['dist_km']:5.0f}km | Rdc={r['Rdc_all']:.3f}/{r['Rdc_tv']:.3f} | Z={r['Z_all']:5.1f}/{r['Z_tv']:4.1f} "
            f"| ibd={r['ibd_cm_all']:5.1f}/{r['ibd_cm_tv']:5.1f} | llr={r['llr_all']:5.1f}/{r['llr_tv']:4.1f} "
            f"| k1A/R_gw={r['k1_alt_gw_all']:+.2f}/{r['k1_ref_gw_all']:+.2f} "
            f"| snp={r['snps1']//1000:4d}k/{r['snps2']//1000:4d}k | xst={int(r['cross_study'])} aadr={int(r['in_aadr_fam'])} "
            f"| {r['loc1'][:15]} <-> {r['loc2'][:15]}",
            flush=True,
        )
    print(f"\nTotal Stage 2 (v5) wall time: {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
