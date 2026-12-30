#!/usr/bin/env python3
"""Study 85: Blind single-burial (n=1) outlier-to-source discovery and single-locus
trace-ancestry attribution under realistic ancient error, batch artifacts, and UDG=minus.

Runs read-only over the pinned 45-panel archive (`atlas-catalog`, `5b5f6c49`, `8baa81f0`),
strictly training all parameters on `catalog` (8,273 individuals) and evaluating strictly
out-of-fit on `fit_only` (1,853 deduplicated nuclear family representatives).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
import hashlib
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas.adapters.discovery import reference_statistics, unpack_dosage
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.baselines import auc_score, fit_loco_pca, project_pca_ridge
from pattern_atlas.models.recognition import (
    RareCluster,
    TwoCopyModel,
    error_adjusted,
    extract_rare_clusters,
    fit_rare_cluster,
    fit_two_copy_em,
    polarize_minor_draws,
    two_copy_log_marginal,
)
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns

# Import exact Study 73 regional & structural definitions (read-only)
BASE = Path(__file__).resolve().parent.parent
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE / "73_regional_lineage_markers"))
from classify_lineage_markers import (  # noqa: E402
    CENTROMERE_BUFFER_BP,
    CHR17Q21_INV,
    GRCH37_CENTROMERE_GAPS,
    REGIONS_12,
    SSA_IDX,
    _classify_region_12,
)

EURO_NAME = "Europe_and_PonticSteppe"
CAND_REGIONS: tuple[str, ...] = tuple(r for r in REGIONS_12 if r != EURO_NAME)  # 11 non-European regions
CAND_TO_IDX = {r: i for i, r in enumerate(CAND_REGIONS)}
N_CAND = len(CAND_REGIONS)

# 4-way non-European macro-region map for Module 2 sister-region decomposition
MACRO_OF_CAND = np.array([
    0 if r == "SubSaharan_Nubia_Swahili"
    else 1 if r in ("East_SE_Asia", "Siberia_FarEast", "Americas", "Oceania_Pacific_ISEA")
    else 2 if r in ("Anatolia_Aegean", "South_Caucasus", "Levant_NearEast_Iran", "North_Africa_Canaries")
    else 3
    for r in CAND_REGIONS
], dtype=np.int32)

# 10 non-European donor regions with >= 10 fit_only family representatives
DONOR_REGIONS: tuple[str, ...] = (
    "Americas",
    "CentralAsia_Steppe_Xinjiang",
    "East_SE_Asia",
    "Anatolia_Aegean",
    "South_Caucasus",
    "Siberia_FarEast",
    "Oceania_Pacific_ISEA",
    "Levant_NearEast_Iran",
    "South_Asia_Himalayas",
    "SubSaharan_Nubia_Swahili",
)
TRIALS_PER_DONOR = 30
N_ADMIX = len(DONOR_REGIONS) * TRIALS_PER_DONOR  # 300 admixed trials per (alpha, noise)
ALPHAS: tuple[float, ...] = (0.05, 0.10, 0.25, 1.00)
NOISE_MODES: tuple[tuple[str, float, float], ...] = (
    # (name, sym_err_eps, batch_frac)
    ("clean", 0.0, 0.0),
    ("err_0.5%", 0.005, 0.0),
    ("err_1.0%", 0.010, 0.0),
    ("err_2.0%", 0.020, 0.0),
    ("batch_0.5%", 0.0, 0.005),
)
BATCH_FLIP_P = 0.25
HET_WS: tuple[float, ...] = (0.05, 0.10, 0.20, 0.50)  # 4 het mixture fractions + index 4 = hom (w=1.0)
N_GRID = len(HET_WS) + 1
MIX_W = 0.10  # retained for unit-test compatibility
LOG_1MW = math.log(1.0 - MIX_W)
LOG_W = math.log(MIX_W)

M1_BASE_METHODS: tuple[str, ...] = (
    "CommonTV",
    "AllRare_nom",
    "AllRare_ora",
    "MatchedRare_nom",
    "AtlasRare_nom",
    "AtlasRare_ora",
    "CatReg_nom",
    "CatReg_Tier1_nom",
    "CatReg_Hard2_nom",
)

M1_METHODS: tuple[str, ...] = (
    "CommonTV",
    "AllRare_nom",
    "AllRare_ora",
    "MatchedRare_nom",
    "AtlasRare_nom",
    "AtlasRare_ora",
    "CatReg_nom",
    "CatReg_Tier1_nom",
    "CatReg_Hard2_nom",
    "Common_plus_AllRare",
    "Common_plus_AtlasRare",
    "Common_plus_CatReg",
)
M2_METHODS: tuple[str, ...] = (
    "CommonTV_Win0.5cM",
    "AllRare_SNP_nom",
    "AllRare_SNP_ora",
    "AllRare_Win0.5cM",
    "MatchedRare_SNP_nom",
    "AtlasRare_nom",
    "AtlasRare_ora",
    "CatReg_nom",
    "CatReg_Tier1_nom",
    "CatReg_Hard2_nom",
)


def _seed(token: str) -> int:
    return int.from_bytes(hashlib.sha256(token.encode("utf-8")).digest()[:8], "little")


def save_tsv(out_dir: Path, name: str, header: str, rows: list[Any]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / f"{name}.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def simulate_mosaic_tracts(
    cm_min: float,
    cm_max: float,
    alpha: float,
    rng: np.random.Generator,
    gen_rate: float = 0.10,
) -> list[tuple[float, float]]:
    """Generate alternating 1-copy heterozygous donor tracts covering expected fraction 2*alpha."""
    p_tract = min(1.0, 2.0 * alpha)
    if p_tract <= 0.0:
        return []
    if p_tract >= 1.0:
        return [(cm_min - 1e-6, cm_max + 1e-6)]
    # Two-state Markov process with stationary probability p_tract and total switch rate gen_rate
    # Rate 0->1 = gen_rate * p_tract; rate 1->0 = gen_rate * (1 - p_tract)
    # Mean donor tract length = 1 / (gen_rate * (1 - p_tract)) ~ 10-12 cM at small alpha
    state = int(rng.random() < p_tract)
    pos = cm_min
    tracts: list[tuple[float, float]] = []
    start = pos if state == 1 else None
    while pos < cm_max:
        rate = gen_rate * (1.0 - p_tract) if state == 1 else gen_rate * p_tract
        step = float(rng.exponential(1.0 / max(rate, 1e-9)))
        nxt = min(cm_max, pos + step)
        if state == 1 and nxt >= cm_max:
            assert start is not None
            tracts.append((start, cm_max + 1e-6))
            break
        if nxt < cm_max:
            if state == 1:
                assert start is not None
                tracts.append((start, nxt))
                start = None
                state = 0
            else:
                start = nxt
                state = 1
        pos = nxt
    return tracts


def sites_in_tracts(cm: np.ndarray, tracts: list[tuple[float, float]]) -> np.ndarray:
    mask = np.zeros(len(cm), dtype=bool)
    for lo, hi in tracts:
        mask |= (cm >= lo) & (cm <= hi)
    return mask


def single_snp_het_llr_tables(
    p_src: np.ndarray,
    p_bg: np.ndarray,
    error: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (llr_if_1, llr_if_0) of shape (M, K) for pseudohaploid 1-copy het (src+bg) vs (bg+bg)."""
    q_bg = error_adjusted(p_bg, error)[:, None]  # (M, 1)
    q_s = error_adjusted(p_src, error)           # (M, K)
    q_het = np.clip(0.5 * (q_s + q_bg), 1e-7, 1.0 - 1e-7)
    q_b = np.clip(q_bg, 1e-7, 1.0 - 1e-7)
    llr1 = np.log(q_het / q_b)
    llr0 = np.log((1.0 - q_het) / (1.0 - q_b))
    return llr1, llr0


def single_snp_hom_llr_tables(
    p_src: np.ndarray,
    p_bg: np.ndarray,
    error: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (llr_if_1, llr_if_0) of shape (M, K) for pseudohaploid 2-copy donor (src+src) vs (bg+bg)."""
    q_b = np.clip(error_adjusted(p_bg, error)[:, None], 1e-7, 1.0 - 1e-7)
    q_s = np.clip(error_adjusted(p_src, error), 1e-7, 1.0 - 1e-7)
    return np.log(q_s / q_b), np.log((1.0 - q_s) / (1.0 - q_b))


def trace_mixture_sum_snp(
    draws: np.ndarray,
    llr1: np.ndarray,
    llr0: np.ndarray,
    w: float = MIX_W,
) -> np.ndarray:
    """Exact sum_j log((1-w) + w*exp(LLR_j(i, r))) for draws (N, M) in {-1, 0, 1}. Returns (N, K)."""
    l1m = math.log(1.0 - w)
    lw = math.log(w)
    f1 = np.logaddexp(l1m, lw + llr1)
    f0 = np.logaddexp(l1m, lw + llr0)
    ones = (draws == 1).astype(np.float64)
    zeros = (draws == 0).astype(np.float64)
    return ones @ f1 + zeros @ f0


def profile_grid_snp(
    draws: np.ndarray,
    llr1_het: np.ndarray,
    llr0_het: np.ndarray,
    llr1_hom: np.ndarray,
    llr0_hom: np.ndarray,
) -> np.ndarray:
    """Exact 5-point blind profile grid (N, 5, K): 4 het mixture weights + 1 hom (w=1.0)."""
    ones = (draws == 1).astype(np.float64)
    zeros = (draws == 0).astype(np.float64)
    out = np.empty((draws.shape[0], N_GRID, llr1_het.shape[1]), dtype=np.float64)
    for gi, w in enumerate(HET_WS):
        l1m, lw = math.log(1.0 - w), math.log(w)
        out[:, gi, :] = ones @ np.logaddexp(l1m, lw + llr1_het) + zeros @ np.logaddexp(l1m, lw + llr0_het)
    out[:, len(HET_WS), :] = ones @ llr1_hom + zeros @ llr0_hom
    return out


def profile_grid_cluster(llr_het: np.ndarray, llr_hom: np.ndarray) -> np.ndarray:
    """Exact 5-point blind profile grid (N, 5, K) from cluster het/hom LLR tensors (N, C, K)."""
    out = np.zeros((llr_het.shape[0], N_GRID, llr_het.shape[2]), dtype=np.float64)
    if llr_het.shape[1] == 0:
        return out
    for gi, w in enumerate(HET_WS):
        l1m, lw = math.log(1.0 - w), math.log(w)
        out[:, gi, :] = np.logaddexp(l1m, lw + llr_het).sum(axis=1)
    out[:, len(HET_WS), :] = llr_hom.sum(axis=1)
    return out


def is_structural_interval(chrom: int, bp_start: int, bp_end: int, span_cm: float) -> bool:
    c_lo, c_hi = GRCH37_CENTROMERE_GAPS[chrom]
    if bp_end >= c_lo - CENTROMERE_BUFFER_BP and bp_start <= c_hi + CENTROMERE_BUFFER_BP:
        return True
    if chrom == 17 and bp_end >= CHR17Q21_INV[0] and bp_start <= CHR17Q21_INV[1]:
        return True
    span_mb = (bp_end - bp_start) / 1e6
    if span_mb >= 0.05 and (span_cm / span_mb) < 0.20:
        return True
    return False


def compute_locus_metrics(
    scores: np.ndarray,
    is_tp: np.ndarray,
    trial_ids: np.ndarray,
    n_admix: int,
    n_local: int,
    fdr_levels: tuple[float, ...] = (0.05, 0.10),
) -> dict[str, Any]:
    """Compute exact AUPRC, burial localization recall at <= 5%/10% locus FDR, and <= 0.05 FP/local."""
    # trial_ids: 0..n_admix-1 are admixed burials, n_admix..n_admix+n_local-1 are pure locals
    if len(scores) == 0 or not is_tp.any():
        out = {"auprc": 0.0, "n_pos_events": int(is_tp.sum()), "fw05_burial_recall": 0.0, "fw05_mean_tp": 0.0}
        for fl in fdr_levels:
            k = f"fdr{int(round(fl*100)):02d}"
            out[f"{k}_burial_recall"] = 0.0
            out[f"{k}_mean_tp"] = 0.0
            out[f"{k}_thresh"] = float("inf")
        return out

    order = np.argsort(-scores, kind="mergesort")
    sc = scores[order]
    tp = is_tp[order].astype(np.int64)
    tid = trial_ids[order]
    cum_tp = np.cumsum(tp)
    cum_tot = np.arange(1, len(tp) + 1, dtype=np.int64)
    total_tp = int(cum_tp[-1])

    # Handle tied scores cleanly: evaluate at end of each distinct score block
    change = np.r_[np.flatnonzero(sc[1:] != sc[:-1]), len(sc) - 1]
    prec_blk = cum_tp[change] / cum_tot[change]
    rec_blk = cum_tp[change] / max(1, total_tp)
    # Stepwise average precision (standard AUPRC)
    d_rec = np.diff(np.r_[0.0, rec_blk])
    auprc = float((prec_blk * d_rec).sum())

    out: dict[str, Any] = {"auprc": auprc, "n_pos_events": total_tp}

    # Exact locus FDR thresholds (largest prefix whose empirical FDR <= fl)
    for fl in fdr_levels:
        k = f"fdr{int(round(fl*100)):02d}"
        ok = np.flatnonzero((1.0 - prec_blk) <= fl + 1e-12)
        if len(ok) == 0:
            out[f"{k}_burial_recall"] = 0.0
            out[f"{k}_mean_tp"] = 0.0
            out[f"{k}_thresh"] = float("inf")
            out[f"{k}_burial_hits"] = np.zeros(n_admix, dtype=bool)
        else:
            end_idx = int(change[ok[-1]])
            thr = float(sc[end_idx])
            hit_mask = tp[:end_idx + 1] == 1
            hit_burials = np.zeros(n_admix, dtype=bool)
            if hit_mask.any():
                hit_burials[tid[:end_idx + 1][hit_mask]] = True
            out[f"{k}_burial_recall"] = float(hit_burials.mean())
            out[f"{k}_mean_tp"] = float(hit_mask.sum() / n_admix)
            out[f"{k}_thresh"] = thr
            out[f"{k}_burial_hits"] = hit_burials

    # Exact <= 0.05 false locus calls per pure-local burial (at most floor(0.05 * n_local) local FP loci)
    local_mask = tid >= n_admix
    local_scores = sc[local_mask]
    max_local_fp = int(math.floor(0.05 * n_local))
    if len(local_scores) > max_local_fp:
        # Threshold strictly above the (max_local_fp)-th highest local score
        thr_fw = float(local_scores[max_local_fp])
        keep = sc > thr_fw
    else:
        thr_fw = 0.0
        keep = sc > 0.0
    tp_fw = keep & (tp == 1)
    hb_fw = np.zeros(n_admix, dtype=bool)
    if tp_fw.any():
        hb_fw[tid[tp_fw]] = True
    out["fw05_burial_recall"] = float(hb_fw.mean())
    out["fw05_mean_tp"] = float(tp_fw.sum() / n_admix)
    out["fw05_thresh"] = thr_fw
    out["fw05_burial_hits"] = hb_fw
    return out


def apply_noise_to_draws(
    draws: np.ndarray,
    minor_draw: np.ndarray,
    sym_eps: float,
    batch_mask: np.ndarray | None,
    rng: np.random.Generator,
) -> np.ndarray:
    """Apply symmetric genotyping error or systematic minor-allele batch artifact on valid draws."""
    if sym_eps <= 0.0 and batch_mask is None:
        return draws
    out = draws.copy()
    valid = out >= 0
    if sym_eps > 0.0:
        flip = valid & (rng.random(out.shape) < sym_eps)
        out[flip] = 1 - out[flip]
    if batch_mask is not None and batch_mask.any():
        # Inject systematic minor-allele bias at isolated batch-artifact sites
        bm = np.broadcast_to(batch_mask[None, :], out.shape)
        target = valid & bm & (rng.random(out.shape) < BATCH_FLIP_P)
        out[target] = np.broadcast_to(minor_draw[None, :], out.shape)[target]
    return out


def _match_random_rare(
    atlas_idx: np.ndarray,
    non_atlas_idx: np.ndarray,
    maf: np.ndarray,
    cov: np.ndarray,
    chrom: int,
) -> np.ndarray:
    """1-to-1 within-chrom matching of non-atlas rare SNPs to atlas rare SNPs on 20 MAF x 10 cov bins."""
    if len(atlas_idx) == 0:
        return np.empty(0, dtype=np.int64)
    q_m = np.quantile(maf, np.linspace(0, 1, 21))
    q_c = np.quantile(cov, np.linspace(0, 1, 11))
    mb = np.clip(np.searchsorted(q_m[1:-1], maf, side="right"), 0, 19)
    cb = np.clip(np.searchsorted(q_c[1:-1], cov, side="right"), 0, 9)
    pools: dict[tuple[int, int], list[int]] = defaultdict(list)
    for idx in non_atlas_idx.tolist():
        pools[(int(mb[idx]), int(cb[idx]))].append(idx)
    rng = np.random.default_rng(_seed(f"study85-match-rare|{chrom}"))
    for k in pools:
        rng.shuffle(pools[k])
    avail = sorted(pools.keys())
    chosen = np.empty(len(atlas_idx), dtype=np.int64)
    for pos in rng.permutation(len(atlas_idx)).tolist():
        ai = int(atlas_idx[pos])
        key = (int(mb[ai]), int(cb[ai]))
        if pools.get(key):
            chosen[pos] = pools[key].pop()
            continue
        best_k, best_d = None, 10**9
        for k in avail:
            if not pools[k]:
                continue
            d = abs(k[0] - key[0]) + abs(k[1] - key[1])
            if d < best_d:
                best_d, best_k = d, k
        assert best_k is not None
        chosen[pos] = pools[best_k].pop()
    return chosen


@dataclass
class SharedState:
    packed: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    positions: dict[int, int]
    ref_panel_rows: np.ndarray
    cat_panel_rows: np.ndarray
    fit_panel_rows: np.ndarray
    cat_bg_local: np.ndarray
    cat_src_local: list[np.ndarray]
    cat_ssa_local: np.ndarray
    cat_prelgm_local: np.ndarray
    cat_perm_src_local: list[np.ndarray]
    fit_local_ctrl_idx: np.ndarray      # indices into fit_only (len 83)
    trial_host_idx: np.ndarray          # indices into fit_only (len 300)
    trial_donor_idx: np.ndarray         # indices into fit_only (len 300)
    trial_donor_reg: np.ndarray         # 0..10 index into CAND_REGIONS (len 300)
    tracts: dict[tuple[int, float], list[list[tuple[float, float]]]]
    clusters_by_chrom: dict[int, list[RareCluster]]
    sld_by_chrom: dict[int, list[tuple[str, np.ndarray, float, float]]]


_STATE: SharedState | None = None


def _process_chrom(chrom: int) -> dict[str, Any]:
    st = _STATE
    assert st is not None
    cm_all, cols_all = st.tv[chrom]
    col_to_cm = dict(zip(cols_all.tolist(), cm_all.tolist()))

    # 1. Scan reference for exact < 3% MAF transversions (AllRare)
    rare_cols_l, rare_maf_l, rare_cov_l, rare_minor_l, rare_bp_l = [], [], [], [], []
    for begin in range(0, len(cols_all), 512):
        batch = cols_all[begin:begin + 512]
        raw = unpack_dosage(st.packed, st.ref_panel_rows, batch)
        stats = reference_statistics(raw)
        picked = np.flatnonzero(stats.eligible & (np.minimum(stats.smoothed, 1.0 - stats.smoothed) < 0.03))
        if not len(picked):
            continue
        sd = single_draws(raw[:, picked])
        cov = (sd >= 0).mean(axis=0)
        fp = stats.smoothed[picked]
        maf = np.minimum(fp, 1.0 - fp)
        minor = (fp < 0.5).astype(np.int8)
        for j, idx in enumerate(picked.tolist()):
            c_id = int(batch[idx])
            rare_cols_l.append(c_id)
            rare_maf_l.append(float(maf[j]))
            rare_cov_l.append(float(cov[j]))
            rare_minor_l.append(int(minor[j]))
            rare_bp_l.append(int(st.positions[c_id]))

    rare_cols = np.array(rare_cols_l, dtype=np.int64)
    rare_maf = np.array(rare_maf_l, dtype=np.float64)
    rare_cov = np.array(rare_cov_l, dtype=np.float64)
    rare_minor = np.array(rare_minor_l, dtype=np.int8)
    rare_cm = np.array([col_to_cm[int(c)] for c in rare_cols], dtype=np.float64)
    rare_col_pos = {int(c): i for i, c in enumerate(rare_cols.tolist())}

    # AtlasRare & MatchedRare indices into rare_cols
    clusters = st.clusters_by_chrom.get(chrom, [])
    atlas_col_set = {int(c) for cl in clusters for c in cl.cols.tolist()}
    atlas_idx = np.array([i for i, c in enumerate(rare_cols.tolist()) if c in atlas_col_set], dtype=np.int64)
    non_atlas_idx = np.array([i for i, c in enumerate(rare_cols.tolist()) if c not in atlas_col_set], dtype=np.int64)
    matched_idx = _match_random_rare(atlas_idx, non_atlas_idx, rare_maf, rare_cov, chrom)

    # CommonTV from short_ld windows
    sld_wins = st.sld_by_chrom.get(chrom, [])
    common_cols_set: set[int] = set()
    for _, wcols, _, _ in sld_wins:
        common_cols_set.update(int(c) for c in wcols.tolist())
    common_cols = np.array(sorted(common_cols_set), dtype=np.int64)
    common_col_pos = {int(c): i for i, c in enumerate(common_cols.tolist())}
    common_cm = np.array([col_to_cm[int(c)] for c in common_cols], dtype=np.float64)
    # Reference frequencies for CommonTV
    raw_ref_com = unpack_dosage(st.packed, st.ref_panel_rows, common_cols)
    ref_com_freq = reference_statistics(raw_ref_com).smoothed
    common_minor = (ref_com_freq < 0.5).astype(np.int8)

    # Unified column set on this chromosome so admixture & noise draws are 100% shared across methods!
    union_cols = np.union1d(rare_cols, common_cols)
    union_cm = np.array([col_to_cm[int(c)] for c in union_cols], dtype=np.float64)
    u_minor = np.zeros(len(union_cols), dtype=np.int8)
    u_rare_map = np.searchsorted(union_cols, rare_cols)
    u_common_map = np.searchsorted(union_cols, common_cols)
    u_minor[u_common_map] = common_minor
    u_minor[u_rare_map] = rare_minor

    # 2. Unpack catalog and fit_only draws on union_cols ONCE
    cat_draws_u = single_draws(unpack_dosage(st.packed, st.cat_panel_rows, union_cols))
    fit_draws_u = single_draws(unpack_dosage(st.packed, st.fit_panel_rows, union_cols))

    # --- Fit CommonTV on catalog ---
    cat_com = cat_draws_u[:, u_common_map]
    p_com_bg = np.empty(len(common_cols), dtype=np.float64)
    p_com_src = np.empty((len(common_cols), N_CAND), dtype=np.float64)
    p_com_perm = np.empty((len(common_cols), N_CAND), dtype=np.float64)

    def _fit_snp_freqs(draws_mat: np.ndarray, p_prior: np.ndarray, alpha0: float = 1.0):
        sub_bg = draws_mat[st.cat_bg_local]
        n_bg = (sub_bg >= 0).sum(axis=0)
        k_bg = (sub_bg == 1).sum(axis=0)
        pb = (k_bg + alpha0 * p_prior) / (n_bg + alpha0)
        ps = np.empty((draws_mat.shape[1], N_CAND), dtype=np.float64)
        pp = np.empty((draws_mat.shape[1], N_CAND), dtype=np.float64)
        for r in range(N_CAND):
            sub_r = draws_mat[st.cat_src_local[r]]
            nr = (sub_r >= 0).sum(axis=0)
            kr = (sub_r == 1).sum(axis=0)
            ps[:, r] = (kr + alpha0 * p_prior) / (nr + alpha0)
            sub_p = draws_mat[st.cat_perm_src_local[r]]
            np_ = (sub_p >= 0).sum(axis=0)
            kp_ = (sub_p == 1).sum(axis=0)
            pp[:, r] = (kp_ + alpha0 * p_prior) / (np_ + alpha0)
        return pb, ps, pp

    p_com_bg, p_com_src, p_com_perm = _fit_snp_freqs(cat_com, ref_com_freq)

    # --- Fit AllRare (polarized to minor allele!) on catalog ---
    cat_rare_raw = cat_draws_u[:, u_rare_map]
    cat_rare = polarize_minor_draws(cat_rare_raw, rare_minor)
    p_rare_bg, p_rare_src, p_rare_perm = _fit_snp_freqs(cat_rare, rare_maf)

    # Non-overlapping 0.5 cM bins for AllRare_Win0.5cM
    rare_bin_id = np.floor(rare_cm / 0.5).astype(np.int64)
    uniq_rbins = np.unique(rare_bin_id)
    rare_win_members = [np.flatnonzero(rare_bin_id == b) for b in uniq_rbins]
    rare_win_cm = np.array([float(rare_cm[m].mean()) for m in rare_win_members], dtype=np.float64)

    # CommonTV short_ld windows local index arrays
    sld_win_members = [np.array([common_col_pos[int(c)] for c in wcols], dtype=np.int64) for _, wcols, _, _ in sld_wins]
    sld_win_cm = np.array([0.5 * (s + e) for _, _, s, e in sld_wins], dtype=np.float64)

    # --- Fit AtlasRare clusters strictly on catalog + strictly catalog-only CatReg filter ---
    cl_models_bg: list[TwoCopyModel] = []
    cl_models_src: list[list[TwoCopyModel]] = []
    cl_models_perm: list[list[TwoCopyModel]] = []
    cl_local_ucols: list[np.ndarray] = []
    cl_minor_draws: list[np.ndarray] = []
    cl_mid_cm: list[float] = []
    cl_n_markers: list[int] = []
    cl_is_catreg: list[bool] = []
    cl_is_tier1: list[bool] = []
    cl_catreg_meta: list[dict[str, Any]] = []

    n_cat = len(st.cat_panel_rows)
    for cl in clusters:
        u_ix = np.searchsorted(union_cols, cl.cols)
        obs_cat = polarize_minor_draws(cat_draws_u[:, u_ix], cl.minor_draws)
        base_model = fit_rare_cluster(obs_cat, cl.p_ref_minor)
        n_states = base_model.n_states
        # Fit bg (NWEurope) and all 11 source regions with frozen haplotype profiles (update_theta=False)
        m_bg, _, _ = fit_two_copy_em(
            obs_cat[st.cat_bg_local], base_model.theta, base_model.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
        )
        src_mods, perm_mods = [], []
        src_pis = np.zeros((N_CAND, n_states), dtype=np.float64)
        src_copies = np.zeros((N_CAND, n_states), dtype=np.float64)
        for r in range(N_CAND):
            mr, _, ec = fit_two_copy_em(
                obs_cat[st.cat_src_local[r]], base_model.theta, base_model.pi, cl.p_ref_minor,
                update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
            )
            src_mods.append(mr)
            src_pis[r] = mr.pi
            src_copies[r] = ec
            mp_m, _, _ = fit_two_copy_em(
                obs_cat[st.cat_perm_src_local[r]], base_model.theta, base_model.pi, cl.p_ref_minor,
                update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
            )
            perm_mods.append(mp_m)

        # Strictly catalog-only regional mini-Y nomination (zero fit genotypes!)
        struct_flag = is_structural_interval(chrom, int(cl.bps.min()), int(cl.bps.max()), cl.span_cm)
        # Catalog OOA & pre-LGM checks
        m_ssa, _, _ = fit_two_copy_em(
            obs_cat[st.cat_ssa_local], base_model.theta, base_model.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
        )
        non_afr_mask = np.ones(n_cat, dtype=bool)
        non_afr_mask[st.cat_ssa_local] = False
        m_nonafr, _, _ = fit_two_copy_em(
            obs_cat[non_afr_mask], base_model.theta, base_model.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
        )
        m_pre, _, ec_pre = fit_two_copy_em(
            obs_cat[st.cat_prelgm_local], base_model.theta, base_model.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
        )
        # Catalog-wide expected copies across all 12 regions for rest-of-catalog enrichment
        m_all_cat, _, ec_all = fit_two_copy_em(
            obs_cat, base_model.theta, base_model.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_model.pi, alpha_pi=2.0,
        )
        tot_cat_copies = float(ec_all.sum())
        pass_catreg = False
        best_r_name = ""
        best_enrich = 0.0
        if not struct_flag:
            for k in range(1, n_states):
                ooa_shared = (m_ssa.pi[k] >= 0.02) and (m_nonafr.pi[k] >= 0.01)
                pre_lgm = (ec_pre[k] >= 1.0) and (m_pre.pi[k] >= 0.02)
                if ooa_shared or pre_lgm:
                    continue
                for r in range(N_CAND):
                    c_r = float(src_copies[r, k])
                    n_r_tot = float(src_copies[r].sum())
                    rest_c = max(0.0, float(ec_all[k]) - c_r)
                    rest_tot = max(1.0, tot_cat_copies - n_r_tot)
                    p_r = c_r / max(1.0, n_r_tot)
                    p_rest = (rest_c + 0.5) / (rest_tot + 1.0)
                    enrich = p_r / max(p_rest, 1e-6)
                    if c_r >= 4.0 and enrich >= 5.0 and m_bg.pi[k] < 0.02:
                        pass_catreg = True
                        if enrich > best_enrich:
                            best_enrich = enrich
                            best_r_name = CAND_REGIONS[r]

        cl_models_bg.append(m_bg)
        cl_models_src.append(src_mods)
        cl_models_perm.append(perm_mods)
        cl_local_ucols.append(u_ix)
        cl_minor_draws.append(cl.minor_draws)
        cl_mid_cm.append(0.5 * (cl.start_cm + cl.end_cm))
        cl_n_markers.append(cl.n_markers)
        cl_is_catreg.append(pass_catreg)
        cl_is_tier1.append(pass_catreg and cl.n_markers >= 3)
        if pass_catreg:
            cl_catreg_meta.append({
                "cluster_id": cl.cluster_id,
                "chrom": chrom,
                "n_markers": cl.n_markers,
                "peak_region": best_r_name,
                "cat_enrich": round(best_enrich, 2),
            })

    n_cl = len(clusters)
    cl_mid_arr = np.array(cl_mid_cm, dtype=np.float64)
    catreg_mask = np.array(cl_is_catreg, dtype=bool)
    tier1_mask = np.array(cl_is_tier1, dtype=bool)

    def _cluster_llr_tensor(
        draws_u: np.ndarray,
        error_val: float,
        use_perm: bool = False,
        return_h2: bool = False,
    ) -> tuple[np.ndarray, np.ndarray] | tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return exact (llr_het, llr_hom [, h2_mask]) cluster LLR tensors of shape (N, n_cl, N_CAND)."""
        n_ind = draws_u.shape[0]
        out_het = np.zeros((n_ind, n_cl, N_CAND), dtype=np.float64)
        out_hom = np.zeros((n_ind, n_cl, N_CAND), dtype=np.float64)
        h2_mask = np.zeros((n_ind, n_cl), dtype=bool) if return_h2 else None
        for ci in range(n_cl):
            obs = polarize_minor_draws(draws_u[:, cl_local_ucols[ci]], cl_minor_draws[ci])
            if h2_mask is not None and tier1_mask[ci]:
                h2_mask[:, ci] = (obs == 1).sum(axis=1) >= 2
            mb = TwoCopyModel(cl_models_bg[ci].theta, cl_models_bg[ci].pi, error=error_val)
            ll_bg = two_copy_log_marginal(obs, mb, mb)
            mods = cl_models_perm[ci] if use_perm else cl_models_src[ci]
            for r in range(N_CAND):
                mr = TwoCopyModel(mods[r].theta, mods[r].pi, error=error_val)
                out_het[:, ci, r] = two_copy_log_marginal(obs, mr, mb) - ll_bg
                out_hom[:, ci, r] = two_copy_log_marginal(obs, mr, mr) - ll_bg
        if return_h2:
            assert h2_mask is not None
            return out_het, out_hom, h2_mask
        return out_het, out_hom

    # Helper to extract positive Module 2 events (> 0.05 LLR) with exact/macro/tract TP flags
    def _extract_m2_events(
        llr_nc_k: np.ndarray,
        in_tract_nc: np.ndarray,
        true_reg_admix: np.ndarray,
        min_score: float = 0.05,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        if llr_nc_k.shape[1] == 0:
            z_f, z_b, z_i = np.empty(0, np.float32), np.empty(0, np.bool_), np.empty(0, np.int32)
            return z_f, z_b, z_b, z_b, z_i
        best_r = np.argmax(llr_nc_k, axis=2)
        best_s = np.take_along_axis(llr_nc_k, best_r[:, :, None], axis=2)[:, :, 0]
        ii, cc = np.nonzero(best_s > min_score)
        if len(ii) == 0:
            z_f, z_b, z_i = np.empty(0, np.float32), np.empty(0, np.bool_), np.empty(0, np.int32)
            return z_f, z_b, z_b, z_b, z_i
        sc = best_s[ii, cc].astype(np.float32)
        is_admix = ii < N_ADMIX
        tp_ex = np.zeros(len(ii), dtype=bool)
        tp_ma = np.zeros(len(ii), dtype=bool)
        tp_tr = np.zeros(len(ii), dtype=bool)
        if is_admix.any():
            ia = ii[is_admix]
            ca = cc[is_admix]
            tr = in_tract_nc[ia, ca]
            tp_tr[is_admix] = tr
            tp_ex[is_admix] = tr & (best_r[ia, ca] == true_reg_admix[ia])
            tp_ma[is_admix] = tr & (MACRO_OF_CAND[best_r[ia, ca]] == MACRO_OF_CAND[true_reg_admix[ia]])
        return sc, tp_ex, tp_ma, tp_tr, ii.astype(np.int32)

    # 3. Precompute fixed batch-artifact site mask on union_cols (0.5% isolated random sites)
    rng_batch = np.random.default_rng(_seed(f"study85-batch|{chrom}"))
    batch_site_mask = rng_batch.random(len(union_cols)) < 0.005

    # Build clean real-genotype test matrices for each alpha (300 admixed + 83 pure locals = 383 rows)
    n_local = len(st.fit_local_ctrl_idx)
    n_tot = N_ADMIX + n_local
    local_clean_u = fit_draws_u[st.fit_local_ctrl_idx]

    m1_scores: dict[tuple[float, str, str], np.ndarray] = {}
    m2_events: dict[tuple[float, str, str], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    null_m1: dict[str, np.ndarray] = {}
    null_m2: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    cov_qc: dict[float, tuple[float, float]] = {}

    # Precompute nominal het + hom LLR lookup tables (e = ERROR_RATE)
    com_llr1_nom, com_llr0_nom = single_snp_het_llr_tables(p_com_src, p_com_bg, ERROR_RATE)
    com_h1_nom, com_h0_nom = single_snp_hom_llr_tables(p_com_src, p_com_bg, ERROR_RATE)
    com_llr1_perm, com_llr0_perm = single_snp_het_llr_tables(p_com_perm, p_com_bg, ERROR_RATE)
    com_h1_perm, com_h0_perm = single_snp_hom_llr_tables(p_com_perm, p_com_bg, ERROR_RATE)
    rare_llr1_nom, rare_llr0_nom = single_snp_het_llr_tables(p_rare_src, p_rare_bg, ERROR_RATE)
    rare_h1_nom, rare_h0_nom = single_snp_hom_llr_tables(p_rare_src, p_rare_bg, ERROR_RATE)
    rare_llr1_perm, rare_llr0_perm = single_snp_het_llr_tables(p_rare_perm, p_rare_bg, ERROR_RATE)
    rare_h1_perm, rare_h0_perm = single_snp_hom_llr_tables(p_rare_perm, p_rare_bg, ERROR_RATE)

    for alpha in ALPHAS:
        rng_adm = np.random.default_rng(_seed(f"study85-admix|{chrom}|{alpha:.2f}"))
        admix_u = np.empty((N_ADMIX, len(union_cols)), dtype=np.int8)
        in_tract_u = np.zeros((N_ADMIX, len(union_cols)), dtype=bool)
        in_tract_cl = np.zeros((N_ADMIX, n_cl), dtype=bool)
        in_tract_rwin = np.zeros((N_ADMIX, len(rare_win_cm)), dtype=bool)
        in_tract_cwin = np.zeros((N_ADMIX, len(sld_win_cm)), dtype=bool)

        if alpha >= 1.0:
            admix_u[:] = fit_draws_u[st.trial_donor_idx]
            in_tract_u[:] = True
            in_tract_cl[:] = True
            in_tract_rwin[:] = True
            in_tract_cwin[:] = True
        else:
            tracts_c = st.tracts[(chrom, alpha)]
            for ti in range(N_ADMIX):
                host_row = fit_draws_u[st.trial_host_idx[ti]]
                donor_row = fit_draws_u[st.trial_donor_idx[ti]]
                tm = sites_in_tracts(union_cm, tracts_c[ti])
                in_tract_u[ti] = tm
                in_tract_cl[ti] = sites_in_tracts(cl_mid_arr, tracts_c[ti])
                in_tract_rwin[ti] = sites_in_tracts(rare_win_cm, tracts_c[ti])
                in_tract_cwin[ti] = sites_in_tracts(sld_win_cm, tracts_c[ti])
                pick_donor = tm & (rng_adm.random(len(union_cols)) < 0.5)
                admix_u[ti] = np.where(pick_donor, donor_row, host_row)

        clean_all_u = np.vstack([admix_u, local_clean_u])
        cov_qc[alpha] = (float((admix_u >= 0).mean()), float((local_clean_u >= 0).mean()))
        in_tract_rare = in_tract_u[:, u_rare_map]

        for nname, sym_eps, bfrac in NOISE_MODES:
            # Skip alpha=1.00 under noise modes other than clean & err_2.0% to stay focused & fast?
            # Actually fast enough to run ALL 4 alphas x 5 noise modes cleanly!
            rng_nz = np.random.default_rng(_seed(f"study85-noise|{chrom}|{alpha:.2f}|{nname}"))
            bm = batch_site_mask if bfrac > 0 else None
            obs_u = apply_noise_to_draws(clean_all_u, u_minor, sym_eps, bm, rng_nz)
            obs_com = obs_u[:, u_common_map]
            obs_rare = polarize_minor_draws(obs_u[:, u_rare_map], rare_minor)

            e_ora = max(ERROR_RATE, sym_eps if sym_eps > 0 else (ERROR_RATE + bfrac * BATCH_FLIP_P))
            if abs(e_ora - ERROR_RATE) < 1e-12:
                rare_llr1_ora, rare_llr0_ora = rare_llr1_nom, rare_llr0_nom
                rare_h1_ora, rare_h0_ora = rare_h1_nom, rare_h0_nom
            else:
                rare_llr1_ora, rare_llr0_ora = single_snp_het_llr_tables(p_rare_src, p_rare_bg, e_ora)
                rare_h1_ora, rare_h0_ora = single_snp_hom_llr_tables(p_rare_src, p_rare_bg, e_ora)

            # --- Module 1: Blind 5-point profile-likelihood grid (N_tot, 5, N_CAND) ---
            s_com = profile_grid_snp(obs_com, com_llr1_nom, com_llr0_nom, com_h1_nom, com_h0_nom)
            s_all_nom = profile_grid_snp(obs_rare, rare_llr1_nom, rare_llr0_nom, rare_h1_nom, rare_h0_nom)
            s_all_ora = profile_grid_snp(obs_rare, rare_llr1_ora, rare_llr0_ora, rare_h1_ora, rare_h0_ora)
            s_mat_nom = profile_grid_snp(
                obs_rare[:, matched_idx], rare_llr1_nom[matched_idx], rare_llr0_nom[matched_idx],
                rare_h1_nom[matched_idx], rare_h0_nom[matched_idx],
            )

            cl_llr_nom, cl_hom_nom, h2_mask = _cluster_llr_tensor(obs_u, ERROR_RATE, use_perm=False, return_h2=True)
            if abs(e_ora - ERROR_RATE) < 1e-12:
                cl_llr_ora, cl_hom_ora = cl_llr_nom, cl_hom_nom
            else:
                cl_llr_ora, cl_hom_ora = _cluster_llr_tensor(obs_u, e_ora, use_perm=False, return_h2=False)
            cl_llr_h2 = np.where(h2_mask[:, :, None], cl_llr_nom, 0.0)
            cl_hom_h2 = np.where(h2_mask[:, :, None], cl_hom_nom, 0.0)

            s_atlas_nom = profile_grid_cluster(cl_llr_nom, cl_hom_nom)
            s_atlas_ora = profile_grid_cluster(cl_llr_ora, cl_hom_ora)
            s_catreg_nom = profile_grid_cluster(cl_llr_nom[:, catreg_mask, :], cl_hom_nom[:, catreg_mask, :])
            s_tier1_nom = profile_grid_cluster(cl_llr_nom[:, tier1_mask, :], cl_hom_nom[:, tier1_mask, :])
            s_hard2_nom = profile_grid_cluster(cl_llr_h2[:, tier1_mask, :], cl_hom_h2[:, tier1_mask, :])

            for mname, mat in [
                ("CommonTV", s_com),
                ("AllRare_nom", s_all_nom),
                ("AllRare_ora", s_all_ora),
                ("MatchedRare_nom", s_mat_nom),
                ("AtlasRare_nom", s_atlas_nom),
                ("AtlasRare_ora", s_atlas_ora),
                ("CatReg_nom", s_catreg_nom),
                ("CatReg_Tier1_nom", s_tier1_nom),
                ("CatReg_Hard2_nom", s_hard2_nom),
            ]:
                m1_scores[(alpha, nname, mname)] = mat.astype(np.float64)

            # --- Module 2: Single-locus attribution (alphas 0.05, 0.10, 0.25) ---
            if alpha < 1.0:
                # 2a. Cluster methods
                m2_events[(alpha, nname, "AtlasRare_nom")] = _extract_m2_events(cl_llr_nom, in_tract_cl, st.trial_donor_reg)
                m2_events[(alpha, nname, "AtlasRare_ora")] = _extract_m2_events(cl_llr_ora, in_tract_cl, st.trial_donor_reg)
                m2_events[(alpha, nname, "CatReg_nom")] = _extract_m2_events(cl_llr_nom[:, catreg_mask, :], in_tract_cl[:, catreg_mask], st.trial_donor_reg)
                m2_events[(alpha, nname, "CatReg_Tier1_nom")] = _extract_m2_events(cl_llr_nom[:, tier1_mask, :], in_tract_cl[:, tier1_mask], st.trial_donor_reg)
                m2_events[(alpha, nname, "CatReg_Hard2_nom")] = _extract_m2_events(cl_llr_h2[:, tier1_mask, :], in_tract_cl[:, tier1_mask], st.trial_donor_reg)

                # 2b. Single-SNP rare methods (vectorized over observed minor/major alleles where max_r LLR > 0.05)
                def _snp_m2_events(obs_m: np.ndarray, l1: np.ndarray, l0: np.ndarray, tract_m: np.ndarray):
                    r1 = np.argmax(l1, axis=1)
                    s1 = l1[np.arange(len(l1)), r1]
                    r0 = np.argmax(l0, axis=1)
                    s0 = l0[np.arange(len(l0)), r0]
                    ev_sc, ev_ex, ev_ma, ev_tr, ev_id = [], [], [], [], []
                    for draw_val, r_arr, s_arr in ((1, r1, s1), (0, r0, s0)):
                        pos = np.flatnonzero(s_arr > 0.05)
                        if not len(pos):
                            continue
                        ii, jj_l = np.nonzero(obs_m[:, pos] == draw_val)
                        if not len(ii):
                            continue
                        jj = pos[jj_l]
                        sc = s_arr[jj].astype(np.float32)
                        tp_ex = np.zeros(len(ii), dtype=bool)
                        tp_ma = np.zeros(len(ii), dtype=bool)
                        tp_tr = np.zeros(len(ii), dtype=bool)
                        ad = ii < N_ADMIX
                        if ad.any():
                            ia, ja = ii[ad], jj[ad]
                            tr = tract_m[ia, ja]
                            tp_tr[ad] = tr
                            tp_ex[ad] = tr & (r_arr[ja] == st.trial_donor_reg[ia])
                            tp_ma[ad] = tr & (MACRO_OF_CAND[r_arr[ja]] == MACRO_OF_CAND[st.trial_donor_reg[ia]])
                        ev_sc.append(sc); ev_ex.append(tp_ex); ev_ma.append(tp_ma); ev_tr.append(tp_tr); ev_id.append(ii.astype(np.int32))
                    if not ev_sc:
                        z_f, z_b, z_i = np.empty(0, np.float32), np.empty(0, np.bool_), np.empty(0, np.int32)
                        return z_f, z_b, z_b, z_b, z_i
                    return np.concatenate(ev_sc), np.concatenate(ev_ex), np.concatenate(ev_ma), np.concatenate(ev_tr), np.concatenate(ev_id)

                m2_events[(alpha, nname, "AllRare_SNP_nom")] = _snp_m2_events(obs_rare, rare_llr1_nom, rare_llr0_nom, in_tract_rare)
                m2_events[(alpha, nname, "AllRare_SNP_ora")] = _snp_m2_events(obs_rare, rare_llr1_ora, rare_llr0_ora, in_tract_rare)
                m2_events[(alpha, nname, "MatchedRare_SNP_nom")] = _snp_m2_events(
                    obs_rare[:, matched_idx], rare_llr1_nom[matched_idx], rare_llr0_nom[matched_idx], in_tract_rare[:, matched_idx]
                )

                # 2c. 0.5 cM window-summed rare & common SNP LLRs
                def _win_llr(obs_m: np.ndarray, l1: np.ndarray, l0: np.ndarray, win_members: list[np.ndarray]) -> np.ndarray:
                    out_w = np.zeros((obs_m.shape[0], len(win_members), N_CAND), dtype=np.float64)
                    for wi, mem in enumerate(win_members):
                        sub = obs_m[:, mem]
                        out_w[:, wi, :] = (sub == 1).astype(np.float64) @ l1[mem] + (sub == 0).astype(np.float64) @ l0[mem]
                    return out_w

                w_rare_llr = _win_llr(obs_rare, rare_llr1_nom, rare_llr0_nom, rare_win_members)
                w_com_llr = _win_llr(obs_com, com_llr1_nom, com_llr0_nom, sld_win_members)
                m2_events[(alpha, nname, "AllRare_Win0.5cM")] = _extract_m2_events(w_rare_llr, in_tract_rwin, st.trial_donor_reg)
                m2_events[(alpha, nname, "CommonTV_Win0.5cM")] = _extract_m2_events(w_com_llr, in_tract_cwin, st.trial_donor_reg)

            # Label-permuted null control on alpha=0.25 clean
            if abs(alpha - 0.25) < 1e-6 and nname == "clean":
                null_m1["AllRare_perm"] = profile_grid_snp(obs_rare, rare_llr1_perm, rare_llr0_perm, rare_h1_perm, rare_h0_perm)
                null_m1["CommonTV_perm"] = profile_grid_snp(obs_com, com_llr1_perm, com_llr0_perm, com_h1_perm, com_h0_perm)
                cl_p, cl_ph = _cluster_llr_tensor(obs_u, ERROR_RATE, use_perm=True, return_h2=False)
                null_m1["AtlasRare_perm"] = profile_grid_cluster(cl_p, cl_ph)
                null_m2["AtlasRare_perm"] = _extract_m2_events(cl_p, in_tract_cl, st.trial_donor_reg)

    # 4. Module 3: Score all 1,853 real held-out fit_only burials (zero synthetic edits!)
    fit_com = fit_draws_u[:, u_common_map]
    fit_rare = polarize_minor_draws(fit_draws_u[:, u_rare_map], rare_minor)
    m3_s_com = profile_grid_snp(fit_com, com_llr1_nom, com_llr0_nom, com_h1_nom, com_h0_nom)
    m3_s_all = profile_grid_snp(fit_rare, rare_llr1_nom, rare_llr0_nom, rare_h1_nom, rare_h0_nom)
    m3_s_mat = profile_grid_snp(
        fit_rare[:, matched_idx], rare_llr1_nom[matched_idx], rare_llr0_nom[matched_idx],
        rare_h1_nom[matched_idx], rare_h0_nom[matched_idx],
    )
    m3_cl, m3_cl_hom, m3_h2_mask = _cluster_llr_tensor(fit_draws_u, ERROR_RATE, use_perm=False, return_h2=True)
    m3_h2 = np.where(m3_h2_mask[:, :, None], m3_cl, 0.0)
    m3_h2_hom = np.where(m3_h2_mask[:, :, None], m3_cl_hom, 0.0)
    m3_s_atlas = profile_grid_cluster(m3_cl, m3_cl_hom)
    m3_s_catreg = profile_grid_cluster(m3_cl[:, catreg_mask, :], m3_cl_hom[:, catreg_mask, :])
    m3_s_tier1 = profile_grid_cluster(m3_cl[:, tier1_mask, :], m3_cl_hom[:, tier1_mask, :])
    m3_s_hard2 = profile_grid_cluster(m3_h2[:, tier1_mask, :], m3_h2_hom[:, tier1_mask, :])

    # Count high-confidence locus hits (> 5.0 LLR) per real burial on this chrom for UDG=minus & outlier audit
    # plus record top localized CatReg_Tier1 hits (LLR >= 5.0 & >= 2 minor calls)
    r_best_cl = np.argmax(m3_cl, axis=2)
    s_best_cl = np.take_along_axis(m3_cl, r_best_cl[:, :, None], axis=2)[:, :, 0]
    m3_hits_atlas = (s_best_cl >= 5.0).sum(axis=1).astype(np.int32)
    m3_hits_tier1 = (s_best_cl[:, tier1_mask] >= 5.0).sum(axis=1).astype(np.int32)
    r_best_h2 = np.argmax(m3_h2, axis=2)
    s_best_h2 = np.take_along_axis(m3_h2, r_best_h2[:, :, None], axis=2)[:, :, 0]
    m3_hits_hard2 = (s_best_h2[:, tier1_mask] >= 4.0).sum(axis=1).astype(np.int32)

    # Single-SNP AllRare high-LLR locus count (>= 3.5 LLR) per real burial
    r1_all = np.argmax(rare_llr1_nom, axis=1)
    s1_all = rare_llr1_nom[np.arange(len(rare_llr1_nom)), r1_all]
    hi_all = s1_all >= 3.5
    m3_hits_allrare = ((fit_rare[:, hi_all] == 1).sum(axis=1)).astype(np.int32) if hi_all.any() else np.zeros(len(fit_draws_u), np.int32)

    # Store notable real CatReg_Hard2 locus hits (LLR >= 5.0) for descriptive dossiers
    tier1_indices = np.flatnonzero(tier1_mask)
    m3_top_loci: list[tuple[int, int, str, int, int, float]] = []
    if len(tier1_indices):
        ii, jj = np.nonzero(s_best_h2[:, tier1_indices] >= 5.0)
        for bi, tj in zip(ii.tolist(), jj.tolist()):
            ci = int(tier1_indices[tj])
            m3_top_loci.append((
                bi, chrom, clusters[ci].cluster_id, int(clusters[ci].bps.min()),
                int(r_best_h2[bi, ci]), round(float(s_best_h2[bi, ci]), 3),
            ))

    # Per-burial call count on union_cols
    fit_obs_cnt = (fit_draws_u >= 0).sum(axis=1).astype(np.int32)

    return {
        "chrom": chrom,
        "n_allrare": len(rare_cols),
        "n_atlasrare": len(atlas_idx),
        "n_clusters": n_cl,
        "n_catreg": int(catreg_mask.sum()),
        "n_tier1": int(tier1_mask.sum()),
        "n_common": len(common_cols),
        "n_union": len(union_cols),
        "catreg_meta": cl_catreg_meta,
        "cov_qc": cov_qc,
        "m1_scores": m1_scores,
        "m2_events": m2_events,
        "null_m1": null_m1,
        "null_m2": null_m2,
        "m3_scores": {
            "CommonTV": m3_s_com,
            "AllRare_nom": m3_s_all,
            "MatchedRare_nom": m3_s_mat,
            "AtlasRare_nom": m3_s_atlas,
            "CatReg_nom": m3_s_catreg,
            "CatReg_Tier1_nom": m3_s_tier1,
            "CatReg_Hard2_nom": m3_s_hard2,
        },
        "m3_hits": {
            "AllRare_ge3.5": m3_hits_allrare,
            "AtlasRare_ge5": m3_hits_atlas,
            "CatReg_Tier1_ge5": m3_hits_tier1,
            "CatReg_Hard2_ge4": m3_hits_hard2,
        },
        "m3_top_loci": m3_top_loci,
        "fit_obs_cnt": fit_obs_cnt,
    }


def _classify_udg(m: Any) -> str:
    raw = (m.roster.get("udg") or m.registry.get("udg") or "").strip().lower()
    if raw in ("minus", "ds.minus", "ss.minus"):
        return "udg_minus"
    if any(k in raw for k in ("half", "plus", "user", "full")):
        return "udg_treated"
    return "udg_unknown"


def paired_boot_diff(a_bool: np.ndarray, b_bool: np.ndarray, n_boot: int = 2000, seed: int = 85099) -> tuple[float, float, float]:
    diff = a_bool.astype(np.float64) - b_bool.astype(np.float64)
    n = len(diff)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boots = diff[idx].mean(axis=1)
    return float(diff.mean()), float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--store", required=True)
    ap.add_argument("--panel-dir", required=True)
    ap.add_argument("--release-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()
    assert 1 <= args.workers <= 16

    t0 = time.monotonic()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cat = load_catalog(Path(args.store), Path(args.panel_dir), Path(args.release_dir))
    print("Loaded verified catalog; toolkit versions:", cat.versions, flush=True)

    # Region assignments for all 13,152 members
    reg_all = np.array([
        _classify_region_12(m.owning_panel, m.country(prefer_registry=False))
        for m in cat.cohort.members
    ], dtype=np.int32)
    ce_all = np.array([m.mean_ce for m in cat.cohort.members], dtype=np.float64)

    cat_idx = cat.cohort.catalog
    ref_idx = cat.cohort.reference
    fit_idx = cat.cohort.fit_only

    cat_panel_rows = cat.cohort.panel_rows[cat_idx]
    ref_panel_rows = cat.cohort.panel_rows[ref_idx]
    fit_panel_rows = cat.cohort.panel_rows[fit_idx]

    cat_reg = reg_all[cat_idx]
    cat_ce = ce_all[cat_idx]
    cat_bg_local = np.array([
        i for i, ci in enumerate(cat_idx.tolist())
        if cat.cohort.members[ci].primary_panel in ("iron_age_nw_europe", "medieval_nw_europe")
    ], dtype=np.int64)
    cat_src_local = [np.flatnonzero(cat_reg == REGIONS_12.index(r)) for r in CAND_REGIONS]
    cat_ssa_local = np.flatnonzero(cat_reg == SSA_IDX)
    cat_prelgm_local = np.flatnonzero(cat_ce < -20000.0)

    # Null control: permute non-European region labels strictly inside catalog
    rng_perm = np.random.default_rng(_seed("study85-cat-label-perm"))
    non_eur_cat = np.flatnonzero(cat_reg != REGIONS_12.index(EURO_NAME))
    perm_labels = rng_perm.permutation(cat_reg[non_eur_cat])
    cat_perm_reg = cat_reg.copy()
    cat_perm_reg[non_eur_cat] = perm_labels
    cat_perm_src_local = [np.flatnonzero(cat_perm_reg == REGIONS_12.index(r)) for r in CAND_REGIONS]

    # Partition held-out fit_only NW Europe (183 reps) into 83 pure local controls + 100 hosts
    # Stratified by call fraction across autosomal TVs so hosts and controls have matched callability!
    fit_nw = np.array([
        i for i, fi in enumerate(fit_idx.tolist())
        if cat.cohort.members[fi].primary_panel in ("iron_age_nw_europe", "medieval_nw_europe")
    ], dtype=np.int64)
    assert len(fit_nw) == 183, len(fit_nw)
    stride_cols = np.concatenate([cat.tv[c][1][::10] for c in CHROMS])
    nw_raw = unpack_dosage(cat.packed, fit_panel_rows[fit_nw], stride_cols)
    nw_cf = (nw_raw != 3).mean(axis=1)
    nw_order = fit_nw[np.lexsort((fit_nw, nw_cf))]
    ctrl_pos = np.round(np.linspace(1, len(fit_nw) - 2, 83)).astype(int)
    assert len(set(ctrl_pos.tolist())) == 83
    ctrl_mask = np.zeros(len(fit_nw), dtype=bool)
    ctrl_mask[ctrl_pos] = True
    fit_local_ctrl_idx = np.sort(nw_order[ctrl_mask])
    fit_host_pool = np.sort(nw_order[~ctrl_mask])
    assert len(fit_local_ctrl_idx) == 83 and len(fit_host_pool) == 100

    # Deterministic 300 (host, donor) trial schedule across 10 non-European donor regions
    fit_reg = reg_all[fit_idx]
    rng_sched = np.random.default_rng(_seed("study85-trial-schedule"))
    trial_host_l, trial_donor_l, trial_dreg_l = [], [], []
    for rname in DONOR_REGIONS:
        r_global = REGIONS_12.index(rname)
        r_cand = CAND_TO_IDX[rname]
        pool = np.flatnonzero(fit_reg == r_global)
        assert len(pool) >= 10, (rname, len(pool))
        hosts = rng_sched.choice(fit_host_pool, size=TRIALS_PER_DONOR, replace=False)
        donors = rng_sched.choice(pool, size=TRIALS_PER_DONOR, replace=len(pool) < TRIALS_PER_DONOR)
        trial_host_l.extend(hosts.tolist())
        trial_donor_l.extend(donors.tolist())
        trial_dreg_l.extend([r_cand] * TRIALS_PER_DONOR)
    trial_host_idx = np.array(trial_host_l, dtype=np.int64)
    trial_donor_idx = np.array(trial_donor_l, dtype=np.int64)
    trial_donor_reg = np.array(trial_dreg_l, dtype=np.int32)

    # Pre-generate chromosome mosaic donor tracts for each (chrom, alpha < 1.0)
    tracts: dict[tuple[int, float], list[list[tuple[float, float]]]] = {}
    for c in CHROMS:
        cm_c = cat.tv[c][0]
        c_lo, c_hi = float(cm_c.min()), float(cm_c.max())
        for alpha in ALPHAS:
            if alpha >= 1.0:
                continue
            rng_t = np.random.default_rng(_seed(f"study85-tracts|{c}|{alpha:.2f}"))
            tracts[(c, alpha)] = [simulate_mosaic_tracts(c_lo, c_hi, alpha, rng_t) for _ in range(N_ADMIX)]

    # Group clusters and short_ld windows by chromosome via canonical index_patterns()
    pidx = index_patterns(cat.store)
    clusters_by_chrom = pidx.clusters
    sld_by_chrom: dict[int, list[tuple[str, np.ndarray, float, float]]] = {}
    for ch in CHROMS:
        sld_by_chrom[ch] = [
            (w["vids"][0], np.asarray(w["cols"], dtype=np.int64), float(w["start_cm"]), float(w["end_cm"]))
            for w in pidx.windows[ch]
        ]

    global _STATE
    _STATE = SharedState(
        packed=cat.packed,
        tv=cat.tv,
        positions=cat.positions,
        ref_panel_rows=ref_panel_rows,
        cat_panel_rows=cat_panel_rows,
        fit_panel_rows=fit_panel_rows,
        cat_bg_local=cat_bg_local,
        cat_src_local=cat_src_local,
        cat_ssa_local=cat_ssa_local,
        cat_prelgm_local=cat_prelgm_local,
        cat_perm_src_local=cat_perm_src_local,
        fit_local_ctrl_idx=fit_local_ctrl_idx,
        trial_host_idx=trial_host_idx,
        trial_donor_idx=trial_donor_idx,
        trial_donor_reg=trial_donor_reg,
        tracts=tracts,
        clusters_by_chrom=dict(clusters_by_chrom),
        sld_by_chrom=dict(sld_by_chrom),
    )

    print(f"Dispatching 22 chromosomes on {args.workers} workers...", flush=True)
    ctx = multiprocessing.get_context("fork")
    results = []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        for res in ex.map(_process_chrom, CHROMS):
            results.append(res)
            print(
                f"  chr{res['chrom']:02d}: allrare={res['n_allrare']} atlas={res['n_atlasrare']} "
                f"cl={res['n_clusters']} catreg={res['n_catreg']} tier1={res['n_tier1']} ({time.monotonic()-t0:.1f}s)",
                flush=True,
            )

    # --- Aggregate genome-wide counts & verify Study 73 overlap descriptively ---
    tot_allrare = sum(r["n_allrare"] for r in results)
    tot_atlas = sum(r["n_atlasrare"] for r in results)
    tot_cl = sum(r["n_clusters"] for r in results)
    tot_catreg = sum(r["n_catreg"] for r in results)
    tot_tier1 = sum(r["n_tier1"] for r in results)
    tot_com = sum(r["n_common"] for r in results)
    tot_union = sum(r["n_union"] for r in results)
    all_catreg_meta = [m for r in results for m in r["catreg_meta"]]
    catreg_ids = {m["cluster_id"] for m in all_catreg_meta}

    s73_path = BASE / "73_regional_lineage_markers/outputs/regional_mini_y_catalog.tsv"
    s73_ids = set()
    if s73_path.is_file():
        with s73_path.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["peak_region"] != EURO_NAME:
                    s73_ids.add(row["cluster_id"])
    overlap_s73 = len(catreg_ids & s73_ids)

    print(
        f"Totals: AllRare={tot_allrare}, AtlasRare={tot_atlas} ({tot_cl} clusters), "
        f"CatReg={tot_catreg} (Tier1 m>=3: {tot_tier1}; overlap w/ Study73 non-Eur {len(s73_ids)}: {overlap_s73}), "
        f"CommonTV={tot_com}",
        flush=True,
    )

    # Save cohort & marker QC ledger
    qc_rows = [
        ("AllRare_TVs", tot_allrare, "reference <3% MAF"),
        ("AtlasRare_TVs", tot_atlas, f"{tot_cl} connected clusters"),
        ("MatchedRare_TVs", tot_atlas, "1-to-1 MAF x ref-cov matched"),
        ("CatReg_clusters_cat_only", tot_catreg, f"overlap Study73 non-Eur={overlap_s73}/{len(s73_ids)}"),
        ("CatReg_Tier1_m>=3", tot_tier1, "catalog-only non-structural non-OOA >=5x"),
        ("CommonTV_short_ld", tot_com, "3660 short_ld windows"),
        ("catalog_NWEurope_bg", len(cat_bg_local), "iron_age_nw_europe + medieval_nw_europe"),
        ("fit_local_controls", len(fit_local_ctrl_idx), "pure NW Europe negative controls"),
        ("fit_admix_hosts", len(fit_host_pool), "NW Europe hosts for mosaic trials"),
        ("admix_trials_per_cell", N_ADMIX, f"{len(DONOR_REGIONS)} donor regions x {TRIALS_PER_DONOR}"),
    ]
    for alpha in ALPHAS:
        ca = float(np.average([r["cov_qc"][alpha][0] for r in results], weights=[r["n_union"] for r in results]))
        cl_c = float(np.average([r["cov_qc"][alpha][1] for r in results], weights=[r["n_union"] for r in results]))
        qc_rows.append((f"call_frac_alpha_{alpha:.2f}", round(ca, 5), f"local_ctrl={cl_c:.5f}"))
    save_tsv(out_dir, "cohort_qc", "metric value note", qc_rows)

    # --- Aggregate Module 1: Blind genome-wide n=1 source attribution (5-point profile grid) ---
    n_local = len(fit_local_ctrl_idx)
    n_tot = N_ADMIX + n_local
    m1_rows = []
    m1_joint_hits: dict[tuple[float, str, str], np.ndarray] = {}
    for alpha in ALPHAS:
        for nname, _, _ in NOISE_MODES:
            grid_agg = {
                bm: sum(r["m1_scores"][(alpha, nname, bm)] for r in results)
                for bm in M1_BASE_METHODS
            }
            prof_scores = {bm: grid_agg[bm].max(axis=1) for bm in M1_BASE_METHODS}
            prof_scores["Common_plus_AllRare"] = (grid_agg["CommonTV"] + grid_agg["AllRare_nom"]).max(axis=1)
            prof_scores["Common_plus_AtlasRare"] = (grid_agg["CommonTV"] + grid_agg["AtlasRare_nom"]).max(axis=1)
            prof_scores["Common_plus_CatReg"] = (grid_agg["CommonTV"] + grid_agg["CatReg_nom"]).max(axis=1)

            for mname in M1_METHODS:
                S = prof_scores[mname]  # (383, 11)
                best_r = np.argmax(S, axis=1)
                best_s = S[np.arange(n_tot), best_r]
                local_s = best_s[N_ADMIX:]
                # Calibrate strictly <= 5% FPR on the 83 pure-local negative controls (max 4/83 false alarms)
                max_fp = int(math.floor(0.05 * n_local))  # 4
                cutoff = float(np.sort(local_s)[-(max_fp + 1)])
                flagged_loc = local_s > cutoff
                fpr_loc = float(flagged_loc.mean())

                ad_s = best_s[:N_ADMIX]
                ad_r = best_r[:N_ADMIX]
                flagged = ad_s > cutoff
                top1_ok = ad_r == trial_donor_reg
                joint_top1 = flagged & top1_ok
                m1_joint_hits[(alpha, nname, mname)] = joint_top1

                # Top-3
                top3 = np.argsort(-S[:N_ADMIX], axis=1)[:, :3]
                in_top3 = (top3 == trial_donor_reg[:, None]).any(axis=1)
                joint_top3 = flagged & in_top3
                cond_top1 = float(joint_top1.sum() / max(1, int(flagged.sum()))) if flagged.any() else 0.0

                m1_rows.append((
                    f"{alpha:.2f}", nname, mname,
                    round(cutoff, 4), int(flagged_loc.sum()), round(fpr_loc, 5),
                    int(flagged.sum()), round(float(flagged.mean()), 5),
                    int(joint_top1.sum()), round(float(joint_top1.mean()), 5),
                    int(joint_top3.sum()), round(float(joint_top3.mean()), 5),
                    round(cond_top1, 5),
                ))
    save_tsv(
        out_dir, "m1_genomewide",
        "alpha noise method cutoff_5pct local_fp local_fpr det_hits det_recall joint_top1_hits joint_top1 joint_top3_hits joint_top3 cond_top1",
        m1_rows,
    )

    # Module 1 paired bootstrap contrasts (clusters vs AllRare_nom / AllRare_ora & hybrids)
    m1_con_rows = []
    pairs_m1 = [
        ("AtlasRare_nom", "AllRare_nom"),
        ("AtlasRare_ora", "AllRare_ora"),
        ("CatReg_nom", "AllRare_nom"),
        ("CatReg_nom", "AllRare_ora"),
        ("CatReg_Tier1_nom", "AllRare_nom"),
        ("CatReg_Tier1_nom", "AllRare_ora"),
        ("CatReg_Hard2_nom", "AllRare_nom"),
        ("CatReg_Hard2_nom", "AllRare_ora"),
        ("AtlasRare_nom", "MatchedRare_nom"),
        ("Common_plus_AtlasRare", "Common_plus_AllRare"),
        ("Common_plus_CatReg", "Common_plus_AllRare"),
    ]
    for alpha in ALPHAS:
        for nname, _, _ in NOISE_MODES:
            for ma, mb in pairs_m1:
                ha, hb = m1_joint_hits[(alpha, nname, ma)], m1_joint_hits[(alpha, nname, mb)]
                g, lo, hi = paired_boot_diff(ha, hb, seed=_seed(f"m1b|{alpha}|{nname}|{ma}|{mb}") % (2**31))
                m1_con_rows.append((
                    f"{alpha:.2f}", nname, ma, mb,
                    int((ha & ~hb).sum()), int((hb & ~ha).sum()),
                    round(g, 5), round(lo, 5), round(hi, 5),
                ))
    save_tsv(out_dir, "m1_contrasts", "alpha noise method baseline helped hurt gain low high", m1_con_rows)

    # Null control summary (permuted catalog labels)
    null_rows = []
    for k in ("AllRare_perm", "CommonTV_perm", "AtlasRare_perm"):
        S = sum(r["null_m1"][k] for r in results).max(axis=1)
        best_r = np.argmax(S, axis=1)
        best_s = S[np.arange(n_tot), best_r]
        max_fp = int(math.floor(0.05 * n_local))
        cut = float(np.sort(best_s[N_ADMIX:])[-(max_fp + 1)])
        jt1 = float(((best_s[:N_ADMIX] > cut) & (best_r[:N_ADMIX] == trial_donor_reg)).mean())
        raw_t1 = float((best_r[:N_ADMIX] == trial_donor_reg).mean())
        null_rows.append((k, round(raw_t1, 5), round(jt1, 5)))
    # Null locus FDR
    n_sc = np.concatenate([r["null_m2"]["AtlasRare_perm"][0] for r in results])
    n_tp = np.concatenate([r["null_m2"]["AtlasRare_perm"][1] for r in results])
    n_id = np.concatenate([r["null_m2"]["AtlasRare_perm"][4] for r in results])
    nm = compute_locus_metrics(n_sc, n_tp, n_id, N_ADMIX, n_local)
    null_rows.append(("AtlasRare_perm_locus_fdr05", round(nm["auprc"], 5), round(nm["fdr05_burial_recall"], 5)))
    save_tsv(out_dir, "null_controls", "control metric1 metric2", null_rows)

    # --- Aggregate Module 2: Single-locus (< 1 cM) trace-ancestry attribution ---
    m2_rows = []
    m2_decomp_rows = []
    m2_burial_hits: dict[tuple[float, str, str, str], np.ndarray] = {}
    for alpha in (0.05, 0.10, 0.25):
        for nname, _, _ in NOISE_MODES:
            for mname in M2_METHODS:
                sc = np.concatenate([r["m2_events"][(alpha, nname, mname)][0] for r in results])
                tp_ex = np.concatenate([r["m2_events"][(alpha, nname, mname)][1] for r in results])
                tp_ma = np.concatenate([r["m2_events"][(alpha, nname, mname)][2] for r in results])
                tp_tr = np.concatenate([r["m2_events"][(alpha, nname, mname)][3] for r in results])
                tid = np.concatenate([r["m2_events"][(alpha, nname, mname)][4] for r in results])
                met = compute_locus_metrics(sc, tp_ex, tid, N_ADMIX, n_local)
                m2_burial_hits[(alpha, nname, mname, "fdr05")] = met.get("fdr05_burial_hits", np.zeros(N_ADMIX, bool))
                m2_burial_hits[(alpha, nname, mname, "fw05")] = met.get("fw05_burial_hits", np.zeros(N_ADMIX, bool))
                m2_rows.append((
                    f"{alpha:.2f}", nname, mname,
                    len(sc), met["n_pos_events"],
                    round(met["auprc"], 5),
                    round(met["fdr05_burial_recall"], 5), round(met["fdr05_mean_tp"], 4),
                    round(met["fdr05_thresh"], 3) if math.isfinite(met["fdr05_thresh"]) else "INF",
                    round(met["fdr10_burial_recall"], 5), round(met["fdr10_mean_tp"], 4),
                    round(met["fw05_burial_recall"], 5), round(met["fw05_mean_tp"], 4),
                ))
                if alpha in (0.10, 0.25):
                    met_ma = compute_locus_metrics(sc, tp_ma, tid, N_ADMIX, n_local)
                    met_tr = compute_locus_metrics(sc, tp_tr, tid, N_ADMIX, n_local)
                    m2_decomp_rows.append((
                        f"{alpha:.2f}", nname, mname,
                        round(met["auprc"], 5), round(met["fw05_burial_recall"], 5),
                        round(met_ma["auprc"], 5), round(met_ma["fdr05_burial_recall"], 5), round(met_ma["fw05_burial_recall"], 5),
                        round(met_tr["auprc"], 5), round(met_tr["fdr05_burial_recall"], 5), round(met_tr["fw05_burial_recall"], 5),
                    ))
    save_tsv(
        out_dir, "m2_single_locus",
        "alpha noise method n_events n_tp_events auprc fdr05_recall fdr05_mean_tp fdr05_thresh fdr10_recall fdr10_mean_tp fw05_recall fw05_mean_tp",
        m2_rows,
    )
    save_tsv(
        out_dir, "m2_tract_decomp",
        "alpha noise method exact_auprc exact_fw05 macro_auprc macro_fdr05 macro_fw05 tract_auprc tract_fdr05 tract_fw05",
        m2_decomp_rows,
    )

    m2_con_rows = []
    for alpha in (0.05, 0.10, 0.25):
        for nname, _, _ in NOISE_MODES:
            for criterion in ("fdr05", "fw05"):
                for ma in ("AtlasRare_nom", "CatReg_nom", "CatReg_Tier1_nom", "CatReg_Hard2_nom"):
                    for mb in ("AllRare_SNP_nom", "AllRare_SNP_ora", "AllRare_Win0.5cM", "CommonTV_Win0.5cM"):
                        ha = m2_burial_hits[(alpha, nname, ma, criterion)]
                        hb = m2_burial_hits[(alpha, nname, mb, criterion)]
                        g, lo, hi = paired_boot_diff(ha, hb, seed=_seed(f"m2b|{alpha}|{nname}|{criterion}|{ma}|{mb}") % (2**31))
                        m2_con_rows.append((
                            f"{alpha:.2f}", nname, criterion, ma, mb,
                            int((ha & ~hb).sum()), int((hb & ~ha).sum()),
                            round(g, 5), round(lo, 5), round(hi, 5),
                        ))
    save_tsv(out_dir, "m2_contrasts", "alpha noise criterion method baseline helped hurt gain low high", m2_con_rows)

    # --- Module 3: Real held-out fit_only burial audit (1,853 genomes + independent PCA) ---
    # Fit 10-PC PCA on reference split (zero overlap with fit_only) and project catalog & fit_only
    pca_model = fit_loco_pca(cat.packed, cat.tv, ref_panel_rows, exclude_chroms=(), n_components=10)
    cat_pcs = project_pca_ridge(cat.packed, cat_panel_rows, pca_model)[0]
    fit_pcs = project_pca_ridge(cat.packed, fit_panel_rows, pca_model)[0]
    # Mahalanobis distance in PC1..PC10 from catalog NWEurope centroid
    bg_pcs = cat_pcs[cat_bg_local]
    bg_mu = bg_pcs.mean(axis=0)
    bg_cov = np.cov(bg_pcs.T) + 1e-4 * np.eye(10)
    bg_inv = np.linalg.inv(bg_cov)
    diff_f = fit_pcs - bg_mu[None, :]
    fit_pc_mahal = np.sqrt(np.einsum("ij,jk,ik->i", diff_f, bg_inv, diff_f))
    # East Eurasian axis (projection onto catalog East_SE_Asia - NWEurope vector in PC1..PC10)
    ea_mu = cat_pcs[cat_src_local[CAND_TO_IDX["East_SE_Asia"]]].mean(axis=0)
    ea_vec = ea_mu - bg_mu
    ea_vec /= max(float(np.linalg.norm(ea_vec)), 1e-9)
    fit_ea_proj = (fit_pcs - bg_mu[None, :]) @ ea_vec

    fit_cf = sum(r["fit_obs_cnt"] for r in results) / float(tot_union)

    # Pre-registered stratifications: Module 1 by donor region (alpha=0.10 & 1.00) & Module 2 by coverage/region (alpha=0.10)
    host_cf = fit_cf[trial_host_idx]
    m1_don_rows = []
    for alpha_d in (0.10, 1.00):
        noises_d = ("clean",) if alpha_d >= 1.0 else ("clean", "err_0.5%", "err_1.0%", "batch_0.5%")
        for nname in noises_d:
            for mname in ("CommonTV", "AllRare_nom", "AllRare_ora", "AtlasRare_nom", "CatReg_nom", "CatReg_Hard2_nom", "Common_plus_AllRare", "Common_plus_AtlasRare"):
                jh = m1_joint_hits[(alpha_d, nname, mname)]
                for rname in DONOR_REGIONS:
                    rc = CAND_TO_IDX[rname]
                    rm = trial_donor_reg == rc
                    m1_don_rows.append((
                        f"{alpha_d:.2f}", nname, mname, rname,
                        int(rm.sum()), int(jh[rm].sum()), round(float(jh[rm].mean()), 5),
                    ))
    save_tsv(out_dir, "m1_by_donor", "alpha noise method donor_region n_trials joint_top1_hits joint_top1", m1_don_rows)

    m2_strat_rows = []
    for nname in ("clean", "err_0.5%", "err_1.0%", "batch_0.5%"):
        for mname in ("CommonTV_Win0.5cM", "AllRare_SNP_nom", "AllRare_SNP_ora", "AllRare_Win0.5cM", "AtlasRare_nom", "CatReg_nom", "CatReg_Tier1_nom", "CatReg_Hard2_nom"):
            hb_fdr = m2_burial_hits[(0.10, nname, mname, "fdr05")]
            hb_fw = m2_burial_hits[(0.10, nname, mname, "fw05")]
            for bname, bmask in [("cf<0.45", host_cf < 0.45), ("cf>=0.45", host_cf >= 0.45)]:
                if bmask.any():
                    m2_strat_rows.append((
                        "0.10", nname, mname, "coverage", bname,
                        int(bmask.sum()), int(hb_fdr[bmask].sum()), round(float(hb_fdr[bmask].mean()), 5),
                        int(hb_fw[bmask].sum()), round(float(hb_fw[bmask].mean()), 5),
                    ))
            for rname in DONOR_REGIONS:
                rm = trial_donor_reg == CAND_TO_IDX[rname]
                m2_strat_rows.append((
                    "0.10", nname, mname, "donor_region", rname,
                    int(rm.sum()), int(hb_fdr[rm].sum()), round(float(hb_fdr[rm].mean()), 5),
                    int(hb_fw[rm].sum()), round(float(hb_fw[rm].mean()), 5),
                ))
    save_tsv(out_dir, "m2_stratified", "alpha noise method stratum group n_trials fdr05_hits fdr05_recall fw05_hits fw05_recall", m2_strat_rows)
    m3_grid = {k: sum(r["m3_scores"][k] for r in results) for k in results[0]["m3_scores"]}
    m3_s_agg = {k: v.max(axis=1) for k, v in m3_grid.items()}
    m3_s_agg["Common_plus_AllRare"] = (m3_grid["CommonTV"] + m3_grid["AllRare_nom"]).max(axis=1)
    m3_s_agg["Common_plus_AtlasRare"] = (m3_grid["CommonTV"] + m3_grid["AtlasRare_nom"]).max(axis=1)
    m3_s_agg["Common_plus_CatReg"] = (m3_grid["CommonTV"] + m3_grid["CatReg_nom"]).max(axis=1)
    m3_h_agg = {k: sum(r["m3_hits"][k] for r in results) for k in results[0]["m3_hits"]}

    # 3a. Real UDG=minus vs UDG=treated false-outlier audit stratified by ancestry-matched panel group & coverage
    udg_labels = np.array([_classify_udg(cat.cohort.members[fi]) for fi in fit_idx.tolist()])
    fit_panels = np.array([cat.cohort.members[fi].primary_panel for fi in fit_idx.tolist()])
    panel_groups = [
        ("nw_europe_only", {"iron_age_nw_europe", "medieval_nw_europe"}),
        ("central_east_eur", {"central_europe_steppe_ba", "slavic_period"}),
        ("neolithic_eur", {"central_europe_neolithic_ca"}),
        ("all_five_eur", {"iron_age_nw_europe", "medieval_nw_europe", "central_europe_steppe_ba", "central_europe_neolithic_ca", "slavic_period"}),
    ]

    # Use exact clean 5%-FPR cutoffs from Module 1 (alpha=0.10 clean) to audit empirical real-burial flags
    m1_cut_clean = {}
    for row in m1_rows:
        if row[0] == "0.10" and row[1] == "clean":
            m1_cut_clean[row[2]] = float(row[3])

    udg_rows = []
    for pgrp, pset in panel_groups:
        pmask = np.array([p in pset for p in fit_panels.tolist()])
        cf_bands = [("all", np.ones(len(fit_idx), bool)), ("cf<0.5", fit_cf < 0.5), ("cf>=0.5", fit_cf >= 0.5)] if pgrp in ("nw_europe_only", "all_five_eur") else [("all", np.ones(len(fit_idx), bool))]
        for cf_band, cf_mask in cf_bands:
            for u_grp in ("udg_minus", "udg_treated"):
                sel = pmask & cf_mask & (udg_labels == u_grp)
                n_sel = int(sel.sum())
                if n_sel == 0:
                    continue
                mean_cf = float(fit_cf[sel].mean())
                for mname in ("CommonTV", "AllRare_nom", "MatchedRare_nom", "AtlasRare_nom", "CatReg_nom", "CatReg_Tier1_nom", "CatReg_Hard2_nom"):
                    S = m3_s_agg[mname][sel]
                    mx = S.max(axis=1)
                    fl = mx > m1_cut_clean[mname]
                    udg_rows.append((
                        pgrp, cf_band, u_grp, n_sel, round(mean_cf, 4), mname,
                        int(fl.sum()), round(float(fl.mean()), 5),
                        round(float(np.median(mx)), 3),
                    ))
                for hname in ("AllRare_ge3.5", "AtlasRare_ge5", "CatReg_Tier1_ge5", "CatReg_Hard2_ge4"):
                    hv = m3_h_agg[hname][sel]
                    udg_rows.append((
                        pgrp, cf_band, u_grp, n_sel, round(mean_cf, 4), f"locus:{hname}",
                        int((hv > 0).sum()), round(float((hv > 0).mean()), 5),
                        round(float(hv.mean()), 4),
                    ))
    save_tsv(out_dir, "m3_udg_audit", "panel_group cf_band udg_group n mean_cf metric flagged_n flagged_rate median_or_mean", udg_rows)

    # 3b. Real Carpathian Avar (343 fit_only) & Roman/Viking outlier concordance vs independent PC1..PC10
    from scipy.stats import spearmanr

    m3_out_rows = []
    cohorts_m3 = [
        ("carpathian_migration", np.array([cat.cohort.members[fi].primary_panel == "carpathian_migration" for fi in fit_idx.tolist()])),
        ("roman_med", np.array([cat.cohort.members[fi].primary_panel in ("roman_italy", "roman_iberia", "roman_balkans", "punic_greek_med") for fi in fit_idx.tolist()])),
        ("viking_nw", np.array([cat.cohort.members[fi].primary_panel in ("viking_scandinavia", "medieval_nw_europe", "iron_age_nw_europe") for fi in fit_idx.tolist()])),
    ]
    for cname, cmask in cohorts_m3:
        n_c = int(cmask.sum())
        if n_c < 20:
            continue
        # Define independent PC-outlier label: PC1..PC10 Mahalanobis > 90th pct of fit_local_ctrl
        pc_thr = float(np.quantile(fit_pc_mahal[fit_local_ctrl_idx], 0.95))
        y_pc = (fit_pc_mahal[cmask] > pc_thr).astype(np.int8)
        target_axis = fit_ea_proj[cmask] if cname == "carpathian_migration" else fit_pc_mahal[cmask]
        for mname in ("CommonTV", "AllRare_nom", "MatchedRare_nom", "AtlasRare_nom", "CatReg_nom", "CatReg_Tier1_nom", "CatReg_Hard2_nom", "Common_plus_AllRare", "Common_plus_AtlasRare", "Common_plus_CatReg"):
            sc_c = m3_s_agg[mname][cmask].max(axis=1)
            rho = float(spearmanr(sc_c, target_axis).statistic)
            auc = float(auc_score(y_pc, sc_c)) if 0 < y_pc.sum() < n_c else float("nan")
            fl = int((sc_c > m1_cut_clean.get(mname, 1e9)).sum())
            m3_out_rows.append((
                cname, n_c, int(y_pc.sum()), mname,
                round(rho, 5), round(auc, 5) if math.isfinite(auc) else "NA",
                fl, round(fl / n_c, 5),
            ))
    save_tsv(out_dir, "m3_real_outliers", "cohort n pc_outliers_n method spearman_vs_pc auc_vs_pc flagged_n flagged_rate", m3_out_rows)

    # Top real burial dossiers with localized CatReg_Hard2 hits inside Europe panels
    all_top_loci = [item for r in results for item in r["m3_top_loci"]]
    loci_by_bi: dict[int, list[tuple[int, str, int, int, float]]] = defaultdict(list)
    for bi, ch, cid, bp, r_idx, llr in all_top_loci:
        loci_by_bi[bi].append((ch, cid, bp, r_idx, llr))
    dossier_rows = []
    for bi in sorted(loci_by_bi, key=lambda i: (-len(loci_by_bi[i]), -max(x[4] for x in loci_by_bi[i]))):
        m = cat.cohort.members[fit_idx[bi]]
        if reg_all[fit_idx[bi]] != REGIONS_12.index(EURO_NAME):
            continue
        hits = sorted(loci_by_bi[bi], key=lambda x: -x[4])
        top_str = ";".join(f"chr{h[0]}:{h[1]}({CAND_REGIONS[h[3]]},{h[4]:.1f})" for h in hits[:4])
        dossier_rows.append((
            m.master_id, m.primary_panel, m.country(prefer_registry=False),
            round(m.mean_ce, 1), udg_labels[bi], round(float(fit_cf[bi]), 4),
            round(float(fit_pc_mahal[bi]), 3), round(float(fit_ea_proj[bi]), 3),
            len(hits), round(float(m3_s_agg["CatReg_Hard2_nom"][bi].max()), 2),
            top_str,
        ))
    save_tsv(
        out_dir, "m3_real_dossiers",
        "master_id panel country mean_ce udg cf pc_mahal ea_proj n_hard2_loci hard2_gw_score top_loci",
        dossier_rows[:60],
    )

    # --- Pre-registered decision table ---
    m1_con_map = {(r[0], r[1], r[2], r[3]): r for r in m1_con_rows}
    m2_con_map = {(r[0], r[1], r[2], r[3], r[4]): r for r in m2_con_rows}
    dec_rows = []
    # Check Module 1 criterion across alpha in (0.05, 0.10) & realistic noise (err_0.5%, err_1.0%, batch_0.5%)
    m1_pass = False
    for alpha_s in ("0.05", "0.10"):
        for nname in ("err_0.5%", "err_1.0%", "batch_0.5%"):
            for cmeth in ("AtlasRare_nom", "CatReg_nom", "CatReg_Tier1_nom", "CatReg_Hard2_nom"):
                r_nom = m1_con_map[(alpha_s, nname, cmeth, "AllRare_nom")]
                g_nom, lo_nom = float(r_nom[6]), float(r_nom[7])
                ora_key = (alpha_s, nname, "AtlasRare_ora" if cmeth == "AtlasRare_nom" else cmeth, "AllRare_ora")
                r_ora = m1_con_map[ora_key]
                g_ora, lo_ora = float(r_ora[6]), float(r_ora[7])
                min_g, min_lo = min(g_nom, g_ora), min(lo_nom, lo_ora)
                ok = (min_g >= 0.05 and min_lo > 0.0)
                if ok:
                    m1_pass = True
                dec_rows.append(("M1_genomewide", alpha_s, nname, cmeth, "min(AllRare_nom,ora)", round(min_g, 5), round(min_lo, 5), int(ok)))
            for hmeth in ("Common_plus_AtlasRare", "Common_plus_CatReg"):
                r_h = m1_con_map[(alpha_s, nname, hmeth, "Common_plus_AllRare")]
                g_h, lo_h = float(r_h[6]), float(r_h[7])
                ok_h = (g_h >= 0.05 and lo_h > 0.0)
                if ok_h:
                    m1_pass = True
                dec_rows.append(("M1_hybrid", alpha_s, nname, hmeth, "Common_plus_AllRare", round(g_h, 5), round(lo_h, 5), int(ok_h)))

    # Check Module 2 criterion across alpha in (0.05, 0.10, 0.25) & noise in (clean, err_0.5%, err_1.0%, batch_0.5%)
    m2_pass = False
    for alpha_s in ("0.05", "0.10", "0.25"):
        for nname in ("clean", "err_0.5%", "err_1.0%", "batch_0.5%"):
            for crit in ("fdr05", "fw05"):
                for cmeth in ("AtlasRare_nom", "CatReg_nom", "CatReg_Tier1_nom", "CatReg_Hard2_nom"):
                    r1 = m2_con_map[(alpha_s, nname, crit, cmeth, "AllRare_SNP_nom")]
                    r1o = m2_con_map[(alpha_s, nname, crit, cmeth, "AllRare_SNP_ora")]
                    r2 = m2_con_map[(alpha_s, nname, crit, cmeth, "CommonTV_Win0.5cM")]
                    r3 = m2_con_map[(alpha_s, nname, crit, cmeth, "AllRare_Win0.5cM")]
                    min_g = min(float(r1[7]), float(r1o[7]), float(r2[7]), float(r3[7]))
                    min_lo = min(float(r1[8]), float(r1o[8]), float(r2[8]), float(r3[8]))
                    ok = (min_g >= 0.10 and min_lo > 0.0)
                    if ok:
                        m2_pass = True
                    dec_rows.append((f"M2_locus_{crit}", alpha_s, nname, cmeth, "min(AllRare_nom,ora,WinRare,WinCom)", round(min_g, 5), round(min_lo, 5), int(ok)))

    dec_rows.append(("SUMMARY", "ALL", "ALL", "M1_genomewide", "AllRare", 0, 0, int(m1_pass)))
    dec_rows.append(("SUMMARY", "ALL", "ALL", "M2_single_locus", "AllRare+Win", 0, 0, int(m2_pass)))
    save_tsv(out_dir, "decision", "module alpha noise method baseline gain_or_min low_or_min pass", dec_rows)

    # Record pinned input digests
    pins = catalog_pins()
    in_rows = [
        ("85_outlier_source_attribution/DESIGN.md", "Repository", sha256_file(HERE / "DESIGN.md")),
        ("atlas_catalog_manifest", "AtlasStore", pins["store_manifest"]),
        ("genetic_networks_collection", "GeneticNetworks", pins["collection"]),
        ("merge_manifest.tsv", "GenotypeBundle", pins["merge_manifest"]),
        ("markers.snp", "GenotypeBundle", pins["markers_snp"]),
        ("panel.tsv", "GenotypeBundle", pins["panel_tsv"]),
        ("panel.npz", "GenotypeBundle", pins["panel_npz"]),
    ]
    save_tsv(out_dir, "inputs", "input source sha256", in_rows)

    elapsed = time.monotonic() - t0
    print(f"Study 85 COMPLETE in {elapsed:.2f}s | M1_pass={m1_pass} | M2_pass={m2_pass}", flush=True)


if __name__ == "__main__":
    main()
