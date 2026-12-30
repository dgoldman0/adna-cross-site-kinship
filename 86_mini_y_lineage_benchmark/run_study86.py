#!/usr/bin/env python3
"""Study 86: Head-to-head benchmark of autosomal 'mini-Y' rare haplotypes vs. fair
catalog-matched regional single rare SNPs, standard IBD (>= 12 cM), and PCA (PC1..PC10)
across two tracks:
  Track 1: Real held-out pedigree Mendelian fidelity, parent-of-origin, and out-marriage sorting
  Track 2: Cross-site deep lineage tracing past the >= 12 cM IBD horizon (500–10,000+ yr)
           with independent local (0.05–4.0 cM) flanking haplotype-sharing validation.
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
    fit_rare_cluster,
    fit_two_copy_em,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns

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

N_REG = len(REGIONS_12)
EURO_IDX = REGIONS_12.index("Europe_and_PonticSteppe")
EAST_ASIA_IDX = REGIONS_12.index("East_SE_Asia")

# 4-way macro-region grouping of REGIONS_12
MACRO_OF_REG12 = np.array([
    0 if r == "Europe_and_PonticSteppe"
    else 1 if r == "SubSaharan_Nubia_Swahili"
    else 2 if r in ("East_SE_Asia", "Siberia_FarEast", "Americas", "Oceania_Pacific_ISEA")
    else 3
    for r in REGIONS_12
], dtype=np.int32)

NOISE_MODES: tuple[tuple[str, float, float], ...] = (
    ("clean", 0.0, 0.0),
    ("err_0.5%", 0.005, 0.0),
    ("err_1.0%", 0.010, 0.0),
    ("batch_0.5%", 0.0, 0.005),
)
BATCH_FLIP_P = 0.25

MARKER_METHODS: tuple[str, ...] = (
    "MiniY_All",
    "MiniY_Tier1",
    "MiniY_Post",
    "RegRareSNP_Matched",
    "RegRareSNP_All",
    "MatchedRareSNP",
)
FLANK_METHODS: tuple[str, ...] = (
    "MiniY_All",
    "MiniY_Tier1",
    "RegRareSNP_Matched",
    "MatchedRareSNP",
)
DT_BINS: tuple[tuple[str, float, float], ...] = (
    ("0-500", 0.0, 500.0),
    ("500-2000", 500.0, 2000.0),
    ("2000-5000", 2000.0, 5000.0),
    (">=5000", 5000.0, 1e9),
)

AVAR_SITES = {
    "Rákóczifalva": "Rákóczifalva",
    "Mödling": "Mödling",
    "Kunszállás": "Kunszállás",
    "Leobersdorf": "Leobersdorf",
}
PATRILOCAL_PREFIXES = (
    "Rákóczifalva",
    "Mödling",
    "Leobersdorf",
    "Kunszállás",
    "Niederwünsch",
    "Leubingen",
    "Koszyce",
)


def _seed(token: str) -> int:
    return int.from_bytes(hashlib.sha256(token.encode("utf-8")).digest()[:8], "little")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save_tsv(out_dir: Path, name: str, header: str, rows: list[Any]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / f"{name}.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def _site_bucket(site: str) -> str:
    for prefix, label in AVAR_SITES.items():
        if site.startswith(prefix):
            return label
    for prefix, label in (
        ("Niederwünsch", "Niederwünsch"),
        ("Leubingen", "Leubingen-1"),
        ("Koszyce", "Koszyce-3"),
        ("Winterbourne Kingston", "Winterbourne Kingston"),
        ("Winterborne Kingston", "Winterbourne Kingston"),
        ("Polgár-Basatanya", "Polgár-Basatanya"),
        ("Erfurt", "Erfurt"),
    ):
        if site.startswith(prefix):
            return label
    return site.strip() or "Unknown"


def _classify_udg(m: Any) -> str:
    raw = (m.roster.get("udg") or m.registry.get("udg") or "").strip().lower()
    if raw in ("minus", "ds.minus", "ss.minus"):
        return "udg_minus"
    if any(k in raw for k in ("half", "plus", "user", "full")):
        return "udg_treated"
    return "udg_unknown"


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


def local_recomb_desert_mask(bps: np.ndarray, cms: np.ndarray, chrom: int) -> np.ndarray:
    """Boolean mask for single SNPs inside pericentromeric, chr17q21 inv, or <0.20 cM/Mb local desert."""
    n = len(bps)
    mask = np.zeros(n, dtype=bool)
    c_lo, c_hi = GRCH37_CENTROMERE_GAPS[chrom]
    mask |= (bps >= c_lo - CENTROMERE_BUFFER_BP) & (bps <= c_hi + CENTROMERE_BUFFER_BP)
    if chrom == 17:
        mask |= (bps >= CHR17Q21_INV[0]) & (bps <= CHR17Q21_INV[1])
    # Measure local cM/Mb over +-500 kb window using sorted bps/cms
    lo_idx = np.searchsorted(bps, bps - 500_000, side="left")
    hi_idx = np.clip(np.searchsorted(bps, bps + 500_000, side="right") - 1, 0, max(0, n - 1))
    d_mb = (bps[hi_idx] - bps[lo_idx]) / 1e6
    d_cm = cms[hi_idx] - cms[lo_idx]
    mask |= (d_mb >= 0.20) & ((d_cm / np.maximum(d_mb, 1e-6)) < 0.20)
    return mask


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
        bm = np.broadcast_to(batch_mask[None, :], out.shape)
        target = valid & bm & (rng.random(out.shape) < BATCH_FLIP_P)
        out[target] = np.broadcast_to(minor_draw[None, :], out.shape)[target]
    return out


def compute_trio_mendelian_counts(
    state_mat: np.ndarray,
    trios: np.ndarray,
    pc_pairs: np.ndarray,
    sib_pairs: np.ndarray,
    unrel_pairs: np.ndarray,
    chains3: np.ndarray,
    chains4: np.ndarray,
    trio_udg_minus: np.ndarray,
) -> dict[str, int]:
    """Compute exact Mendelian counts from ternary call matrix `state_mat` (N_eval, M) in {-1: ambig, 0: NC, 1: carrier}."""
    m = state_mat.shape[1]
    if m == 0:
        return {k: 0 for k in (
            "t0_num", "t0_den", "t1_num", "t1_den", "t2_num", "t2_den",
            "t0_udg_num", "t0_udg_den", "t0_tr_num", "t0_tr_den",
            "drop_num", "drop_den", "pc_num", "pc_den", "sib_num", "sib_den",
            "unrel_num", "unrel_den", "c3_mid_num", "c3_mid_den",
            "c3_null_num", "c3_null_den", "c4_end_num", "c4_end_den",
        )}

    p1 = state_mat[trios[:, 0]]
    p2 = state_mat[trios[:, 1]]
    ch = state_mat[trios[:, 2]]
    obs_all = (p1 >= 0) & (p2 >= 0) & (ch >= 0)
    both_nc = obs_all & (p1 == 0) & (p2 == 0)
    one_car = obs_all & ((p1 + p2) == 1)
    both_car = obs_all & (p1 == 1) & (p2 == 1)
    ch_car = obs_all & (ch == 1)

    t0_den = int(both_nc.sum())
    t0_num = int((both_nc & (ch == 1)).sum())
    t1_den = int(one_car.sum())
    t1_num = int((one_car & (ch == 1)).sum())
    t2_den = int(both_car.sum())
    t2_num = int((both_car & (ch == 1)).sum())
    drop_den = int(ch_car.sum())
    drop_num = int((ch_car & (p1 == 0) & (p2 == 0)).sum())

    um = trio_udg_minus[:, None]
    t0_udg_den = int((both_nc & um).sum())
    t0_udg_num = int((both_nc & um & (ch == 1)).sum())
    t0_tr_den = int((both_nc & ~um).sum())
    t0_tr_num = int((both_nc & ~um & (ch == 1)).sum())

    # Directed parent-child conditional sharing P(child=1 | parent=1, child obs)
    pa = state_mat[pc_pairs[:, 0]]
    pb = state_mat[pc_pairs[:, 1]]
    pc_elig = (pa == 1) & (pb >= 0)
    pc_den = int(pc_elig.sum())
    pc_num = int((pc_elig & (pb == 1)).sum())

    # Symmetric sibling conditional sharing
    sa = state_mat[sib_pairs[:, 0]]
    sb = state_mat[sib_pairs[:, 1]]
    s1 = (sa == 1) & (sb >= 0)
    s2 = (sb == 1) & (sa >= 0)
    sib_den = int(s1.sum() + s2.sum())
    sib_num = int((s1 & (sb == 1)).sum() + (s2 & (sa == 1)).sum())

    # Same-site unrelated conditional sharing (batched to avoid huge memory)
    unrel_num, unrel_den = 0, 0
    for start in range(0, len(unrel_pairs), 2000):
        sub = unrel_pairs[start:start + 2000]
        ua = state_mat[sub[:, 0]]
        ub = state_mat[sub[:, 1]]
        u1 = (ua == 1) & (ub >= 0)
        u2 = (ub == 1) & (ua >= 0)
        unrel_den += int(u1.sum() + u2.sum())
        unrel_num += int((u1 & (ub == 1)).sum() + (u2 & (ua == 1)).sum())

    # 3-generation chains (G0 -> G1 -> G2)
    c3_mid_num = c3_mid_den = c3_null_num = c3_null_den = 0
    if len(chains3):
        g0 = state_mat[chains3[:, 0]]
        g1 = state_mat[chains3[:, 1]]
        g2 = state_mat[chains3[:, 2]]
        obs3 = (g0 >= 0) & (g1 >= 0) & (g2 >= 0)
        ends_car = obs3 & (g0 == 1) & (g2 == 1)
        c3_mid_den = int(ends_car.sum())
        c3_mid_num = int((ends_car & (g1 == 1)).sum())
        top_nc = obs3 & (g0 == 0) & (g1 == 0)
        c3_null_den = int(top_nc.sum())
        c3_null_num = int((top_nc & (g2 == 1)).sum())

    # 4-generation chains (G0 -> G1 -> G2 -> G3): P(G3=1 | G0=1, G3 obs)
    c4_end_num = c4_end_den = 0
    if len(chains4):
        g0_4 = state_mat[chains4[:, 0]]
        g3_4 = state_mat[chains4[:, 3]]
        e4 = (g0_4 == 1) & (g3_4 >= 0)
        c4_end_den = int(e4.sum())
        c4_end_num = int((e4 & (g3_4 == 1)).sum())

    return {
        "t0_num": t0_num, "t0_den": t0_den,
        "t1_num": t1_num, "t1_den": t1_den,
        "t2_num": t2_num, "t2_den": t2_den,
        "t0_udg_num": t0_udg_num, "t0_udg_den": t0_udg_den,
        "t0_tr_num": t0_tr_num, "t0_tr_den": t0_tr_den,
        "drop_num": drop_num, "drop_den": drop_den,
        "pc_num": pc_num, "pc_den": pc_den,
        "sib_num": sib_num, "sib_den": sib_den,
        "unrel_num": unrel_num, "unrel_den": unrel_den,
        "c3_mid_num": c3_mid_num, "c3_mid_den": c3_mid_den,
        "c3_null_num": c3_null_num, "c3_null_den": c3_null_den,
        "c4_end_num": c4_end_num, "c4_end_den": c4_end_den,
    }


def compute_flanking_ibs_for_pair(
    com_a: np.ndarray,
    com_b: np.ndarray,
    rare_a: np.ndarray,
    rare_b: np.ndarray,
) -> tuple[float, int, float, int]:
    """Compute pseudohaploid common-TV IBS and rare-TV shared-minor rate for one pair in one ring."""
    jc = (com_a >= 0) & (com_b >= 0)
    nc = int(jc.sum())
    ibs = float((com_a[jc] == com_b[jc]).mean()) if nc >= 5 else float("nan")
    jr = (rare_a >= 0) & (rare_b >= 0)
    nr = int(jr.sum())
    r_sh = float(((rare_a[jr] == 1) & (rare_b[jr] == 1)).mean()) if nr >= 5 else float("nan")
    return ibs, nc, r_sh, nr


def dt_bin_idx(dt: float) -> int:
    if dt < 500.0:
        return 0
    if dt < 2000.0:
        return 1
    if dt < 5000.0:
        return 2
    return 3


def _match_reg_snps(
    miniy_regs: np.ndarray,
    miniy_pis: np.ndarray,
    cand_idx: np.ndarray,
    cand_regs: np.ndarray,
    cand_pis: np.ndarray,
    chrom: int,
) -> tuple[np.ndarray, np.ndarray]:
    """1-to-1 within-(chrom, peak_region) matching of regional single rare SNPs to MiniY_All by catalog frequency."""
    pools: dict[int, list[tuple[float, int]]] = defaultdict(list)
    for ci, r, p in zip(cand_idx.tolist(), cand_regs.tolist(), cand_pis.tolist()):
        pools[int(r)].append((float(p), int(ci)))
    for r in pools:
        pools[r].sort()
    used: set[int] = set()
    chosen_idx: list[int] = []
    chosen_reg: list[int] = []
    # Match rarest MiniYs first for tighter frequency parity
    order = np.argsort(miniy_pis, kind="mergesort")
    for pos in order.tolist():
        r = int(miniy_regs[pos])
        target_p = float(miniy_pis[pos])
        best_i, best_d = -1, 1e9
        for p, ci in pools.get(r, ()):
            if ci in used:
                continue
            d = abs(p - target_p)
            if d < best_d:
                best_d, best_i = d, ci
        if best_i >= 0:
            used.add(best_i)
            chosen_idx.append(best_i)
            chosen_reg.append(r)
    return np.array(chosen_idx, dtype=np.int64), np.array(chosen_reg, dtype=np.int32)


def _match_unfiltered_rare(
    n_needed: int,
    target_mafs: np.ndarray,
    cand_idx: np.ndarray,
    cand_mafs: np.ndarray,
    chrom: int,
) -> np.ndarray:
    """1-to-1 within-chromosome MAF matching of unfiltered non-atlas rare SNPs."""
    if n_needed == 0 or len(cand_idx) == 0:
        return np.empty(0, dtype=np.int64)
    rng = np.random.default_rng(_seed(f"study86-unfilt-match|{chrom}"))
    perm = rng.permutation(len(cand_idx))
    c_i = cand_idx[perm]
    c_m = cand_mafs[perm]
    used = np.zeros(len(c_i), dtype=bool)
    out = []
    for tm in sorted(target_mafs.tolist()):
        d = np.where(used, 1e9, np.abs(c_m - tm))
        best = int(np.argmin(d))
        if d[best] >= 1e8:
            break
        used[best] = True
        out.append(int(c_i[best]))
    return np.array(out, dtype=np.int64)


@dataclass
class SharedState:
    packed: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    positions: dict[int, int]
    ref_panel_rows: np.ndarray
    cat_panel_rows: np.ndarray
    eval_panel_rows: np.ndarray
    cat_reg12: np.ndarray
    cat_ssa_local: np.ndarray
    cat_prelgm_local: np.ndarray
    clusters_by_chrom: dict[int, list[RareCluster]]
    # Track 1 eval-local index arrays
    trios_all: np.ndarray          # (146, 3) (p1, p2, ch)
    trios_mf: np.ndarray           # (140, 3) (father, mother, ch)
    trios_shuf: np.ndarray         # (140, 3) within-site shuffled parents
    trio_udg_minus: np.ndarray     # (146,) bool
    pc_pairs: np.ndarray           # (621, 2)
    sib_pairs: np.ndarray          # (445, 2)
    unrel_pairs: np.ndarray        # (N_u, 2)
    chains3: np.ndarray            # (153, 3)
    chains4: np.ndarray            # (38, 4)
    couple_pairs: np.ndarray       # (86, 2) (father, mother)
    # Track 2 fit_only eval-local index arrays
    fit_eval_pos: np.ndarray       # (1853,) positions inside eval_panel_rows
    fit_reg12: np.ndarray          # (1853,)
    fit_ce: np.ndarray             # (1853,)
    fit_site_id: np.ndarray        # (1853,) int32 site bucket id
    fit_udg_minus: np.ndarray      # (1853,) bool
    fit_ibd12_set: set[tuple[int, int]]  # (u, v) in 0..1852 with max_cm >= 12.0
    fit_pc_nn: np.ndarray          # (1853, 20) int32 nearest same-reg PC neighbors
    # Different-chromosome flanking null block (chr22 for ch!=22, chr21 for ch==22)
    null_com_22: np.ndarray        # (1853, M22c) int8
    null_rare_22: np.ndarray       # (1853, M22r) int8
    null_com_21: np.ndarray        # (1853, M21c) int8
    null_rare_21: np.ndarray       # (1853, M21r) int8


_STATE: SharedState | None = None


def _process_chrom(chrom: int) -> dict[str, Any]:
    st = _STATE
    assert st is not None
    cm_all, cols_all = st.tv[chrom]
    bps_all = np.array([st.positions[int(c)] for c in cols_all.tolist()], dtype=np.int64)
    col_to_cm = dict(zip(cols_all.tolist(), cm_all.tolist()))

    # 1. Scan reference for < 3% MAF transversions (AllRare) and >= 5% MAF common TVs (for flanking IBS)
    rare_cols_l, rare_maf_l, rare_cov_l, rare_minor_l, rare_bp_l, rare_cm_l = [], [], [], [], [], []
    com_cols_l, com_cm_l = [], []
    for begin in range(0, len(cols_all), 512):
        batch = cols_all[begin:begin + 512]
        raw = unpack_dosage(st.packed, st.ref_panel_rows, batch)
        stats = reference_statistics(raw)
        maf = np.minimum(stats.smoothed, 1.0 - stats.smoothed)
        picked_r = np.flatnonzero(stats.eligible & (maf < 0.03))
        if len(picked_r):
            sd = single_draws(raw[:, picked_r])
            cov = (sd >= 0).mean(axis=0)
            minor = (stats.smoothed[picked_r] < 0.5).astype(np.int8)
            for j, idx in enumerate(picked_r.tolist()):
                c_id = int(batch[idx])
                rare_cols_l.append(c_id)
                rare_maf_l.append(float(maf[idx]))
                rare_cov_l.append(float(cov[j]))
                rare_minor_l.append(int(minor[j]))
                rare_bp_l.append(int(st.positions[c_id]))
                rare_cm_l.append(float(col_to_cm[c_id]))
        picked_c = np.flatnonzero(stats.eligible & (maf >= 0.05))
        if len(picked_c):
            for idx in picked_c.tolist():
                c_id = int(batch[idx])
                com_cols_l.append(c_id)
                com_cm_l.append(float(col_to_cm[c_id]))

    rare_cols = np.array(rare_cols_l, dtype=np.int64)
    rare_maf = np.array(rare_maf_l, dtype=np.float64)
    rare_minor = np.array(rare_minor_l, dtype=np.int8)
    rare_bp = np.array(rare_bp_l, dtype=np.int64)
    rare_cm = np.array(rare_cm_l, dtype=np.float64)
    com_cols = np.array(com_cols_l, dtype=np.int64)
    com_cm = np.array(com_cm_l, dtype=np.float64)

    # Unpack catalog & eval draws on rare_cols, plus fit_only common TVs for flanking IBS
    cat_rare_raw = single_draws(unpack_dosage(st.packed, st.cat_panel_rows, rare_cols))
    eval_rare_raw = single_draws(unpack_dosage(st.packed, st.eval_panel_rows, rare_cols))
    fit_com_clean = single_draws(unpack_dosage(st.packed, st.eval_panel_rows[st.fit_eval_pos], com_cols))
    fit_rare_clean = polarize_minor_draws(eval_rare_raw[st.fit_eval_pos], rare_minor)

    cat_rare_pol = polarize_minor_draws(cat_rare_raw, rare_minor)
    n_cat = len(st.cat_panel_rows)

    # 2. Nominate MiniY_All & MiniY_Tier1 strictly on catalog across ALL 12 REGIONS_12
    clusters = st.clusters_by_chrom.get(chrom, [])
    cat_reg_masks = [np.flatnonzero(st.cat_reg12 == r) for r in range(N_REG)]
    non_afr_mask = np.ones(n_cat, dtype=bool)
    non_afr_mask[st.cat_ssa_local] = False

    miniy_specs: list[dict[str, Any]] = []
    for cl in clusters:
        if is_structural_interval(chrom, int(cl.bps.min()), int(cl.bps.max()), cl.span_cm):
            continue
        r_ix = np.searchsorted(rare_cols, cl.cols)
        assert np.array_equal(rare_cols[r_ix], cl.cols)
        obs_cat = polarize_minor_draws(cat_rare_raw[:, r_ix], cl.minor_draws)
        base_mod = fit_rare_cluster(obs_cat, cl.p_ref_minor, max_k=2)
        n_states = base_mod.n_states

        m_ssa, _, _ = fit_two_copy_em(
            obs_cat[st.cat_ssa_local], base_mod.theta, base_mod.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_mod.pi, alpha_pi=2.0,
        )
        m_nonafr, _, _ = fit_two_copy_em(
            obs_cat[non_afr_mask], base_mod.theta, base_mod.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_mod.pi, alpha_pi=2.0,
        )
        m_pre, _, ec_pre = fit_two_copy_em(
            obs_cat[st.cat_prelgm_local], base_mod.theta, base_mod.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_mod.pi, alpha_pi=2.0,
        )
        m_all, _, ec_all = fit_two_copy_em(
            obs_cat, base_mod.theta, base_mod.pi, cl.p_ref_minor,
            update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_mod.pi, alpha_pi=2.0,
        )
        tot_copies = float(ec_all.sum())
        reg_copies = np.zeros((N_REG, n_states), dtype=np.float64)
        for r in range(N_REG):
            _, _, ec_r = fit_two_copy_em(
                obs_cat[cat_reg_masks[r]], base_mod.theta, base_mod.pi, cl.p_ref_minor,
                update_theta=False, update_bg=True, alpha_bg=2.0, pi_prior=base_mod.pi, alpha_pi=2.0,
            )
            reg_copies[r] = ec_r

        for k in range(1, n_states):
            ooa = (m_ssa.pi[k] >= 0.02) and (m_nonafr.pi[k] >= 0.01)
            pre = (ec_pre[k] >= 1.0) and (m_pre.pi[k] >= 0.02)
            if ooa or pre:
                continue
            best_r, best_enr = -1, 0.0
            for r in range(N_REG):
                c_r = float(reg_copies[r, k])
                n_r = float(reg_copies[r].sum())
                rest_c = max(0.0, float(ec_all[k]) - c_r)
                rest_n = max(1.0, tot_copies - n_r)
                p_r = c_r / max(1.0, n_r)
                p_rest = (rest_c + 0.5) / (rest_n + 1.0)
                enr = p_r / max(p_rest, 1e-6)
                if c_r >= 4.0 and enr >= 5.0 and enr > best_enr:
                    best_enr, best_r = enr, r
            if best_r >= 0:
                miniy_specs.append({
                    "id": f"{cl.cluster_id}:h{k}",
                    "cluster_id": cl.cluster_id,
                    "k": k,
                    "n_markers": cl.n_markers,
                    "is_tier1": cl.n_markers >= 3,
                    "r_ix": r_ix,
                    "minor_draws": cl.minor_draws,
                    "model": base_mod,
                    "peak_reg": best_r,
                    "cat_pi": float(m_all.pi[k]),
                    "cat_enrich": best_enr,
                    "start_cm": float(cl.start_cm),
                    "end_cm": float(cl.end_cm),
                    "mid_cm": 0.5 * (float(cl.start_cm) + float(cl.end_cm)),
                    "bp_start": int(cl.bps.min()),
                })

    # 3. Nominate fair catalog-only RegRareSNP_All & RegRareSNP_Matched across ALL 12 REGIONS_12
    struct_snp = local_recomb_desert_mask(rare_bp, rare_cm, chrom)
    # Vectorized catalog regional frequencies on polarized rare SNPs
    sub_ssa = cat_rare_pol[st.cat_ssa_local]
    p_ssa = (sub_ssa == 1).sum(axis=0) / np.maximum((sub_ssa >= 0).sum(axis=0), 1)
    sub_nafr = cat_rare_pol[non_afr_mask]
    p_nafr = (sub_nafr == 1).sum(axis=0) / np.maximum((sub_nafr >= 0).sum(axis=0), 1)
    sub_pre = cat_rare_pol[st.cat_prelgm_local]
    k_pre = (sub_pre == 1).sum(axis=0)
    p_pre = k_pre / np.maximum((sub_pre >= 0).sum(axis=0), 1)

    n_tot_snp = (cat_rare_pol >= 0).sum(axis=0).astype(np.float64)
    k_tot_snp = (cat_rare_pol == 1).sum(axis=0).astype(np.float64)
    p_cat_snp = k_tot_snp / np.maximum(n_tot_snp, 1.0)

    best_r_snp = np.full(len(rare_cols), -1, dtype=np.int32)
    best_enr_snp = np.zeros(len(rare_cols), dtype=np.float64)
    for r in range(N_REG):
        sub_r = cat_rare_pol[cat_reg_masks[r]]
        nr = (sub_r >= 0).sum(axis=0).astype(np.float64)
        kr = (sub_r == 1).sum(axis=0).astype(np.float64)
        pr = kr / np.maximum(nr, 1.0)
        p_rest = (np.maximum(0.0, k_tot_snp - kr) + 0.5) / (np.maximum(1.0, n_tot_snp - nr) + 1.0)
        enr = pr / np.maximum(p_rest, 1e-6)
        qual = (kr >= 4.0) & (enr >= 5.0) & (enr > best_enr_snp)
        best_r_snp = np.where(qual, r, best_r_snp)
        best_enr_snp = np.where(qual, enr, best_enr_snp)

    ooa_snp = (p_ssa >= 0.02) & (p_nafr >= 0.01)
    pre_snp = (k_pre >= 1) & (p_pre >= 0.02)
    reg_snp_mask = (~struct_snp) & (~ooa_snp) & (~pre_snp) & (best_r_snp >= 0)
    reg_snp_idx = np.flatnonzero(reg_snp_mask)
    reg_snp_regs = best_r_snp[reg_snp_idx]
    reg_snp_pis = p_cat_snp[reg_snp_idx]

    miniy_regs = np.array([s["peak_reg"] for s in miniy_specs], dtype=np.int32)
    miniy_pis = np.array([s["cat_pi"] for s in miniy_specs], dtype=np.float64)
    miniy_tier1_mask = np.array([s["is_tier1"] for s in miniy_specs], dtype=bool)
    miniy_ids = [s["id"] for s in miniy_specs]

    matched_reg_idx, matched_reg_regs = _match_reg_snps(
        miniy_regs, miniy_pis, reg_snp_idx, reg_snp_regs, reg_snp_pis, chrom,
    )
    atlas_col_set = {int(c) for cl in clusters for c in cl.cols.tolist()}
    non_atlas_idx = np.array([i for i, c in enumerate(rare_cols.tolist()) if c not in atlas_col_set], dtype=np.int64)
    unfilt_matched_idx = _match_unfiltered_rare(len(miniy_specs), miniy_pis, non_atlas_idx, rare_maf[non_atlas_idx], chrom)

    # Precompute batch-artifact site mask on rare_cols
    rng_batch = np.random.default_rng(_seed(f"study86-batch|{chrom}"))
    batch_site_mask = rng_batch.random(len(rare_cols)) < 0.005

    # Precompute flanking index arrays for each marker on chrom (strictly excluding +-0.05 cM!)
    def _build_rings(starts: np.ndarray, ends: np.ndarray) -> list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
        rings = []
        for s_cm, e_cm in zip(starts.tolist(), ends.tolist()):
            # Distance outside [s_cm, e_cm]
            dc = np.where(com_cm < s_cm, s_cm - com_cm, np.where(com_cm > e_cm, com_cm - e_cm, -1.0))
            dr = np.where(rare_cm < s_cm, s_cm - rare_cm, np.where(rare_cm > e_cm, rare_cm - e_cm, -1.0))
            rings.append((
                np.flatnonzero((dc >= 0.05) & (dc < 0.50)),
                np.flatnonzero((dc >= 0.50) & (dc < 1.50)),
                np.flatnonzero((dc >= 1.50) & (dc < 4.00)),
                np.flatnonzero((dr >= 0.05) & (dr < 0.50)),
                np.flatnonzero((dr >= 0.50) & (dr < 1.50)),
                np.flatnonzero((dr >= 1.50) & (dr < 4.00)),
            ))
        return rings

    miniy_rings = _build_rings(
        np.array([s["start_cm"] for s in miniy_specs], dtype=np.float64),
        np.array([s["end_cm"] for s in miniy_specs], dtype=np.float64),
    )
    mreg_rings = _build_rings(rare_cm[matched_reg_idx], rare_cm[matched_reg_idx])
    unfilt_rings = _build_rings(rare_cm[unfilt_matched_idx], rare_cm[unfilt_matched_idx])

    null_com = st.null_com_21 if chrom == 22 else st.null_com_22
    null_rare = st.null_rare_21 if chrom == 22 else st.null_rare_22

    # 4. Evaluate across all 4 noise modes
    n_eval = len(st.eval_panel_rows)
    n_mf = len(st.trios_mf)
    n_cpl = len(st.couple_pairs)

    t1_mend: dict[tuple[str, str], dict[str, int]] = {}
    t1_mend_shuf: dict[str, dict[str, int]] = {}
    # Per-trio parent-of-origin counts: (noise, method) -> (n_mf, 6) [carried, pat_only, mat_only, both, neither, unass]
    # for both ALL markers and NON-EUR/East-Eurasian markers!
    t1_poo_all: dict[tuple[str, str], np.ndarray] = {}
    t1_poo_ea: dict[tuple[str, str], np.ndarray] = {}
    t1_poo_ea_shuf: dict[str, np.ndarray] = {}
    # Per-couple carrier counts (father, mother) for ALL markers & non-EUR markers (clean only + err_1.0%)
    t1_cpl_counts: dict[tuple[str, str], np.ndarray] = {}  # (n_cpl, 4): f_all, m_all, f_noneur, m_noneur
    t1_site_eval_counts: dict[str, np.ndarray] = {}  # clean: (n_eval, 2) [all_car, ea_car]

    # Track 2A tallies: (noise, method, dt_bin, ibd_flag) -> [n_events, same_peak, same_reg12, same_macro, both_udg_m, eur_noneur]
    t2_tallies: dict[tuple[str, str, int, int], list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    # Unique person pairs (u, v) for selected methods on clean & err_1.0% (dt>=500, no_ibd12)
    t2_unique_pairs: dict[tuple[str, str], set[tuple[int, int]]] = defaultdict(set)
    # Track 2B flanking IBS diffs per marker-pair (noise, method) -> list of (d_near_c, d_mid_c, d_far_c, d_null_c, d_near_r, d_mid_r, d_far_r, d_null_r, is_eur_noneur)
    t2_flank_records: dict[tuple[str, str], list[tuple[float, float, float, float, float, float, float, float, int]]] = defaultdict(list)
    # Track 2C European carrier flags on non-European markers (clean & err_1.0%) for PC-lift validation
    t2_eur_car_cnt: dict[tuple[str, str], np.ndarray] = {}  # (1853,) count of carried East-Eurasian/non-Eur markers shared with >=500yr older non-Eur carrier
    # Dossier candidates (clean, MiniY_All / MiniY_Tier1, dt>=500, no_ibd12)
    t2_dossiers: list[tuple[Any, ...]] = []

    for nname, sym_eps, bfrac in NOISE_MODES:
        rng_nz = np.random.default_rng(_seed(f"study86-noise|{chrom}|{nname}"))
        bm = batch_site_mask if bfrac > 0 else None
        obs_eval_raw = apply_noise_to_draws(eval_rare_raw, rare_minor, sym_eps, bm, rng_nz)
        obs_eval_pol = polarize_minor_draws(obs_eval_raw, rare_minor)

        # Call MiniY_All (strict >=2 minor), MiniY_Tier1, MiniY_Post (P>=0.80 any minor)
        n_my = len(miniy_specs)
        my_strict = np.full((n_eval, n_my), -1, dtype=np.int8)
        my_post = np.full((n_eval, n_my), -1, dtype=np.int8)
        for mi, sp in enumerate(miniy_specs):
            sub_o = polarize_minor_draws(obs_eval_raw[:, sp["r_ix"]], sp["minor_draws"])
            cf_v = (sub_o >= 0).mean(axis=1)
            n_min = (sub_o == 1).sum(axis=1)
            p_car = two_copy_carrier_posterior(sub_o, sp["model"], mode="pseudohaploid")[:, sp["k"] - 1]
            # Strict (Study 74 rule)
            is_car_s = (cf_v >= 0.50) & (p_car >= 0.80) & (n_min >= 2)
            is_nc_s = (cf_v >= 0.50) & (p_car <= 0.05) & (n_min == 0)
            my_strict[is_car_s, mi] = 1
            my_strict[is_nc_s, mi] = 0
            # Probabilistic (allows 1-minor partial evidence)
            is_car_p = (cf_v >= 0.50) & (p_car >= 0.80)
            is_nc_p = (cf_v >= 0.50) & (p_car <= 0.05)
            my_post[is_car_p, mi] = 1
            my_post[is_nc_p, mi] = 0

        my_tier1 = my_strict[:, miniy_tier1_mask]
        snp_mreg = obs_eval_pol[:, matched_reg_idx]
        snp_areg = obs_eval_pol[:, reg_snp_idx]
        snp_unfilt = obs_eval_pol[:, unfilt_matched_idx]

        method_mats: dict[str, tuple[np.ndarray, np.ndarray]] = {
            "MiniY_All": (my_strict, miniy_regs),
            "MiniY_Tier1": (my_tier1, miniy_regs[miniy_tier1_mask]),
            "MiniY_Post": (my_post, miniy_regs),
            "RegRareSNP_Matched": (snp_mreg, matched_reg_regs),
            "RegRareSNP_All": (snp_areg, reg_snp_regs),
            "MatchedRareSNP": (snp_unfilt, np.full(len(unfilt_matched_idx), -1, dtype=np.int32)),
        }

        # --- Track 1: Mendelian + Parent-of-Origin + Couples ---
        for mname, (smat, mregs) in method_mats.items():
            t1_mend[(nname, mname)] = compute_trio_mendelian_counts(
                smat, st.trios_all, st.pc_pairs, st.sib_pairs, st.unrel_pairs,
                st.chains3, st.chains4, st.trio_udg_minus,
            )
            if nname == "clean":
                t1_mend_shuf[mname] = compute_trio_mendelian_counts(
                    smat, st.trios_shuf, st.pc_pairs, st.sib_pairs, st.unrel_pairs,
                    st.chains3, st.chains4, st.trio_udg_minus[:len(st.trios_shuf)],
                )

            # Parent-of-origin per M+F trio
            def _poo_counts(mat_sub: np.ndarray, trios_arr: np.ndarray) -> np.ndarray:
                out_p = np.zeros((len(trios_arr), 6), dtype=np.int32)
                if mat_sub.shape[1] == 0:
                    return out_p
                fa = mat_sub[trios_arr[:, 0]]
                mo = mat_sub[trios_arr[:, 1]]
                ch = mat_sub[trios_arr[:, 2]]
                c1 = ch == 1
                out_p[:, 0] = c1.sum(axis=1)
                out_p[:, 1] = (c1 & (fa == 1) & (mo == 0)).sum(axis=1)
                out_p[:, 2] = (c1 & (fa == 0) & (mo == 1)).sum(axis=1)
                out_p[:, 3] = (c1 & (fa == 1) & (mo == 1)).sum(axis=1)
                out_p[:, 4] = (c1 & (fa == 0) & (mo == 0)).sum(axis=1)
                out_p[:, 5] = out_p[:, 0] - out_p[:, 1:5].sum(axis=1)
                return out_p

            t1_poo_all[(nname, mname)] = _poo_counts(smat, st.trios_mf)
            # East-Eurasian / non-European regional markers for discordant Avar couple validation
            ea_reg_mask = (mregs >= 0) & (MACRO_OF_REG12[np.maximum(mregs, 0)] == 2)
            t1_poo_ea[(nname, mname)] = _poo_counts(smat[:, ea_reg_mask], st.trios_mf)
            if nname == "clean":
                t1_poo_ea_shuf[mname] = _poo_counts(smat[:, ea_reg_mask], st.trios_shuf)

            # Per-couple carrier counts (Module 1C)
            if nname in ("clean", "err_1.0%"):
                f_m = smat[st.couple_pairs[:, 0]]
                m_m = smat[st.couple_pairs[:, 1]]
                noneur_mask = (mregs >= 0) & (mregs != EURO_IDX)
                cc = np.zeros((n_cpl, 4), dtype=np.int32)
                if smat.shape[1]:
                    cc[:, 0] = (f_m == 1).sum(axis=1)
                    cc[:, 1] = (m_m == 1).sum(axis=1)
                if noneur_mask.any():
                    cc[:, 2] = (f_m[:, noneur_mask] == 1).sum(axis=1)
                    cc[:, 3] = (m_m[:, noneur_mask] == 1).sum(axis=1)
                t1_cpl_counts[(nname, mname)] = cc
            if nname == "clean":
                se = np.zeros((n_eval, 2), dtype=np.int32)
                if smat.shape[1]:
                    se[:, 0] = (smat == 1).sum(axis=1)
                if ea_reg_mask.any():
                    se[:, 1] = (smat[:, ea_reg_mask] == 1).sum(axis=1)
                t1_site_eval_counts[mname] = se

        # --- Track 2: Cross-site deep lineage tracing on 1,853 fit_only ---
        # Prepare ring map for Track 2B flanking validation
        flank_ring_map = {
            "MiniY_All": miniy_rings,
            "MiniY_Tier1": [miniy_rings[i] for i in np.flatnonzero(miniy_tier1_mask).tolist()],
            "RegRareSNP_Matched": mreg_rings,
            "MatchedRareSNP": unfilt_rings,
        }
        rng_fl = np.random.default_rng(_seed(f"study86-flank|{chrom}|{nname}"))

        for mname, (smat, mregs) in method_mats.items():
            fmat = smat[st.fit_eval_pos]  # (1853, M)
            n_m = fmat.shape[1]
            eur_shared_cnt = np.zeros(len(st.fit_eval_pos), dtype=np.int32)
            do_flank = mname in FLANK_METHODS
            rings_m = flank_ring_map.get(mname)
            my_tier1_ids = [miniy_ids[i] for i in np.flatnonzero(miniy_tier1_mask).tolist()] if mname == "MiniY_Tier1" else None

            for j in range(n_m):
                cars = np.flatnonzero(fmat[:, j] == 1)
                if len(cars) < 2:
                    continue
                pk = int(mregs[j])
                # Collect cross-site pairs among carriers
                flank_cands = []
                # Track whether any non-European carrier is >=500 yr older for Track 2C
                is_noneur_marker = (pk >= 0) and (pk != EURO_IDX)
                for a_i in range(len(cars)):
                    u = int(cars[a_i])
                    su = int(st.fit_site_id[u])
                    ru = int(st.fit_reg12[u])
                    mu = int(MACRO_OF_REG12[ru])
                    cu = float(st.fit_ce[u])
                    uu = bool(st.fit_udg_minus[u])
                    for b_i in range(a_i + 1, len(cars)):
                        v = int(cars[b_i])
                        if su == int(st.fit_site_id[v]):
                            continue
                        rv = int(st.fit_reg12[v])
                        mv = int(MACRO_OF_REG12[rv])
                        dt = abs(cu - float(st.fit_ce[v]))
                        db = dt_bin_idx(dt)
                        ibd = 1 if (u, v) in st.fit_ibd12_set else 0
                        same_pk = 1 if (pk >= 0 and ru == pk and rv == pk) else 0
                        same_r = 1 if ru == rv else 0
                        same_m = 1 if mu == mv else 0
                        both_um = 1 if (uu and bool(st.fit_udg_minus[v])) else 0
                        eur_ne = 1 if ((ru == EURO_IDX) != (rv == EURO_IDX)) else 0

                        rec = t2_tallies[(nname, mname, db, ibd)]
                        rec[0] += 1
                        rec[1] += same_pk
                        rec[2] += same_r
                        rec[3] += same_m
                        rec[4] += both_um
                        rec[5] += eur_ne

                        if ibd == 0 and dt >= 500.0:
                            if mname in ("MiniY_All", "MiniY_Tier1", "RegRareSNP_Matched", "MatchedRareSNP") and nname in ("clean", "err_1.0%"):
                                t2_unique_pairs[(nname, mname)].add((u, v))
                            if is_noneur_marker and eur_ne == 1:
                                # Check if the non-European carrier is >= 500 yr older than the European carrier
                                if ru == EURO_IDX and float(st.fit_ce[v]) <= cu - 500.0:
                                    eur_shared_cnt[u] += 1
                                elif rv == EURO_IDX and cu <= float(st.fit_ce[v]) - 500.0:
                                    eur_shared_cnt[v] += 1
                            if do_flank:
                                flank_cands.append((u, v, db, eur_ne, dt))

                # Subsample at most 25 pairs per marker for Track 2B flanking IBS (prevents single common marker from dominating!)
                if do_flank and flank_cands and rings_m is not None:
                    if len(flank_cands) > 25:
                        pick = rng_fl.choice(len(flank_cands), size=25, replace=False)
                        flank_cands = [flank_cands[int(i)] for i in sorted(pick.tolist())]
                    c_near, c_mid, c_far, r_near, r_mid, r_far = rings_m[j]
                    car_set = set(cars.tolist())
                    for u, v, db, eur_ne, dt in flank_cands:
                        # Find deterministic PC-matched non-sharing control pair (uc, vc) in same regions & dt_bin
                        uc = vc = -1
                        nn_u = st.fit_pc_nn[u]
                        nn_v = st.fit_pc_nn[v]
                        for cand_u in nn_u.tolist():
                            if cand_u < 0 or cand_u == u or cand_u == v:
                                continue
                            scu = int(st.fit_site_id[cand_u])
                            cu_c = float(st.fit_ce[cand_u])
                            for cand_v in nn_v.tolist():
                                if cand_v < 0 or cand_v == u or cand_v == v or cand_v == cand_u:
                                    continue
                                if scu == int(st.fit_site_id[cand_v]):
                                    continue
                                if cand_u in car_set and cand_v in car_set:
                                    continue
                                p_key = (cand_u, cand_v) if cand_u < cand_v else (cand_v, cand_u)
                                if p_key in st.fit_ibd12_set:
                                    continue
                                if dt_bin_idx(abs(cu_c - float(st.fit_ce[cand_v]))) != db:
                                    continue
                                uc, vc = cand_u, cand_v
                                break
                            if uc >= 0:
                                break
                        if uc < 0:
                            # Fallback relaxing dt_bin to >=500 yr
                            for cand_u in nn_u.tolist():
                                if cand_u < 0 or cand_u == u or cand_u == v:
                                    continue
                                scu = int(st.fit_site_id[cand_u])
                                cu_c = float(st.fit_ce[cand_u])
                                for cand_v in nn_v.tolist():
                                    if cand_v < 0 or cand_v == u or cand_v == v or cand_v == cand_u:
                                        continue
                                    if scu == int(st.fit_site_id[cand_v]):
                                        continue
                                    if cand_u in car_set and cand_v in car_set:
                                        continue
                                    p_key = (cand_u, cand_v) if cand_u < cand_v else (cand_v, cand_u)
                                    if p_key in st.fit_ibd12_set:
                                        continue
                                    if abs(cu_c - float(st.fit_ce[cand_v])) < 500.0:
                                        continue
                                    uc, vc = cand_u, cand_v
                                    break
                                if uc >= 0:
                                    break
                        if uc < 0:
                            continue

                        # Measure independent CLEAN flanking IBS (using untouched flanking genotypes — or wait:
                        # using untouched flanking genotypes directly tests physical truth of whether the called pair shares an ancestral haplotype!)
                        def _ring_diff(c_ix: np.ndarray, r_ix: np.ndarray, mat_c: np.ndarray, mat_r: np.ndarray) -> tuple[float, float]:
                            i1, _, r1, _ = compute_flanking_ibs_for_pair(mat_c[u, c_ix], mat_c[v, c_ix], mat_r[u, r_ix], mat_r[v, r_ix])
                            i2, _, r2, _ = compute_flanking_ibs_for_pair(mat_c[uc, c_ix], mat_c[vc, c_ix], mat_r[uc, r_ix], mat_r[vc, r_ix])
                            dc_v = (i1 - i2) if (math.isfinite(i1) and math.isfinite(i2)) else float("nan")
                            dr_v = (r1 - r2) if (math.isfinite(r1) and math.isfinite(r2)) else float("nan")
                            return dc_v, dr_v

                        dnc, dnr = _ring_diff(c_near, r_near, fit_com_clean, fit_rare_clean)
                        dmc, dmr = _ring_diff(c_mid, r_mid, fit_com_clean, fit_rare_clean)
                        dfc, dfr = _ring_diff(c_far, r_far, fit_com_clean, fit_rare_clean)
                        # Distant chromosome null
                        i1_0, _, r1_0, _ = compute_flanking_ibs_for_pair(null_com[u], null_com[v], null_rare[u], null_rare[v])
                        i2_0, _, r2_0, _ = compute_flanking_ibs_for_pair(null_com[uc], null_com[vc], null_rare[uc], null_rare[vc])
                        d0c = (i1_0 - i2_0) if (math.isfinite(i1_0) and math.isfinite(i2_0)) else float("nan")
                        d0r = (r1_0 - r2_0) if (math.isfinite(r1_0) and math.isfinite(r2_0)) else float("nan")

                        t2_flank_records[(nname, mname)].append((dnc, dmc, dfc, d0c, dnr, dmr, dfr, d0r, eur_ne))

                        if nname == "clean" and mname == "MiniY_Tier1" and my_tier1_ids is not None and math.isfinite(dnc):
                            t2_dossiers.append((
                                my_tier1_ids[j], chrom, pk, u, v, round(dt, 1), eur_ne,
                                round(dnc, 4), round(dmc, 4) if math.isfinite(dmc) else float("nan"),
                            ))

            if nname in ("clean", "err_1.0%") and mname in ("MiniY_All", "MiniY_Tier1", "RegRareSNP_Matched"):
                t2_eur_car_cnt[(nname, mname)] = eur_shared_cnt

    return {
        "chrom": chrom,
        "n_allrare": len(rare_cols),
        "n_miniy_all": len(miniy_specs),
        "n_miniy_tier1": int(miniy_tier1_mask.sum()),
        "n_reg_snp_all": len(reg_snp_idx),
        "n_reg_snp_matched": len(matched_reg_idx),
        "n_unfilt_matched": len(unfilt_matched_idx),
        "miniy_ids": miniy_ids,
        "t1_mend": t1_mend,
        "t1_mend_shuf": t1_mend_shuf,
        "t1_poo_all": t1_poo_all,
        "t1_poo_ea": t1_poo_ea,
        "t1_poo_ea_shuf": t1_poo_ea_shuf,
        "t1_cpl_counts": t1_cpl_counts,
        "t1_site_eval_counts": t1_site_eval_counts,
        "t2_tallies": dict(t2_tallies),
        "t2_unique_pairs": dict(t2_unique_pairs),
        "t2_flank_records": dict(t2_flank_records),
        "t2_eur_car_cnt": t2_eur_car_cnt,
        "t2_dossiers": t2_dossiers,
    }


def extract_pedigrees_and_ibd(release_dir: Path, cohort: Any) -> dict[str, Any]:
    """Extract verified directed pedigree graph (Study 74 exact rules) plus merged.jsonl IBD segments."""
    idx_by_mid = cohort.index_by_person
    sex_by_mid: dict[str, str] = {}
    site_by_mid: dict[str, str] = {}
    family_by_mid: dict[str, str] = {}

    for m in cohort.members:
        mid = m.master_id
        family_by_mid[mid] = m.family
        site_by_mid[mid] = _site_bucket(str(m.registry.get("site") or m.roster.get("site") or ""))
        s = (m.roster.get("sex") or "").strip()
        if s in ("M", "F"):
            sex_by_mid[mid] = s

    with (release_dir / "regional_annotations.tsv").open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            mid = r["master_id"]
            if mid not in sex_by_mid and r.get("sex") in ("M", "F"):
                sex_by_mid[mid] = r["sex"]

    gid_to_mid: dict[str, str] = {}
    ibd_max_cm: dict[tuple[str, str], float] = {}
    ibd_sum_cm: dict[tuple[str, str], float] = defaultdict(float)
    linked_pairs: set[tuple[str, str]] = set()
    with (release_dir / "merged.jsonl").open() as f:
        for line in f:
            d = json.loads(line)
            k = d.get("kind")
            if k == "person":
                gid_to_mid[d["id"]] = d.get("master_id") or d["id"]
            elif k == "link":
                a = gid_to_mid.get(d["a"], d["a"])
                b = gid_to_mid.get(d["b"], d["b"])
                if a == b:
                    continue
                pair = (a, b) if a < b else (b, a)
                linked_pairs.add(pair)
                sp = d.get("span")
                if sp and len(sp) >= 5:
                    lcm = float(sp[4]) - float(sp[3])
                    ibd_sum_cm[pair] += lcm
                    if lcm > ibd_max_cm.get(pair, 0.0):
                        ibd_max_cm[pair] = lcm

    directed_pc: dict[tuple[str, str], str] = {}
    full_sibs: dict[tuple[str, str], str] = {}
    arm_files = sorted(
        list((release_dir / "evidence").glob("*.jsonl"))
        + [p for p in release_dir.glob("*.jsonl") if p.name != "merged.jsonl"]
    )
    for path in arm_files:
        with path.open() as f:
            for line in f:
                d = json.loads(line)
                if d.get("kind") != "arm":
                    continue
                ev = d.get("evidence")
                a, b = d.get("a"), d.get("b")
                if not a or not b:
                    continue
                ma, mb = gid_to_mid.get(a, a), gid_to_mid.get(b, b)
                if ma == mb:
                    continue
                pair = (ma, mb) if ma < mb else (mb, ma)
                linked_pairs.add(pair)
                par = d.get("parent")
                src = str(d.get("source") or "")
                if ev == "parent_child" and par in (a, b):
                    pm = gid_to_mid.get(par, par)
                    cm = mb if par == a else ma
                    directed_pc[(pm, cm)] = path.name
                elif "full_sibling" in src or "VERIFIED_FULL_SIB" in src:
                    full_sibs[pair] = path.name

    pc_edges = sorted((p, c) for (p, c) in directed_pc if p in idx_by_mid and c in idx_by_mid)
    sib_edges = sorted((a, b) for (a, b) in full_sibs if a in idx_by_mid and b in idx_by_mid)
    for p, c in pc_edges:
        assert cohort.members[idx_by_mid[p]].role != "catalog" and cohort.members[idx_by_mid[c]].role != "catalog"
    for a, b in sib_edges:
        assert cohort.members[idx_by_mid[a]].role != "catalog" and cohort.members[idx_by_mid[b]].role != "catalog"

    parents_of: dict[str, set[str]] = defaultdict(set)
    children_of: dict[str, set[str]] = defaultdict(set)
    for p, c in pc_edges:
        parents_of[c].add(p)
        children_of[p].add(c)

    mf_trios: list[tuple[str, str, str]] = []
    all_trios: list[tuple[str, str, str]] = []
    couples: dict[tuple[str, str], list[str]] = defaultdict(list)
    for c in sorted(parents_of):
        ps = sorted(parents_of[c])
        if len(ps) == 2:
            p1, p2 = ps
            s1, s2 = sex_by_mid.get(p1), sex_by_mid.get(p2)
            if {s1, s2} == {"M", "F"}:
                fa, mo = (p1, p2) if s1 == "M" else (p2, p1)
                mf_trios.append((fa, mo, c))
                all_trios.append((fa, mo, c))
                couples[(fa, mo)].append(c)
            else:
                all_trios.append((p1, p2, c))

    chains3 = sorted((gp, p, c) for (gp, p) in pc_edges for c in sorted(children_of[p]))
    chains4 = sorted((ggp, gp, p, c) for (ggp, gp, p) in chains3 for c in sorted(children_of[p]))

    # Connected pedigree components
    adj: dict[str, set[str]] = defaultdict(set)
    for p, c in pc_edges:
        adj[p].add(c); adj[c].add(p)
    for a, b in sib_edges:
        adj[a].add(b); adj[b].add(a)
    comp_of: dict[str, int] = {}
    cid = 0
    for node in sorted(adj):
        if node in comp_of:
            continue
        stack = [node]
        comp_of[node] = cid
        while stack:
            cur = stack.pop()
            for nb in sorted(adj[cur]):
                if nb not in comp_of:
                    comp_of[nb] = cid
                    stack.append(nb)
        cid += 1

    # Non-catalog same-site unrelated pairs at pedigree sites
    pc_sites = {site_by_mid[c] for _, c in pc_edges if site_by_mid.get(c)}
    by_site: dict[str, list[str]] = defaultdict(list)
    for m in cohort.members:
        if m.role == "catalog":
            continue
        s = site_by_mid[m.master_id]
        if s in pc_sites:
            by_site[s].append(m.master_id)

    rng_u = np.random.default_rng(_seed("study86-unrel-pairs"))
    unrel_pairs: list[tuple[str, str]] = []
    for s in sorted(pc_sites):
        mems = sorted(by_site[s])
        cands = []
        for i in range(len(mems)):
            for j in range(i + 1, len(mems)):
                a, b = mems[i], mems[j]
                if family_by_mid[a] == family_by_mid[b]:
                    continue
                if (a, b) in linked_pairs:
                    continue
                if a in comp_of and b in comp_of and comp_of[a] == comp_of[b]:
                    continue
                cands.append((a, b))
        if len(cands) > 500:
            pick = sorted(rng_u.choice(len(cands), size=500, replace=False).tolist())
            cands = [cands[k] for k in pick]
        unrel_pairs.extend(cands)

    return {
        "pc_edges": pc_edges,
        "sib_edges": sib_edges,
        "mf_trios": mf_trios,
        "all_trios": all_trios,
        "couples": sorted(couples.keys()),
        "chains3": chains3,
        "chains4": chains4,
        "unrel_pairs": unrel_pairs,
        "site_by_mid": site_by_mid,
        "sex_by_mid": sex_by_mid,
        "ibd_max_cm": ibd_max_cm,
        "ibd_sum_cm": dict(ibd_sum_cm),
        "linked_pairs": linked_pairs,
        "comp_of": comp_of,
    }


def _boot_mean_ci(arr: np.ndarray, n_boot: int = 1000, seed: int = 86001) -> tuple[float, float, float, float]:
    vals = arr[np.isfinite(arr)]
    if len(vals) < 2:
        m = float(vals.mean()) if len(vals) == 1 else float("nan")
        return m, float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    bs = vals[idx].mean(axis=1)
    mean = float(vals.mean())
    se = float(bs.std(ddof=1))
    z = mean / max(se, 1e-12)
    return mean, se, z, float(np.quantile(bs, 0.025))


def _boot_prop_diff(a_ok: np.ndarray, b_ok: np.ndarray, n_boot: int = 2000, seed: int = 86002) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    na, nb = len(a_ok), len(b_ok)
    if na == 0 or nb == 0:
        return 0.0, 0.0, 0.0
    ba = a_ok[rng.integers(0, na, size=(n_boot, na))].mean(axis=1)
    bb = b_ok[rng.integers(0, nb, size=(n_boot, nb))].mean(axis=1)
    d = ba - bb
    return float(a_ok.mean() - b_ok.mean()), float(np.quantile(d, 0.025)), float(np.quantile(d, 0.975))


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

    ped = extract_pedigrees_and_ibd(Path(args.release_dir), cat.cohort)
    print(
        f"Extracted held-out pedigrees: PC={len(ped['pc_edges'])}, MF_trios={len(ped['mf_trios'])}, "
        f"couples={len(ped['couples'])}, sibs={len(ped['sib_edges'])}, 3gen={len(ped['chains3'])}, "
        f"4gen={len(ped['chains4'])}, unrel={len(ped['unrel_pairs'])}",
        flush=True,
    )

    idx_by_mid = cat.cohort.index_by_person
    reg_all = np.array([
        _classify_region_12(m.owning_panel, m.country(prefer_registry=False))
        for m in cat.cohort.members
    ], dtype=np.int32)
    ce_all = np.array([m.mean_ce for m in cat.cohort.members], dtype=np.float64)
    udg_all = np.array([_classify_udg(m) for m in cat.cohort.members])

    cat_idx = cat.cohort.catalog
    ref_idx = cat.cohort.reference
    fit_idx = cat.cohort.fit_only

    # Assemble strictly non-catalog evaluation universe (fit_only U pedigree individuals U non-catalog unrel)
    eval_set = set(fit_idx.tolist())
    for p, c in ped["pc_edges"]:
        eval_set.add(idx_by_mid[p]); eval_set.add(idx_by_mid[c])
    for a, b in ped["sib_edges"]:
        eval_set.add(idx_by_mid[a]); eval_set.add(idx_by_mid[b])
    for a, b in ped["unrel_pairs"]:
        eval_set.add(idx_by_mid[a]); eval_set.add(idx_by_mid[b])
    eval_global = np.array(sorted(eval_set), dtype=np.int64)
    for gi in eval_global.tolist():
        assert cat.cohort.members[gi].role != "catalog"
    g2e = {int(gi): i for i, gi in enumerate(eval_global.tolist())}
    mid2e = {cat.cohort.members[gi].master_id: i for i, gi in enumerate(eval_global.tolist())}

    cat_panel_rows = cat.cohort.panel_rows[cat_idx]
    ref_panel_rows = cat.cohort.panel_rows[ref_idx]
    eval_panel_rows = cat.cohort.panel_rows[eval_global]

    # Fit independent 10-PC PCA strictly on reference (zero overlap with fit_only!)
    pca_model = fit_loco_pca(cat.packed, cat.tv, ref_panel_rows, exclude_chroms=(), n_components=10)
    cat_pcs = project_pca_ridge(cat.packed, cat_panel_rows, pca_model)[0]
    eval_pcs = project_pca_ridge(cat.packed, eval_panel_rows, pca_model)[0]

    # East-Eurasian PC projection axis (catalog East_SE_Asia - NWEurope)
    cat_bg_local = np.array([
        i for i, ci in enumerate(cat_idx.tolist())
        if cat.cohort.members[ci].primary_panel in ("iron_age_nw_europe", "medieval_nw_europe")
    ], dtype=np.int64)
    bg_mu = cat_pcs[cat_bg_local].mean(axis=0)
    ea_mu = cat_pcs[reg_all[cat_idx] == EAST_ASIA_IDX].mean(axis=0)
    ea_vec = ea_mu - bg_mu
    ea_vec /= max(float(np.linalg.norm(ea_vec)), 1e-9)
    eval_ea_proj = (eval_pcs - bg_mu[None, :]) @ ea_vec

    # Build Track 1 index arrays in eval space
    trios_all = np.array([(mid2e[p1], mid2e[p2], mid2e[c]) for p1, p2, c in ped["all_trios"]], dtype=np.int32)
    trios_mf = np.array([(mid2e[f], mid2e[m], mid2e[c]) for f, m, c in ped["mf_trios"]], dtype=np.int32)
    pc_pairs = np.array([(mid2e[p], mid2e[c]) for p, c in ped["pc_edges"]], dtype=np.int32)
    sib_pairs = np.array([(mid2e[a], mid2e[b]) for a, b in ped["sib_edges"]], dtype=np.int32)
    unrel_pairs = np.array([(mid2e[a], mid2e[b]) for a, b in ped["unrel_pairs"]], dtype=np.int32)
    chains3 = np.array([(mid2e[a], mid2e[b], mid2e[c]) for a, b, c in ped["chains3"]], dtype=np.int32)
    chains4 = np.array([(mid2e[a], mid2e[b], mid2e[c], mid2e[d]) for a, b, c, d in ped["chains4"]], dtype=np.int32)
    couple_pairs = np.array([(mid2e[f], mid2e[m]) for f, m in ped["couples"]], dtype=np.int32)
    trio_udg_minus = np.array([
        any(udg_all[idx_by_mid[x]] == "udg_minus" for x in tr)
        for tr in ped["all_trios"]
    ], dtype=bool)

    # Shuffled-parent null control (permute parents across trios within the same site, or globally if site has 1 trio)
    rng_sh = np.random.default_rng(_seed("study86-trio-shuffle"))
    trios_shuf = trios_mf.copy()
    by_s_tr: dict[str, list[int]] = defaultdict(list)
    for ti, (_, _, c) in enumerate(ped["mf_trios"]):
        by_s_tr[ped["site_by_mid"][c]].append(ti)
    for s, idxs in sorted(by_s_tr.items()):
        if len(idxs) >= 3:
            # Derangement shift
            perm_f = [idxs[(k + 1) % len(idxs)] for k in range(len(idxs))]
            perm_m = [idxs[(k + 2) % len(idxs)] for k in range(len(idxs))]
            for k, ti in enumerate(idxs):
                trios_shuf[ti, 0] = trios_mf[perm_f[k], 0]
                trios_shuf[ti, 1] = trios_mf[perm_m[k], 1]
        else:
            for ti in idxs:
                r1, r2 = int(rng_sh.integers(0, len(trios_mf))), int(rng_sh.integers(0, len(trios_mf)))
                trios_shuf[ti, 0] = trios_mf[r1, 0]
                trios_shuf[ti, 1] = trios_mf[r2, 1]

    # Build Track 2 fit_only arrays
    fit_eval_pos = np.array([g2e[int(fi)] for fi in fit_idx.tolist()], dtype=np.int32)
    fit_mids = [cat.cohort.members[int(fi)].master_id for fi in fit_idx.tolist()]
    fit_mid2pos = {m: i for i, m in enumerate(fit_mids)}
    fit_reg12 = reg_all[fit_idx]
    fit_ce = ce_all[fit_idx]
    fit_udg_minus = (udg_all[fit_idx] == "udg_minus")
    fit_pcs = eval_pcs[fit_eval_pos]
    fit_ea_proj = eval_ea_proj[fit_eval_pos]
    fit_sites_str = [ped["site_by_mid"][m] for m in fit_mids]
    uniq_sites = sorted(set(fit_sites_str))
    s2id = {s: i for i, s in enumerate(uniq_sites)}
    fit_site_id = np.array([s2id[s] for s in fit_sites_str], dtype=np.int32)

    # Exact >= 12 cM IBD pairs among fit_only
    fit_ibd12_set: set[tuple[int, int]] = set()
    for (ma, mb), mcm in ped["ibd_max_cm"].items():
        if mcm >= 12.0 and ma in fit_mid2pos and mb in fit_mid2pos:
            ua, ub = fit_mid2pos[ma], fit_mid2pos[mb]
            fit_ibd12_set.add((ua, ub) if ua < ub else (ub, ua))

    # Precompute top-20 same-region PC1..PC10 nearest neighbors for every fit_only person
    n_fit = len(fit_idx)
    fit_pc_nn = np.full((n_fit, 20), -1, dtype=np.int32)
    for r in range(N_REG):
        rm = np.flatnonzero(fit_reg12 == r)
        if len(rm) < 2:
            continue
        sub_p = fit_pcs[rm]
        # Pairwise squared Euclidean distance inside region
        sq = np.sum((sub_p[:, None, :] - sub_p[None, :, :]) ** 2, axis=2)
        np.fill_diagonal(sq, 1e18)
        k_nn = min(20, len(rm) - 1)
        ord_nn = np.argsort(sq, axis=1)[:, :k_nn]
        fit_pc_nn[rm, :k_nn] = rm[ord_nn]

    # Pre-extract different-chromosome null slices (chr22 and chr21 mid 2 cM blocks) for Track 2B
    def _null_slice(ch: int) -> tuple[np.ndarray, np.ndarray]:
        cm_c, cols_c = cat.tv[ch]
        mid_c = 0.5 * (float(cm_c.min()) + float(cm_c.max()))
        sel = np.flatnonzero((cm_c >= mid_c - 1.5) & (cm_c <= mid_c + 1.5))
        bcols = cols_c[sel]
        raw_r = unpack_dosage(cat.packed, ref_panel_rows, bcols)
        st_r = reference_statistics(raw_r)
        maf = np.minimum(st_r.smoothed, 1.0 - st_r.smoothed)
        c_ix = np.flatnonzero(st_r.eligible & (maf >= 0.05))
        r_ix = np.flatnonzero(st_r.eligible & (maf < 0.03))
        f_com = single_draws(unpack_dosage(cat.packed, eval_panel_rows[fit_eval_pos], bcols[c_ix]))
        f_rar_raw = single_draws(unpack_dosage(cat.packed, eval_panel_rows[fit_eval_pos], bcols[r_ix]))
        f_rar = polarize_minor_draws(f_rar_raw, (st_r.smoothed[r_ix] < 0.5).astype(np.int8))
        return f_com, f_rar

    null_com_22, null_rare_22 = _null_slice(22)
    null_com_21, null_rare_21 = _null_slice(21)

    pidx = index_patterns(cat.store)
    cat_reg12 = reg_all[cat_idx]
    cat_ssa_local = np.flatnonzero(cat_reg12 == SSA_IDX)
    cat_prelgm_local = np.flatnonzero(ce_all[cat_idx] < -20000.0)

    global _STATE
    _STATE = SharedState(
        packed=cat.packed,
        tv=cat.tv,
        positions=cat.positions,
        ref_panel_rows=ref_panel_rows,
        cat_panel_rows=cat_panel_rows,
        eval_panel_rows=eval_panel_rows,
        cat_reg12=cat_reg12,
        cat_ssa_local=cat_ssa_local,
        cat_prelgm_local=cat_prelgm_local,
        clusters_by_chrom=pidx.clusters,
        trios_all=trios_all,
        trios_mf=trios_mf,
        trios_shuf=trios_shuf,
        trio_udg_minus=trio_udg_minus,
        pc_pairs=pc_pairs,
        sib_pairs=sib_pairs,
        unrel_pairs=unrel_pairs,
        chains3=chains3,
        chains4=chains4,
        couple_pairs=couple_pairs,
        fit_eval_pos=fit_eval_pos,
        fit_reg12=fit_reg12,
        fit_ce=fit_ce,
        fit_site_id=fit_site_id,
        fit_udg_minus=fit_udg_minus,
        fit_ibd12_set=fit_ibd12_set,
        fit_pc_nn=fit_pc_nn,
        null_com_22=null_com_22,
        null_rare_22=null_rare_22,
        null_com_21=null_com_21,
        null_rare_21=null_rare_21,
    )

    print(f"Dispatching 22 chromosomes on {args.workers} workers...", flush=True)
    ctx = multiprocessing.get_context("fork")
    results = []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        for res in ex.map(_process_chrom, CHROMS):
            results.append(res)
            print(
                f"  chr{res['chrom']:02d}: allrare={res['n_allrare']} miniy={res['n_miniy_all']} "
                f"(tier1={res['n_miniy_tier1']}) reg_snp={res['n_reg_snp_all']} matched={res['n_reg_snp_matched']} ({time.monotonic()-t0:.1f}s)",
                flush=True,
            )

    # --- QC & Study 73 descriptive overlap ---
    tot_allrare = sum(r["n_allrare"] for r in results)
    tot_miniy = sum(r["n_miniy_all"] for r in results)
    tot_tier1 = sum(r["n_miniy_tier1"] for r in results)
    tot_regsnp = sum(r["n_reg_snp_all"] for r in results)
    tot_mreg = sum(r["n_reg_snp_matched"] for r in results)
    tot_unfilt = sum(r["n_unfilt_matched"] for r in results)
    all_miniy_ids = {hid for r in results for hid in r["miniy_ids"]}

    s73_ids = set()
    s73_path = BASE / "73_regional_lineage_markers/outputs/regional_mini_y_catalog.tsv"
    if s73_path.is_file():
        with s73_path.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                s73_ids.add(row["hap_id"])
    ov_s73 = len(all_miniy_ids & s73_ids)

    qc_rows = [
        ("AllRare_TVs", tot_allrare, "reference <3% MAF"),
        ("MiniY_All_cat_only", tot_miniy, f"overlap Study73 452={ov_s73}/{len(s73_ids)}"),
        ("MiniY_Tier1_m>=3", tot_tier1, "catalog-only non-structural non-OOA >=5x"),
        ("RegRareSNP_All_cat_only", tot_regsnp, "identical catalog-only >=5x single-SNP filter"),
        ("RegRareSNP_Matched", tot_mreg, "1-to-1 within (chrom, peak_region) cat-freq matched"),
        ("MatchedRareSNP", tot_unfilt, "1-to-1 within-chrom MAF matched unfiltered"),
        ("directed_pc_pairs", len(ped["pc_edges"]), "0 catalog"),
        ("nuclear_trios_all", len(ped["all_trios"]), f"sex_resolved_MF={len(ped['mf_trios'])}"),
        ("independent_couples", len(ped["couples"]), "sex-resolved M+F"),
        ("full_siblings", len(ped["sib_edges"]), "0 catalog"),
        ("chains_3gen", len(ped["chains3"]), "directed G0->G1->G2"),
        ("chains_4gen", len(ped["chains4"]), "directed G0->G1->G2->G3"),
        ("unrel_same_site_pairs", len(ped["unrel_pairs"]), "non-catalog pedigree-site controls"),
        ("fit_only_reps", n_fit, f"IBD>=12cM pairs={len(fit_ibd12_set)}"),
    ]
    save_tsv(out_dir, "cohort_qc", "metric value note", qc_rows)

    # --- Track 1A: Mendelian lineage fidelity ---
    t1m_rows = []
    t1m_map: dict[tuple[str, str], dict[str, float]] = {}

    def _agg_mend(dicts: list[dict[str, int]]) -> dict[str, int]:
        keys = dicts[0].keys()
        return {k: sum(d[k] for d in dicts) for k in keys}

    def _emit_mend_row(nname: str, mname: str, c: dict[str, int]) -> None:
        t0 = c["t0_num"] / max(1, c["t0_den"])
        t1 = c["t1_num"] / max(1, c["t1_den"])
        t2 = c["t2_num"] / max(1, c["t2_den"])
        snr = t1 / max(t0, 1e-9)
        unrel = c["unrel_num"] / max(1, c["unrel_den"])
        lift = t1 / max(unrel, 1e-9)
        drop = c["drop_num"] / max(1, c["drop_den"])
        pc_r = c["pc_num"] / max(1, c["pc_den"])
        sib_r = c["sib_num"] / max(1, c["sib_den"])
        t0_um = c["t0_udg_num"] / max(1, c["t0_udg_den"])
        t0_tr = c["t0_tr_num"] / max(1, c["t0_tr_den"])
        c3_mid = c["c3_mid_num"] / max(1, c["c3_mid_den"]) if c["c3_mid_den"] else float("nan")
        c3_null = c["c3_null_num"] / max(1, c["c3_null_den"])
        c4_end = c["c4_end_num"] / max(1, c["c4_end_den"]) if c["c4_end_den"] else float("nan")
        t1m_map[(nname, mname)] = {
            "t0": t0, "t1": t1, "t2": t2, "snr": snr, "unrel": unrel,
            "lift": lift, "drop": drop, "c3_mid": c3_mid, "c3_null": c3_null,
        }
        t1m_rows.append((
            nname, mname,
            c["t0_num"], c["t0_den"], round(t0, 6),
            c["t1_num"], c["t1_den"], round(t1, 5),
            c["t2_num"], c["t2_den"], round(t2, 5),
            round(snr, 2), round(unrel, 5), round(lift, 2),
            c["drop_num"], c["drop_den"], round(drop, 5),
            round(pc_r, 5), round(sib_r, 5),
            round(t0_um, 6), round(t0_tr, 6),
            c["c3_mid_num"], c["c3_mid_den"], round(c3_mid, 5) if math.isfinite(c3_mid) else "NA",
            round(c3_null, 6),
            c["c4_end_num"], c["c4_end_den"], round(c4_end, 5) if math.isfinite(c4_end) else "NA",
        ))

    for nname, _, _ in NOISE_MODES:
        for mname in MARKER_METHODS:
            _emit_mend_row(nname, mname, _agg_mend([r["t1_mend"][(nname, mname)] for r in results]))
    for mname in MARKER_METHODS:
        _emit_mend_row("shuf_null", mname, _agg_mend([r["t1_mend_shuf"][mname] for r in results]))

    save_tsv(
        out_dir, "track1_mendelian",
        "noise method t0_num t0_den t0 t1_num t1_den t1 t2_num t2_den t2 t1_over_t0 unrel_cond t1_over_unrel drop_num drop_den parent_dropout pc_cond sib_cond t0_udg_minus t0_udg_treated c3_mid_num c3_mid_den c3_mid_rate c3_null_rate c4_end_num c4_end_den c4_end_rate",
        t1m_rows,
    )

    # --- Track 1B: Parent-of-Origin attribution on 140 M+F trios & discordant-ancestry couples ---
    fa_ea = eval_ea_proj[trios_mf[:, 0]]
    mo_ea = eval_ea_proj[trios_mf[:, 1]]
    disc_ea_mask = np.abs(fa_ea - mo_ea) >= 5.0
    fa_higher_ea = fa_ea > mo_ea
    n_disc_trios = int(disc_ea_mask.sum())

    # External >= 12 cM IBD parent-of-origin benchmark (does child share external non-site IBD >= 12 cM exclusively via one parent?)
    ibd12_adj: dict[str, set[str]] = defaultdict(set)
    for (a, b), mcm in ped["ibd_max_cm"].items():
        if mcm >= 12.0:
            ibd12_adj[a].add(b)
            ibd12_adj[b].add(a)

    ibd_ext_pat = ibd_ext_mat = ibd_ext_both = ibd_ext_disc_ok = ibd_ext_disc_tot = 0
    for ti, (fa_id, mo_id, ch_id) in enumerate(ped["mf_trios"]):
        ch_site = ped["site_by_mid"][ch_id]
        ep_c = {o for o in ibd12_adj.get(ch_id, ()) if ped["site_by_mid"].get(o, "") != ch_site}
        if not ep_c:
            continue
        ep_f = {o for o in ibd12_adj.get(fa_id, ()) if ped["site_by_mid"].get(o, "") != ch_site}
        ep_m = {o for o in ibd12_adj.get(mo_id, ()) if ped["site_by_mid"].get(o, "") != ch_site}
        via_f = len(ep_c & ep_f - ep_m) > 0
        via_m = len(ep_c & ep_m - ep_f) > 0
        if via_f and not via_m:
            ibd_ext_pat += 1
        elif via_m and not via_f:
            ibd_ext_mat += 1
        elif via_f and via_m:
            ibd_ext_both += 1
        # Check East-Eurasian external IBD partner on discordant trios
        if disc_ea_mask[ti]:
            ea_f_link = any(
                (o in idx_by_mid) and MACRO_OF_REG12[reg_all[idx_by_mid[o]]] == 2
                for o in (ep_c & ep_f - ep_m)
            )
            ea_m_link = any(
                (o in idx_by_mid) and MACRO_OF_REG12[reg_all[idx_by_mid[o]]] == 2
                for o in (ep_c & ep_m - ep_f)
            )
            if ea_f_link and not ea_m_link:
                ibd_ext_disc_tot += 1
                if fa_higher_ea[ti]:
                    ibd_ext_disc_ok += 1
            elif ea_m_link and not ea_f_link:
                ibd_ext_disc_tot += 1
                if not fa_higher_ea[ti]:
                    ibd_ext_disc_ok += 1

    poo_rows = []
    poo_disc_hits: dict[tuple[str, str], np.ndarray] = {}  # binary vector of per-call correctness on discordant EA trios
    poo_disc_recall: dict[tuple[str, str], float] = {}

    def _emit_poo(nname: str, mname: str, mat_all: np.ndarray, mat_ea: np.ndarray) -> None:
        tot_car = int(mat_all[:, 0].sum())
        tot_pat = int(mat_all[:, 1].sum())
        tot_mat = int(mat_all[:, 2].sum())
        tot_both = int(mat_all[:, 3].sum())
        tot_neith = int(mat_all[:, 4].sum())
        tot_unass = int(mat_all[:, 5].sum())
        uniq_rate = (tot_pat + tot_mat) / max(1, tot_car)
        neith_rate = tot_neith / max(1, tot_car)

        # Discordant East-Eurasian couples validation
        d_sub = mat_ea[disc_ea_mask]
        d_fa_hi = fa_higher_ea[disc_ea_mask]
        d_pat = d_sub[:, 1]
        d_mat = d_sub[:, 2]
        n_disc_labeled_children = int(((d_pat + d_mat) > 0).sum())
        disc_rec = n_disc_labeled_children / max(1, n_disc_trios)
        correct_calls = int(d_pat[d_fa_hi].sum() + d_mat[~d_fa_hi].sum())
        wrong_calls = int(d_pat[~d_fa_hi].sum() + d_mat[d_fa_hi].sum())
        tot_calls = correct_calls + wrong_calls
        prec = correct_calls / max(1, tot_calls) if tot_calls else float("nan")
        call_vec = np.r_[np.ones(correct_calls, dtype=np.float64), np.zeros(wrong_calls, dtype=np.float64)]
        poo_disc_hits[(nname, mname)] = call_vec
        poo_disc_recall[(nname, mname)] = disc_rec

        # Child-level majority vote on discordant trios
        maj_ok = maj_tot = 0
        for ci in range(len(d_sub)):
            if d_pat[ci] == d_mat[ci]:
                continue
            maj_tot += 1
            pred_fa = d_pat[ci] > d_mat[ci]
            if pred_fa == bool(d_fa_hi[ci]):
                maj_ok += 1
        maj_prec = maj_ok / max(1, maj_tot) if maj_tot else float("nan")

        poo_rows.append((
            nname, mname, tot_car, tot_pat, tot_mat, tot_both, tot_neith, tot_unass,
            round(uniq_rate, 5), round(neith_rate, 5),
            n_disc_trios, n_disc_labeled_children, round(disc_rec, 5),
            correct_calls, tot_calls, round(prec, 5) if math.isfinite(prec) else "NA",
            maj_ok, maj_tot, round(maj_prec, 5) if math.isfinite(maj_prec) else "NA",
        ))

    for nname, _, _ in NOISE_MODES:
        for mname in MARKER_METHODS:
            ma = sum(r["t1_poo_all"][(nname, mname)] for r in results)
            me = sum(r["t1_poo_ea"][(nname, mname)] for r in results)
            _emit_poo(nname, mname, ma, me)
    for mname in MARKER_METHODS:
        ma = sum(r["t1_poo_all"][("clean", mname)] for r in results)
        me = sum(r["t1_poo_ea_shuf"][mname] for r in results)
        _emit_poo("shuf_null", mname, ma, me)

    # Add external >= 12 cM IBD row for direct comparison
    poo_rows.append((
        "clean", "IBD_12cM_external", ibd_ext_pat + ibd_ext_mat + ibd_ext_both,
        ibd_ext_pat, ibd_ext_mat, ibd_ext_both, 0, 0,
        round((ibd_ext_pat + ibd_ext_mat) / max(1, ibd_ext_pat + ibd_ext_mat + ibd_ext_both), 5), 0.0,
        n_disc_trios, ibd_ext_disc_tot, round(ibd_ext_disc_tot / max(1, n_disc_trios), 5),
        ibd_ext_disc_ok, ibd_ext_disc_tot,
        round(ibd_ext_disc_ok / max(1, ibd_ext_disc_tot), 5) if ibd_ext_disc_tot else "NA",
        ibd_ext_disc_ok, ibd_ext_disc_tot,
        round(ibd_ext_disc_ok / max(1, ibd_ext_disc_tot), 5) if ibd_ext_disc_tot else "NA",
    ))
    save_tsv(
        out_dir, "track1_parent_of_origin",
        "noise method carried pat_only mat_only both_par neither_par unass uniq_rate neither_rate disc_trios disc_labeled_children disc_child_recall disc_call_ok disc_call_tot disc_call_prec disc_maj_ok disc_maj_tot disc_maj_prec",
        poo_rows,
    )

    # --- Track 1C: Out-marriage & Cemetery Sorting (86 couples + Leobersdorf vs Mödling) ---
    cpl_f_pcs = eval_pcs[couple_pairs[:, 0]]
    cpl_m_pcs = eval_pcs[couple_pairs[:, 1]]
    cpl_pc_dist = np.linalg.norm(cpl_f_pcs - cpl_m_pcs, axis=1)
    cpl_f_ea = eval_ea_proj[couple_pairs[:, 0]]
    cpl_m_ea = eval_ea_proj[couple_pairs[:, 1]]
    y_disc_cpl = (cpl_pc_dist >= float(np.quantile(cpl_pc_dist, 0.75))).astype(np.int8)
    cpl_patrilocal = np.array([
        any(ped["site_by_mid"][f].startswith(p) for p in PATRILOCAL_PREFIXES)
        for f, _ in ped["couples"]
    ], dtype=bool)

    # Site masks in eval space for Leobersdorf vs Mödling (20 km apart in Vienna Basin!)
    eval_sites = [ped["site_by_mid"][cat.cohort.members[gi].master_id] for gi in eval_global.tolist()]
    leo_mask = np.array([s == "Leobersdorf" for s in eval_sites], dtype=bool)
    mod_mask = np.array([s == "Mödling" for s in eval_sites], dtype=bool)
    y_lm = np.r_[np.ones(int(leo_mask.sum()), dtype=np.int8), np.zeros(int(mod_mask.sum()), dtype=np.int8)]

    outm_rows = []
    # PCA baseline
    r_pc_assort = float(np.corrcoef(cpl_f_ea, cpl_m_ea)[0, 1])
    auc_lm_pc = float(auc_score(y_lm, np.r_[eval_ea_proj[leo_mask], eval_ea_proj[mod_mask]]))
    outm_rows.append((
        "clean", "PCA_PC1_10", len(couple_pairs), round(r_pc_assort, 4),
        1.0, round(auc_lm_pc, 4),
        round(float(eval_ea_proj[leo_mask].mean()), 3), round(float(eval_ea_proj[mod_mask].mean()), 3),
        int((cpl_m_ea[cpl_patrilocal] > cpl_f_ea[cpl_patrilocal]).sum()),
        int((cpl_f_ea[cpl_patrilocal] > cpl_m_ea[cpl_patrilocal]).sum()),
    ))
    # IBD baseline: couple shares >= 12 cM IBD (consanguinity) & site separation via external East Eurasian IBD
    cpl_ibd_same = np.array([
        1.0 if ((min(f, m), max(f, m)) in ped["ibd_max_cm"] and ped["ibd_max_cm"][(min(f, m), max(f, m))] >= 12.0) else 0.0
        for f, m in ped["couples"]
    ])
    outm_rows.append((
        "clean", "IBD_12cM", len(couple_pairs),
        round(float(cpl_ibd_same.mean()), 4),
        round(float(auc_score(y_disc_cpl, -cpl_ibd_same)), 4),
        "NA", "NA", "NA", 0, 0,
    ))

    for nname in ("clean", "err_1.0%"):
        for mname in MARKER_METHODS:
            cc = sum(r["t1_cpl_counts"][(nname, mname)] for r in results)  # (86, 4)
            f_ne, m_ne = cc[:, 2].astype(np.float64), cc[:, 3].astype(np.float64)
            r_ass = float(np.corrcoef(f_ne, m_ne)[0, 1]) if f_ne.std() > 0 and m_ne.std() > 0 else 0.0
            diff_ne = np.abs(f_ne - m_ne)
            auc_disc = float(auc_score(y_disc_cpl, diff_ne))
            if nname == "clean":
                se = sum(r["t1_site_eval_counts"][mname] for r in results)
                s_leo = se[leo_mask, 1].astype(np.float64)
                s_mod = se[mod_mask, 1].astype(np.float64)
                auc_lm = float(auc_score(y_lm, np.r_[s_leo, s_mod]))
                m_leo, m_mod = round(float(s_leo.mean()), 3), round(float(s_mod.mean()), 3)
            else:
                auc_lm, m_leo, m_mod = "NA", "NA", "NA"
            mat_gt = int((m_ne[cpl_patrilocal] > f_ne[cpl_patrilocal]).sum())
            pat_gt = int((f_ne[cpl_patrilocal] > m_ne[cpl_patrilocal]).sum())
            outm_rows.append((
                nname, mname, len(couple_pairs), round(r_ass, 4),
                round(auc_disc, 4), round(auc_lm, 4) if isinstance(auc_lm, float) else auc_lm,
                m_leo, m_mod, mat_gt, pat_gt,
            ))
    save_tsv(
        out_dir, "track1_outmarriage_sorting",
        "noise method n_couples couple_assort_r auc_discordant_couples auc_leobersdorf_vs_modling leo_mean mod_mean patrilocal_mat_gt_pat patrilocal_pat_gt_mat",
        outm_rows,
    )

    # --- Track 2A: Cross-site deep lineage tracing horizon & purity ---
    # Compute exact Standard_IBD12 & total cross-site fit_only pair background across dt_bins
    bg_pairs_by_dt = [0, 0, 0, 0]
    bg_same_r_by_dt = [0, 0, 0, 0]
    ibd_by_dt = [[0, 0, 0] for _ in range(4)]  # [n_pairs, same_reg12, same_macro]
    for u in range(n_fit):
        su = int(fit_site_id[u])
        ru = int(fit_reg12[u])
        mu = int(MACRO_OF_REG12[ru])
        cu = float(fit_ce[u])
        for v in range(u + 1, n_fit):
            if su == int(fit_site_id[v]):
                continue
            db = dt_bin_idx(abs(cu - float(fit_ce[v])))
            bg_pairs_by_dt[db] += 1
            if ru == int(fit_reg12[v]):
                bg_same_r_by_dt[db] += 1
    for u, v in fit_ibd12_set:
        if int(fit_site_id[u]) == int(fit_site_id[v]):
            continue
        db = dt_bin_idx(abs(float(fit_ce[u]) - float(fit_ce[v])))
        ibd_by_dt[db][0] += 1
        if int(fit_reg12[u]) == int(fit_reg12[v]):
            ibd_by_dt[db][1] += 1
        if int(MACRO_OF_REG12[fit_reg12[u]]) == int(MACRO_OF_REG12[fit_reg12[v]]):
            ibd_by_dt[db][2] += 1

    # Aggregate worker Track 2A tallies
    t2_agg: dict[tuple[str, str, int, int], list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    for r in results:
        for k, vals in r["t2_tallies"].items():
            dst = t2_agg[k]
            for i in range(6):
                dst[i] += vals[i]

    t2_uniq_agg: dict[tuple[str, str], set[tuple[int, int]]] = defaultdict(set)
    for r in results:
        for k, pset in r["t2_unique_pairs"].items():
            t2_uniq_agg[k].update(pset)

    # PCA nearest-neighbor baseline matched to MiniY_All clean >=500 yr no-IBD unique pair count!
    n_pca_budget = max(500, len(t2_uniq_agg[("clean", "MiniY_All")]))
    # Compute all pairwise squared Euclidean distances on fit_pcs (1853 x 1853 = 3.4M floats = 27 MB, instant!)
    pc_d2 = np.sum((fit_pcs[:, None, :] - fit_pcs[None, :, :]) ** 2, axis=2)
    tri_u, tri_v = np.triu_indices(n_fit, k=1)
    cross_m = fit_site_id[tri_u] != fit_site_id[tri_v]
    dt_vec = np.abs(fit_ce[tri_u] - fit_ce[tri_v])
    no_ibd_vec = np.array([(int(u), int(v)) not in fit_ibd12_set for u, v in zip(tri_u.tolist(), tri_v.tolist())], dtype=bool)
    elig_pca = cross_m & (dt_vec >= 500.0) & no_ibd_vec
    eu_idx = np.flatnonzero(elig_pca)
    d2_elig = pc_d2[tri_u[eu_idx], tri_v[eu_idx]]
    top_k = min(n_pca_budget, len(d2_elig))
    top_pos = np.argpartition(d2_elig, top_k - 1)[:top_k]
    pca_u = tri_u[eu_idx[top_pos]]
    pca_v = tri_v[eu_idx[top_pos]]

    t2a_rows = []
    t2a_map: dict[tuple[str, str, str, str], dict[str, float]] = {}

    # Emit Standard_IBD12 rows
    for db, (dname, _, _) in enumerate(DT_BINS):
        n_p, sr, sm = ibd_by_dt[db]
        dens = n_p / max(1, bg_pairs_by_dt[db])
        t2a_rows.append((
            "clean", "Standard_IBD12", dname, "ibd12_only",
            n_p, n_p, round(dens, 7),
            "NA", round(sr / max(1, n_p), 5) if n_p else "NA",
            round(sm / max(1, n_p), 5) if n_p else "NA",
            0, 0,
        ))
    # Pooled >=500 yr IBD12
    ibd_ge500 = sum(ibd_by_dt[i][0] for i in (1, 2, 3))
    ibd_ge500_sr = sum(ibd_by_dt[i][1] for i in (1, 2, 3))
    ibd_ge500_sm = sum(ibd_by_dt[i][2] for i in (1, 2, 3))
    bg_ge500 = sum(bg_pairs_by_dt[i] for i in (1, 2, 3))
    t2a_rows.append((
        "clean", "Standard_IBD12", ">=500_all", "ibd12_only",
        ibd_ge500, ibd_ge500, round(ibd_ge500 / max(1, bg_ge500), 7),
        "NA", round(ibd_ge500_sr / max(1, ibd_ge500), 5) if ibd_ge500 else "NA",
        round(ibd_ge500_sm / max(1, ibd_ge500), 5) if ibd_ge500 else "NA",
        0, 0,
    ))

    # Emit PCA nearest-neighbor rows (>=500 yr, no IBD)
    pca_sr = int((fit_reg12[pca_u] == fit_reg12[pca_v]).sum())
    pca_sm = int((MACRO_OF_REG12[fit_reg12[pca_u]] == MACRO_OF_REG12[fit_reg12[pca_v]]).sum())
    pca_ene = int(((fit_reg12[pca_u] == EURO_IDX) != (fit_reg12[pca_v] == EURO_IDX)).sum())
    t2a_rows.append((
        "clean", "PCA_NN_matched", ">=500_all", "no_ibd12",
        top_k, top_k, round(top_k / max(1, bg_ge500), 7),
        "NA", round(pca_sr / max(1, top_k), 5), round(pca_sm / max(1, top_k), 5),
        0, pca_ene,
    ))

    # Emit all marker methods across noise modes and dt bins (strictly no_ibd12 + pooled >=500_all)
    for nname, _, _ in NOISE_MODES:
        for mname in MARKER_METHODS:
            for db, (dname, _, _) in enumerate(DT_BINS):
                v0 = t2_agg[(nname, mname, db, 0)]
                n_ev = v0[0]
                t2a_rows.append((
                    nname, mname, dname, "no_ibd12",
                    n_ev, -1, round(n_ev / max(1, bg_pairs_by_dt[db]), 7),
                    round(v0[1] / max(1, n_ev), 5) if n_ev else "NA",
                    round(v0[2] / max(1, n_ev), 5) if n_ev else "NA",
                    round(v0[3] / max(1, n_ev), 5) if n_ev else "NA",
                    v0[4], v0[5],
                ))
            # Pooled >= 500 yr no_ibd12
            p500 = [sum(t2_agg[(nname, mname, db, 0)][i] for db in (1, 2, 3)) for i in range(6)]
            n_ev = p500[0]
            n_uq = len(t2_uniq_agg[(nname, mname)]) if (nname, mname) in t2_uniq_agg else -1
            pk_ppv = p500[1] / max(1, n_ev) if n_ev else 0.0
            sr_ppv = p500[2] / max(1, n_ev) if n_ev else 0.0
            sm_ppv = p500[3] / max(1, n_ev) if n_ev else 0.0
            t2a_map[(nname, mname, ">=500_all", "no_ibd12")] = {
                "n_ev": n_ev, "pk_ppv": pk_ppv, "sr_ppv": sr_ppv, "sm_ppv": sm_ppv,
            }
            t2a_rows.append((
                nname, mname, ">=500_all", "no_ibd12",
                n_ev, n_uq, round(n_ev / max(1, bg_ge500), 7),
                round(pk_ppv, 5) if n_ev else "NA",
                round(sr_ppv, 5) if n_ev else "NA",
                round(sm_ppv, 5) if n_ev else "NA",
                p500[4], p500[5],
            ))
    save_tsv(
        out_dir, "track2_horizon_purity",
        "noise method dt_bin ibd_scope n_events n_unique_pairs pair_rate peak_reg_ppv same_reg12_ppv same_macro_ppv both_udg_minus eur_noneur_events",
        t2a_rows,
    )

    # --- Track 2B: Independent local flanking IBS & rare-sharing validation past >= 12 cM IBD ---
    flank_rows = []
    flank_map: dict[tuple[str, str, str], tuple[float, float]] = {}  # (noise, method, ring) -> (mean, z)
    for nname, _, _ in NOISE_MODES:
        for mname in FLANK_METHODS:
            recs = [x for r in results for x in r["t2_flank_records"].get((nname, mname), [])]
            if not recs:
                continue
            arr = np.array(recs, dtype=np.float64)  # (N, 9)
            for r_i, ring_name in enumerate(("near_0.05-0.5cM", "mid_0.5-1.5cM", "far_1.5-4.0cM", "diff_chrom_null")):
                cm_m, cm_se, cm_z, cm_lo = _boot_mean_ci(arr[:, r_i], seed=_seed(f"flc|{nname}|{mname}|{ring_name}") % (2**31))
                rr_m, rr_se, rr_z, rr_lo = _boot_mean_ci(arr[:, 4 + r_i], seed=_seed(f"flr|{nname}|{mname}|{ring_name}") % (2**31))
                flank_map[(nname, mname, ring_name)] = (cm_m, cm_z)
                n_val_c = int(np.isfinite(arr[:, r_i]).sum())
                n_val_r = int(np.isfinite(arr[:, 4 + r_i]).sum())
                flank_rows.append((
                    nname, mname, ring_name, n_val_c,
                    round(cm_m, 6) if math.isfinite(cm_m) else "NA",
                    round(cm_se, 6) if math.isfinite(cm_se) else "NA",
                    round(cm_z, 3) if math.isfinite(cm_z) else "NA",
                    round(cm_lo, 6) if math.isfinite(cm_lo) else "NA",
                    n_val_r,
                    round(rr_m, 6) if math.isfinite(rr_m) else "NA",
                    round(rr_se, 6) if math.isfinite(rr_se) else "NA",
                    round(rr_z, 3) if math.isfinite(rr_z) else "NA",
                ))
    save_tsv(
        out_dir, "track2_flanking_ibs",
        "noise method ring n_pairs_com com_ibs_excess com_se com_z com_ci_lo n_pairs_rare rare_share_excess rare_se rare_z",
        flank_rows,
    )

    # --- Track 2C: "Beyond BOTH IBD and Global PCA" admixed-descendant quadrant ---
    # European fit_only individuals sharing >= 1 non-European marker with a >=500 yr older non-European carrier (0 IBD)
    eur_fit_mask = fit_reg12 == EURO_IDX
    t2c_rows = []
    for nname in ("clean", "err_1.0%"):
        for mname in ("MiniY_All", "MiniY_Tier1", "RegRareSNP_Matched"):
            cnt = sum(r["t2_eur_car_cnt"][(nname, mname)] for r in results)
            car_eur = eur_fit_mask & (cnt > 0)
            nc_eur = eur_fit_mask & (cnt == 0)
            n_car = int(car_eur.sum())
            n_nc = int(nc_eur.sum())
            ea_car = float(fit_ea_proj[car_eur].mean()) if n_car else float("nan")
            ea_nc = float(fit_ea_proj[nc_eur].mean()) if n_nc else float("nan")
            # Also check flanking near_0.05-0.5cM excess strictly on eur_noneur pairs!
            recs = [x for r in results for x in r["t2_flank_records"].get((nname, mname), []) if x[8] == 1]
            if recs:
                a_en = np.array(recs, dtype=np.float64)
                fn_m, _, fn_z, _ = _boot_mean_ci(a_en[:, 0], seed=_seed(f"t2c|{nname}|{mname}") % (2**31))
                f0_m, _, f0_z, _ = _boot_mean_ci(a_en[:, 3], seed=_seed(f"t2c0|{nname}|{mname}") % (2**31))
                n_en = int(np.isfinite(a_en[:, 0]).sum())
            else:
                fn_m = fn_z = f0_m = f0_z = float("nan")
                n_en = 0
            # Global PC distance of those cross-continental pairs
            u_pairs = [
                (u, v) for (u, v) in t2_uniq_agg[(nname, mname)]
                if (int(fit_reg12[u]) == EURO_IDX) != (int(fit_reg12[v]) == EURO_IDX)
            ]
            med_pc_d = float(np.median([math.sqrt(pc_d2[u, v]) for u, v in u_pairs])) if u_pairs else float("nan")
            t2c_rows.append((
                nname, mname, n_car, n_nc,
                round(ea_car, 3) if math.isfinite(ea_car) else "NA",
                round(ea_nc, 3) if math.isfinite(ea_nc) else "NA",
                round(ea_car - ea_nc, 3) if (math.isfinite(ea_car) and math.isfinite(ea_nc)) else "NA",
                len(u_pairs), round(med_pc_d, 3) if math.isfinite(med_pc_d) else "NA",
                n_en,
                round(fn_m, 6) if math.isfinite(fn_m) else "NA",
                round(fn_z, 3) if math.isfinite(fn_z) else "NA",
                round(f0_m, 6) if math.isfinite(f0_m) else "NA",
            ))
    save_tsv(
        out_dir, "track2_admixed_quadrant",
        "noise method n_eur_linked n_eur_unlinked eur_linked_ea_pc eur_unlinked_ea_pc ea_pc_lift n_eur_noneur_pairs median_pc_dist n_flank_pairs near_ibs_excess near_z diff_chrom_null",
        t2c_rows,
    )

    # --- Track 2 Deep Lineage Dossiers (clean MiniY_Tier1, dt >= 500 yr, 0 IBD) ---
    all_dossiers = [x for r in results for x in r["t2_dossiers"]]
    # Sort by (eur_noneur desc, near_ibs_excess desc, dt desc) and pick diverse top examples (max 3 per marker)
    all_dossiers.sort(key=lambda x: (-x[6], -x[7], -x[5], x[0]))
    seen_m_cnt: Counter[str] = Counter()
    dos_rows = []
    for hid, ch, pk, u, v, dt, eur_ne, dnc, dmc in all_dossiers:
        if seen_m_cnt[hid] >= 2:
            continue
        seen_m_cnt[hid] += 1
        mu_m = cat.cohort.members[int(fit_idx[u])]
        mv_m = cat.cohort.members[int(fit_idx[v])]
        # Order older first
        if mu_m.mean_ce > mv_m.mean_ce:
            mu_m, mv_m = mv_m, mu_m
            u, v = v, u
        dos_rows.append((
            hid, ch, REGIONS_12[pk],
            mu_m.master_id, mu_m.country(prefer_registry=False), round(mu_m.mean_ce, 0),
            mv_m.master_id, mv_m.country(prefer_registry=False), round(mv_m.mean_ce, 0),
            dt, 0, round(math.sqrt(pc_d2[u, v]), 2), dnc,
            dmc if math.isfinite(dmc) else "NA", eur_ne,
        ))
        if len(dos_rows) >= 60:
            break
    save_tsv(
        out_dir, "track2_deep_lineage_dossiers",
        "hap_id chrom peak_region older_id older_country older_ce younger_id younger_country younger_ce dt_yr ibd12 pc_dist near_ibs_excess mid_ibs_excess eur_noneur",
        dos_rows,
    )

    # --- Positive & Null Controls Summary ---
    ctrl_rows = []
    for mname in ("MiniY_All", "RegRareSNP_Matched"):
        m = t1m_map[("clean", mname)]
        ok_ord = (m["t0"] < m["unrel"] < m["t1"] < m["t2"])
        ctrl_rows.append(("POS_T1_Mendelian_order", mname, round(m["snr"], 2), f"t0={m['t0']:.5f}<u={m['unrel']:.4f}<t1={m['t1']:.4f}<t2={m['t2']:.4f}", int(ok_ord)))
    ibd_0_500_ppv = ibd_by_dt[0][1] / max(1, ibd_by_dt[0][0])
    ibd_0_500_rate = ibd_by_dt[0][0] / max(1, bg_pairs_by_dt[0])
    ibd_ge2k_rate = (ibd_by_dt[2][0] + ibd_by_dt[3][0]) / max(1, bg_pairs_by_dt[2] + bg_pairs_by_dt[3])
    ibd_drop_ok = (ibd_0_500_ppv >= 0.90) and (ibd_ge2k_rate <= 0.10 * ibd_0_500_rate)
    ctrl_rows.append(("POS_T2_IBD_horizon", "Standard_IBD12", round(ibd_0_500_ppv, 4), f"rate_0_500={ibd_0_500_rate:.6f};rate_ge2k={ibd_ge2k_rate:.7f}", int(ibd_drop_ok)))

    shuf_snr = t1m_map[("shuf_null", "MiniY_All")]["snr"]
    shuf_ok = shuf_snr < 3.0
    ctrl_rows.append(("NULL_T1_shuf_parents", "MiniY_All", round(shuf_snr, 2), f"t1={t1m_map[('shuf_null','MiniY_All')]['t1']:.5f};t0={t1m_map[('shuf_null','MiniY_All')]['t0']:.5f}", int(shuf_ok)))

    nc_m, nc_z = flank_map.get(("clean", "MiniY_All", "diff_chrom_null"), (0.0, 0.0))
    ctrl_rows.append(("NULL_T2_diff_chrom", "MiniY_All", round(nc_m, 6), f"z={nc_z:.2f}", int(abs(nc_z) < 3.0)))
    save_tsv(out_dir, "controls", "control method value detail pass", ctrl_rows)

    # --- Pre-registered Decision Table ---
    dec_rows = []
    t1_pass = False
    for nname, _, _ in NOISE_MODES:
        base_m = t1m_map[(nname, "RegRareSNP_Matched")]
        base_poo = poo_disc_hits[(nname, "RegRareSNP_Matched")]
        for my_m in ("MiniY_All", "MiniY_Tier1"):
            cur = t1m_map[(nname, my_m)]
            snr_ratio = cur["snr"] / max(base_m["snr"], 1e-9)
            drop_ratio = cur["drop"] / max(base_m["drop"], 1e-9)
            ok_1a = (snr_ratio >= 2.0) and (drop_ratio <= 0.50)
            dec_rows.append(("T1a_mendelian", nname, my_m, "RegRareSNP_Matched", round(snr_ratio, 3), round(drop_ratio, 3), int(ok_1a)))

            cur_poo = poo_disc_hits[(nname, my_m)]
            g_p, lo_p, _ = _boot_prop_diff(cur_poo, base_poo, seed=_seed(f"d1b|{nname}|{my_m}") % (2**31))
            rec_p = poo_disc_recall[(nname, my_m)]
            ok_1b = (g_p >= 0.10) and (lo_p > 0.0) and (rec_p >= 0.20)
            dec_rows.append(("T1b_parent_of_origin", nname, my_m, "RegRareSNP_Matched", round(g_p, 5), round(lo_p, 5), int(ok_1b)))
            if ok_1a or ok_1b:
                t1_pass = True

    t2_pass = False
    for nname, _, _ in NOISE_MODES:
        base_t2 = t2a_map[(nname, "RegRareSNP_Matched", ">=500_all", "no_ibd12")]
        base_fl_m, _ = flank_map.get((nname, "RegRareSNP_Matched", "near_0.05-0.5cM"), (0.0, 0.0))
        for my_m in ("MiniY_All", "MiniY_Tier1"):
            cur_t2 = t2a_map[(nname, my_m, ">=500_all", "no_ibd12")]
            ppv_gain_pk = cur_t2["pk_ppv"] - base_t2["pk_ppv"]
            ppv_gain_sr = cur_t2["sr_ppv"] - base_t2["sr_ppv"]
            best_ppv_gain = max(ppv_gain_pk, ppv_gain_sr)
            fl_near_m, fl_near_z = flank_map.get((nname, my_m, "near_0.05-0.5cM"), (0.0, 0.0))
            fl_null_m, _ = flank_map.get((nname, my_m, "diff_chrom_null"), (0.0, 0.0))
            ok_2 = (best_ppv_gain >= 0.10) and (fl_near_z >= 3.0) and (fl_near_m > fl_null_m) and (fl_near_m > base_fl_m)
            dec_rows.append(("T2_deep_lineage", nname, my_m, "RegRareSNP_Matched", round(best_ppv_gain, 5), round(fl_near_z, 3), int(ok_2)))
            if ok_2:
                t2_pass = True

    dec_rows.append(("SUMMARY", "ALL", "Track1_Pedigree", "RegRareSNP_Matched", 0, 0, int(t1_pass)))
    dec_rows.append(("SUMMARY", "ALL", "Track2_DeepLineage", "RegRareSNP_Matched", 0, 0, int(t2_pass)))
    save_tsv(out_dir, "decision", "module noise method baseline metric1 metric2 pass", dec_rows)

    # Pinned input digests
    pins = catalog_pins()
    in_rows = [
        ("86_mini_y_lineage_benchmark/DESIGN.md", "Repository", sha256_file(HERE / "DESIGN.md")),
        ("atlas_catalog_manifest", "AtlasStore", pins["store_manifest"]),
        ("genetic_networks_collection", "GeneticNetworks", pins["collection"]),
        ("merge_manifest.tsv", "GenotypeBundle", pins["merge_manifest"]),
        ("markers.snp", "GenotypeBundle", pins["markers_snp"]),
        ("panel.tsv", "GenotypeBundle", pins["panel_tsv"]),
        ("panel.npz", "GenotypeBundle", pins["panel_npz"]),
    ]
    save_tsv(out_dir, "inputs", "input source sha256", in_rows)

    print(f"Study 86 COMPLETE in {time.monotonic()-t0:.2f}s | T1_pass={t1_pass} | T2_pass={t2_pass}", flush=True)


if __name__ == "__main__":
    main()
