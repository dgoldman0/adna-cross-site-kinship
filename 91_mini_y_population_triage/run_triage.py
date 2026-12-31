#!/usr/bin/env python3
"""Study 91: Population-history triage of predictive mini-Y cores and late-period diploid feasibility audit.

Module A classifies all 47 admitted ancient-predictive cores and all 67 diploid-resolved
extensions of the 271 regional two-marker leads (114 definitions, plus 4 frozen Study 73
positive-control clusters) using Study 73's exact GRCh37 structural, Out-of-Africa,
pre-LGM, and 12-region / 7-European-horizon two-copy EM hierarchy.

Module B screens on-disk pseudohaploid observations of post-1 CE high-depth Shotgun
(>=4x / >=8x), post-1 CE 1240k/Twist capture (>=8x / >=4x), and all 95 two-parent
nuclear families (focusing on 22 post-1000 BCE families >=1.5x, with Karasuk-3 as a
positive control) against the 47 cores, 67 extensions, 35 modern-supported branches,
and 15 admitted-core branches.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
import gzip
import hashlib
import json
import math
import multiprocessing
from pathlib import Path
import struct
import sys
import time
from typing import Any
import zipfile

import numpy as np


# Pinned input digests (pre-registered in DESIGN.md)
COLLECTION_PIN = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
BUNDLE_PINS = {
    "merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
    "markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
}
ATLAS_PINS = {
    "mini_y_cores.tsv": "98c18d1c5fd50f8a57dc6a11fac9e65f142ff02ac56856d6b2549ab110c737f6",
    "mini_y_diploid_cores.tsv": "2a8027ff7139e51cd76d3b372aba5c320ddb2efe28b3ba7c78832f5b212c796d",
    "mini_y_diploid_pairs.tsv": "b0a65f17df2d5416e71d9c53f8b96e5f919a63e75cf6487510492d6c587db060",
    "mini_y_diploid_branches.tsv": "67036a4a971a26c8a78cd3640eb08f1f264dcc454079a737996a4c9675411de3",
    "mini_y_survey.json": "25901b931ad1f8e08bee9a1a965154ea369dacec595abb8d477eecb5b2a3b121",
    "mini_y_diploid.json": "2c5688de52adb3c7af3371d4a11306c453f289e36ebb0c625ce8d251a74c8492",
}
AADR_ANNO_PIN = "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a"
FAMILIES_PIN = "f53ad5a9756cb4d551d8b0a2b6bd8ed36ab46dd4541bcbd0590b4851e3b4dc2e"
STUDY73_ALL_PIN = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"

S73_CONTROL_IDS = (
    "rcl_cdc6304067ed8d6f",  # chr16 centromere structural control
    "rcl_c0320066f77f841e",  # chr10 OOA + pre-LGM control
    "rcl_b61c16b0f72a6a52",  # Americas regional control
    "rcl_6ee0dcf87b91a2e7",  # Africa-private regional control
)

TV_PAIRS = frozenset({"AC", "CA", "GT", "TG", "AT", "TA", "CG", "GC"})
NONPAL_TV_PAIRS = frozenset({"AC", "CA", "GT", "TG"})


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def open_packed_memmap(npz_path: Path) -> np.memmap:
    """Memory-map the uncompressed packed_mat.npy array inside panel.npz without copying 4.5 GB."""
    with zipfile.ZipFile(npz_path, "r") as zf:
        info = zf.getinfo("packed_mat.npy")
        if info.compress_type != zipfile.ZIP_STORED:
            raise ValueError(f"Expected uncompressed packed_mat.npy, got compress_type={info.compress_type}")
        # Compute exact local file header offset -> data offset
        with open(npz_path, "rb") as raw_f:
            raw_f.seek(info.header_offset)
            lfh = raw_f.read(30)
            sig, _, _, _, _, _, _, _, _, fn_len, ex_len = struct.unpack("<IHHHHHIIIHH", lfh)
            if sig != 0x04034B50:
                raise ValueError("Invalid ZIP local file header signature")
            npy_start = info.header_offset + 30 + fn_len + ex_len
            raw_f.seek(npy_start)
            version = np.lib.format.read_magic(raw_f)
            if version == (1, 0):
                shape, fortran_order, dtype = np.lib.format.read_array_header_1_0(raw_f)
            elif version == (2, 0):
                shape, fortran_order, dtype = np.lib.format.read_array_header_2_0(raw_f)
            else:
                raise ValueError(f"Unsupported .npy version: {version}")
            data_offset = raw_f.tell()
    if fortran_order or dtype != np.uint8 or len(shape) != 2:
        raise ValueError(f"Unexpected packed_mat.npy layout: shape={shape}, dtype={dtype}, fortran={fortran_order}")
    return np.memmap(npz_path, dtype=np.uint8, mode="r", offset=data_offset, shape=shape)


def poisson_ge(k: int, lam: float) -> float:
    """Probability that Poisson(lam) >= k."""
    if lam <= 0.0:
        return 0.0
    cdf = 0.0
    term = math.exp(-lam)
    for i in range(k):
        cdf += term
        term *= lam / (i + 1)
    return max(0.0, min(1.0, 1.0 - cdf))


def classify_udg(lib_str: str) -> str:
    s = (lib_str or "").strip().lower()
    if not s or s == "..":
        return "unknown"
    has_minus = "minus" in s
    has_repaired = any(tok in s for tok in ("plus", "half", "user"))
    if has_minus and has_repaired:
        return "mixed"
    if has_minus:
        return "minus"
    if has_repaired:
        return "repaired"
    return "other"


def classify_core_match(obs_minor: int, obs_major: int, obs_miss: int, m: int, p_carry: float) -> str:
    if obs_minor == 0 and obs_major == 0:
        return "unmeasured"
    if obs_major >= 1:
        return "excluded_major_seen"
    if obs_minor == m and obs_miss == 0:
        return "exact_all_minor"
    if obs_minor >= 2 and obs_miss >= 1:
        return "compatible_partial_m2"
    if p_carry >= 0.80:
        return "confident_em_only"
    return "single_minor_only"


def orient_branch_pair(
    left_first: int,
    right_first: int,
    left_minor: int,
    right_minor: int,
    same: int,
    route: str,
) -> str:
    """Orient a pair of pseudohaploid branch tags matching MINI_Y_DIPLOID.md corrected coding.

    left_first / right_first are single_draws values (-1 missing, 0 second allele, 1 first allele).
    left_minor / right_minor are polarized minor-allele indicators (-1 missing, 0 major, 1 minor).
    """
    if route == "phased":
        if left_first < 0 or right_first < 0:
            return "tag_missing_resolvable"
        x = int(left_first == 1)
        y = int(right_first == same)
    elif route == "ancient":
        if left_minor < 0 or right_minor < 0:
            return "tag_missing_resolvable"
        x = int(left_minor == 1)
        y = int(right_minor == same)
    else:
        raise ValueError(f"Unknown branch route: {route}")
    if x == 0 and y == 0:
        return "conc_00"
    if x == 1 and y == 1:
        return "conc_11"
    return "discordant"


def _load_markers_meta(markers_snp: Path, needed_cols: set[int]) -> tuple[dict[int, tuple[int, int, float, str]], dict[int, tuple[np.ndarray, np.ndarray]]]:
    """Read GRCh37 genetic map + exact metadata for needed marker columns."""
    by_chr_bp: dict[int, list[int]] = defaultdict(list)
    by_chr_cm: dict[int, list[float]] = defaultdict(list)
    col_meta: dict[int, tuple[int, int, float, str]] = {}
    with open(markers_snp, "r", encoding="utf-8") as f:
        for idx, line in enumerate(f):
            parts = line.split()
            ch = int(parts[1])
            if 1 <= ch <= 22:
                cm = float(parts[2]) * 100.0
                bp = int(parts[3])
                by_chr_cm[ch].append(cm)
                by_chr_bp[ch].append(bp)
                if idx in needed_cols:
                    col_meta[idx] = (ch, bp, cm, parts[4] + parts[5])
    gmap = {
        ch: (np.array(by_chr_bp[ch], dtype=np.int64), np.array(by_chr_cm[ch], dtype=np.float64))
        for ch in range(1, 23)
    }
    return col_meta, gmap


@dataclass
class CoreDef:
    core_id: str
    definition_set: str  # admitted_core, pair_extension, s73_control
    chrom: int
    cols: tuple[int, ...]
    bps: tuple[int, ...]
    cms: tuple[float, ...]
    minor: tuple[int, ...]
    parent_components: tuple[str, ...]
    novel_vs_old: int
    modern_phased: int
    modern_phased_copies: int
    diploid_direct_unambig: int
    diploid_external_unambig: int
    diploid_family_copies: int
    diploid_ambig: int
    diploid_inferred_matches: int


_WORKER_STATE: dict[str, Any] = {}


def _score_core_worker(core: CoreDef) -> tuple[dict[str, Any], np.ndarray, np.ndarray, np.ndarray]:
    """Score one core definition across all 13,152 dated people using exact Study 73 rules."""
    from pattern_atlas.models.recognition import (
        em_frequency_subset,
        fit_rare_cluster,
        polarize_minor_draws,
        two_copy_carrier_posterior,
    )
    import classify_lineage_markers as s73

    st = _WORKER_STATE
    col_to_u: dict[int, int] = st["col_to_u"]
    raw_all: np.ndarray = st["raw_all"]
    cat_idx: np.ndarray = st["cat_idx"]
    ref_idx: np.ndarray = st["ref_idx"]
    held_all_idx: np.ndarray = st["held_all_idx"]
    fit_only_idx: np.ndarray = st["fit_only_idx"]
    eval587_idx: np.ndarray = st["eval587_idx"]
    mean_ce: np.ndarray = st["mean_ce"]
    reg12_id: np.ndarray = st["reg12_id"]
    euro_hor_id: np.ndarray = st["euro_hor_id"]
    countries: list[str] = st["countries"]
    master_ids: list[str] = st["master_ids"]
    gmap = st["gmap"]
    col_meta = st["col_meta"]
    reg12_subs = st["reg12_subs"]
    reg12_rest = st["reg12_rest"]
    eh_subs = st["eh_subs"]
    eh_rest = st["eh_rest"]
    pre_lgm_cat = st["pre_lgm_cat"]
    pre_lgm_held = st["pre_lgm_held"]
    s73_by_cluster = st["s73_by_cluster"]
    s73_reg_intervals = st["s73_reg_intervals"]

    u_idx = np.array([col_to_u[c] for c in core.cols], dtype=np.int64)
    draws_all = polarize_minor_draws(raw_all[:, u_idx], np.array(core.minor, dtype=np.int8))
    m = len(core.cols)

    # Reference minor allele frequencies strictly on reference split (2,069 people)
    ref_draws = draws_all[ref_idx]
    ref_obs = (ref_draws >= 0).sum(axis=0)
    ref_min = (ref_draws == 1).sum(axis=0)
    p_ref_minor = np.where(ref_obs > 0, (ref_min + 0.5) / (ref_obs + 1.0), 0.01)
    p_ref_raw = np.where(ref_obs > 0, ref_min / np.maximum(ref_obs, 1), 0.0)

    # Fit single-state (max_k=1) two-copy model strictly on catalog (for exact defined core)
    # For s73_control clusters, allow max_k=2 and select h1 so Study 73 parity is exact
    max_k = 2 if core.definition_set == "s73_control" else 1
    mod = fit_rare_cluster(draws_all[cat_idx], p_ref_minor, max_k=max_k)
    p_carry_mat = two_copy_carrier_posterior(draws_all, mod)
    pk = np.nan_to_num(p_carry_mat[:, 0], nan=0.0)

    n_minor = (draws_all == 1).sum(axis=1)
    n_major = (draws_all == 0).sum(axis=1)
    n_miss = (draws_all < 0).sum(axis=1)
    exact_mask = (n_minor == m) & (n_major == 0)

    chrom = core.chrom
    bp_start = int(core.bps[0])
    bp_end = int(core.bps[-1])
    span_bp = max(0, bp_end - bp_start)
    span_cm = float(core.cms[-1] - core.cms[0])
    bps_map, cms_map = gmap[chrom]
    cen_lo, cen_hi = s73.GRCH37_CENTROMERE_GAPS[chrom]
    local_rate = s73._local_cm_per_mb(bps_map, cms_map, bp_start, bp_end)
    cluster_rate = (span_cm / (span_bp / 1e6)) if span_bp > 0 else local_rate

    all_tv = int(all(col_meta[c][3] in TV_PAIRS for c in core.cols))
    all_nonpal_tv = int(all(col_meta[c][3] in NONPAL_TV_PAIRS for c in core.cols))
    flag_pericentromeric = bool(
        (bp_end >= max(0, cen_lo - s73.CENTROMERE_BUFFER_BP)) and (bp_start <= cen_hi + s73.CENTROMERE_BUFFER_BP)
    )
    flag_known_inversion = bool(chrom == 17 and bp_end >= s73.CHR17Q21_INV[0] and bp_start <= s73.CHR17Q21_INV[1])
    flag_recomb_desert = bool(local_rate < 0.20 or (span_bp >= 500_000 and cluster_rate < 0.25))

    # 12-region two-copy EM frequencies on catalog, heldout_all, fit_only
    n_reg = len(s73.REGIONS_12)
    reg_em_in: dict[str, np.ndarray] = {}
    reg_em_out: dict[str, np.ndarray] = {}
    for sname in ("catalog", "heldout_all", "fit_only"):
        m_in = np.zeros(n_reg, dtype=np.float64)
        m_out = np.zeros(n_reg, dtype=np.float64)
        for r in range(n_reg):
            m_in[r] = float(em_frequency_subset(draws_all[reg12_subs[sname][r]], mod)[0])
            m_out[r] = float(em_frequency_subset(draws_all[reg12_rest[sname][r]], mod)[0])
        reg_em_in[sname] = m_in
        reg_em_out[sname] = m_out

    n_eh = len(s73.EURO_HORIZONS)
    eh_em_in: dict[str, np.ndarray] = {}
    eh_em_out: dict[str, np.ndarray] = {}
    for sname in ("catalog", "heldout_all"):
        m_in = np.zeros(n_eh, dtype=np.float64)
        m_out = np.zeros(n_eh, dtype=np.float64)
        for h in range(n_eh):
            m_in[h] = float(em_frequency_subset(draws_all[eh_subs[sname][h]], mod)[0])
            m_out[h] = float(em_frequency_subset(draws_all[eh_rest[sname][h]], mod)[0])
        eh_em_in[sname] = m_in
        eh_em_out[sname] = m_out

    cat_conf = cat_idx[pk[cat_idx] >= 0.80]
    held_conf = held_all_idx[pk[held_all_idx] >= 0.80]
    fit_conf = fit_only_idx[pk[fit_only_idx] >= 0.80]

    cat_exp_chroms = round(float(2.0 * np.nansum(p_carry_mat[cat_idx, 0])), 2)
    held_exp_chroms = round(float(2.0 * np.nansum(p_carry_mat[held_all_idx, 0])), 2)

    def _span(idxs: np.ndarray) -> float | None:
        if len(idxs) == 0:
            return None
        ds = mean_ce[idxs]
        return round(float(ds.max() - ds.min()), 1)

    cat_span_yr = _span(cat_conf)
    held_span_yr = _span(held_conf)
    bio_eligible = (cat_exp_chroms >= 10.0 and held_exp_chroms >= 5.0)

    cat_r_conf = np.bincount(reg12_id[cat_conf], minlength=n_reg)
    held_r_conf = np.bincount(reg12_id[held_conf], minlength=n_reg)
    fit_r_conf = np.bincount(reg12_id[fit_conf], minlength=n_reg)

    pi_cat_ssa = float(reg_em_in["catalog"][s73.SSA_IDX])
    pi_cat_nonssa = float(reg_em_out["catalog"][s73.SSA_IDX])
    n_cat_ssa_conf = int(cat_r_conf[s73.SSA_IDX])
    n_cat_nonssa_conf = int(len(cat_conf) - n_cat_ssa_conf)
    flag_ooa_shared = bool(
        (pi_cat_ssa >= 0.03 or n_cat_ssa_conf >= 2)
        and pi_cat_nonssa >= 0.005
        and n_cat_nonssa_conf >= 3
    )

    pre_cat_conf = pre_lgm_cat[pk[pre_lgm_cat] >= 0.80]
    pre_cat_m2 = pre_lgm_cat[(pk[pre_lgm_cat] >= 0.80) & (n_minor[pre_lgm_cat] >= 2)]
    pre_held_conf = pre_lgm_held[pk[pre_lgm_held] >= 0.80]
    pre_held_m2 = pre_lgm_held[(pk[pre_lgm_held] >= 0.80) & (n_minor[pre_lgm_held] >= 2)]
    flag_pre_lgm_cat = bool(len(pre_cat_conf) >= 2 or len(pre_cat_m2) >= 1)
    flag_pre_lgm_held = bool(len(pre_held_conf) >= 2 or len(pre_held_m2) >= 1)

    best_r = -1
    best_pi_cat = -1.0
    for r in range(n_reg):
        min_c = 2 if r == s73.NAFR_IDX else 3
        if int(cat_r_conf[r]) >= min_c:
            pi_r = float(reg_em_in["catalog"][r])
            if pi_r > best_pi_cat:
                best_pi_cat = pi_r
                best_r = r
    if best_r == -1:
        best_r = int(np.argmax(reg_em_in["catalog"]))
        best_pi_cat = float(reg_em_in["catalog"][best_r])

    pi_cat_rest = float(reg_em_out["catalog"][best_r])
    enrich_cat = best_pi_cat / max(pi_cat_rest, 1e-4)
    share_cat = int(cat_r_conf[best_r]) / max(len(cat_conf), 1)

    pi_held_peak = float(reg_em_in["heldout_all"][best_r])
    pi_held_rest = float(reg_em_out["heldout_all"][best_r])
    enrich_held = pi_held_peak / max(pi_held_rest, 1e-4)
    share_held = int(held_r_conf[best_r]) / max(len(held_conf), 1)

    pi_fit_peak = float(reg_em_in["fit_only"][best_r])
    pi_fit_rest = float(reg_em_out["fit_only"][best_r])
    enrich_fit = pi_fit_peak / max(pi_fit_rest, 1e-4)

    is_structural = flag_pericentromeric or flag_known_inversion or flag_recomb_desert
    is_ooa_prelgm = flag_ooa_shared or flag_pre_lgm_cat
    min_cat_global = 2 if best_r == s73.NAFR_IDX else 3
    powered_step_c = bio_eligible and (len(cat_conf) >= min_cat_global)

    cat_regional_nom = False
    if powered_step_c:
        min_r_c = 2 if best_r == s73.NAFR_IDX else 3
        if int(cat_r_conf[best_r]) >= min_r_c and best_pi_cat >= 0.01:
            if enrich_cat >= 5.0 or (best_r == s73.EURO_IDX and share_cat >= 0.80 and enrich_cat >= 3.0):
                cat_regional_nom = True

    held_regional_rep = False
    if cat_regional_nom:
        min_r_h = 1 if best_r == s73.NAFR_IDX else 2
        if int(held_r_conf[best_r]) >= min_r_h and pi_held_peak >= 0.005:
            if enrich_held >= 2.5 or (best_r == s73.EURO_IDX and share_held >= 0.65):
                held_regional_rep = True

    held_in_reg = held_conf[reg12_id[held_conf] == best_r]
    held_reg_span_yr = _span(held_in_reg)

    if is_structural:
        primary_class = "structural_or_pericentromeric"
        tier = ""
    elif is_ooa_prelgm:
        primary_class = "deep_ooa_or_pre_lgm"
        tier = ""
    elif not powered_step_c:
        primary_class = "underpowered_sparse"
        tier = ""
    elif not cat_regional_nom:
        primary_class = "pan_continental_diffuse"
        tier = ""
    elif not held_regional_rep:
        primary_class = "regional_unreplicated"
        tier = ""
    else:
        primary_class = "regional_lineage_marker"
        is_tier1 = (
            m >= 3
            and len(pre_held_m2) == 0
            and (
                (held_reg_span_yr is not None and held_reg_span_yr >= 2000.0)
                or (held_span_yr is not None and held_span_yr >= 2000.0)
            )
        )
        tier = "tier1_mini_y" if is_tier1 else "tier2_regional"

    euro_top_horizon = ""
    euro_hor_enrich_cat = 0.0
    euro_hor_enrich_held = 0.0
    if best_r == s73.EURO_IDX:
        cat_e_conf = cat_conf[reg12_id[cat_conf] == s73.EURO_IDX]
        eh_counts = np.bincount(euro_hor_id[cat_e_conf], minlength=n_eh) if len(cat_e_conf) else np.zeros(n_eh, dtype=int)
        best_h = -1
        best_h_rat = 0.0
        for h in range(n_eh):
            if int(eh_counts[h]) >= 3:
                rat = float(eh_em_in["catalog"][h]) / max(float(eh_em_out["catalog"][h]), 1e-4)
                if rat > best_h_rat:
                    best_h_rat = rat
                    best_h = h
        if best_h != -1:
            euro_top_horizon = s73.EURO_HORIZONS[best_h]
            euro_hor_enrich_cat = best_h_rat
            euro_hor_enrich_held = float(eh_em_in["heldout_all"][best_h]) / max(float(eh_em_out["heldout_all"][best_h]), 1e-4)

    ascertainment_class = "regionally_common_pooled_rare" if best_pi_cat >= 0.05 else "regionally_rare"

    def _end_carriers(idxs: np.ndarray) -> tuple[str, str]:
        if len(idxs) == 0:
            return "", ""
        ord_i = idxs[np.argsort(mean_ce[idxs], kind="mergesort")]
        i0, i1 = int(ord_i[0]), int(ord_i[-1])
        return (
            f"{master_ids[i0]}|{countries[i0]}|{round(float(mean_ce[i0]), 1)}",
            f"{master_ids[i1]}|{countries[i1]}|{round(float(mean_ce[i1]), 1)}",
        )

    c_earliest, c_latest = _end_carriers(cat_conf)
    h_earliest, h_latest = _end_carriers(held_conf)
    hr_earliest, hr_latest = _end_carriers(held_in_reg)

    top_c_ctry = ";".join(f"{c}:{v}" for c, v in Counter(countries[int(i)] for i in cat_conf.tolist()).most_common(5))
    top_h_ctry = ";".join(f"{c}:{v}" for c, v in Counter(countries[int(i)] for i in held_conf.tolist()).most_common(5))

    # Study 73 parent & interval overlap check
    parent_classes = []
    parent_regions = []
    for p_id in core.parent_components:
        for srow in s73_by_cluster.get(p_id, []):
            parent_classes.append(srow["primary_class"])
            parent_regions.append(srow["peak_region"])
    overlaps_s73_reg = int(
        any(bp_start <= r_end and bp_end >= r_start for r_start, r_end in s73_reg_intervals.get(chrom, []))
    )

    row = {
        "id": core.core_id,
        "definition_set": core.definition_set,
        "parent_components": ",".join(core.parent_components),
        "parent_s73_class": ",".join(sorted(set(parent_classes))),
        "parent_s73_peak_region": ",".join(sorted(set(parent_regions))),
        "chrom": chrom,
        "bp_start": bp_start,
        "bp_end": bp_end,
        "span_bp": span_bp,
        "span_cm": round(span_cm, 5),
        "n_markers": m,
        "positions": ",".join(str(x) for x in core.bps),
        "cols": ",".join(str(x) for x in core.cols),
        "minor_bits": "".join(str(x) for x in core.minor),
        "all_transversions": all_tv,
        "all_nonpalindromic_tv": all_nonpal_tv,
        "novel_vs_old_catalogs": core.novel_vs_old,
        "modern_phased": core.modern_phased,
        "modern_phased_copies": core.modern_phased_copies,
        "diploid_direct_unambig": core.diploid_direct_unambig,
        "diploid_external_unambig": core.diploid_external_unambig,
        "diploid_family_copies": core.diploid_family_copies,
        "diploid_ambig": core.diploid_ambig,
        "diploid_inferred_matches": core.diploid_inferred_matches,
        "local_cm_per_mb": round(local_rate, 4),
        "cluster_cm_per_mb": round(cluster_rate, 4),
        "ref_max_maf": round(float(p_ref_raw.max()), 5),
        "ref_median_maf": round(float(np.median(p_ref_raw)), 5),
        "has_3to5_allele": int(float(p_ref_raw.max()) >= 0.03),
        "flag_pericentromeric": int(flag_pericentromeric),
        "flag_known_inversion": int(flag_known_inversion),
        "flag_recomb_desert": int(flag_recomb_desert),
        "flag_ooa_shared": int(flag_ooa_shared),
        "flag_pre_lgm_cat": int(flag_pre_lgm_cat),
        "flag_pre_lgm_held": int(flag_pre_lgm_held),
        "n_pre_lgm_cat_m2": int(len(pre_cat_m2)),
        "n_pre_lgm_held_m2": int(len(pre_held_m2)),
        "primary_class": primary_class,
        "regional_tier": tier,
        "peak_region": s73.REGIONS_12[best_r],
        "ascertainment_class": ascertainment_class,
        "overlaps_s73_regional": overlaps_s73_reg,
        "cat_exp_chroms": cat_exp_chroms,
        "held_exp_chroms": held_exp_chroms,
        "n_conf_cat_total": int(len(cat_conf)),
        "n_conf_cat_peak": int(cat_r_conf[best_r]),
        "share_conf_cat_peak": round(share_cat, 4),
        "pi_em_cat_peak": round(best_pi_cat, 6),
        "pi_em_cat_rest": round(pi_cat_rest, 6),
        "enrich_cat": round(enrich_cat, 2),
        "pi_em_cat_ssa": round(pi_cat_ssa, 6),
        "pi_em_cat_nonssa": round(pi_cat_nonssa, 6),
        "n_conf_held_total": int(len(held_conf)),
        "n_conf_held_peak": int(held_r_conf[best_r]),
        "share_conf_held_peak": round(share_held, 4),
        "pi_em_held_peak": round(pi_held_peak, 6),
        "pi_em_held_rest": round(pi_held_rest, 6),
        "enrich_held": round(enrich_held, 2),
        "n_conf_fit_peak": int(fit_r_conf[best_r]),
        "pi_em_fit_peak": round(pi_fit_peak, 6),
        "enrich_fit": round(enrich_fit, 2),
        "n_exact_all": int(exact_mask.sum()),
        "n_exact_eval587": int(exact_mask[eval587_idx].sum()),
        "cat_span_yr": cat_span_yr if cat_span_yr is not None else "",
        "held_span_yr": held_span_yr if held_span_yr is not None else "",
        "held_peak_region_span_yr": held_reg_span_yr if held_reg_span_yr is not None else "",
        "cat_earliest": c_earliest,
        "cat_latest": c_latest,
        "held_earliest": h_earliest,
        "held_latest": h_latest,
        "held_reg_earliest": hr_earliest,
        "held_reg_latest": hr_latest,
        "cat_top_countries": top_c_ctry,
        "held_top_countries": top_h_ctry,
        "euro_top_horizon": euro_top_horizon,
        "euro_hor_enrich_cat": round(euro_hor_enrich_cat, 2) if euro_top_horizon else "",
        "euro_hor_enrich_held": round(euro_hor_enrich_held, 2) if euro_top_horizon else "",
    }
    return row, pk.astype(np.float32), n_minor.astype(np.int8), n_major.astype(np.int8)


def main() -> None:
    global _WORKER_STATE
    ap = argparse.ArgumentParser(description="Study 91: Mini-Y population triage & late-period diploid feasibility")
    ap.add_argument("--atlas-repo", type=Path, required=True)
    ap.add_argument("--discovery-repo", type=Path, required=True)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--study73-dir", type=Path, required=True)
    ap.add_argument("--study89-roster", type=Path, required=True)
    ap.add_argument("--families-tsv", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    if not 1 <= args.workers <= 16:
        raise ValueError("Expected --workers in 1..16")

    for p in (args.discovery_repo, args.atlas_repo, args.study73_dir):
        sp = str(p.resolve())
        if sp not in sys.path:
            sys.path.insert(0, sp)

    import adaptive_kinship
    import genetic_kinship
    import genetic_network
    import pattern_atlas
    from pattern_atlas import AtlasStore
    from pattern_atlas.adapters.discovery import read_intervals, unpack_dosage
    from pattern_atlas.builders.partition import build_catalog_partition
    from pattern_atlas.builders.populate import CHROMS, COLLECTION, check_partition, representative_rows
    from pattern_atlas.models.recognition import extract_rare_clusters
    from pattern_atlas.models.short_ld import single_draws
    import classify_lineage_markers as s73

    t0 = time.time()
    versions = {
        "adaptive_kinship": adaptive_kinship.__version__,
        "genetic_kinship": genetic_kinship.__version__,
        "genetic_network": genetic_network.__version__,
        "pattern_atlas": pattern_atlas.__version__,
        "numpy": np.__version__,
    }
    print(f"[0.0s] Study 91 starting | versions={versions}", flush=True)
    if (
        versions["adaptive_kinship"] != "0.5.0"
        or versions["genetic_kinship"] != "0.2.6"
        or versions["genetic_network"] != "0.9.0"
        or versions["pattern_atlas"] != "0.1.0"
    ):
        raise ValueError(f"Package version mismatch: {versions}")

    # 1. Verify all pinned input digests
    input_ledger: list[tuple[str, str, int, str]] = []

    def check_pin(key: str, path: Path, expected: str | None = None) -> None:
        got = sha256_file(path)
        if expected is not None and got != expected:
            raise ValueError(f"Digest mismatch for {key} ({path}): {got} != {expected}")
        input_ledger.append((key, path.name, path.stat().st_size, got))

    check_pin("atlas_catalog_manifest", args.store / "manifest.json", STORE_MANIFEST_PIN)
    for fname, pin in BUNDLE_PINS.items():
        check_pin(f"bundle_{fname}", args.panel_dir / fname, pin)
    for fname, pin in ATLAS_PINS.items():
        check_pin(f"atlas_{fname}", args.atlas_repo / "audits" / fname, pin)
    check_pin("aadr_anno", args.aadr_anno, AADR_ANNO_PIN)
    check_pin("families_tsv", args.families_tsv, FAMILIES_PIN)
    check_pin("study73_all_rare", args.study73_dir / "outputs/all_rare_haplotypes.tsv", STUDY73_ALL_PIN)
    check_pin("study89_roster", args.study89_roster, None)
    input_ledger.append(("genetic_networks_collection", COLLECTION_PIN, 0, COLLECTION_PIN))

    # Locate pinned survey & diploid archives from their JSON ledgers
    survey_meta = json.loads((args.atlas_repo / "audits/mini_y_survey.json").read_text(encoding="utf-8"))
    diploid_meta = json.loads((args.atlas_repo / "audits/mini_y_diploid.json").read_text(encoding="utf-8"))
    survey_archive = args.atlas_repo / "work/archives/mini-y-survey" / survey_meta["evidence"]
    diploid_archive = args.atlas_repo / "work/archives/mini-y-diploid" / diploid_meta["evidence"]
    if not survey_archive.is_dir() or not diploid_archive.is_dir():
        raise FileNotFoundError(f"Missing survey or diploid archive: {survey_archive}, {diploid_archive}")

    # 2. Load the 47 admitted cores, 67 forced extensions, and 50 branch comparisons
    with open(args.atlas_repo / "audits/mini_y_cores.tsv", encoding="utf-8") as f:
        adm_table = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(args.atlas_repo / "audits/mini_y_diploid_cores.tsv", encoding="utf-8") as f:
        dip_core_table = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(args.atlas_repo / "audits/mini_y_diploid_pairs.tsv", encoding="utf-8") as f:
        pair_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(args.atlas_repo / "audits/mini_y_diploid_branches.tsv", encoding="utf-8") as f:
        branch_tsv_rows = list(csv.DictReader(f, delimiter="\t"))

    ext_to_parents: dict[str, list[str]] = defaultdict(list)
    ext_phased_set: set[str] = set()
    for r in pair_rows:
        if int(r["forced"]) > 0:
            for cid in r["forced_ids"].split(","):
                if cid:
                    ext_to_parents[cid].append(r["component"])
        if int(r["forced_phase"]) > 0:
            for cid in r["forced_phase_ids"].split(","):
                if cid:
                    ext_phased_set.add(cid)

    # Identify all 50 target branches (35 primary modern + 15 admitted-core)
    target_branch_keys: set[tuple[str, int, int, str]] = set()
    branch_meta_by_key: dict[tuple[str, int, int, str], dict[str, Any]] = {}
    branch_core_ids: set[str] = set()
    for r in branch_tsv_rows:
        if r["primary"] == "True" or r["admitted"] == "1":
            k = (r["id"], int(r["left_bp"]), int(r["right_bp"]), r["route"])
            target_branch_keys.add(k)
            branch_meta_by_key[k] = r
            branch_core_ids.add(r["id"])

    needed_core_ids = set(adm_table) | set(ext_to_parents) | branch_core_ids
    survey_core_rows: dict[str, dict[str, Any]] = {}
    for ch in CHROMS:
        with gzip.open(survey_archive / f"cores-real-{ch}.json.gz", "rt", encoding="utf-8") as f:
            for row in json.load(f)["rows"]:
                if row["id"] in needed_core_ids:
                    survey_core_rows[row["id"]] = row
    if len(survey_core_rows) != len(needed_core_ids):
        missing = sorted(needed_core_ids - set(survey_core_rows))
        raise ValueError(f"Missing cores in survey archive: {missing[:5]}")

    # Extract exact column indices and orientations for the 50 target branches + diploid counts for extensions
    branch_records: list[dict[str, Any]] = []
    ext_dip_counts: dict[str, dict[str, int]] = {}
    dip_manifest = json.loads((diploid_archive / "manifest.json").read_text(encoding="utf-8"))
    dip_reps_mask = sum((1 << i) for i, p in enumerate(dip_manifest["people"]) if p["representative"])
    dip_ext_mask = sum((1 << i) for i, p in enumerate(dip_manifest["people"]) if p["representative"] and not p["connected"])

    for ch in CHROMS:
        cfiles = sorted(diploid_archive.glob(f"*-{ch}.json.gz"))
        with gzip.open(cfiles[0], "rt", encoding="utf-8") as f:
            ddoc = json.load(f)
        for c_entry in ddoc["cores"]:
            cid = c_entry["id"]
            if cid in ext_to_parents:
                bounds = c_entry["real"]["bounds"]
                certain = bounds[2] & dip_reps_mask
                compat = (bounds[1] & ~bounds[2]) & dip_reps_mask
                ext_certain = bounds[2] & dip_ext_mask
                inf_m = c_entry["real"]["inferred"][1]
                fam_m = c_entry["transmitted"][1]
                ext_dip_counts[cid] = {
                    "direct_unambig": certain.bit_count(),
                    "external_unambig": ext_certain.bit_count(),
                    "ambig": compat.bit_count(),
                    "inferred": inf_m.bit_count(),
                    "family": int(fam_m > 0),
                }
        for s_entry in ddoc["splits"]:
            k = (s_entry["id"], int(s_entry["bp"][0]), int(s_entry["bp"][1]), s_entry["route"])
            if k in target_branch_keys:
                tsv_r = branch_meta_by_key[k]
                crow = survey_core_rows[s_entry["id"]]
                branch_records.append({
                    "id": s_entry["id"],
                    "chrom": ch,
                    "core_cols": tuple(int(x) for x in crow["cols"]),
                    "core_minor": tuple(int(x) for x in crow["minor"]),
                    "left_col": int(s_entry["left"]),
                    "right_col": int(s_entry["right"]),
                    "left_bp": int(s_entry["bp"][0]),
                    "right_bp": int(s_entry["bp"][1]),
                    "same": int(s_entry["same"]),
                    "route": s_entry["route"],
                    "primary": int(tsv_r["primary"] == "True"),
                    "admitted": int(tsv_r["admitted"] == "1"),
                    "old_corrected_both": int(tsv_r["old_corrected_both"]),
                    "old_corrected_neither": int(tsv_r["old_corrected_neither"]),
                    "old_corrected_left_only": int(tsv_r["old_corrected_left_only"]),
                    "old_corrected_right_only": int(tsv_r["old_corrected_right_only"]),
                    "dip_certain_str": tsv_r["certain"],
                    "dip_early_str": tsv_r["early"],
                    "dip_late_str": tsv_r["late"],
                    "dip_family_str": tsv_r["family_copies"],
                })
    if len(branch_records) != 50:
        raise ValueError(f"Expected 50 branch records (35 primary + 15 admitted), got {len(branch_records)}")

    # 3. Load AtlasStore, Study 73 controls, partition, and roster
    print(f"[{time.time()-t0:.1f}s] Loading AtlasStore, catalog partition, release chronology, and markers.snp...", flush=True)
    store = AtlasStore.load(args.store, verify_digests=False, load_profiles=False, load_incidences=False)
    plan, _ = build_catalog_partition(
        release_dir=args.release_dir,
        roster_path=args.panel_dir / "panel.tsv",
        markers_path=args.panel_dir / "markers.snp",
        chroms=CHROMS,
        expected_collection=COLLECTION,
        review_policy="catalog_with_udg_damage",
    )
    check_partition(store, plan)
    src = read_intervals(args.release_dir, COLLECTION)

    with open(args.panel_dir / "panel.tsv", encoding="utf-8") as f:
        roster = list(csv.DictReader(f, delimiter="\t"))

    # Study 73 control clusters from AtlasStore + Study 73 output table for parent/interval cross-reference
    s73_controls_by_id = {cl.cluster_id: cl for cl in extract_rare_clusters(store) if cl.cluster_id in S73_CONTROL_IDS}
    if len(s73_controls_by_id) != len(S73_CONTROL_IDS):
        raise ValueError(f"Missing Study 73 control clusters: {set(S73_CONTROL_IDS) - set(s73_controls_by_id)}")

    s73_by_cluster: dict[str, list[dict[str, str]]] = defaultdict(list)
    s73_reg_intervals: dict[int, list[tuple[int, int]]] = defaultdict(list)
    with open(args.study73_dir / "outputs/all_rare_haplotypes.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s73_by_cluster[r["cluster_id"]].append(r)
            if r["primary_class"] == "regional_lineage_marker":
                s73_reg_intervals[int(r["chrom"])].append((int(r["bp_start"]), int(r["bp_end"])))

    # Build unified CoreDef list: 47 admitted + 67 pair extensions + 4 Study 73 controls
    core_defs: list[CoreDef] = []
    for cid in sorted(adm_table):
        sr = survey_core_rows[cid]
        dc = dip_core_table[cid]
        mod_copies = int(sr["modern"]["copies"]) if sr.get("modern") and sr["modern"].get("copies") is not None else 0
        core_defs.append(CoreDef(
            core_id=cid,
            definition_set="admitted_core",
            chrom=int(sr["chrom"]),
            cols=tuple(int(x) for x in sr["cols"]),
            bps=tuple(int(x) for x in sr["bp"]),
            cms=tuple(float(x) for x in sr["cm"]),
            minor=tuple(int(x) for x in sr["minor"]),
            parent_components=tuple(sr.get("parents") or ()),
            novel_vs_old=int(bool(sr["novel"])),
            modern_phased=int(bool(sr["phase"])),
            modern_phased_copies=mod_copies,
            diploid_direct_unambig=int(dc["direct_unambiguous"]),
            diploid_external_unambig=int(dc["external_unambiguous"]),
            diploid_family_copies=int(dc["family_copies"]),
            diploid_ambig=int(dc["ambiguous"]),
            diploid_inferred_matches=int(dc["inferred_matches"]),
        ))
    for cid in sorted(ext_to_parents):
        sr = survey_core_rows[cid]
        dc = ext_dip_counts[cid]
        mod_copies = int(sr["modern"]["copies"]) if sr.get("modern") and sr["modern"].get("copies") is not None else 0
        core_defs.append(CoreDef(
            core_id=cid,
            definition_set="pair_extension",
            chrom=int(sr["chrom"]),
            cols=tuple(int(x) for x in sr["cols"]),
            bps=tuple(int(x) for x in sr["bp"]),
            cms=tuple(float(x) for x in sr["cm"]),
            minor=tuple(int(x) for x in sr["minor"]),
            parent_components=tuple(sorted(set(ext_to_parents[cid]))),
            novel_vs_old=int(bool(sr["novel"])),
            modern_phased=int(bool(sr["phase"])),
            modern_phased_copies=mod_copies,
            diploid_direct_unambig=dc["direct_unambig"],
            diploid_external_unambig=dc["external_unambig"],
            diploid_family_copies=dc["family"],
            diploid_ambig=dc["ambig"],
            diploid_inferred_matches=dc["inferred"],
        ))
    for cl_id in S73_CONTROL_IDS:
        cl = s73_controls_by_id[cl_id]
        core_defs.append(CoreDef(
            core_id=cl_id,
            definition_set="s73_control",
            chrom=int(cl.chrom),
            cols=tuple(int(x) for x in cl.cols.tolist()),
            bps=tuple(int(x) for x in cl.bps.tolist()),
            cms=tuple(float(x) for x in cl.cms.tolist()),
            minor=tuple(int(x) for x in cl.minor_draws.tolist()),
            parent_components=(cl_id,),
            novel_vs_old=0,
            modern_phased=0,
            modern_phased_copies=0,
            diploid_direct_unambig=0,
            diploid_external_unambig=0,
            diploid_family_copies=0,
            diploid_ambig=0,
            diploid_inferred_matches=0,
        ))

    # Collect every needed SNP column (cores + branch cores + branch flanking tags)
    needed_cols: set[int] = set()
    for cdef in core_defs:
        needed_cols.update(cdef.cols)
    for br in branch_records:
        needed_cols.update(br["core_cols"])
        needed_cols.add(br["left_col"])
        needed_cols.add(br["right_col"])

    col_meta, gmap = _load_markers_meta(args.panel_dir / "markers.snp", needed_cols)
    unique_cols = sorted(needed_cols)
    col_to_u = {c: i for i, c in enumerate(unique_cols)}
    print(f"[{time.time()-t0:.1f}s] Extracting {len(unique_cols)} marker columns via memmap from panel.npz...", flush=True)

    packed_mm = open_packed_memmap(args.panel_dir / "panel.npz")
    if packed_mm.shape[0] != len(roster):
        raise ValueError(f"Row mismatch: packed_mm={packed_mm.shape[0]} vs roster={len(roster)}")

    # Unpack ALL 14,478 bundle rows across ONLY our ~550 needed columns (fast, <10 MB)
    all_bundle_rows = np.arange(len(roster), dtype=np.int64)
    raw_bundle_dosage = unpack_dosage(packed_mm, all_bundle_rows, np.array(unique_cols, dtype=np.int64))
    raw_bundle_draws = single_draws(raw_bundle_dosage)

    # 4. Assemble exact 13,152 dated partition & Study 89 evaluation roster
    roles = plan["roles"]
    cat_entries = roles["catalog"]
    ref_entries = roles["reference"]
    fit_entries = roles["fit"]
    all_entries = cat_entries + ref_entries + fit_entries
    n_cat, n_ref, n_fit = len(cat_entries), len(ref_entries), len(fit_entries)
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)
    raw_all = raw_bundle_draws[all_rows]

    pid_to_all = {r[5]: i for i, r in enumerate(all_entries)}
    gid_to_bundle_row = {r["genetic_id"]: i for i, r in enumerate(roster)}
    mid_to_bundle_rows: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(roster):
        mid_to_bundle_rows[r["master_id"]].append(i)

    # Map bundle row -> Atlas role & true connected family component ID (entry[8], matching representative_rows)
    bundle_row_to_atlas: dict[int, tuple[str, str, int]] = {}
    for role_name, entries in (("catalog", cat_entries), ("reference", ref_entries), ("fit", fit_entries)):
        for entry in entries:
            b_row = int(entry[0])
            comp_id = str(entry[8])
            all_i = pid_to_all[entry[5]]
            bundle_row_to_atlas[b_row] = (role_name, comp_id, all_i)

    cat_idx = np.arange(0, n_cat, dtype=np.int64)
    ref_idx = np.arange(n_cat, n_cat + n_ref, dtype=np.int64)
    ref_reps = representative_rows(ref_entries)
    fit_reps = representative_rows(fit_entries)
    ref_rep_idx = np.array([pid_to_all[r[5]] for r in ref_reps], dtype=np.int64)
    fit_only_idx = np.array([pid_to_all[r[5]] for r in fit_reps], dtype=np.int64)
    held_all_idx = np.r_[ref_rep_idx, fit_only_idx]

    # Load Study 89 evaluation 587 roster
    s89_eval_rows: dict[str, dict[str, str]] = {}
    with open(args.study89_roster, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["role"] == "evaluation":
                s89_eval_rows[r["master"]] = r
    eval587_idx = np.array([pid_to_all[m] for m in sorted(s89_eval_rows) if m in pid_to_all], dtype=np.int64)
    if len(eval587_idx) != 587:
        raise ValueError(f"Expected 587 Study 89 evaluation people, matched {len(eval587_idx)}")

    mean_ce = np.empty(len(all_entries), dtype=np.float64)
    reg12_id = np.empty(len(all_entries), dtype=np.int8)
    euro_hor_id = np.empty(len(all_entries), dtype=np.int8)
    countries: list[str] = []
    sites: list[str] = []
    master_ids: list[str] = []
    for i, entry in enumerate(all_entries):
        row_idx = entry[0]
        pid, gid = entry[5], entry[6]
        r_meta = roster[row_idx]
        p_meta = src.panel.people.get(gid, {})
        raw_ce = p_meta.get("mean_ce")
        if raw_ce is None or str(raw_ce).strip() == "":
            raw_ce = r_meta.get("mean_ce", "")
        ce = float(raw_ce)
        ctry = (r_meta.get("country") or "").strip()
        op = (r_meta.get("owning_panel") or "").strip()
        site = (p_meta.get("site") or r_meta.get("site") or "").strip()
        mean_ce[i] = ce
        r12 = s73._classify_region_12(op, ctry)
        reg12_id[i] = r12
        euro_hor_id[i] = s73._classify_euro_horizon(r12, op, ce)
        countries.append(ctry)
        sites.append(site)
        master_ids.append(pid)

    # Precompute region & horizon subset index lists
    splits_map = {"catalog": cat_idx, "heldout_all": held_all_idx, "fit_only": fit_only_idx}
    reg12_subs = {sn: [idx[reg12_id[idx] == r] for r in range(len(s73.REGIONS_12))] for sn, idx in splits_map.items()}
    reg12_rest = {sn: [idx[reg12_id[idx] != r] for r in range(len(s73.REGIONS_12))] for sn, idx in splits_map.items()}
    eh_subs, eh_rest = {}, {}
    for sn in ("catalog", "heldout_all"):
        eu = splits_map[sn][reg12_id[splits_map[sn]] == s73.EURO_IDX]
        eh_subs[sn] = [eu[euro_hor_id[eu] == h] for h in range(len(s73.EURO_HORIZONS))]
        eh_rest[sn] = [eu[euro_hor_id[eu] != h] for h in range(len(s73.EURO_HORIZONS))]
    pre_lgm_cat = cat_idx[mean_ce[cat_idx] < -18_000.0]
    pre_lgm_held = held_all_idx[mean_ce[held_all_idx] < -18_000.0]

    _WORKER_STATE = {
        "col_to_u": col_to_u,
        "raw_all": raw_all,
        "cat_idx": cat_idx,
        "ref_idx": ref_idx,
        "held_all_idx": held_all_idx,
        "fit_only_idx": fit_only_idx,
        "eval587_idx": eval587_idx,
        "mean_ce": mean_ce,
        "reg12_id": reg12_id,
        "euro_hor_id": euro_hor_id,
        "countries": countries,
        "master_ids": master_ids,
        "gmap": gmap,
        "col_meta": col_meta,
        "reg12_subs": reg12_subs,
        "reg12_rest": reg12_rest,
        "eh_subs": eh_subs,
        "eh_rest": eh_rest,
        "pre_lgm_cat": pre_lgm_cat,
        "pre_lgm_held": pre_lgm_held,
        "s73_by_cluster": s73_by_cluster,
        "s73_reg_intervals": s73_reg_intervals,
    }

    print(f"[{time.time()-t0:.1f}s] Module A: Scoring {len(core_defs)} definitions ({args.workers} workers)...", flush=True)
    if args.workers <= 1:
        scored = [_score_core_worker(cd) for cd in core_defs]
    else:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
            scored = list(ex.map(_score_core_worker, core_defs))
    _WORKER_STATE = {}

    triage_rows: list[dict[str, Any]] = []
    pk_by_core: dict[str, np.ndarray] = {}
    nmin_by_core: dict[str, np.ndarray] = {}
    nmaj_by_core: dict[str, np.ndarray] = {}
    coredef_by_id = {cd.core_id: cd for cd in core_defs}
    for row, pk, nmin, nmaj in scored:
        triage_rows.append(row)
        pk_by_core[row["id"]] = pk
        nmin_by_core[row["id"]] = nmin
        nmaj_by_core[row["id"]] = nmaj

    triage_rows.sort(key=lambda r: (
        {"admitted_core": 0, "pair_extension": 1, "s73_control": 2}[r["definition_set"]],
        r["chrom"], r["bp_start"], r["id"]
    ))
    triage_by_id = {r["id"]: r for r in triage_rows}

    # Verify Study 73 positive controls & polarity controls
    ctrl_checks = {
        "ctrl_s73_structural_chr16": (
            triage_by_id["rcl_cdc6304067ed8d6f"]["primary_class"] == "structural_or_pericentromeric"
            and triage_by_id["rcl_cdc6304067ed8d6f"]["flag_pericentromeric"] == 1
        ),
        "ctrl_s73_ooa_prelgm_chr10": (
            triage_by_id["rcl_c0320066f77f841e"]["primary_class"] == "deep_ooa_or_pre_lgm"
            and triage_by_id["rcl_c0320066f77f841e"]["flag_ooa_shared"] == 1
            and triage_by_id["rcl_c0320066f77f841e"]["flag_pre_lgm_cat"] == 1
        ),
        "ctrl_s73_regional_americas": (
            triage_by_id["rcl_b61c16b0f72a6a52"]["primary_class"] == "regional_lineage_marker"
            and triage_by_id["rcl_b61c16b0f72a6a52"]["peak_region"] == "Americas"
        ),
        "ctrl_s73_regional_africa_private": (
            triage_by_id["rcl_6ee0dcf87b91a2e7"]["primary_class"] == "regional_lineage_marker"
            and triage_by_id["rcl_6ee0dcf87b91a2e7"]["peak_region"] == "SubSaharan_Nubia_Swahili"
            and triage_by_id["rcl_6ee0dcf87b91a2e7"]["flag_ooa_shared"] == 0
        ),
        "ctrl_all_114_transversions": all(
            r["all_transversions"] == 1 for r in triage_rows if r["definition_set"] != "s73_control"
        ),
        "ctrl_all_50_branch_tags_transversions": all(
            col_meta[br["left_col"]][3] in TV_PAIRS and col_meta[br["right_col"]][3] in TV_PAIRS
            for br in branch_records
        ),
        "ctrl_polarity_chr2_latvia_serbia": all(
            nmin_by_core["core_8873483ad3124a05ece9"][pid_to_all[mid]] == 4
            and nmaj_by_core["core_8873483ad3124a05ece9"][pid_to_all[mid]] == 0
            for mid in ("I4438", "I4596", "I4873", "I5236")
        ),
        "ctrl_polarity_chr2_firstallele111": (
            triage_by_id["core_b81a32884080e788d146"]["n_exact_eval587"] >= 2
            and triage_by_id["core_b81a32884080e788d146"]["n_conf_cat_total"] >= 20
        ),
    }
    print(f"[{time.time()-t0:.1f}s] Module A controls: {ctrl_checks}", flush=True)
    if not all(ctrl_checks.values()):
        raise RuntimeError(f"Module A control failure: {ctrl_checks}")

    # 5. Build case dossiers for all 10 diploid/family-resolved admitted cores + Yarnton chr7 + all Tier-1 admitted regional cores
    dossier_ids = sorted({
        r["id"] for r in triage_rows
        if r["definition_set"] == "admitted_core" and (
            r["diploid_direct_unambig"] > 0 or r["diploid_family_copies"] > 0 or r["primary_class"] == "regional_lineage_marker"
        )
    } | {"core_da16e305f109c0809c19"})

    dossier_rows: list[dict[str, Any]] = []
    for cid in dossier_ids:
        tr = triage_by_id[cid]
        pk = pk_by_core[cid]
        nmin = nmin_by_core[cid]
        nmaj = nmaj_by_core[cid]
        m = tr["n_markers"]
        conf_all = np.flatnonzero(pk >= 0.80)
        exact_all = np.flatnonzero((nmin == m) & (nmaj == 0))
        reg_counts = Counter(s73.REGIONS_12[reg12_id[i]] for i in conf_all.tolist())
        era_counts = Counter(
            "pre_6000bce" if mean_ce[i] < -6000 else
            "6000_3000bce" if mean_ce[i] < -3000 else
            "3000_1000bce" if mean_ce[i] < -1000 else
            "1000_1bce" if mean_ce[i] < 1 else
            "1_1000ce" if mean_ce[i] < 1000 else "post_1000ce"
            for i in conf_all.tolist()
        )
        ctry_all = Counter(countries[i] for i in conf_all.tolist())
        exact_ctry = Counter(countries[i] for i in exact_all.tolist())
        post1ce_exact = [i for i in exact_all.tolist() if mean_ce[i] >= 1.0]
        dossier_rows.append({
            "id": cid,
            "definition_set": tr["definition_set"],
            "chrom": tr["chrom"],
            "bp_start": tr["bp_start"],
            "bp_end": tr["bp_end"],
            "n_markers": m,
            "primary_class": tr["primary_class"],
            "regional_tier": tr["regional_tier"],
            "peak_region": tr["peak_region"],
            "euro_top_horizon": tr["euro_top_horizon"],
            "diploid_direct_unambig": tr["diploid_direct_unambig"],
            "diploid_family_copies": tr["diploid_family_copies"],
            "modern_phased_copies": tr["modern_phased_copies"],
            "n_conf_all13152": int(len(conf_all)),
            "n_exact_all13152": int(len(exact_all)),
            "n_exact_post1ce": len(post1ce_exact),
            "conf_by_region": ";".join(f"{k}:{v}" for k, v in reg_counts.most_common(6)),
            "conf_by_era": ";".join(f"{k}:{era_counts[k]}" for k in ("pre_6000bce", "6000_3000bce", "3000_1000bce", "1000_1bce", "1_1000ce", "post_1000ce") if era_counts[k] > 0),
            "conf_top_countries": ";".join(f"{k}:{v}" for k, v in ctry_all.most_common(6)),
            "exact_top_countries": ";".join(f"{k}:{v}" for k, v in exact_ctry.most_common(6)),
            "post1ce_exact_examples": ";".join(f"{master_ids[i]}({countries[i]},{int(round(mean_ce[i]))})" for i in sorted(post1ce_exact, key=lambda x: mean_ce[x])[:5]),
        })

    # 6. Sparsity relief comparison on Study 89's 587 evaluation cohort & 1,853 fit reps
    new_reg_adm_ids = [r["id"] for r in triage_rows if r["definition_set"] == "admitted_core" and r["primary_class"] == "regional_lineage_marker"]
    new_t1_adm_ids = [r["id"] for r in triage_rows if r["definition_set"] == "admitted_core" and r["regional_tier"] == "tier1_mini_y"]
    all_adm_ids = [r["id"] for r in triage_rows if r["definition_set"] == "admitted_core"]

    def _chrom_coverage_stats(sample_idxs: np.ndarray, core_id_list: list[str], baseline_chroms: dict[str, set[int]] | None = None) -> dict[str, Any]:
        n = len(sample_idxs)
        n_ge1 = n_ge2 = n_ge3 = 0
        total_chroms = 0
        for idx in sample_idxs.tolist():
            ch_set: set[int] = set(baseline_chroms.get(master_ids[idx], set())) if baseline_chroms is not None else set()
            for cid in core_id_list:
                if pk_by_core[cid][idx] >= 0.80 and nmin_by_core[cid][idx] >= 2:
                    ch_set.add(coredef_by_id[cid].chrom)
            k = len(ch_set)
            total_chroms += k
            if k >= 1:
                n_ge1 += 1
            if k >= 2:
                n_ge2 += 1
            if k >= 3:
                n_ge3 += 1
        return {
            "n_people": n,
            "n_ge1_chrom": n_ge1,
            "pct_ge1": round(100.0 * n_ge1 / n, 2),
            "n_ge2_chrom": n_ge2,
            "pct_ge2": round(100.0 * n_ge2 / n, 2),
            "n_ge3_chrom": n_ge3,
            "pct_ge3": round(100.0 * n_ge3 / n, 2),
            "mean_chroms": round(total_chroms / n, 4),
        }

    # Build Study 89 baseline chromosomes per evaluation person using states.tsv or observed_states -> cluster chrom lookup
    s73_hap_chrom: dict[str, int] = {}
    with open(args.study73_dir / "outputs/all_rare_haplotypes.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s73_hap_chrom[r["hap_id"]] = int(r["chrom"])
    s89_base_chroms: dict[str, set[int]] = {}
    for m_id, r in s89_eval_rows.items():
        st_str = r["observed_states"].strip()
        if st_str and st_str != ".":
            s89_base_chroms[m_id] = {s73_hap_chrom[h] for h in st_str.split(",") if h in s73_hap_chrom}
        else:
            s89_base_chroms[m_id] = set()

    sparsity_rows = []
    for label, idxs, cids, base in (
        ("eval587_study89_93_regional_baseline", eval587_idx, [], s89_base_chroms),
        ("eval587_new_admitted_regional_only", eval587_idx, new_reg_adm_ids, None),
        ("eval587_study89_plus_new_admitted_regional", eval587_idx, new_reg_adm_ids, s89_base_chroms),
        ("eval587_new_admitted_tier1_only", eval587_idx, new_t1_adm_ids, None),
        ("eval587_all_47_admitted_cores", eval587_idx, all_adm_ids, None),
        ("fit1853_new_admitted_regional_only", fit_only_idx, new_reg_adm_ids, None),
        ("fit1853_all_47_admitted_cores", fit_only_idx, all_adm_ids, None),
    ):
        stats = _chrom_coverage_stats(idxs, cids, base)
        sparsity_rows.append({"scenario": label, "n_added_cores": len(cids), **stats})

    # 7. MODULE B: Load AADR v66.p1 & screen late-period high-depth genomes + nuclear families
    print(f"[{time.time()-t0:.1f}s] Module B: Screening late-period high-depth genomes and 95 nuclear families...", flush=True)
    with open(args.aadr_anno, encoding="utf-8") as f:
        f.readline()
        aadr_rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]

    def ffloat(s: str) -> float | None:
        try:
            return float(s)
        except (ValueError, TypeError):
            return None

    aadr_by_gid = {r[0]: r for r in aadr_rows}
    aadr_by_mid: dict[str, list[list[str]]] = defaultdict(list)
    for r in aadr_rows:
        aadr_by_mid[r[2]].append(r)

    # Deduplicate Pool B1 (post-1 CE Shotgun >=4x, non-Shotgun.diploid) and Pool B2 (post-1 CE 1240k/Twist >=4x) by Master ID (highest cov Pass row)
    pool_b1_best: dict[str, tuple[float, list[str]]] = {}
    pool_b2_best: dict[str, tuple[float, list[str]]] = {}
    for r in aadr_rows:
        if r[47] != "Pass":
            continue
        bp = ffloat(r[10])
        cov = ffloat(r[23])
        if bp is None or cov is None or not (0.0 < bp < 1950.0) or cov < 4.0:
            continue
        dt = r[21]
        mid = r[2]
        if "Shotgun" in dt and dt != "Shotgun.diploid":
            if mid not in pool_b1_best or cov > pool_b1_best[mid][0]:
                pool_b1_best[mid] = (cov, r)
        elif "1240k" in dt or "Twist" in dt:
            if mid not in pool_b2_best or cov > pool_b2_best[mid][0]:
                pool_b2_best[mid] = (cov, r)

    # Resolve each Pool B1/B2 Master ID to its bundle row (if present) and Atlas role/component
    def _resolve_pool(pool_dict: dict[str, tuple[float, list[str]]], pool_label: str) -> list[dict[str, Any]]:
        out = []
        for mid in sorted(pool_dict):
            cov, r = pool_dict[mid]
            ce = round(1950.0 - float(r[10]), 1)
            b_rows = mid_to_bundle_rows.get(mid, [])
            b_row = -1
            if r[0] in gid_to_bundle_row:
                b_row = gid_to_bundle_row[r[0]]
            elif b_rows:
                # Prefer row present in Atlas dated partition if multiple
                in_atlas = [br for br in b_rows if br in bundle_row_to_atlas]
                b_row = in_atlas[0] if in_atlas else b_rows[0]
            if b_row >= 0 and b_row in bundle_row_to_atlas:
                atlas_role, comp_id, all_i = bundle_row_to_atlas[b_row]
            elif b_row >= 0:
                atlas_role, comp_id, all_i = "in_bundle_not_atlas_dated", f"bundle_only:{mid}", -1
            else:
                atlas_role, comp_id, all_i = "untested_outside_bundle", f"outside:{mid}", -1
            out.append({
                "pool": pool_label,
                "master_id": mid,
                "aadr_gid": r[0],
                "bundle_gid": roster[b_row]["genetic_id"] if b_row >= 0 else "",
                "bundle_row": b_row,
                "all_idx": all_i,
                "data_type": r[21],
                "cov_1240k": round(cov, 3),
                "udg_class": classify_udg(r[44]),
                "mean_ce": ce,
                "country": r[16],
                "site": r[15],
                "atlas_role": atlas_role,
                "component_id": comp_id,
            })
        return out

    pool_b1_all = _resolve_pool(pool_b1_best, "late_shotgun_4x")
    pool_b2_all = _resolve_pool(pool_b2_best, "late_capture_4x")
    # Primary screening targets: Pool B1 (>=4x shotgun, with >=8x flagged) + Pool B2 >=8x capture (and full >=4x summary)
    pool_b1_in = [p for p in pool_b1_all if p["bundle_row"] >= 0]
    pool_b1_8x_in = [p for p in pool_b1_in if p["cov_1240k"] >= 8.0]
    pool_b2_in = [p for p in pool_b2_all if p["bundle_row"] >= 0]
    pool_b2_8x_in = [p for p in pool_b2_in if p["cov_1240k"] >= 8.0]

    # Screen Pools B1 (>=4x) and B2 (>=8x) on all 114 definitions (47 admitted + 67 pair extensions)
    target_114_defs = [cd for cd in core_defs if cd.definition_set != "s73_control"]
    late_core_hits: list[dict[str, Any]] = []
    # Also tally per-pool summary counts
    pool_hit_summary: dict[str, Counter[str]] = defaultdict(Counter)

    for p in pool_b1_in + pool_b2_8x_in:
        b_row = p["bundle_row"]
        all_i = p["all_idx"]
        tier_label = (
            "late_shotgun_8x" if (p["pool"] == "late_shotgun_4x" and p["cov_1240k"] >= 8.0)
            else "late_shotgun_4to8x" if p["pool"] == "late_shotgun_4x"
            else "late_capture_8x"
        )
        raw_person = raw_bundle_draws[b_row]
        for cd in target_114_defs:
            u_idx = [col_to_u[c] for c in cd.cols]
            obs = raw_person[u_idx]
            minor = np.array(cd.minor, dtype=np.int8)
            valid = obs >= 0
            obs_min = int((valid & (obs == minor)).sum())
            obs_maj = int((valid & (obs != minor)).sum())
            obs_miss = int((~valid).sum())
            p_c = float(pk_by_core[cd.core_id][all_i]) if all_i >= 0 else -1.0
            cat = classify_core_match(obs_min, obs_maj, obs_miss, len(cd.cols), p_c)
            pool_hit_summary[f"{tier_label}|{cd.definition_set}"][cat] += 1
            if cat in ("exact_all_minor", "compatible_partial_m2", "confident_em_only"):
                tr = triage_by_id[cd.core_id]
                late_core_hits.append({
                    "pool_tier": tier_label,
                    "master_id": p["master_id"],
                    "bundle_gid": p["bundle_gid"],
                    "cov_1240k": p["cov_1240k"],
                    "p_dp_ge6": round(poisson_ge(6, p["cov_1240k"]), 4),
                    "udg_class": p["udg_class"],
                    "mean_ce": p["mean_ce"],
                    "country": p["country"],
                    "site": p["site"],
                    "atlas_role": p["atlas_role"],
                    "component_id": p["component_id"],
                    "core_id": cd.core_id,
                    "definition_set": cd.definition_set,
                    "chrom": cd.chrom,
                    "n_markers": len(cd.cols),
                    "core_primary_class": tr["primary_class"],
                    "core_peak_region": tr["peak_region"],
                    "modern_phased": cd.modern_phased,
                    "obs_minor": obs_min,
                    "obs_major": obs_maj,
                    "obs_miss": obs_miss,
                    "p_carry": round(p_c, 4) if p_c >= 0 else "",
                    "match_category": cat,
                })

    late_core_hits.sort(key=lambda r: (
        {"exact_all_minor": 0, "compatible_partial_m2": 1, "confident_em_only": 2}[r["match_category"]],
        {"admitted_core": 0, "pair_extension": 1}[r["definition_set"]],
        -r["cov_1240k"], r["core_id"], r["master_id"]
    ))

    # 8. Screen all 50 branch comparisons (35 modern + 15 admitted-core) on Pools B1 & B2 (collapsed by connected component!)
    branch_feas_rows: list[dict[str, Any]] = []
    # Precompute reference minor bit for flanking branch markers (needed for route == "ancient")
    flank_cols = sorted({br["left_col"] for br in branch_records} | {br["right_col"] for br in branch_records})
    flank_minor_bit: dict[int, int] = {}
    for c in flank_cols:
        u = col_to_u[c]
        vals = raw_all[ref_idx, u]
        valid = vals >= 0
        # minor = 1 if first allele (1) is less common than second allele (0) in reference
        p1 = float((vals[valid] == 1).mean()) if valid.any() else 0.5
        flank_minor_bit[c] = 1 if p1 < 0.5 else 0

    def _screen_branch_pool(br: dict[str, Any], pool_list: list[dict[str, Any]]) -> dict[str, Any]:
        u_core = [col_to_u[c] for c in br["core_cols"]]
        minor = np.array(br["core_minor"], dtype=np.int8)
        m = len(br["core_cols"])
        ul, ur = col_to_u[br["left_col"]], col_to_u[br["right_col"]]
        ml, mr = flank_minor_bit[br["left_col"]], flank_minor_bit[br["right_col"]]

        # Collapse to one best-covered matching person per connected component
        comp_best_compat: dict[str, tuple[float, str, str, str]] = {}  # comp -> (cov, state, role, mid)
        comp_best_exact: dict[str, tuple[float, str, str, str]] = {}
        for p in pool_list:
            raw_p = raw_bundle_draws[p["bundle_row"]]
            obs = raw_p[u_core]
            valid = obs >= 0
            obs_min = int((valid & (obs == minor)).sum())
            obs_maj = int((valid & (obs != minor)).sum())
            if obs_maj > 0 or obs_min < 2:
                continue
            lf, rf = int(raw_p[ul]), int(raw_p[ur])
            lm = -1 if lf < 0 else int(lf == ml)
            rm = -1 if rf < 0 else int(rf == mr)
            state = orient_branch_pair(lf, rf, lm, rm, br["same"], br["route"])
            cid = p["component_id"]
            cand = (p["cov_1240k"], state, p["atlas_role"], p["master_id"])
            if cid not in comp_best_compat or cand[0] > comp_best_compat[cid][0]:
                comp_best_compat[cid] = cand
            if obs_min == m:
                if cid not in comp_best_exact or cand[0] > comp_best_exact[cid][0]:
                    comp_best_exact[cid] = cand

        c_compat = Counter(v[1] for v in comp_best_compat.values())
        c_exact = Counter(v[1] for v in comp_best_exact.values())
        fit_compat = Counter(v[1] for v in comp_best_compat.values() if v[2] == "fit")
        examples = ";".join(
            f"{v[3]}({v[1]},{v[0]:.1f}x,{v[2]})"
            for _, v in sorted(comp_best_compat.items(), key=lambda kv: (-kv[1][0], kv[1][3]))[:4]
        )
        return {
            "compat_comps": len(comp_best_compat),
            "compat_00": c_compat["conc_00"],
            "compat_11": c_compat["conc_11"],
            "compat_disc": c_compat["discordant"],
            "compat_miss": c_compat["tag_missing_resolvable"],
            "exact_comps": len(comp_best_exact),
            "exact_00": c_exact["conc_00"],
            "exact_11": c_exact["conc_11"],
            "fit_00": fit_compat["conc_00"],
            "fit_11": fit_compat["conc_11"],
            "fit_miss": fit_compat["tag_missing_resolvable"],
            "examples": examples,
        }

    # Combine Pool B1 (>=4x shotgun) + Pool B2 (>=8x capture) deduplicated by master_id for combined high-depth late pool
    seen_hi: set[str] = set()
    pool_hi_combined: list[dict[str, Any]] = []
    for p in sorted(pool_b1_in + pool_b2_8x_in, key=lambda x: (-x["cov_1240k"], x["master_id"])):
        if p["master_id"] not in seen_hi:
            seen_hi.add(p["master_id"])
            pool_hi_combined.append(p)

    # Also build combined >=4x pool (shotgun + capture) as an upper bound on in-bundle high-depth carriers
    seen_4x: set[str] = set()
    pool_4x_combined: list[dict[str, Any]] = []
    for p in sorted(pool_b1_in + pool_b2_in, key=lambda x: (-x["cov_1240k"], x["master_id"])):
        if p["master_id"] not in seen_4x:
            seen_4x.add(p["master_id"])
            pool_4x_combined.append(p)

    for br in sorted(branch_records, key=lambda x: (-x["primary"], x["chrom"], x["left_bp"], x["id"])):
        res_sg4 = _screen_branch_pool(br, pool_b1_in)
        res_cap8 = _screen_branch_pool(br, pool_b2_8x_in)
        res_hi = _screen_branch_pool(br, pool_hi_combined)
        res_all4 = _screen_branch_pool(br, pool_4x_combined)

        early_counts = [int(x) for x in br["dip_early_str"].split(",")]
        early_00, early_11 = early_counts[0], early_counts[3]
        # Optimistic check: can early diploid + late hi-depth compatible (even treating missing tags favorably) reach >=2 each overall & >=1 each in late?
        max_late_00 = res_hi["compat_00"] + res_hi["compat_miss"]
        max_late_11 = res_hi["compat_11"] + res_hi["compat_miss"]
        obs_both_late = (res_hi["compat_00"] >= 1 and res_hi["compat_11"] >= 1)
        tot_00 = early_00 + res_hi["compat_00"]
        tot_11 = early_11 + res_hi["compat_11"]
        viable_obs = int(obs_both_late and tot_00 >= 2 and tot_11 >= 2)
        viable_if_miss_resolved = int(
            res_hi["compat_comps"] >= 2
            and max_late_00 >= 1
            and max_late_11 >= 1
            and (early_00 + early_11 + res_hi["compat_00"] + res_hi["compat_11"] + res_hi["compat_miss"] >= 4)
            and (early_00 + max_late_00 >= 2)
            and (early_11 + max_late_11 >= 2)
        )
        fit_viable = int(res_hi["fit_00"] >= 1 and res_hi["fit_11"] >= 1)

        if res_hi["compat_comps"] == 0:
            status = "zero_late_carriers"
        elif viable_obs and fit_viable:
            status = "viable_with_fit_components"
        elif viable_obs:
            status = "viable_internal_re_measurement"
        elif viable_if_miss_resolved:
            status = "missing_tags_need_bam"
        elif res_hi["compat_00"] > 0 and res_hi["compat_11"] == 0 and res_hi["compat_miss"] == 0:
            status = "one_state_only_00"
        elif res_hi["compat_11"] > 0 and res_hi["compat_00"] == 0 and res_hi["compat_miss"] == 0:
            status = "one_state_only_11"
        else:
            status = "underpowered_late_counts"

        branch_feas_rows.append({
            "id": br["id"],
            "chrom": br["chrom"],
            "left_bp": br["left_bp"],
            "right_bp": br["right_bp"],
            "route": br["route"],
            "primary_modern": br["primary"],
            "admitted_core": br["admitted"],
            "same": br["same"],
            "old_corr_both": br["old_corrected_both"],
            "old_corr_neither": br["old_corrected_neither"],
            "dip_early_00": early_00,
            "dip_early_11": early_11,
            "sg4_compat": res_sg4["compat_comps"],
            "sg4_00": res_sg4["compat_00"],
            "sg4_11": res_sg4["compat_11"],
            "sg4_miss": res_sg4["compat_miss"],
            "cap8_compat": res_cap8["compat_comps"],
            "cap8_00": res_cap8["compat_00"],
            "cap8_11": res_cap8["compat_11"],
            "cap8_miss": res_cap8["compat_miss"],
            "hi_compat_comps": res_hi["compat_comps"],
            "hi_exact_comps": res_hi["exact_comps"],
            "hi_00": res_hi["compat_00"],
            "hi_11": res_hi["compat_11"],
            "hi_disc": res_hi["compat_disc"],
            "hi_miss": res_hi["compat_miss"],
            "hi_fit_00": res_hi["fit_00"],
            "hi_fit_11": res_hi["fit_11"],
            "all4x_compat_comps": res_all4["compat_comps"],
            "all4x_00": res_all4["compat_00"],
            "all4x_11": res_all4["compat_11"],
            "diploid_continuity_viable": viable_obs,
            "viable_if_missing_resolved": viable_if_miss_resolved,
            "feasibility_status": status,
            "hi_examples": res_hi["examples"],
        })

    # 9. Screen all 95 two-parent nuclear families from 13_parental_transmission
    with open(args.families_tsv, encoding="utf-8") as f:
        fam_rows_in = list(csv.DictReader(f, delimiter="\t"))

    # Target cores for family screen: 47 admitted + 33 modern-branch cores = 80 cores
    fam_target_cores: list[tuple[str, str, int, tuple[int, ...], tuple[int, ...]]] = []
    for cd in core_defs:
        if cd.definition_set == "admitted_core":
            fam_target_cores.append((cd.core_id, "admitted_core", cd.chrom, cd.cols, cd.minor))
    for cid in sorted({br["id"] for br in branch_records if br["primary"] == 1}):
        sr = survey_core_rows[cid]
        fam_target_cores.append((cid, "modern_branch_core", int(sr["chrom"]), tuple(int(x) for x in sr["cols"]), tuple(int(x) for x in sr["minor"])))

    fam_summary_rows: list[dict[str, Any]] = []
    fam_hit_rows: list[dict[str, Any]] = []

    def _lookup_member(gid_or_mid: str) -> tuple[int, float | None, float | None, str, str]:
        """Return (bundle_row, cov_1240k, mean_ce, data_type, udg_class)."""
        b_row = gid_to_bundle_row.get(gid_or_mid, -1)
        base = gid_or_mid.split(".")[0]
        if b_row < 0 and base in mid_to_bundle_rows:
            b_row = mid_to_bundle_rows[base][0]
        ar = aadr_by_gid.get(gid_or_mid)
        if ar is None and base in aadr_by_mid:
            # prefer matching suffix or highest cov Pass row
            pass_cands = [x for x in aadr_by_mid[base] if x[47] == "Pass"]
            cands = pass_cands if pass_cands else aadr_by_mid[base]
            ar = max(cands, key=lambda x: ffloat(x[23]) or -1.0)
        cov = ffloat(ar[23]) if ar is not None else None
        bp = ffloat(ar[10]) if ar is not None else None
        ce = (1950.0 - bp) if bp is not None else None
        if ce is None and b_row >= 0:
            ce = ffloat(roster[b_row].get("mean_ce", ""))
        dt = ar[21] if ar is not None else ""
        udg = classify_udg(ar[44]) if ar is not None else "unknown"
        return b_row, cov, ce, dt, udg

    for fam_i, fr in enumerate(fam_rows_in):
        p1, p2 = fr["parent1"], fr["parent2"]
        children = [c for c in fr["children"].split(",") if c]
        members = [p1, p2] + children
        m_info = [_lookup_member(m) for m in members]
        b_rows = [x[0] for x in m_info]
        covs = [x[1] for x in m_info if x[1] is not None]
        ces = [x[2] for x in m_info if x[2] is not None]
        dts = sorted({x[3] for x in m_info if x[3]})
        udgs = sorted({x[4] for x in m_info if x[4] != "unknown"})

        all_in_bundle = all(r >= 0 for r in b_rows)
        all_have_cov = (len(covs) == len(members))
        min_cov = round(min(covs), 3) if all_have_cov else -1.0
        mean_cov = round(sum(covs) / len(covs), 3) if covs else -1.0
        fam_ce = round(sum(ces) / len(ces), 1) if ces else float("nan")
        era_bucket = "post1000bce" if (not math.isnan(fam_ce) and fam_ce >= -1000.0) else "pre1000bce"

        if not all_in_bundle or not all_have_cov or min_cov < 1.5:
            tier = "low_depth_or_unmatched"
        elif era_bucket == "post1000bce" and min_cov >= 2.0:
            tier = "post1000bce_min2.0x"
        elif era_bucket == "post1000bce":
            tier = "post1000bce_min1.5x"
        elif min_cov >= 2.0:
            tier = "pre1000bce_min2.0x"
        else:
            tier = "pre1000bce_min1.5x"

        # Check Atlas roles of members
        fam_roles = sorted({bundle_row_to_atlas[r][0] for r in b_rows if r in bundle_row_to_atlas})
        p_dp6_min = round(poisson_ge(6, min_cov), 4) if min_cov > 0 else 0.0

        n_adm_shared_hits = 0
        n_adm_strong_hits = 0
        n_br_shared_hits = 0
        n_br_strong_hits = 0

        if all_in_bundle:
            p1_raw, p2_raw = raw_bundle_draws[b_rows[0]], raw_bundle_draws[b_rows[1]]
            ch_raws = [(children[j], b_rows[2 + j], raw_bundle_draws[b_rows[2 + j]]) for j in range(len(children))]

            for cid, cset, chrom, cols, minor_t in fam_target_cores:
                u_idx = [col_to_u[c] for c in cols]
                minor = np.array(minor_t, dtype=np.int8)
                m = len(cols)
                p1_obs, p2_obs = p1_raw[u_idx], p2_raw[u_idx]
                p1_min_mask = (p1_obs >= 0) & (p1_obs == minor)
                p2_min_mask = (p2_obs >= 0) & (p2_obs == minor)
                p1_nmin = int(p1_min_mask.sum())
                p2_nmin = int(p2_min_mask.sum())
                p1_nmaj = int(((p1_obs >= 0) & (p1_obs != minor)).sum())
                p2_nmaj = int(((p2_obs >= 0) & (p2_obs != minor)).sum())
                if p1_nmin == 0 and p2_nmin == 0:
                    continue

                best_child_hit = None
                for ch_id, ch_brow, ch_raw in ch_raws:
                    ch_obs = ch_raw[u_idx]
                    ch_min_mask = (ch_obs >= 0) & (ch_obs == minor)
                    ch_nmin = int(ch_min_mask.sum())
                    ch_nmaj = int(((ch_obs >= 0) & (ch_obs != minor)).sum())
                    if ch_nmin == 0:
                        continue
                    # Parent-child minor evidence (allowing diploid het -> pseudohaploid major at some sites)
                    # Strong candidate: at least one of (parent, child) has >=2 minor calls and the other >=1
                    # Strict compatible: zero major calls in both parent and child
                    p_best_nmin = max(p1_nmin, p2_nmin)
                    which_p = "both" if (p1_nmin > 0 and p2_nmin > 0) else ("parent1" if p1_nmin > 0 else "parent2")
                    distinct_sites_any = int((p1_min_mask | p2_min_mask | ch_min_mask).sum())
                    shared_sites = int(((p1_min_mask | p2_min_mask) & ch_min_mask).sum())
                    is_strong = (ch_nmin >= 2 and p_best_nmin >= 1) or (p_best_nmin >= 2 and ch_nmin >= 1)
                    p_zero_maj = (p1_nmin > 0 and p1_nmaj == 0) or (p2_nmin > 0 and p2_nmaj == 0)
                    is_strict_zero_maj = is_strong and ch_nmaj == 0 and p_zero_maj
                    cand = (int(is_strict_zero_maj), int(is_strong), distinct_sites_any, shared_sites, ch_nmin, p_best_nmin, ch_id, which_p, ch_nmaj, p1_nmin, p1_nmaj, p2_nmin, p2_nmaj)
                    if best_child_hit is None or cand[:6] > best_child_hit[:6]:
                        best_child_hit = cand

                if best_child_hit is not None:
                    strict_zm, strong, dist_sites, sh_sites, ch_nmin, p_best, ch_id, which_p, ch_nmaj, p1m, p1j, p2m, p2j = best_child_hit
                    if cset == "admitted_core":
                        n_adm_shared_hits += 1
                        if strong:
                            n_adm_strong_hits += 1
                    else:
                        n_br_shared_hits += 1
                        if strong:
                            n_br_strong_hits += 1
                    if strong or (tier != "low_depth_or_unmatched" and dist_sites >= 2):
                        tr = triage_by_id.get(cid)
                        fam_hit_rows.append({
                            "family_idx": fam_i,
                            "tier": tier,
                            "mean_ce": fam_ce if not math.isnan(fam_ce) else "",
                            "min_cov": min_cov,
                            "mean_cov": mean_cov,
                            "panels": fr["panels"],
                            "sites": fr["sites"],
                            "parent1": p1,
                            "parent2": p2,
                            "child": ch_id,
                            "core_id": cid,
                            "core_set": cset,
                            "chrom": chrom,
                            "n_markers": m,
                            "core_primary_class": tr["primary_class"] if tr else "modern_branch_only",
                            "core_peak_region": tr["peak_region"] if tr else "",
                            "parent_signal_side": which_p,
                            "p1_min_maj": f"{p1m}/{p1j}",
                            "p2_min_maj": f"{p2m}/{p2j}",
                            "child_min_maj": f"{ch_nmin}/{ch_nmaj}",
                            "distinct_minor_sites_family": dist_sites,
                            "shared_minor_sites_pc": sh_sites,
                            "is_strong_pc": strong,
                            "is_strict_zero_major": strict_zm,
                            "trio_phasing_candidate": int(min_cov >= 2.0 and strong == 1),
                        })

        fam_summary_rows.append({
            "family_idx": fam_i,
            "tier": tier,
            "era_bucket": era_bucket,
            "mean_ce": fam_ce if not math.isnan(fam_ce) else "",
            "n_children": len(children),
            "panels": fr["panels"],
            "sites": fr["sites"],
            "parent1": p1,
            "parent2": p2,
            "children": fr["children"],
            "all_in_bundle": int(all_in_bundle),
            "min_cov": min_cov if min_cov >= 0 else "",
            "mean_cov": mean_cov if mean_cov >= 0 else "",
            "p_dp_ge6_at_min_cov": p_dp6_min,
            "data_types": ",".join(dts),
            "udg_classes": ",".join(udgs),
            "atlas_roles": ",".join(fam_roles),
            "n_adm_shared_cores": n_adm_shared_hits,
            "n_adm_strong_cores": n_adm_strong_hits,
            "n_branch_shared_cores": n_br_shared_hits,
            "n_branch_strong_cores": n_br_strong_hits,
            "is_trio_phasing_candidate": int(min_cov >= 2.0 and (n_adm_strong_hits > 0 or n_br_strong_hits > 0)),
        })

    ctrl_checks["ctrl_component_ids_not_panel_ids"] = (
        len({p["component_id"] for p in pool_b1_in}) > 80
        and len({p["component_id"] for p in pool_b2_in}) > 400
    )
    if not ctrl_checks["ctrl_component_ids_not_panel_ids"]:
        raise RuntimeError("Family component IDs appear collapsed to panel IDs!")

    # Verify Karasuk-3 positive family control
    k3_summary = [r for r in fam_summary_rows if "I3950" in r["parent1"] or "I3950" in r["parent2"]]
    k3_hits = [r for r in fam_hit_rows if "I3950" in r["parent1"] or "I3950" in r["parent2"]]
    k3_hit_ids = {r["core_id"] for r in k3_hits}
    ctrl_checks["ctrl_karasuk3_family_recovered"] = (
        len(k3_summary) == 1
        and k3_summary[0]["tier"] == "pre1000bce_min2.0x"
        and k3_summary[0]["is_trio_phasing_candidate"] == 1
        and ({"core_12c5e0995fb5a02f04aa", "core_c4172644873ca7c3827b"} & k3_hit_ids != set())
    )
    print(f"[{time.time()-t0:.1f}s] Karasuk-3 control: recovered={ctrl_checks['ctrl_karasuk3_family_recovered']} | hits={sorted(k3_hit_ids)}", flush=True)
    if not ctrl_checks["ctrl_karasuk3_family_recovered"]:
        raise RuntimeError(f"Karasuk-3 family control failed! k3_summary={k3_summary}, k3_hits={k3_hits}")

    # 10. Build late_cohort_inventory.tsv summarizing all Pool B1/B2/B3 denominators
    inv_rows = []
    for label, lst in (
        ("B1_late_shotgun_ge4x_all_aadr", pool_b1_all),
        ("B1_late_shotgun_ge4x_in_bundle", pool_b1_in),
        ("B1_late_shotgun_ge8x_in_bundle", pool_b1_8x_in),
        ("B2_late_capture_ge4x_all_aadr", pool_b2_all),
        ("B2_late_capture_ge4x_in_bundle", pool_b2_in),
        ("B2_late_capture_ge8x_in_bundle", pool_b2_8x_in),
    ):
        role_c = Counter(p["atlas_role"] for p in lst)
        udg_c = Counter(p["udg_class"] for p in lst)
        comps = len({p["component_id"] for p in lst})
        inv_rows.append({
            "pool": label,
            "n_individuals": len(lst),
            "n_components": comps,
            "n_catalog": role_c["catalog"],
            "n_reference": role_c["reference"],
            "n_fit": role_c["fit"],
            "n_in_bundle_undated": role_c["in_bundle_not_atlas_dated"],
            "n_outside_bundle": role_c["untested_outside_bundle"],
            "udg_repaired": udg_c["repaired"],
            "udg_minus": udg_c["minus"],
            "udg_mixed_or_unknown": udg_c["mixed"] + udg_c["unknown"] + udg_c["other"],
        })

    # 11. Write all outputs cleanly
    args.out_dir.mkdir(parents=True, exist_ok=True)

    def write_tsv(name: str, rows_list: list[dict[str, Any]], fieldnames: list[str] | None = None) -> str:
        path = args.out_dir / name
        cols = fieldnames if fieldnames is not None else (list(rows_list[0].keys()) if rows_list else [])
        with open(path, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows_list)
        return sha256_file(path)

    with open(args.out_dir / "inputs.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["input_key", "artifact_name", "size_bytes", "sha256"])
        for row in input_ledger:
            w.writerow(row)

    out_hashes = {
        "inputs.tsv": sha256_file(args.out_dir / "inputs.tsv"),
        "core_triage.tsv": write_tsv("core_triage.tsv", triage_rows),
        "case_dossiers.tsv": write_tsv("case_dossiers.tsv", dossier_rows),
        "sparsity_comparison.tsv": write_tsv("sparsity_comparison.tsv", sparsity_rows),
        "late_cohort_inventory.tsv": write_tsv("late_cohort_inventory.tsv", inv_rows),
        "late_core_hits.tsv": write_tsv(
            "late_core_hits.tsv",
            late_core_hits,
            fieldnames=[
                "pool_tier", "master_id", "bundle_gid", "cov_1240k", "p_dp_ge6", "udg_class",
                "mean_ce", "country", "site", "atlas_role", "component_id", "core_id",
                "definition_set", "chrom", "n_markers", "core_primary_class", "core_peak_region",
                "modern_phased", "obs_minor", "obs_major", "obs_miss", "p_carry", "match_category",
            ],
        ),
        "late_branch_feasibility.tsv": write_tsv("late_branch_feasibility.tsv", branch_feas_rows),
        "family_phasing_feasibility.tsv": write_tsv(
            "family_phasing_feasibility.tsv",
            sorted(fam_summary_rows, key=lambda r: (
                {"post1000bce_min2.0x": 0, "post1000bce_min1.5x": 1, "pre1000bce_min2.0x": 2, "pre1000bce_min1.5x": 3, "low_depth_or_unmatched": 4}[r["tier"]],
                -(r["min_cov"] if isinstance(r["min_cov"], (int, float)) else -1.0),
                r["family_idx"],
            )),
        ),
        "family_core_hits.tsv": write_tsv(
            "family_core_hits.tsv",
            sorted(fam_hit_rows, key=lambda r: (
                -r["trio_phasing_candidate"], -r["is_strict_zero_major"], -r["is_strong_pc"],
                -r["min_cov"], r["family_idx"], r["core_id"]
            )),
            fieldnames=[
                "family_idx", "tier", "mean_ce", "min_cov", "mean_cov", "panels", "sites",
                "parent1", "parent2", "child", "core_id", "core_set", "chrom", "n_markers",
                "core_primary_class", "core_peak_region", "parent_signal_side", "p1_min_maj",
                "p2_min_maj", "child_min_maj", "distinct_minor_sites_family", "shared_minor_sites_pc",
                "is_strong_pc", "is_strict_zero_major", "trio_phasing_candidate",
            ],
        ),
    }

    # Aggregate high-level summary JSON
    adm_only = [r for r in triage_rows if r["definition_set"] == "admitted_core"]
    ext_only = [r for r in triage_rows if r["definition_set"] == "pair_extension"]
    resolved10 = [r for r in adm_only if r["diploid_direct_unambig"] > 0 or r["diploid_family_copies"] > 0]
    summary = {
        "versions": versions,
        "controls": ctrl_checks,
        "module_a": {
            "n_admitted_cores": len(adm_only),
            "n_pair_extensions": len(ext_only),
            "n_pair_parent_components": len({p for r in ext_only for p in r["parent_components"].split(",") if p}),
            "admitted_class_counts": dict(Counter(r["primary_class"] for r in adm_only)),
            "admitted_tier_counts": dict(Counter(r["regional_tier"] for r in adm_only if r["regional_tier"])),
            "admitted_peak_regions_regional": dict(Counter(r["peak_region"] for r in adm_only if r["primary_class"] == "regional_lineage_marker")),
            "resolved10_class_counts": dict(Counter(r["primary_class"] for r in resolved10)),
            "extension_class_counts": dict(Counter(r["primary_class"] for r in ext_only)),
            "extension_tier_counts": dict(Counter(r["regional_tier"] for r in ext_only if r["regional_tier"])),
            "admitted_with_3to5_allele": sum(r["has_3to5_allele"] for r in adm_only),
            "admitted_overlaps_s73_regional": sum(r["overlaps_s73_regional"] for r in adm_only),
            "sparsity_comparison": sparsity_rows,
        },
        "module_b": {
            "pool_b1_shotgun_4x_aadr": len(pool_b1_all),
            "pool_b1_shotgun_4x_in_bundle": len(pool_b1_in),
            "pool_b1_shotgun_8x_in_bundle": len(pool_b1_8x_in),
            "pool_b2_capture_4x_aadr": len(pool_b2_all),
            "pool_b2_capture_4x_in_bundle": len(pool_b2_in),
            "pool_b2_capture_8x_in_bundle": len(pool_b2_8x_in),
            "late_core_hits_total": len(late_core_hits),
            "late_core_hits_by_cat": dict(Counter((r["definition_set"], r["match_category"]) for r in late_core_hits)),
            "branch_50_status_counts": dict(Counter((r["primary_modern"], r["feasibility_status"]) for r in branch_feas_rows)),
            "branch_35_modern_viable": sum(r["diploid_continuity_viable"] for r in branch_feas_rows if r["primary_modern"] == 1),
            "branch_35_modern_viable_if_miss": sum(r["viable_if_missing_resolved"] for r in branch_feas_rows if r["primary_modern"] == 1),
            "branch_15_admitted_viable": sum(r["diploid_continuity_viable"] for r in branch_feas_rows if r["admitted_core"] == 1),
            "branch_15_admitted_viable_if_miss": sum(r["viable_if_missing_resolved"] for r in branch_feas_rows if r["admitted_core"] == 1),
            "families_total": len(fam_summary_rows),
            "families_by_tier": dict(Counter(r["tier"] for r in fam_summary_rows)),
            "families_post1000bce_trio_candidates": sum(1 for r in fam_summary_rows if r["era_bucket"] == "post1000bce" and r["is_trio_phasing_candidate"] == 1),
            "families_pre1000bce_trio_candidates": sum(1 for r in fam_summary_rows if r["era_bucket"] == "pre1000bce" and r["is_trio_phasing_candidate"] == 1),
            "karasuk3_hit_cores": sorted(k3_hit_ids),
            "pool_hit_summary": {k: dict(v) for k, v in sorted(pool_hit_summary.items())},
        },
        "output_hashes": out_hashes,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    # Convert tuple keys in dicts for JSON serialization
    summary["module_b"]["late_core_hits_by_cat"] = {f"{a}|{b}": v for (a, b), v in summary["module_b"]["late_core_hits_by_cat"].items()}
    summary["module_b"]["branch_50_status_counts"] = {f"modern={a}|{b}": v for (a, b), v in summary["module_b"]["branch_50_status_counts"].items()}

    summary_path = args.out_dir / "triage_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"[{time.time()-t0:.1f}s] Study 91 complete. Summary written to {summary_path}", flush=True)


if __name__ == "__main__":
    main()
