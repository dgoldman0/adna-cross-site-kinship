#!/usr/bin/env python3
"""Study 92: Three probes of the 43 deep Out-of-Africa / pre-LGM predictive mini-Y cores.

Probe 1: Uneven survival across early Eurasian/global branches (catalog vs. held-out),
         fine-scale recombination cold-spot matched-null test, canonical sweep/archaic
         overlap test, and cross-continental flanking haplotype width.
Probe 2: Held-out pedigree transmission (621 directed PC pairs, 140 M+F trios),
         head-to-head parent-of-origin labeling yield & synthetic error resistance vs.
         regional markers and frequency-matched single SNPs, and intra-core fragmentation
         bounds across 621 real ancient meioses.
Probe 3: Calibration benchmark separating recent regional descent from deep shared
         persistence across a six-rule filter cascade plus GLIMPSE2/modern-phase bias.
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
import sys
import time
from typing import Any

import numpy as np
from scipy import stats


COLLECTION_PIN = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
BUNDLE_PINS = {
    "merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
    "markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
}
STUDY91_TRIAGE_PIN = "7656b95b6c05a65ea3c198ac1844fb1edd58894d4db951a5f1917f5ed0dae0eb"
DIPLOID_JSON_PIN = "2c5688de52adb3c7af3371d4a11306c453f289e36ebb0c625ce8d251a74c8492"

TV_PAIRS = frozenset({"AC", "CA", "GT", "TG", "AT", "TA", "CG", "GC"})

EARLY_BRANCHES_10: tuple[str, ...] = (
    "SubSaharan_Africa",
    "Europe_Paleo_Meso_HG",
    "Anatolia_Levant_Iran_Early",
    "Europe_Neolithic_CA",
    "Steppe_Pontic_Volga_BA",
    "South_Caucasus_Early",
    "Siberia_Early",
    "East_SE_Asia_Early",
    "Americas_All",
    "Oceania_Pacific_All",
)
NON_AFR_EARLY_8: tuple[str, ...] = (
    "Europe_Paleo_Meso_HG",
    "Anatolia_Levant_Iran_Early",
    "Europe_Neolithic_CA",
    "Steppe_Pontic_Volga_BA",
    "South_Caucasus_Early",
    "Siberia_Early",
    "East_SE_Asia_Early",
    "Americas_All",
)
ALL_BRANCHES_12: tuple[str, ...] = EARLY_BRANCHES_10 + ("Europe_Post1CE", "Other_Later")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def merge_loci(items: list[dict[str, Any]], gap_bp: int = 100_000) -> dict[str, tuple[str, bool]]:
    """Single-linkage merge intervals within gap_bp on the same chrom.

    Returns {id: (locus_id, is_representative)} where the representative per merged
    locus has the largest n_markers (breaking ties by largest span_bp then lexical id).
    """
    by_chr: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for it in items:
        by_chr[int(it["chrom"])].append(it)
    out: dict[str, tuple[str, bool]] = {}
    for ch in sorted(by_chr):
        rows = sorted(by_chr[ch], key=lambda r: (int(r["bp_start"]), int(r["bp_end"]), r["id"]))
        clusters: list[list[dict[str, Any]]] = []
        for r in rows:
            s, e = int(r["bp_start"]), int(r["bp_end"])
            if not clusters or s > max(int(x["bp_end"]) for x in clusters[-1]) + gap_bp:
                clusters.append([r])
            else:
                clusters[-1].append(r)
        for idx, cl in enumerate(clusters, 1):
            c_s = min(int(x["bp_start"]) for x in cl)
            c_e = max(int(x["bp_end"]) for x in cl)
            loc_id = f"chr{ch}_{c_s}_{c_e}_L{idx}"
            rep = sorted(cl, key=lambda x: (-int(x["n_markers"]), -int(x["span_bp"]), x["id"]))[0]["id"]
            for x in cl:
                out[x["id"]] = (loc_id, x["id"] == rep)
    return out


def classify_prehistoric_branch(region12: str, owning_panel: str, mean_ce: float) -> str:
    if region12 == "SubSaharan_Nubia_Swahili":
        return "SubSaharan_Africa"
    if region12 == "Americas":
        return "Americas_All"
    if region12 == "Oceania_Pacific_ISEA":
        return "Oceania_Pacific_All"
    if owning_panel == "europe_paleo_meso" or (
        region12 == "Europe_and_PonticSteppe" and mean_ce < -5000.0 and "neolithic" not in owning_panel
    ):
        return "Europe_Paleo_Meso_HG"
    if owning_panel == "anatolia_levant_early_neolithic" or (
        region12 in ("Anatolia_Aegean", "Levant_NearEast_Iran") and mean_ce <= -3000.0
    ):
        return "Anatolia_Levant_Iran_Early"
    if owning_panel == "central_europe_neolithic_ca" or (
        region12 == "Europe_and_PonticSteppe" and -5500.0 <= mean_ce <= -2800.0
    ):
        return "Europe_Neolithic_CA"
    if owning_panel in ("pontic_volga_steppe_ba", "central_europe_steppe_ba") and mean_ce <= -1500.0:
        return "Steppe_Pontic_Volga_BA"
    if region12 == "South_Caucasus" and mean_ce <= -1000.0:
        return "South_Caucasus_Early"
    if region12 == "Siberia_FarEast" and mean_ce <= -1500.0:
        return "Siberia_Early"
    if region12 == "East_SE_Asia" and mean_ce <= -1500.0:
        return "East_SE_Asia_Early"
    if region12 == "Europe_and_PonticSteppe" and mean_ce >= 1.0:
        return "Europe_Post1CE"
    return "Other_Later"


def classify_hg_subbranch(country: str, site: str) -> str:
    s = (site or "").lower()
    if country in ("Serbia", "Romania") or any(k in s for k in ("padina", "vlasac", "lepenski", "hajdu", "schela", "iron gates")):
        return "IronGates_Danube"
    if country in ("Latvia", "Lithuania", "Estonia", "Russia", "Ukraine", "Sweden", "Norway") or "zvejnieki" in s:
        return "Baltic_North_EHG"
    return "Western_Central_HG"


def analytical_pseudohaploid_t1(m: int) -> float:
    """P(child observes >=2 minor reads | 1 het carrier parent, 0 other parent, m intact sites)."""
    if m < 2:
        return 0.0
    return 0.5 * (1.0 - (1 + m) * (2.0 ** (-m)))


def analytical_mixed_given_any_minor(m_obs: int) -> float:
    """P(child shows both >=1 minor and >=1 major | het child carrying unbroken core and >=1 minor seen)."""
    if m_obs < 2:
        return 0.0
    return (2.0 ** m_obs - 2.0) / (2.0 ** m_obs - 1.0)


def classify_trio_parent_of_origin(
    c_carry: bool,
    f_carry: bool,
    m_carry: bool,
    f_nmin: int,
    m_nmin: int,
    f_nc: bool,
    m_nc: bool,
) -> str:
    """Classify parent-of-origin for a child carrier in a sex-resolved M+F nuclear trio."""
    if not c_carry:
        return "child_not_carrier"
    if f_carry and m_carry:
        return "both_parents"
    if f_carry and m_nc and m_nmin == 0:
        return "paternal_only"
    if m_carry and f_nc and f_nmin == 0:
        return "maternal_only"
    if f_nmin == 0 and m_nmin == 0:
        return "parent_dropout"
    return "ambiguous_parent"


def run_coldspot_matched_null(
    loci: list[dict[str, Any]],
    tv_by_chrom: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]],
    *,
    n_perm: int = 1000,
    seed: int = 20261231,
) -> dict[str, Any]:
    """Compare internal cluster_cM/Mb of target loci against span- and local_cM/Mb-matched random intervals.

    tv_by_chrom[ch] = (bps, cms, local_rates_at_tv) for eligible non-masked transversions on chrom ch.
    """
    rng = np.random.default_rng(seed)
    # Build per-chromosome quintile edges of local_cM/Mb
    quintiles_by_chr: dict[int, np.ndarray] = {}
    for ch, (_, _, lr) in tv_by_chrom.items():
        quintiles_by_chr[ch] = np.quantile(lr, [0.2, 0.4, 0.6, 0.8])

    # Pre-build candidate null pools per locus: exact chrom, same local_cM/Mb quintile, span within +-15% (fallback +-30%)
    obs_rates = []
    obs_spans_cm = []
    null_pools: list[tuple[np.ndarray, np.ndarray]] = []  # (cluster_rates, spans_cm)

    for loc in loci:
        ch = int(loc["chrom"])
        sp = max(1000, int(loc["span_bp"]))
        lr_target = float(loc["local_cm_per_mb"])
        obs_rates.append(float(loc["cluster_cm_per_mb"]))
        obs_spans_cm.append(float(loc["span_cm"]))
        bps, cms, lr = tv_by_chrom[ch]
        q_edges = quintiles_by_chr[ch]
        q_target = int(np.searchsorted(q_edges, lr_target))
        q_all = np.searchsorted(q_edges, lr)
        starts_in_q = np.flatnonzero(q_all == q_target)
        if len(starts_in_q) == 0:
            starts_in_q = np.arange(len(bps) - 3)

        # Vectorized lookup of end index near bps[start] + sp
        target_end_bp = bps[starts_in_q] + sp
        end_idx = np.searchsorted(bps, target_end_bp)
        valid = (end_idx < len(bps)) & (end_idx - starts_in_q >= 2)
        s_v = starts_in_q[valid]
        e_v = end_idx[valid]
        actual_bp = bps[e_v] - bps[s_v]
        tol_mask = (actual_bp >= 0.85 * sp) & (actual_bp <= 1.15 * sp)
        if tol_mask.sum() < 20:
            tol_mask = (actual_bp >= 0.70 * sp) & (actual_bp <= 1.30 * sp)
        if tol_mask.sum() < 5:
            # Nearest valid end index >= start+2
            tol_mask = actual_bp > 0
        s_v = s_v[tol_mask]
        e_v = e_v[tol_mask]
        abp = (bps[e_v] - bps[s_v]).astype(np.float64)
        acm = (cms[e_v] - cms[s_v]).astype(np.float64)
        crate = acm / (abp / 1e6)
        null_pools.append((crate, acm))

    obs_rates_arr = np.array(obs_rates, dtype=np.float64)
    obs_cm_arr = np.array(obs_spans_cm, dtype=np.float64)
    obs_med_rate = float(np.median(obs_rates_arr))
    obs_mean_rate = float(np.mean(obs_rates_arr))
    obs_frac_lt05 = float(np.mean(obs_rates_arr < 0.50))
    obs_med_cm = float(np.median(obs_cm_arr))

    null_med_rates = np.empty(n_perm, dtype=np.float64)
    null_mean_rates = np.empty(n_perm, dtype=np.float64)
    null_frac_lt05 = np.empty(n_perm, dtype=np.float64)
    null_med_cm = np.empty(n_perm, dtype=np.float64)

    # Sample n_perm x n_loci matrix
    n_loc = len(loci)
    sampled_rates = np.empty((n_perm, n_loc), dtype=np.float64)
    sampled_cms = np.empty((n_perm, n_loc), dtype=np.float64)
    for j, (pr, pc) in enumerate(null_pools):
        pick = rng.integers(0, len(pr), size=n_perm)
        sampled_rates[:, j] = pr[pick]
        sampled_cms[:, j] = pc[pick]

    null_med_rates = np.median(sampled_rates, axis=1)
    null_mean_rates = np.mean(sampled_rates, axis=1)
    null_frac_lt05 = np.mean(sampled_rates < 0.50, axis=1)
    null_med_cm = np.median(sampled_cms, axis=1)

    p_med_rate = float((np.sum(null_med_rates <= obs_med_rate) + 1) / (n_perm + 1))
    p_mean_rate = float((np.sum(null_mean_rates <= obs_mean_rate) + 1) / (n_perm + 1))
    p_frac_lt05 = float((np.sum(null_frac_lt05 >= obs_frac_lt05) + 1) / (n_perm + 1))
    p_med_cm = float((np.sum(null_med_cm <= obs_med_cm) + 1) / (n_perm + 1))

    # Self-null control: pick one random draw from null_pools and test against the remaining draws
    ctrl_draw = sampled_rates[0]
    p_self_ctrl = float((np.sum(null_med_rates[1:] <= float(np.median(ctrl_draw))) + 1) / n_perm)

    return {
        "n_loci": n_loc,
        "obs_median_cluster_cm_per_mb": round(obs_med_rate, 4),
        "null_median_cluster_cm_per_mb": round(float(np.median(null_med_rates)), 4),
        "p_median_coldspot": round(p_med_rate, 5),
        "obs_mean_cluster_cm_per_mb": round(obs_mean_rate, 4),
        "null_mean_cluster_cm_per_mb": round(float(np.mean(null_mean_rates)), 4),
        "p_mean_coldspot": round(p_mean_rate, 5),
        "obs_frac_lt05": round(obs_frac_lt05, 4),
        "null_frac_lt05": round(float(np.mean(null_frac_lt05)), 4),
        "p_frac_lt05": round(p_frac_lt05, 5),
        "obs_median_span_cm": round(obs_med_cm, 5),
        "null_median_span_cm": round(float(np.median(null_med_cm)), 5),
        "p_median_span_cm": round(p_med_cm, 5),
        "self_null_p": round(p_self_ctrl, 4),
    }


_BRANCH_WORKER_STATE: dict[str, Any] = {}


def _score_branch_worker(item: dict[str, Any]) -> tuple[dict[str, Any], np.ndarray, np.ndarray, np.ndarray, int]:
    """Compute exact two-copy EM frequencies across all 12 branches + best constituent SNP."""
    from pattern_atlas.models.recognition import (
        em_frequency_subset,
        fit_rare_cluster,
        polarize_minor_draws,
        two_copy_carrier_posterior,
    )

    st = _BRANCH_WORKER_STATE
    col_to_u = st["col_to_u"]
    raw_all = st["raw_all"]
    cat_idx = st["cat_idx"]
    ref_idx = st["ref_idx"]
    held_all_idx = st["held_all_idx"]
    branch_subs = st["branch_subs"]
    hg_sub_subs = st["hg_sub_subs"]

    cols = item["cols"]
    minor = np.array(item["minor"], dtype=np.int8)
    u_idx = np.array([col_to_u[c] for c in cols], dtype=np.int64)
    draws_all = polarize_minor_draws(raw_all[:, u_idx], minor)

    ref_draws = draws_all[ref_idx]
    ref_obs = (ref_draws >= 0).sum(axis=0)
    ref_min = (ref_draws == 1).sum(axis=0)
    p_ref_minor = np.where(ref_obs > 0, (ref_min + 0.5) / (ref_obs + 1.0), 0.01)

    max_k = 2 if item["group"] == "s73_tier1" else 1
    mod = fit_rare_cluster(draws_all[cat_idx], p_ref_minor, max_k=max_k)
    k_sel = item.get("hap_k_index", 0)
    if k_sel >= mod.n_states - 1:
        k_sel = 0
    p_mat = two_copy_carrier_posterior(draws_all, mod)
    pk = np.nan_to_num(p_mat[:, k_sel], nan=0.0).astype(np.float32)
    n_minor = (draws_all == 1).sum(axis=1).astype(np.int8)
    n_major = (draws_all == 0).sum(axis=1).astype(np.int8)

    # Best constituent SNP on catalog (highest theta[k_sel+1] / theta[0] lift)
    theta_hap = mod.theta[k_sel + 1]
    theta_bg = np.maximum(mod.theta[0], 1e-4)
    best_j = int(np.argmax(theta_hap / theta_bg))
    best_col = int(cols[best_j])

    out_row: dict[str, Any] = {
        "id": item["id"],
        "group": item["group"],
        "locus_id": item["locus_id"],
        "is_locus_rep": int(item["is_locus_rep"]),
        "chrom": item["chrom"],
        "bp_start": item["bp_start"],
        "bp_end": item["bp_end"],
        "n_markers": len(cols),
        "best_snp_col": best_col,
        "best_snp_minor": int(minor[best_j]),
    }

    if item["group"] in ("deep43", "other_adm4"):
        cat_vec, held_vec = [], []
        for br in ALL_BRANCHES_12:
            pi_c = float(em_frequency_subset(draws_all[branch_subs[("catalog", br)]], mod)[k_sel])
            pi_h = float(em_frequency_subset(draws_all[branch_subs[("heldout_all", br)]], mod)[k_sel])
            out_row[f"cat_{br}"] = round(pi_c, 6)
            out_row[f"held_{br}"] = round(pi_h, 6)
            if br in NON_AFR_EARLY_8:
                cat_vec.append(pi_c)
                held_vec.append(pi_h)

        c_arr = np.array(cat_vec, dtype=np.float64)
        h_arr = np.array(held_vec, dtype=np.float64)
        if np.std(c_arr) > 1e-12 and np.std(h_arr) > 1e-12:
            rho, p_rho = stats.spearmanr(c_arr, h_arr)
            rho = float(rho) if math.isfinite(rho) else 0.0
            p_rho = float(p_rho) if math.isfinite(p_rho) else 1.0
        else:
            rho, p_rho = 0.0, 1.0

        peak_c = NON_AFR_EARLY_8[int(np.argmax(c_arr))]
        peak_h = NON_AFR_EARLY_8[int(np.argmax(h_arr))]
        out_row["cat_peak_early_eurasian"] = peak_c
        out_row["held_peak_early_eurasian"] = peak_h
        out_row["cat_early_max_to_min"] = round(float(c_arr.max() / max(c_arr.min(), 1e-4)), 2)
        out_row["held_early_max_to_min"] = round(float(h_arr.max() / max(h_arr.min(), 1e-4)), 2)
        out_row["cat_vs_held_spearman_rho"] = round(rho, 4)
        out_row["cat_vs_held_spearman_p"] = round(p_rho, 5)
        out_row["cat_anatolia_minus_hg"] = round(out_row["cat_Anatolia_Levant_Iran_Early"] - out_row["cat_Europe_Paleo_Meso_HG"], 6)
        out_row["held_anatolia_minus_hg"] = round(out_row["held_Anatolia_Levant_Iran_Early"] - out_row["held_Europe_Paleo_Meso_HG"], 6)
        out_row["cat_hg_minus_steppe"] = round(out_row["cat_Europe_Paleo_Meso_HG"] - out_row["cat_Steppe_Pontic_Volga_BA"], 6)
        out_row["held_hg_minus_steppe"] = round(out_row["held_Europe_Paleo_Meso_HG"] - out_row["held_Steppe_Pontic_Volga_BA"], 6)

        # Exploratory HG sub-branches (all dated people for power, logged explicitly as exploratory)
        for sub in ("IronGates_Danube", "Baltic_North_EHG", "Western_Central_HG"):
            out_row[f"all_hg_{sub}"] = round(float(em_frequency_subset(draws_all[hg_sub_subs[sub]], mod)[k_sel]), 6)

    return out_row, pk, n_minor, n_major, best_j


def main() -> None:
    global _BRANCH_WORKER_STATE
    ap = argparse.ArgumentParser(description="Study 92: Three probes of the 43 deep OOA predictive cores")
    ap.add_argument("--atlas-repo", type=Path, required=True)
    ap.add_argument("--discovery-repo", type=Path, required=True)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--study73-dir", type=Path, required=True)
    ap.add_argument("--study74-dir", type=Path, required=True)
    ap.add_argument("--study91-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    if not 1 <= args.workers <= 16:
        raise ValueError("Expected --workers in 1..16")

    for p in (args.discovery_repo, args.atlas_repo, args.atlas_repo / "audits", args.study73_dir, args.study74_dir, args.study91_dir):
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
    from pattern_atlas.models.markers import in_masked_region
    from pattern_atlas.models.recognition import extract_rare_clusters, polarize_minor_draws
    from pattern_atlas.models.short_ld import single_draws
    from pattern_atlas.research.cohorts import assemble_cohort
    import classify_lineage_markers as s73
    import run_pedigree_transmission as s74
    from run_triage import open_packed_memmap
    import sweeps as sw_mod

    t0 = time.time()
    versions = {
        "adaptive_kinship": adaptive_kinship.__version__,
        "genetic_kinship": genetic_kinship.__version__,
        "genetic_network": genetic_network.__version__,
        "pattern_atlas": pattern_atlas.__version__,
        "numpy": np.__version__,
    }
    print(f"[0.0s] Study 92 starting | versions={versions}", flush=True)
    if (
        versions["adaptive_kinship"] != "0.5.0"
        or versions["genetic_kinship"] != "0.2.6"
        or versions["genetic_network"] != "0.9.0"
        or versions["pattern_atlas"] != "0.1.0"
    ):
        raise ValueError(f"Package version mismatch: {versions}")

    # 1. Verify pinned inputs
    input_ledger: list[tuple[str, str, int, str]] = []

    def pin(key: str, path: Path, expected: str | None = None) -> None:
        got = sha256_file(path)
        if expected is not None and got != expected:
            raise ValueError(f"Digest mismatch for {key}: {got} != {expected}")
        input_ledger.append((key, path.name, path.stat().st_size, got))

    pin("atlas_catalog_manifest", args.store / "manifest.json", STORE_MANIFEST_PIN)
    for fname, expected in BUNDLE_PINS.items():
        pin(f"bundle_{fname}", args.panel_dir / fname, expected)
    pin("study91_core_triage", args.study91_dir / "outputs/core_triage.tsv", STUDY91_TRIAGE_PIN)
    pin("study73_regional_catalog", args.study73_dir / "outputs/regional_mini_y_catalog.tsv", None)
    pin("atlas_mini_y_diploid_json", args.atlas_repo / "audits/mini_y_diploid.json", DIPLOID_JSON_PIN)
    pin("atlas_sweeps_py", args.atlas_repo / "audits/sweeps.py", None)
    input_ledger.append(("genetic_networks_collection", COLLECTION_PIN, 0, COLLECTION_PIN))

    # 2. Load Study 91 definitions + Study 73 Tier-1 comparator definitions
    with open(args.study91_dir / "outputs/core_triage.tsv", encoding="utf-8") as f:
        s91_rows = list(csv.DictReader(f, delimiter="\t"))
    deep43_raw = [r for r in s91_rows if r["definition_set"] == "admitted_core" and r["primary_class"] == "deep_ooa_or_pre_lgm"]
    other4_raw = [r for r in s91_rows if r["definition_set"] == "admitted_core" and r["primary_class"] != "deep_ooa_or_pre_lgm"]
    reg58_raw = [r for r in s91_rows if r["definition_set"] == "pair_extension" and r["primary_class"] == "regional_lineage_marker"]
    if len(deep43_raw) != 43 or len(other4_raw) != 4 or len(reg58_raw) != 58:
        raise ValueError(f"Unexpected Study 91 counts: deep={len(deep43_raw)}, other={len(other4_raw)}, reg={len(reg58_raw)}")

    deep_loci_map = merge_loci(deep43_raw, gap_bp=100_000)
    other_loci_map = merge_loci(other4_raw, gap_bp=100_000)
    reg58_loci_map = merge_loci(reg58_raw, gap_bp=100_000)

    # Load AtlasStore + catalog partition + Study 74 verified held-out pedigrees
    print(f"[{time.time()-t0:.1f}s] Loading AtlasStore, partition, chronology, and Study 74 pedigrees...", flush=True)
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

    cohort = assemble_cohort(plan, roster, src.panel.people)
    ped = s74.extract_pedigrees(args.release_dir, args.panel_dir, cohort)
    print(
        f"[{time.time()-t0:.1f}s] Pedigrees verified: pc={len(ped['pc_edges'])}, "
        f"mf_trios={len(ped['mf_trios'])}, all_trios={len(ped['all_trios'])}, "
        f"couples={len(ped['couples'])}, sibs={len(ped['sib_edges'])}, unrel={len(ped['all_unrel_pairs'])}",
        flush=True,
    )

    # Load Study 73 Tier-1 regional mini-Ys (123) from AtlasStore clusters + Study 73 catalog
    with open(args.study73_dir / "outputs/regional_mini_y_catalog.tsv", encoding="utf-8") as f:
        s73_t1_rows = [r for r in csv.DictReader(f, delimiter="\t") if r["regional_tier"] == "tier1_mini_y"]
    if len(s73_t1_rows) != 123:
        raise ValueError(f"Expected 123 Study 73 Tier-1 markers, got {len(s73_t1_rows)}")
    store_clusters = {cl.cluster_id: cl for cl in extract_rare_clusters(store)}

    # Assemble unified items list for scoring
    items: list[dict[str, Any]] = []
    for grp, raw_list, lmap in (
        ("deep43", deep43_raw, deep_loci_map),
        ("other_adm4", other4_raw, other_loci_map),
        ("reg58", reg58_raw, reg58_loci_map),
    ):
        for r in raw_list:
            lid, is_rep = lmap[r["id"]]
            items.append({
                "id": r["id"],
                "group": grp,
                "locus_id": lid,
                "is_locus_rep": is_rep,
                "chrom": int(r["chrom"]),
                "bp_start": int(r["bp_start"]),
                "bp_end": int(r["bp_end"]),
                "span_bp": int(r["span_bp"]),
                "span_cm": float(r["span_cm"]),
                "local_cm_per_mb": float(r["local_cm_per_mb"]),
                "cluster_cm_per_mb": float(r["cluster_cm_per_mb"]),
                "cols": tuple(int(x) for x in r["cols"].split(",")),
                "minor": tuple(int(x) for x in r["minor_bits"]),
                "n_markers": int(r["n_markers"]),
                "hap_k_index": 0,
                "s91_row": r,
            })

    for r in s73_t1_rows:
        cl = store_clusters[r["cluster_id"]]
        hap_idx = int(r["hap_id"].split(":h")[1]) - 1
        items.append({
            "id": r["hap_id"],
            "group": "s73_tier1",
            "locus_id": r["cluster_id"],
            "is_locus_rep": True,
            "chrom": int(r["chrom"]),
            "bp_start": int(r["bp_start"]),
            "bp_end": int(r["bp_end"]),
            "span_bp": int(r["span_bp"]),
            "span_cm": float(r["span_cm"]),
            "local_cm_per_mb": float(r["local_cm_per_mb"]),
            "cluster_cm_per_mb": float(r["cluster_cm_per_mb"]),
            "cols": tuple(int(x) for x in cl.cols.tolist()),
            "minor": tuple(int(x) for x in cl.minor_draws.tolist()),
            "n_markers": int(r["n_markers"]),
            "hap_k_index": hap_idx,
            "s73_row": r,
        })

    # 3. Read markers.snp once: genetic map, eligible transversions for cold-spot null + flanking shells!
    print(f"[{time.time()-t0:.1f}s] Scanning GRCh37 markers.snp for recombination null and flanking shells...", flush=True)
    by_chr_bp: dict[int, list[int]] = defaultdict(list)
    by_chr_cm: dict[int, list[float]] = defaultdict(list)
    tv_cols_chr: dict[int, list[int]] = defaultdict(list)
    tv_bps_chr: dict[int, list[int]] = defaultdict(list)
    tv_cms_chr: dict[int, list[float]] = defaultdict(list)

    with open(args.panel_dir / "markers.snp", encoding="utf-8") as f:
        for idx, line in enumerate(f):
            parts = line.split()
            ch = int(parts[1])
            if 1 <= ch <= 22:
                cm = float(parts[2]) * 100.0
                bp = int(parts[3])
                by_chr_cm[ch].append(cm)
                by_chr_bp[ch].append(bp)
                if (parts[4] + parts[5]) in TV_PAIRS:
                    cen_lo, cen_hi = s73.GRCH37_CENTROMERE_GAPS[ch]
                    near_cen = (bp >= max(0, cen_lo - s73.CENTROMERE_BUFFER_BP)) and (bp <= cen_hi + s73.CENTROMERE_BUFFER_BP)
                    if not near_cen and not in_masked_region(ch, bp, bp) and not (ch == 17 and s73.CHR17Q21_INV[0] <= bp <= s73.CHR17Q21_INV[1]):
                        tv_cols_chr[ch].append(idx)
                        tv_bps_chr[ch].append(bp)
                        tv_cms_chr[ch].append(cm)

    gmap = {ch: (np.array(by_chr_bp[ch], dtype=np.int64), np.array(by_chr_cm[ch], dtype=np.float64)) for ch in range(1, 23)}
    tv_by_chrom: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    tv_cols_arr: dict[int, np.ndarray] = {}
    for ch in range(1, 23):
        bps_c = np.array(tv_bps_chr[ch], dtype=np.int64)
        cms_c = np.array(tv_cms_chr[ch], dtype=np.float64)
        tv_cols_arr[ch] = np.array(tv_cols_chr[ch], dtype=np.int64)
        bm, cm_m = gmap[ch]
        lo_bp = np.maximum(float(bm[0]), bps_c.astype(np.float64) - 1_000_000.0)
        hi_bp = np.minimum(float(bm[-1]), bps_c.astype(np.float64) + 1_000_000.0)
        cm_lo = np.interp(lo_bp, bm, cm_m)
        cm_hi = np.interp(hi_bp, bm, cm_m)
        local_r = (cm_hi - cm_lo) / np.maximum((hi_bp - lo_bp) / 1e6, 1e-6)
        tv_by_chrom[ch] = (bps_c, cms_c, local_r)

    # Identify flanking transversion columns for Probe 1d on all independent deep43 loci (capped to <=60 evenly spaced per shell for fast clean memmap)
    deep_reps = [it for it in items if it["group"] == "deep43" and it["is_locus_rep"]]
    reg_reps = [it for it in items if it["group"] == "reg58" and it["is_locus_rep"]]
    SHELLS = (
        ("0.005_0.05cM", 0.005, 0.05),
        ("0.05_0.25cM", 0.05, 0.25),
        ("0.25_1.0cM", 0.25, 1.0),
        ("distant_5_10cM", 5.0, 10.0),
    )
    flank_cols_by_locus: dict[str, dict[str, np.ndarray]] = {}
    flank_needed: set[int] = set()
    for loc in deep_reps:
        ch = loc["chrom"]
        bm, cm_m = gmap[ch]
        c_start_cm = float(np.interp(loc["bp_start"], bm, cm_m))
        c_end_cm = float(np.interp(loc["bp_end"], bm, cm_m))
        t_bps, t_cms, _ = tv_by_chrom[ch]
        t_cols = tv_cols_arr[ch]
        core_col_set = set(loc["cols"])
        # Distance outside [c_start_cm, c_end_cm]
        dist_cm = np.where(t_cms < c_start_cm, c_start_cm - t_cms, np.where(t_cms > c_end_cm, t_cms - c_end_cm, -1.0))
        shell_map: dict[str, np.ndarray] = {}
        for sname, d_lo, d_hi in SHELLS:
            cand_ix = np.flatnonzero((dist_cm >= d_lo) & (dist_cm < d_hi))
            cand_cols = np.array([int(t_cols[i]) for i in cand_ix if int(t_cols[i]) not in core_col_set], dtype=np.int64)
            if len(cand_cols) > 80:
                stride_ix = np.linspace(0, len(cand_cols) - 1, 80, dtype=np.int64)
                cand_cols = cand_cols[stride_ix]
            shell_map[sname] = cand_cols
            flank_needed.update(cand_cols.tolist())
        flank_cols_by_locus[loc["id"]] = shell_map

    # Extract all core + flanking SNP columns via memmap (fast, low RAM)
    needed_cols: set[int] = set(flank_needed)
    for it in items:
        needed_cols.update(it["cols"])
    unique_cols = sorted(needed_cols)
    col_to_u = {c: i for i, c in enumerate(unique_cols)}
    print(f"[{time.time()-t0:.1f}s] Memmap extracting {len(unique_cols)} marker columns (cores + flanking shells)...", flush=True)

    packed_mm = open_packed_memmap(args.panel_dir / "panel.npz")
    roles = plan["roles"]
    cat_entries = roles["catalog"]
    ref_entries = roles["reference"]
    fit_entries = roles["fit"]
    all_entries = cat_entries + ref_entries + fit_entries
    n_cat, n_ref, n_fit = len(cat_entries), len(ref_entries), len(fit_entries)
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)

    raw_all = single_draws(unpack_dosage(packed_mm, all_rows, np.array(unique_cols, dtype=np.int64)))

    # Verify cohort member alignment with all_entries
    pid_to_all = {r[5]: i for i, r in enumerate(all_entries)}
    for m_i, mem in enumerate(cohort.members):
        if pid_to_all.get(mem.master_id) != m_i:
            raise RuntimeError(f"Cohort ordering mismatch at {m_i}: {mem.master_id}")

    cat_idx = np.arange(0, n_cat, dtype=np.int64)
    ref_idx = np.arange(n_cat, n_cat + n_ref, dtype=np.int64)
    ref_reps = representative_rows(ref_entries)
    fit_reps = representative_rows(fit_entries)
    held_all_idx = np.r_[
        np.array([pid_to_all[r[5]] for r in ref_reps], dtype=np.int64),
        np.array([pid_to_all[r[5]] for r in fit_reps], dtype=np.int64),
    ]
    fit_only_idx = np.array([pid_to_all[r[5]] for r in fit_reps], dtype=np.int64)

    # Assign regions, prehistoric branches, dates, sites, countries for all 13,152 people
    mean_ce = np.empty(len(all_entries), dtype=np.float64)
    reg12_names: list[str] = []
    branch_names: list[str] = []
    hg_sub_names: list[str] = []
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
        r12 = s73.REGIONS_12[s73._classify_region_12(op, ctry)]
        br = classify_prehistoric_branch(r12, op, ce)
        mean_ce[i] = ce
        reg12_names.append(r12)
        branch_names.append(br)
        hg_sub_names.append(classify_hg_subbranch(ctry, site) if br == "Europe_Paleo_Meso_HG" else "")
        countries.append(ctry)
        sites.append(site)
        master_ids.append(pid)

    branch_arr = np.array(branch_names)
    hg_sub_arr = np.array(hg_sub_names)
    reg12_arr = np.array(reg12_names)

    branch_subs: dict[tuple[str, str], np.ndarray] = {}
    branch_counts_ledger: dict[str, dict[str, int]] = {}
    for br in ALL_BRANCHES_12:
        c_sub = cat_idx[branch_arr[cat_idx] == br]
        h_sub = held_all_idx[branch_arr[held_all_idx] == br]
        branch_subs[("catalog", br)] = c_sub
        branch_subs[("heldout_all", br)] = h_sub
        branch_counts_ledger[br] = {"catalog": int(len(c_sub)), "heldout_all": int(len(h_sub))}
    hg_sub_subs = {sub: np.flatnonzero(hg_sub_arr == sub) for sub in ("IronGates_Danube", "Baltic_North_EHG", "Western_Central_HG")}

    # 4. Score all definitions across all 13,152 people + Probe 1a branch profiles
    _BRANCH_WORKER_STATE = {
        "col_to_u": col_to_u,
        "raw_all": raw_all,
        "cat_idx": cat_idx,
        "ref_idx": ref_idx,
        "held_all_idx": held_all_idx,
        "branch_subs": branch_subs,
        "hg_sub_subs": hg_sub_subs,
    }
    print(f"[{time.time()-t0:.1f}s] Probe 1a: Scoring {len(items)} definitions across 12 branches ({args.workers} workers)...", flush=True)
    if args.workers <= 1:
        scored = [_score_branch_worker(it) for it in items]
    else:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
            scored = list(ex.map(_score_branch_worker, items))
    _BRANCH_WORKER_STATE = {}

    pk_by_id: dict[str, np.ndarray] = {}
    nmin_by_id: dict[str, np.ndarray] = {}
    nmaj_by_id: dict[str, np.ndarray] = {}
    best_j_by_id: dict[str, int] = {}
    branch_profile_rows: list[dict[str, Any]] = []
    for row, pk, nmin, nmaj, best_j in scored:
        cid = row["id"]
        pk_by_id[cid] = pk
        nmin_by_id[cid] = nmin
        nmaj_by_id[cid] = nmaj
        best_j_by_id[cid] = best_j
        if row["group"] in ("deep43", "other_adm4"):
            branch_profile_rows.append(row)

    branch_profile_rows.sort(key=lambda r: (0 if r["group"] == "deep43" else 1, r["chrom"], r["bp_start"], r["id"]))

    # Aggregate Probe 1a stats on independent deep43 loci
    indep_deep_br = [r for r in branch_profile_rows if r["group"] == "deep43" and r["is_locus_rep"] == 1]
    rhos = [r["cat_vs_held_spearman_rho"] for r in indep_deep_br]
    w_rho_p = float(stats.wilcoxon(rhos, alternative="greater").pvalue) if len(rhos) >= 6 else 1.0
    pos_rho = sum(x > 0 for x in rhos)
    cat_anat_hg = [r["cat_anatolia_minus_hg"] for r in indep_deep_br]
    held_anat_hg = [r["held_anatolia_minus_hg"] for r in indep_deep_br]
    cat_hg_st = [r["cat_hg_minus_steppe"] for r in indep_deep_br]
    held_hg_st = [r["held_hg_minus_steppe"] for r in indep_deep_br]
    p_anat_hg_cat = float(stats.wilcoxon(cat_anat_hg).pvalue)
    p_anat_hg_held = float(stats.wilcoxon(held_anat_hg).pvalue)
    p_hg_st_cat = float(stats.wilcoxon(cat_hg_st).pvalue)
    p_hg_st_held = float(stats.wilcoxon(held_hg_st).pvalue)

    # 5. Probe 1b (Fine-scale recombination cold-spot matched null) & Probe 1c (SWEEPS 88-locus overlap)
    print(f"[{time.time()-t0:.1f}s] Probe 1b & 1c: Running 1,000-draw cold-spot and sweep-overlap nulls...", flush=True)
    cold_deep = run_coldspot_matched_null(deep_reps, tv_by_chrom, n_perm=1000, seed=20261231)
    cold_reg = run_coldspot_matched_null(reg_reps, tv_by_chrom, n_perm=1000, seed=20261232)

    bench_loci = sw_mod.BENCHMARK_LOCI  # (name, tier, kind, chrom, start, end)

    def _sweep_overlap(loci_list: list[dict[str, Any]], pad_bp: int, n_perm: int = 1000, seed: int = 92001) -> dict[str, Any]:
        rng = np.random.default_rng(seed)
        obs_hits = 0
        obs_names: dict[str, list[str]] = {}
        for loc in loci_list:
            ch, s, e = int(loc["chrom"]), int(loc["bp_start"]), int(loc["bp_end"])
            matches = [nm for nm, _, _, bch, bs, be in bench_loci if bch == ch and (s - pad_bp) <= be and (e + pad_bp) >= bs]
            if matches:
                obs_hits += 1
                obs_names[loc["id"]] = matches
        null_hits = np.zeros(n_perm, dtype=np.int32)
        for loc in loci_list:
            ch = int(loc["chrom"])
            sp = int(loc["span_bp"])
            bps_c = tv_by_chrom[ch][0]
            b_on_ch = [(bs, be) for _, _, _, bch, bs, be in bench_loci if bch == ch]
            if not b_on_ch:
                continue
            starts = bps_c[rng.integers(0, len(bps_c), size=n_perm)]
            ends = starts + sp
            hit_any = np.zeros(n_perm, dtype=bool)
            for bs, be in b_on_ch:
                hit_any |= ((starts - pad_bp) <= be) & ((ends + pad_bp) >= bs)
            null_hits += hit_any.astype(np.int32)
        p_emp = float((np.sum(null_hits >= obs_hits) + 1) / (n_perm + 1))
        return {
            "n_loci": len(loci_list),
            "pad_bp": pad_bp,
            "obs_overlaps": obs_hits,
            "null_mean_overlaps": round(float(null_hits.mean()), 3),
            "p_empirical": round(p_emp, 5),
            "matched_loci": obs_names,
        }

    sw_deep_100 = _sweep_overlap(deep_reps, 100_000, n_perm=1000, seed=92001)
    sw_deep_250 = _sweep_overlap(deep_reps, 250_000, n_perm=1000, seed=92002)
    sw_reg_100 = _sweep_overlap(reg_reps, 100_000, n_perm=1000, seed=92003)

    cold_sweep_rows = [
        {"test": "coldspot_deep43_independent", **cold_deep},
        {"test": "coldspot_reg58_independent", **cold_reg},
    ]

    # Build locus_inventory.tsv
    inv_rows: list[dict[str, Any]] = []
    for it in items:
        if it["group"] == "s73_tier1":
            continue
        r91 = it["s91_row"]
        ch, s, e = it["chrom"], it["bp_start"], it["bp_end"]
        m100 = [nm for nm, _, _, bch, bs, be in bench_loci if bch == ch and (s - 100_000) <= be and (e + 100_000) >= bs]
        m250 = [nm for nm, _, _, bch, bs, be in bench_loci if bch == ch and (s - 250_000) <= be and (e + 250_000) >= bs]
        inv_rows.append({
            "id": it["id"],
            "group": it["group"],
            "locus_id": it["locus_id"],
            "is_locus_rep": int(it["is_locus_rep"]),
            "chrom": ch,
            "bp_start": s,
            "bp_end": e,
            "span_bp": it["span_bp"],
            "span_cm": round(it["span_cm"], 5),
            "n_markers": it["n_markers"],
            "local_cm_per_mb": round(it["local_cm_per_mb"], 4),
            "cluster_cm_per_mb": round(it["cluster_cm_per_mb"], 4),
            "ref_max_maf": r91["ref_max_maf"],
            "primary_class": r91["primary_class"],
            "peak_region": r91["peak_region"],
            "modern_phased": r91["modern_phased"],
            "modern_phased_copies": r91["modern_phased_copies"],
            "diploid_direct_unambig": r91["diploid_direct_unambig"],
            "diploid_inferred_matches": r91["diploid_inferred_matches"],
            "sweeps_overlap_100kb": int(bool(m100)),
            "sweeps_overlap_250kb": int(bool(m250)),
            "sweeps_loci_250kb": ",".join(m250),
        })

    # 6. Probe 1d: Flanking local agreement across distance shells for independent deep43 loci (heldout_all)
    print(f"[{time.time()-t0:.1f}s] Probe 1d: Measuring flanking agreement across 4 distance shells...", flush=True)
    flank_rows: list[dict[str, Any]] = []
    # Pre-split heldout_all into SSA and Europe_and_PonticSteppe (all dated heldout reps, plus catalog SSA if heldout SSA is small!)
    # Use heldout_all for Europe and all non-catalog + catalog family reps for SSA? No: keep strict heldout_all first, and also report all-reps SSA x heldout-Europe for power!
    all_rep_idx = np.r_[
        np.array([pid_to_all[r[5]] for r in representative_rows(cat_entries)], dtype=np.int64),
        held_all_idx,
    ]
    ssa_reps = all_rep_idx[reg12_arr[all_rep_idx] == "SubSaharan_Nubia_Swahili"]
    eur_held_reps = held_all_idx[reg12_arr[held_all_idx] == "Europe_and_PonticSteppe"]

    def _pair_ibs(mat_a: np.ndarray, mat_b: np.ndarray, same_group: bool = False, min_obs: int = 5) -> float | None:
        """Mean pairwise allele agreement between rows of mat_a and mat_b (0/1/-1 draws)."""
        if len(mat_a) == 0 or len(mat_b) == 0 or mat_a.shape[1] < min_obs:
            return None
        # Cap each side deterministically to at most 40 people for fast O(N^2) matrix multiply
        a = mat_a[:40]
        b = mat_b[:40]
        va = (a >= 0).astype(np.float32)
        vb = (b >= 0).astype(np.float32)
        a1 = (a == 1).astype(np.float32)
        a0 = (a == 0).astype(np.float32)
        b1 = (b == 1).astype(np.float32)
        b0 = (b == 0).astype(np.float32)
        joint = va @ vb.T
        agree = (a1 @ b1.T) + (a0 @ b0.T)
        mask = joint >= min_obs
        if same_group:
            mask &= np.triu(np.ones_like(mask, dtype=bool), k=1)
        if not mask.any():
            return None
        return float(np.mean(agree[mask] / joint[mask]))

    for mode_label in ("SSA_x_Europe_heldout", "Europe_x_Europe_heldout"):
        shell_excess: dict[str, list[float]] = {sn: [] for sn, _, _ in SHELLS[:3]}
        shell_raw_cc: dict[str, list[float]] = {sn: [] for sn, _, _ in SHELLS}
        shell_raw_cn: dict[str, list[float]] = {sn: [] for sn, _, _ in SHELLS}
        for loc in deep_reps:
            cid = loc["id"]
            pk = pk_by_id[cid]
            nmin = nmin_by_id[cid]
            if mode_label == "SSA_x_Europe_heldout":
                c_a = ssa_reps[(pk[ssa_reps] >= 0.80) & (nmin[ssa_reps] >= 2)]
                nc_a = ssa_reps[(pk[ssa_reps] <= 0.05) & (nmin[ssa_reps] == 0)]
                c_b = eur_held_reps[(pk[eur_held_reps] >= 0.80) & (nmin[eur_held_reps] >= 2)]
                nc_b = eur_held_reps[(pk[eur_held_reps] <= 0.05) & (nmin[eur_held_reps] == 0)]
                same_g = False
            else:
                c_a = eur_held_reps[(pk[eur_held_reps] >= 0.80) & (nmin[eur_held_reps] >= 2)]
                nc_a = eur_held_reps[(pk[eur_held_reps] <= 0.05) & (nmin[eur_held_reps] == 0)]
                c_b, nc_b = c_a, nc_a
                same_g = True
            if len(c_a) < (2 if same_g else 1) or len(c_b) < (2 if same_g else 1) or len(nc_a) < 5 or len(nc_b) < 5:
                continue

            # Compute carrier-carrier minus carrier-noncarrier in each shell, then subtract distant shell!
            shell_diff: dict[str, float | None] = {}
            for sname, _, _ in SHELLS:
                scols = flank_cols_by_locus[cid][sname]
                if len(scols) < 5:
                    shell_diff[sname] = None
                    continue
                su = np.array([col_to_u[int(c)] for c in scols], dtype=np.int64)
                cc = _pair_ibs(raw_all[c_a][:, su], raw_all[c_b][:, su], same_group=same_g)
                cn1 = _pair_ibs(raw_all[c_a][:, su], raw_all[nc_b][:, su], same_group=False)
                cn2 = _pair_ibs(raw_all[nc_a][:, su], raw_all[c_b][:, su], same_group=False)
                if cc is not None and cn1 is not None and cn2 is not None:
                    cn = 0.5 * (cn1 + cn2)
                    shell_diff[sname] = cc - cn
                    shell_raw_cc[sname].append(cc)
                    shell_raw_cn[sname].append(cn)
                else:
                    shell_diff[sname] = None
            dist_base = shell_diff["distant_5_10cM"]
            if dist_base is None:
                continue
            for sname, _, _ in SHELLS[:3]:
                if shell_diff[sname] is not None:
                    shell_excess[sname].append(shell_diff[sname] - dist_base)

        for sname, d_lo, d_hi in SHELLS[:3]:
            vals = shell_excess[sname]
            n_l = len(vals)
            mean_pp = round(100.0 * float(np.mean(vals)), 3) if n_l > 0 else float("nan")
            med_pp = round(100.0 * float(np.median(vals)), 3) if n_l > 0 else float("nan")
            se_pp = round(100.0 * float(np.std(vals, ddof=1) / math.sqrt(n_l)), 3) if n_l > 1 else float("nan")
            p_w = round(float(stats.wilcoxon(vals, alternative="greater").pvalue), 5) if n_l >= 6 else 1.0
            flank_rows.append({
                "contrast": mode_label,
                "shell": sname,
                "dist_lo_cm": d_lo,
                "dist_hi_cm": d_hi,
                "n_loci": n_l,
                "mean_excess_pp": mean_pp,
                "se_pp": se_pp,
                "median_excess_pp": med_pp,
                "n_positive": sum(v > 0 for v in vals),
                "wilcoxon_p_greater": p_w,
            })

    # 7. PROBE 2: Held-out Pedigree Transmission, Parent-of-Origin Benchmark, Error Stress Test, & Fragmentation
    print(f"[{time.time()-t0:.1f}s] Probe 2: Running held-out pedigree transmission, parent-of-origin, error, and fragmentation tests...", flush=True)
    pc_edges = ped["pc_edges"]  # (parent_mid, child_mid)
    mf_trios = ped["mf_trios"]  # (father_mid, mother_mid, child_mid)
    all_trios = ped["all_trios"]
    unrel_pairs = ped["all_unrel_pairs"]  # (site, a_mid, b_mid)
    tv_guard = ped["tv_guard"]
    comp_of = ped["comp_of"]

    # Zero-leakage assertion (Control 1)
    pc_in_cat = sum(1 for p, c in pc_edges if pid_to_all[p] < n_cat or pid_to_all[c] < n_cat)
    ctrl_pedigree = (
        len(pc_edges) == 621
        and len(mf_trios) == 140
        and len(ped["couples"]) == 86
        and pc_in_cat == 0
    )

    item_by_id = {it["id"]: it for it in items}

    def _eval_mendelian(id_list: list[str], label: str) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
        """Evaluate Study 74 Mendelian ladder + m_obs curve + intra-core fragmentation."""
        t0_num = t0_den = t1_num = t1_den = t2_num = t2_den = 0
        t1_pat_num = t1_pat_den = t1_mat_num = t1_mat_den = 0
        t0_min_num = t0_min_den = t0_rep_num = t0_rep_den = 0
        pc_num = pc_den = unrel_num = unrel_den = u_num = u_den = 0
        mobs_t1: dict[str, list[int]] = defaultdict(lambda: [0, 0])
        mobs_drop: dict[str, list[int]] = defaultdict(lambda: [0, 0])
        # Intra-core fragmentation on exact_all_minor parents in 621 PC pairs
        frag_by_m: dict[int, list[int]] = defaultdict(lambda: [0, 0, 0, 0])  # [all_min, mixed, all_maj, n_pairs]

        # Pre-index arrays for speed
        trio_f = np.array([pid_to_all[f] for f, m, c in all_trios], dtype=np.int64)
        trio_m = np.array([pid_to_all[m] for f, m, c in all_trios], dtype=np.int64)
        trio_c = np.array([pid_to_all[c] for f, m, c in all_trios], dtype=np.int64)
        trio_udg_m = np.array([1 if (tv_guard[f] or tv_guard[m] or tv_guard[c]) else 0 for f, m, c in all_trios], dtype=np.int8)

        mf_f = np.array([pid_to_all[f] for f, m, c in mf_trios], dtype=np.int64)
        mf_m = np.array([pid_to_all[m] for f, m, c in mf_trios], dtype=np.int64)
        mf_c = np.array([pid_to_all[c] for f, m, c in mf_trios], dtype=np.int64)

        pc_p = np.array([pid_to_all[p] for p, c in pc_edges], dtype=np.int64)
        pc_c = np.array([pid_to_all[c] for p, c in pc_edges], dtype=np.int64)

        un_a = np.array([pid_to_all[a] for _, a, b in unrel_pairs], dtype=np.int64)
        un_b = np.array([pid_to_all[b] for _, a, b in unrel_pairs], dtype=np.int64)

        for cid in id_list:
            it = item_by_id[cid]
            m_len = it["n_markers"]
            pk = pk_by_id[cid]
            nmin = nmin_by_id[cid]
            nmaj = nmaj_by_id[cid]
            nobs = nmin + nmaj
            cf = nobs / float(m_len)

            carry = (pk >= 0.80) & (nmin >= 2)
            nc = (pk <= 0.05) & (nmin == 0)
            elig = cf >= 0.50

            # Site baseline on trio children
            ec = elig[trio_c]
            u_num += int(carry[trio_c][ec].sum())
            u_den += int(ec.sum())

            # All trios T0 / T1 / T2
            ok_t = elig[trio_c] & elig[trio_f] & elig[trio_m]
            c_t, f_t, m_t = carry[trio_c], carry[trio_f], carry[trio_m]
            fn_t, mn_t = nc[trio_f], nc[trio_m]

            m0 = ok_t & fn_t & mn_t
            m1 = ok_t & ((f_t & mn_t) | (m_t & fn_t))
            m2 = ok_t & f_t & m_t

            t0_num += int(c_t[m0].sum()); t0_den += int(m0.sum())
            t1_num += int(c_t[m1].sum()); t1_den += int(m1.sum())
            t2_num += int(c_t[m2].sum()); t2_den += int(m2.sum())

            m0_min = m0 & (trio_udg_m == 1)
            m0_rep = m0 & (trio_udg_m == 0)
            t0_min_num += int(c_t[m0_min].sum()); t0_min_den += int(m0_min.sum())
            t0_rep_num += int(c_t[m0_rep].sum()); t0_rep_den += int(m0_rep.sum())

            # m_obs stratified T1 & dropout (using observed marker count in child for T1, in carrier parent for dropout)
            for idx_k in np.flatnonzero(m1).tolist():
                mo = int(nobs[trio_c[idx_k]])
                bkey = str(mo) if mo <= 4 else "5+"
                mobs_t1[bkey][0] += int(c_t[idx_k])
                mobs_t1[bkey][1] += 1
            for idx_k in np.flatnonzero(ok_t & c_t).tolist():
                mo = int(min(nobs[trio_f[idx_k]], nobs[trio_m[idx_k]]))
                bkey = str(mo) if mo <= 4 else "5+"
                both_nc_zero = int(nmin[trio_f[idx_k]] == 0 and nmin[trio_m[idx_k]] == 0)
                mobs_drop[bkey][0] += both_nc_zero
                mobs_drop[bkey][1] += 1

            # Sex-resolved M+F T1_pat vs T1_mat
            ok_mf = elig[mf_c] & elig[mf_f] & elig[mf_m]
            mpat = ok_mf & carry[mf_f] & nc[mf_m]
            mmat = ok_mf & carry[mf_m] & nc[mf_f]
            t1_pat_num += int(carry[mf_c][mpat].sum()); t1_pat_den += int(mpat.sum())
            t1_mat_num += int(carry[mf_c][mmat].sum()); t1_mat_den += int(mmat.sum())

            # Directed PC conditional
            ok_pc = elig[pc_p] & elig[pc_c] & carry[pc_p]
            pc_num += int(carry[pc_c][ok_pc].sum()); pc_den += int(ok_pc.sum())

            # Unrelated same-site conditional (both directions)
            ok_un1 = elig[un_a] & elig[un_b] & carry[un_a]
            ok_un2 = elig[un_a] & elig[un_b] & carry[un_b]
            unrel_num += int(carry[un_b][ok_un1].sum()) + int(carry[un_a][ok_un2].sum())
            unrel_den += int(ok_un1.sum()) + int(ok_un2.sum())

            # Probe 2c: Intra-core fragmentation from exact_all_minor parent
            p_exact = (nmin[pc_p] == m_len) & (nmaj[pc_p] == 0)
            for idx_k in np.flatnonzero(p_exact).tolist():
                c_i = int(pc_c[idx_k])
                c_min = int(nmin[c_i])
                c_maj = int(nmaj[c_i])
                c_obs = c_min + c_maj
                if c_obs < 2:
                    continue
                slot = frag_by_m[c_obs]
                slot[3] += 1
                if c_min == c_obs:
                    slot[0] += 1
                elif c_min == 0:
                    slot[2] += 1
                else:
                    slot[1] += 1

        def _rate(n: int, d: int) -> float:
            return round(n / d, 5) if d > 0 else 0.0

        summary_row = {
            "set_label": label,
            "n_patterns": len(id_list),
            "T0_rate": _rate(t0_num, t0_den), "T0_kn": f"{t0_num}/{t0_den}",
            "U_site_rate": _rate(u_num, u_den), "U_site_kn": f"{u_num}/{u_den}",
            "UNREL_cond_rate": _rate(unrel_num, unrel_den), "UNREL_cond_kn": f"{unrel_num}/{unrel_den}",
            "T1_rate": _rate(t1_num, t1_den), "T1_kn": f"{t1_num}/{t1_den}",
            "T1_pat_rate": _rate(t1_pat_num, t1_pat_den), "T1_pat_kn": f"{t1_pat_num}/{t1_pat_den}",
            "T1_mat_rate": _rate(t1_mat_num, t1_mat_den), "T1_mat_kn": f"{t1_mat_num}/{t1_mat_den}",
            "T1_sex_fisher_p": round(float(stats.fisher_exact([[t1_pat_num, t1_pat_den - t1_pat_num], [t1_mat_num, t1_mat_den - t1_mat_num]]).pvalue), 5) if (t1_pat_den > 0 and t1_mat_den > 0) else 1.0,
            "T2_rate": _rate(t2_num, t2_den), "T2_kn": f"{t2_num}/{t2_den}",
            "PC_cond_rate": _rate(pc_num, pc_den), "PC_cond_kn": f"{pc_num}/{pc_den}",
            "T0_udg_minus": _rate(t0_min_num, t0_min_den), "T0_udg_minus_kn": f"{t0_min_num}/{t0_min_den}",
            "T0_udg_repaired": _rate(t0_rep_num, t0_rep_den), "T0_udg_repaired_kn": f"{t0_rep_num}/{t0_rep_den}",
        }

        curve_rows = []
        for bkey in ("2", "3", "4", "5+"):
            tn, td = mobs_t1[bkey]
            dn, dd = mobs_drop[bkey]
            m_ref = 5 if bkey == "5+" else int(bkey)
            curve_rows.append({
                "set_label": label,
                "m_obs_bin": bkey,
                "T1_obs": _rate(tn, td), "T1_kn": f"{tn}/{td}",
                "T1_analytical": round(analytical_pseudohaploid_t1(m_ref), 4),
                "dropout_obs": _rate(dn, dd), "dropout_kn": f"{dn}/{dd}",
                "dropout_analytical": round(2.0 ** (-m_ref), 4),
            })

        # Aggregate fragmentation test across m_obs >= 2
        tot_all_min = sum(v[0] for v in frag_by_m.values())
        tot_mixed = sum(v[1] for v in frag_by_m.values())
        tot_all_maj = sum(v[2] for v in frag_by_m.values())
        tot_pairs = sum(v[3] for v in frag_by_m.values())
        tot_any_min = tot_all_min + tot_mixed
        # Expected mixed count among children with >=1 minor read under 100% unbroken transmission of a single copy!
        exp_mixed_unbroken = sum(
            (v[0] + v[1]) * analytical_mixed_given_any_minor(mo) for mo, v in frag_by_m.items()
        )
        obs_mixed_frac = (tot_mixed / tot_any_min) if tot_any_min > 0 else 0.0
        exp_mixed_frac = (exp_mixed_unbroken / tot_any_min) if tot_any_min > 0 else 0.0
        # Exact binomial p-value for excess mixed above unbroken expectation
        p_excess_frag = float(stats.binomtest(tot_mixed, tot_any_min, min(0.999999, exp_mixed_frac), alternative="greater").pvalue) if tot_any_min > 0 else 1.0
        # One-sided 95% upper bound on excess mixed fraction above unbroken expectation
        if tot_any_min > 0:
            ci_hi = float(stats.binomtest(tot_mixed, tot_any_min).proportion_ci(confidence_level=0.90, method="exact").high)
            excess_ub95 = max(0.0, ci_hi - exp_mixed_frac)
        else:
            excess_ub95 = 1.0

        frag_info = {
            "set_label": label,
            "n_exact_parent_pc_pairs": tot_pairs,
            "child_all_minor": tot_all_min,
            "child_mixed_minor_major": tot_mixed,
            "child_all_major": tot_all_maj,
            "obs_mixed_given_any_minor": round(obs_mixed_frac, 4),
            "exp_unbroken_mixed_given_any_minor": round(exp_mixed_frac, 4),
            "p_excess_fragmentation": round(p_excess_frag, 5),
            "upper_bound_95_excess_frag": round(excess_ub95, 4),
        }
        return summary_row, curve_rows, frag_info

    deep43_ids = [it["id"] for it in items if it["group"] == "deep43"]
    deep_indep_ids = [it["id"] for it in deep_reps]
    reg58_ids = [it["id"] for it in items if it["group"] == "reg58"]
    reg_indep_ids = [it["id"] for it in reg_reps]
    s73_t1_ids = [it["id"] for it in items if it["group"] == "s73_tier1"]

    mend_rows = []
    curve_all = []
    frag_all = []
    for lbl, idl in (
        ("deep43_all", deep43_ids),
        ("deep43_independent_loci", deep_indep_ids),
        ("reg58_all", reg58_ids),
        ("s73_tier1_123", s73_t1_ids),
    ):
        sr, cr, fi = _eval_mendelian(idl, lbl)
        mend_rows.append(sr)
        curve_all.extend(cr)
        frag_all.append(fi)

    # Probe 2b: Head-to-head Parent-of-Origin labeling + synthetic base-call error stress test on 140 M+F trios
    mf_f_idx = np.array([pid_to_all[f] for f, m, c in mf_trios], dtype=np.int64)
    mf_m_idx = np.array([pid_to_all[m] for f, m, c in mf_trios], dtype=np.int64)
    mf_c_idx = np.array([pid_to_all[c] for f, m, c in mf_trios], dtype=np.int64)
    n_mf = len(mf_trios)

    def _eval_poo_multimarker(id_list: list[str], label: str, err_rate: float = 0.0, n_seeds: int = 1) -> dict[str, Any]:
        """Parent-of-origin labeling benchmark (with optional symmetric base-call flip error)."""
        from pattern_atlas.models.recognition import fit_rare_cluster, two_copy_carrier_posterior

        # Precompute polarized draws and fitted models if err_rate > 0
        if err_rate == 0.0:
            n_seeds = 1
        seed_metrics = []
        for s_i in range(n_seeds):
            rng = np.random.default_rng(74000 + s_i)
            tot_child_carry = 0
            tot_pat = tot_mat = tot_both = tot_ambig = tot_drop = 0
            tot_t0_num = tot_t0_den = 0
            child_labeled_chroms: list[set[int]] = [set() for _ in range(n_mf)]
            clean_origin: dict[tuple[int, str], str] = {}

            for cid in id_list:
                it = item_by_id[cid]
                m_len = it["n_markers"]
                ch = it["chrom"]
                if err_rate == 0.0:
                    pk = pk_by_id[cid]
                    nmin = nmin_by_id[cid]
                    nmaj = nmaj_by_id[cid]
                    c_p, f_p, m_p = pk[mf_c_idx], pk[mf_f_idx], pk[mf_m_idx]
                    c_nm, f_nm, m_nm = nmin[mf_c_idx], nmin[mf_f_idx], nmin[mf_m_idx]
                    c_ob = (nmin + nmaj)[mf_c_idx]
                    f_ob = (nmin + nmaj)[mf_f_idx]
                    m_ob = (nmin + nmaj)[mf_m_idx]
                else:
                    # Flip observed calls in the 140 trios at err_rate and re-evaluate posterior with frozen catalog model!
                    u_idx = np.array([col_to_u[c] for c in it["cols"]], dtype=np.int64)
                    minor = np.array(it["minor"], dtype=np.int8)
                    d_all = polarize_minor_draws(raw_all[:, u_idx], minor)
                    ref_d = d_all[ref_idx]
                    r_obs = (ref_d >= 0).sum(axis=0)
                    r_min = (ref_d == 1).sum(axis=0)
                    p_ref = np.where(r_obs > 0, (r_min + 0.5) / (r_obs + 1.0), 0.01)
                    mod = fit_rare_cluster(d_all[cat_idx], p_ref, max_k=1)

                    trio_u = np.unique(np.r_[mf_c_idx, mf_f_idx, mf_m_idx])
                    d_sub = d_all[trio_u].copy()
                    valid = d_sub >= 0
                    flips = valid & (rng.random(d_sub.shape) < err_rate)
                    d_sub[flips] = 1 - d_sub[flips]
                    pk_sub = np.nan_to_num(two_copy_carrier_posterior(d_sub, mod)[:, 0], nan=0.0)
                    nmin_sub = (d_sub == 1).sum(axis=1)
                    nobs_sub = (d_sub >= 0).sum(axis=1)
                    pos_map = {int(u): j for j, u in enumerate(trio_u.tolist())}
                    ci = [pos_map[int(x)] for x in mf_c_idx.tolist()]
                    fi = [pos_map[int(x)] for x in mf_f_idx.tolist()]
                    mi = [pos_map[int(x)] for x in mf_m_idx.tolist()]
                    c_p, f_p, m_p = pk_sub[ci], pk_sub[fi], pk_sub[mi]
                    c_nm, f_nm, m_nm = nmin_sub[ci], nmin_sub[fi], nmin_sub[mi]
                    c_ob, f_ob, m_ob = nobs_sub[ci], nobs_sub[fi], nobs_sub[mi]

                for k in range(n_mf):
                    if c_ob[k] / m_len < 0.50 or f_ob[k] / m_len < 0.50 or m_ob[k] / m_len < 0.50:
                        continue
                    cc = bool(c_p[k] >= 0.80 and c_nm[k] >= 2)
                    fc = bool(f_p[k] >= 0.80 and f_nm[k] >= 2)
                    mc = bool(m_p[k] >= 0.80 and m_nm[k] >= 2)
                    fnc = bool(f_p[k] <= 0.05 and f_nm[k] == 0)
                    mnc = bool(m_p[k] <= 0.05 and m_nm[k] == 0)
                    if fnc and mnc:
                        tot_t0_den += 1
                        if cc:
                            tot_t0_num += 1
                    cls = classify_trio_parent_of_origin(cc, fc, mc, int(f_nm[k]), int(m_nm[k]), fnc, mnc)
                    if cc:
                        tot_child_carry += 1
                        if cls == "paternal_only":
                            tot_pat += 1
                            child_labeled_chroms[k].add(ch)
                        elif cls == "maternal_only":
                            tot_mat += 1
                            child_labeled_chroms[k].add(ch)
                        elif cls == "both_parents":
                            tot_both += 1
                        elif cls == "parent_dropout":
                            tot_drop += 1
                        else:
                            tot_ambig += 1

            n_labeled = tot_pat + tot_mat
            seed_metrics.append({
                "child_carry": tot_child_carry,
                "labeled_total": n_labeled,
                "paternal": tot_pat,
                "maternal": tot_mat,
                "both_parents": tot_both,
                "ambiguous_parent": tot_ambig,
                "parent_dropout": tot_drop,
                "children_ge1_chrom": sum(len(s) >= 1 for s in child_labeled_chroms),
                "children_ge2_chrom": sum(len(s) >= 2 for s in child_labeled_chroms),
                "t0_num": tot_t0_num,
                "t0_den": tot_t0_den,
                "t0_rate": tot_t0_num / tot_t0_den if tot_t0_den > 0 else 0.0,
            })

        def _avg(key: str) -> float:
            return float(np.mean([m[key] for m in seed_metrics]))

        ch_c = _avg("child_carry")
        lab = _avg("labeled_total")
        return {
            "marker_set": label,
            "error_rate": err_rate,
            "n_loci": len(id_list),
            "n_trios": n_mf,
            "child_carried_loci": round(ch_c, 2),
            "labeled_total": round(lab, 2),
            "labeled_per_locus": round(lab / max(len(id_list), 1), 3),
            "labeled_share_of_carried": round(lab / ch_c, 4) if ch_c > 0 else 0.0,
            "both_parents_share": round(_avg("both_parents") / ch_c, 4) if ch_c > 0 else 0.0,
            "dropout_share": round(_avg("parent_dropout") / ch_c, 4) if ch_c > 0 else 0.0,
            "children_ge1_labeled": round(_avg("children_ge1_chrom"), 2),
            "pct_children_ge1": round(100.0 * _avg("children_ge1_chrom") / n_mf, 2),
            "children_ge2_labeled": round(_avg("children_ge2_chrom"), 2),
            "pct_children_ge2": round(100.0 * _avg("children_ge2_chrom") / n_mf, 2),
            "T0_false_child_rate": round(_avg("t0_rate"), 5),
            "T0_num_avg": round(_avg("t0_num"), 2),
            "T0_den_avg": round(_avg("t0_den"), 1),
        }

    def _eval_poo_single_snp(id_list: list[str], label: str, err_rate: float = 0.0, n_seeds: int = 1) -> dict[str, Any]:
        """Matched single-constituent-SNP baseline for parent-of-origin labeling & error resistance."""
        if err_rate == 0.0:
            n_seeds = 1
        seed_metrics = []
        trio_u = np.unique(np.r_[mf_c_idx, mf_f_idx, mf_m_idx])
        pos_map = {int(u): j for j, u in enumerate(trio_u.tolist())}
        ci = [pos_map[int(x)] for x in mf_c_idx.tolist()]
        fi = [pos_map[int(x)] for x in mf_f_idx.tolist()]
        mi = [pos_map[int(x)] for x in mf_m_idx.tolist()]

        for s_i in range(n_seeds):
            rng = np.random.default_rng(75000 + s_i)
            tot_child_carry = tot_pat = tot_mat = tot_both = tot_drop = 0
            tot_t0_num = tot_t0_den = 0
            child_labeled_chroms: list[set[int]] = [set() for _ in range(n_mf)]
            for cid in id_list:
                it = item_by_id[cid]
                bj = best_j_by_id[cid]
                col = it["cols"][bj]
                minor_b = it["minor"][bj]
                ch = it["chrom"]
                raw_col = raw_all[trio_u, col_to_u[col]]
                obs = np.where(raw_col >= 0, (raw_col == minor_b).astype(np.int8), -1)
                if err_rate > 0.0:
                    valid = obs >= 0
                    flips = valid & (rng.random(obs.shape) < err_rate)
                    obs[flips] = 1 - obs[flips]
                for k in range(n_mf):
                    cv, fv, mv = int(obs[ci[k]]), int(obs[fi[k]]), int(obs[mi[k]])
                    if cv < 0 or fv < 0 or mv < 0:
                        continue
                    if fv == 0 and mv == 0:
                        tot_t0_den += 1
                        if cv == 1:
                            tot_t0_num += 1
                    if cv == 1:
                        tot_child_carry += 1
                        if fv == 1 and mv == 1:
                            tot_both += 1
                        elif fv == 1 and mv == 0:
                            tot_pat += 1
                            child_labeled_chroms[k].add(ch)
                        elif mv == 1 and fv == 0:
                            tot_mat += 1
                            child_labeled_chroms[k].add(ch)
                        else:
                            tot_drop += 1
            seed_metrics.append({
                "child_carry": tot_child_carry,
                "labeled_total": tot_pat + tot_mat,
                "both_parents": tot_both,
                "parent_dropout": tot_drop,
                "children_ge1_chrom": sum(len(s) >= 1 for s in child_labeled_chroms),
                "children_ge2_chrom": sum(len(s) >= 2 for s in child_labeled_chroms),
                "t0_num": tot_t0_num,
                "t0_den": tot_t0_den,
                "t0_rate": tot_t0_num / tot_t0_den if tot_t0_den > 0 else 0.0,
            })

        def _avg(key: str) -> float:
            return float(np.mean([m[key] for m in seed_metrics]))

        ch_c = _avg("child_carry")
        lab = _avg("labeled_total")
        return {
            "marker_set": label,
            "error_rate": err_rate,
            "n_loci": len(id_list),
            "n_trios": n_mf,
            "child_carried_loci": round(ch_c, 2),
            "labeled_total": round(lab, 2),
            "labeled_per_locus": round(lab / max(len(id_list), 1), 3),
            "labeled_share_of_carried": round(lab / ch_c, 4) if ch_c > 0 else 0.0,
            "both_parents_share": round(_avg("both_parents") / ch_c, 4) if ch_c > 0 else 0.0,
            "dropout_share": round(_avg("parent_dropout") / ch_c, 4) if ch_c > 0 else 0.0,
            "children_ge1_labeled": round(_avg("children_ge1_chrom"), 2),
            "pct_children_ge1": round(100.0 * _avg("children_ge1_chrom") / n_mf, 2),
            "children_ge2_labeled": round(_avg("children_ge2_chrom"), 2),
            "pct_children_ge2": round(100.0 * _avg("children_ge2_chrom") / n_mf, 2),
            "T0_false_child_rate": round(_avg("t0_rate"), 5),
            "T0_num_avg": round(_avg("t0_num"), 2),
            "T0_den_avg": round(_avg("t0_den"), 1),
        }

    poo_rows = [
        _eval_poo_multimarker(deep43_ids, "deep43_all", 0.0, 1),
        _eval_poo_multimarker(deep_indep_ids, "deep43_independent_loci", 0.0, 1),
        _eval_poo_multimarker(reg58_ids, "reg58_all", 0.0, 1),
        _eval_poo_multimarker(reg_indep_ids, "reg58_independent_loci", 0.0, 1),
        _eval_poo_multimarker(s73_t1_ids, "s73_tier1_123", 0.0, 1),
        _eval_poo_single_snp(deep_indep_ids, "best_single_snp_indep", 0.0, 1),
        _eval_poo_multimarker(deep_indep_ids, "deep43_independent_loci", 0.01, 20),
        _eval_poo_single_snp(deep_indep_ids, "best_single_snp_indep", 0.01, 20),
        _eval_poo_multimarker(deep_indep_ids, "deep43_independent_loci", 0.02, 20),
        _eval_poo_single_snp(deep_indep_ids, "best_single_snp_indep", 0.02, 20),
    ]

    # 8. PROBE 3: Six-Rule Calibration Cascade (FPR on deep43 vs TPR on reg58 & s73_tier1_123) + GLIMPSE2 bias
    print(f"[{time.time()-t0:.1f}s] Probe 3: Running six-rule calibration cascade and GLIMPSE2/phase bias audit...", flush=True)
    we_regions = {"Europe_and_PonticSteppe", "Anatolia_Aegean", "South_Caucasus", "Levant_NearEast_Iran"}
    is_we_all = np.array([r in we_regions for r in reg12_names], dtype=bool)
    is_eur_all = (reg12_arr == "Europe_and_PonticSteppe")
    is_early_3k = (mean_ce <= -3000.0)
    is_late_1ce = (mean_ce >= 1.0)

    def _rule_flags(it: dict[str, Any]) -> dict[str, int]:
        cid = it["id"]
        pk = pk_by_id[cid]
        conf = pk >= 0.80
        conf_we = conf & is_we_all
        conf_eur = conf & is_eur_all
        we_dates = mean_ce[conf_we]
        r1 = int(
            len(we_dates) >= 2
            and float(we_dates.max() - we_dates.min()) >= 4000.0
            and bool((conf_we & is_early_3k).any())
            and bool((conf_we & is_late_1ce).any())
        )
        n_tot = int(conf.sum())
        eur_share = (int(conf_eur.sum()) / n_tot) if n_tot > 0 else 0.0
        r2a = int(n_tot >= 5 and eur_share >= 0.50)
        r2b = int(n_tot >= 5 and eur_share >= 0.70)
        r3 = int(
            int(conf_eur.sum()) >= 10
            and bool((conf_eur & is_early_3k).any())
            and bool((conf_eur & is_late_1ce).any())
        )
        # Step C regional EM check (from Study 91/73 tables directly so thresholds are exact!)
        if "s91_row" in it:
            rr = it["s91_row"]
            flag_ooa = int(rr["flag_ooa_shared"])
            flag_pre = int(rr["flag_pre_lgm_cat"])
            is_struct = int(rr["flag_pericentromeric"]) or int(rr["flag_known_inversion"]) or int(rr["flag_recomb_desert"])
            cat_exp = float(rr["cat_exp_chroms"])
            held_exp = float(rr["held_exp_chroms"])
            peak_r = rr["peak_region"]
            n_cat_p = int(rr["n_conf_cat_peak"])
            n_held_p = int(rr["n_conf_held_peak"])
            pi_c = float(rr["pi_em_cat_peak"])
            pi_h = float(rr["pi_em_held_peak"])
            en_c = float(rr["enrich_cat"])
            en_h = float(rr["enrich_held"])
            sh_c = float(rr["share_conf_cat_peak"])
            sh_h = float(rr["share_conf_held_peak"])
            min_c = 2 if peak_r == "North_Africa_Canaries" else 3
            min_h = 1 if peak_r == "North_Africa_Canaries" else 2
            step_c_cat = (
                cat_exp >= 10.0 and held_exp >= 5.0 and n_cat_p >= min_c and pi_c >= 0.01
                and (en_c >= 5.0 or (peak_r == "Europe_and_PonticSteppe" and sh_c >= 0.80 and en_c >= 3.0))
            )
            step_c_held = (
                step_c_cat and n_held_p >= min_h and pi_h >= 0.005
                and (en_h >= 2.5 or (peak_r == "Europe_and_PonticSteppe" and sh_h >= 0.65))
            )
            r4 = int((not is_struct) and step_c_held)
            r5 = int((not is_struct) and (not flag_pre) and step_c_held)
            r6 = int(rr["primary_class"] == "regional_lineage_marker")
        else:
            # s73_tier1_123: all 123 passed Step A+B+C by definition
            r4 = r5 = r6 = 1
        return {
            "R1_naive_we_persistence_4kyr": r1,
            "R2a_naive_europe_ge50pct": r2a,
            "R2b_naive_europe_ge70pct": r2b,
            "R3_naive_early_to_late_europe": r3,
            "R4_regional_em_no_ooa_no_prelgm": r4,
            "R5_regional_em_plus_prelgm_only": r5,
            "R6_full_calibrated_cascade": r6,
        }

    rules_order = (
        "R1_naive_we_persistence_4kyr",
        "R2a_naive_europe_ge50pct",
        "R2b_naive_europe_ge70pct",
        "R3_naive_early_to_late_europe",
        "R4_regional_em_no_ooa_no_prelgm",
        "R5_regional_em_plus_prelgm_only",
        "R6_full_calibrated_cascade",
    )
    flags_by_group: dict[str, list[dict[str, int]]] = {
        "deep43_all": [_rule_flags(it) for it in items if it["group"] == "deep43"],
        "deep43_indep": [_rule_flags(it) for it in deep_reps],
        "reg58_all": [_rule_flags(it) for it in items if it["group"] == "reg58"],
        "reg58_indep": [_rule_flags(it) for it in reg_reps],
        "s73_tier1_123": [_rule_flags(it) for it in items if it["group"] == "s73_tier1"],
    }

    cascade_rows = []
    for rk in rules_order:
        row_c: dict[str, Any] = {"rule": rk}
        for gk, flist in flags_by_group.items():
            k = sum(f[rk] for f in flist)
            n = len(flist)
            row_c[f"{gk}_kn"] = f"{k}/{n}"
            row_c[f"{gk}_pct"] = round(100.0 * k / n, 2) if n > 0 else 0.0
        cascade_rows.append(row_c)

    # Probe 3b: GLIMPSE2 (33 Study 83 imputed genomes) & modern-phase recovery comparison (deep43 vs reg58)
    d_imp = [int(it["s91_row"]["diploid_inferred_matches"]) for it in deep_reps]
    r_imp = [int(it["s91_row"]["diploid_inferred_matches"]) for it in reg_reps]
    d_ph = [int(it["s91_row"]["modern_phased"]) for it in deep_reps]
    r_ph = [int(it["s91_row"]["modern_phased"]) for it in reg_reps]
    d_all_imp = [int(it["s91_row"]["diploid_inferred_matches"]) for it in items if it["group"] == "deep43"]
    r_all_imp = [int(it["s91_row"]["diploid_inferred_matches"]) for it in items if it["group"] == "reg58"]
    d_all_ph = [int(it["s91_row"]["modern_phased"]) for it in items if it["group"] == "deep43"]
    r_all_ph = [int(it["s91_row"]["modern_phased"]) for it in items if it["group"] == "reg58"]

    p_imp_indep = float(stats.fisher_exact([
        [sum(x > 0 for x in d_imp), sum(x == 0 for x in d_imp)],
        [sum(x > 0 for x in r_imp), sum(x == 0 for x in r_imp)],
    ]).pvalue)
    p_ph_indep = float(stats.fisher_exact([
        [sum(d_ph), len(d_ph) - sum(d_ph)],
        [sum(r_ph), len(r_ph) - sum(r_ph)],
    ]).pvalue)
    p_imp_mw = float(stats.mannwhitneyu(d_imp, r_imp, alternative="two-sided").pvalue)

    imputation_bias = {
        "deep43_indep_glimpse2_ge1": f"{sum(x > 0 for x in d_imp)}/{len(d_imp)}",
        "deep43_indep_glimpse2_pct": round(100.0 * sum(x > 0 for x in d_imp) / len(d_imp), 2),
        "deep43_indep_glimpse2_mean": round(float(np.mean(d_imp)), 3),
        "reg58_indep_glimpse2_ge1": f"{sum(x > 0 for x in r_imp)}/{len(r_imp)}",
        "reg58_indep_glimpse2_pct": round(100.0 * sum(x > 0 for x in r_imp) / len(r_imp), 2),
        "reg58_indep_glimpse2_mean": round(float(np.mean(r_imp)), 3),
        "fisher_p_glimpse2_indep": round(p_imp_indep, 6),
        "mw_p_glimpse2_indep": round(p_imp_mw, 6),
        "deep43_indep_modern_phased": f"{sum(d_ph)}/{len(d_ph)}",
        "reg58_indep_modern_phased": f"{sum(r_ph)}/{len(r_ph)}",
        "fisher_p_modern_phased_indep": round(p_ph_indep, 6),
        "deep43_all_glimpse2_ge1": f"{sum(x > 0 for x in d_all_imp)}/{len(d_all_imp)}",
        "reg58_all_glimpse2_ge1": f"{sum(x > 0 for x in r_all_imp)}/{len(r_all_imp)}",
        "deep43_all_modern_phased": f"{sum(d_all_ph)}/{len(d_all_ph)}",
        "reg58_all_modern_phased": f"{sum(r_all_ph)}/{len(r_all_ph)}",
    }

    # 9. Verify all pre-registered controls
    m_deep = mend_rows[0]
    m_deep_indep = mend_rows[1]
    r6_row = [r for r in cascade_rows if r["rule"] == "R6_full_calibrated_cascade"][0]
    controls = {
        "ctrl_pedigree_zero_leakage": ctrl_pedigree,
        "ctrl_mendelian_order_deep43": bool(
            m_deep["T0_rate"] < m_deep["UNREL_cond_rate"] < m_deep["T1_rate"] < m_deep["T2_rate"]
        ),
        "ctrl_mendelian_sex_symmetry_diff10": bool(abs(m_deep["T1_pat_rate"] - m_deep["T1_mat_rate"]) <= 0.10),
        "ctrl_mendelian_sex_symmetry_fisher_all": bool(m_deep["T1_sex_fisher_p"] >= 0.05),
        "ctrl_mendelian_sex_symmetry_fisher_indep": bool(m_deep_indep["T1_sex_fisher_p"] >= 0.05),
        "ctrl_udg_minus_no_inflation": bool(m_deep["T0_udg_minus"] <= m_deep["T0_udg_repaired"] + 0.01),
        "ctrl_coldspot_self_null": bool(0.05 <= cold_deep["self_null_p"] <= 0.95),
        "ctrl_cascade_r6_anchor": bool(
            r6_row["deep43_all_kn"] == "0/43"
            and r6_row["reg58_all_kn"] == "58/58"
            and r6_row["s73_tier1_123_kn"] == "123/123"
        ),
    }
    print(f"[{time.time()-t0:.1f}s] Controls: {controls}", flush=True)
    hard_controls = ("ctrl_pedigree_zero_leakage", "ctrl_mendelian_order_deep43", "ctrl_udg_minus_no_inflation", "ctrl_coldspot_self_null", "ctrl_cascade_r6_anchor")
    if not all(controls[k] for k in hard_controls):
        raise RuntimeError(f"Hard control failure: {controls}")

    # 10. Write all outputs
    args.out_dir.mkdir(parents=True, exist_ok=True)

    def write_tsv(name: str, rows_list: list[dict[str, Any]]) -> str:
        path = args.out_dir / name
        cols = list(rows_list[0].keys()) if rows_list else []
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
        "locus_inventory.tsv": write_tsv("locus_inventory.tsv", inv_rows),
        "probe1_branch_profiles.tsv": write_tsv("probe1_branch_profiles.tsv", branch_profile_rows),
        "probe1_coldspot_and_sweeps.tsv": write_tsv("probe1_coldspot_and_sweeps.tsv", cold_sweep_rows),
        "probe1_flanking_decay.tsv": write_tsv("probe1_flanking_decay.tsv", flank_rows),
        "probe2_mendelian_summary.tsv": write_tsv("probe2_mendelian_summary.tsv", mend_rows),
        "probe2_pseudohaploid_curve.tsv": write_tsv("probe2_pseudohaploid_curve.tsv", curve_all),
        "probe2_fragmentation_bounds.tsv": write_tsv("probe2_fragmentation_bounds.tsv", frag_all),
        "probe2_parent_of_origin_benchmark.tsv": write_tsv("probe2_parent_of_origin_benchmark.tsv", poo_rows),
        "probe3_calibration_cascade.tsv": write_tsv("probe3_calibration_cascade.tsv", cascade_rows),
    }

    summary = {
        "versions": versions,
        "controls": controls,
        "counts": {
            "deep43_cores": len(deep43_raw),
            "deep43_independent_loci": len(deep_reps),
            "other_admitted_cores": len(other4_raw),
            "reg58_extensions": len(reg58_raw),
            "reg58_independent_loci": len(reg_reps),
            "s73_tier1": len(s73_t1_rows),
            "branch_sample_counts": branch_counts_ledger,
            "hg_subbranch_counts": {k: int(len(v)) for k, v in hg_sub_subs.items()},
        },
        "probe1": {
            "indep_loci_spearman_median_rho": round(float(np.median(rhos)), 4),
            "indep_loci_spearman_mean_rho": round(float(np.mean(rhos)), 4),
            "indep_loci_positive_rho": f"{pos_rho}/{len(rhos)}",
            "indep_loci_wilcoxon_p_greater": round(w_rho_p, 6),
            "peak_early_branch_catalog": dict(Counter(r["cat_peak_early_eurasian"] for r in indep_deep_br)),
            "peak_early_branch_heldout": dict(Counter(r["held_peak_early_eurasian"] for r in indep_deep_br)),
            "anatolia_minus_hg_median_cat": round(float(np.median(cat_anat_hg)), 5),
            "anatolia_minus_hg_p_cat": round(p_anat_hg_cat, 5),
            "anatolia_minus_hg_median_held": round(float(np.median(held_anat_hg)), 5),
            "anatolia_minus_hg_p_held": round(p_anat_hg_held, 5),
            "hg_minus_steppe_median_cat": round(float(np.median(cat_hg_st)), 5),
            "hg_minus_steppe_p_cat": round(p_hg_st_cat, 5),
            "hg_minus_steppe_median_held": round(float(np.median(held_hg_st)), 5),
            "hg_minus_steppe_p_held": round(p_hg_st_held, 5),
            "coldspot_deep": cold_deep,
            "coldspot_reg": cold_reg,
            "sweeps_deep_100kb": {k: v for k, v in sw_deep_100.items() if k != "matched_loci"},
            "sweeps_deep_250kb": {k: v for k, v in sw_deep_250.items() if k != "matched_loci"},
            "sweeps_deep_250kb_hits": sw_deep_250["matched_loci"],
            "sweeps_reg_100kb": {k: v for k, v in sw_reg_100.items() if k != "matched_loci"},
            "flanking_decay": flank_rows,
        },
        "probe2": {
            "mendelian_summary": mend_rows,
            "fragmentation_bounds": frag_all,
            "parent_of_origin_benchmark": poo_rows,
        },
        "probe3": {
            "calibration_cascade": cascade_rows,
            "imputation_and_phase_bias": imputation_bias,
        },
        "output_hashes": out_hashes,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    (args.out_dir / "probe_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"[{time.time()-t0:.1f}s] Study 92 complete.", flush=True)


if __name__ == "__main__":
    main()
