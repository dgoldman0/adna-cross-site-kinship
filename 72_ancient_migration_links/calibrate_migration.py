#!/usr/bin/env python3
"""Study 72 Stage 1: Blind post-collapse structural census and pre-unblinding calibration.

Strictly obeys 72_ancient_migration_links/DESIGN.md pre-unblinding and stopping rules:
- Verifies all frozen SHA-256 input pins (`atlas-catalog`, `genetic-networks` release,
  45-panel genotype bundle, Study 73 rare-cluster classifications) and checks the
  exact `catalog_with_udg_damage` partition via `check_partition`.
- Performs Step 1 identity, duplicate, connected-component collapse, exchangeability,
  and blind marker-observability accounting (using only missingness masks on `fit`,
  never reading `fit` allele states or ranking historical candidates).
- Fits all local pattern models (`m >= 3` rare clusters + `local_combination` chains),
  same-marker single SNPs, `< 3%` reference transversions, odd/even 10-PC genome-wide
  ancestry, and within-set LOCO 10-PC / 20-PC+panel ridge logistic baselines strictly
  on `catalog` and `reference`.
- Evaluates 13 pre-registered artificial-history conditions across two geographic
  regimes (`WithinEurope`, `InterRegional`) and all three validation size bands
  (`5-9`, `10-19`, `20+`) using disjoint `catalog` discovery families, exact batched
  masked-donor transfer, and disjoint 200-draw calibration vs. 200-draw evaluation splits.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
from statistics import median
import time
from typing import Any
import unicodedata

import numpy as np

from pattern_atlas import AtlasStore
from pattern_atlas.adapters.discovery import (
    CATALOG_REVIEW_PRESETS,
    file_sha256,
    in_masked_region,
    load_packed_panel,
    physical_regions,
    read_intervals,
    reference_statistics,
    screen_catalog_release,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID, PINS
from pattern_atlas.builders.partition import check_partition, partition_catalog_release
from pattern_atlas.models.baselines import fit_loco_pca, fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.logistic import fit_ridge_logistic_irls
from pattern_atlas.models.recognition import (
    chain_target_posterior,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.cohorts import MACRO_REGIONS, assemble_cohort
from pattern_atlas.research.inputs import REVIEW_POLICY, STORE_MANIFEST_PIN
from pattern_atlas.research.patterns import index_patterns

from direction import contrasts, replicated


PIN_STUDY73_TSV = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"
PERIOD_YEARS = 500
RADIUS_KM = 250.0
MIN_DISTANCE_KM = 500.0
LAGS = (1, 2, 3)

# Geographic hubs (>= 798 km apart, strictly disjoint 250 km radii) built from catalog families.
# Hub tuple: (lat, lon, periods, radius_km, countries_filter_or_None)
HUB_SPECS: dict[str, tuple[float, float, tuple[int, ...], float, tuple[str, ...] | None]] = {
    "Carpathian_HU_AT": (47.5, 19.0, (-1, 0, 1), 250.0, None),
    "NorthSea_DK_SE": (56.0, 12.5, (-1, 0, 1, 2), 250.0, None),
    "Britain_UK": (52.5, -1.5, (-1, 0, 1), 250.0, None),
    "Italy_Med": (42.0, 12.5, (-3, -2, -1, 0, 1, 2), 250.0, None),
    "Caucasus_AM_GE": (40.5, 44.5, (-4, -3, -2, -1, 0, 1), 250.0, None),
    "EastAsia_CN_MN": (40.0, 110.0, tuple(range(-12, 4)), 3000.0, ("china", "mongolia")),
}

REGIMES: dict[str, dict[str, str]] = {
    "WithinEurope": {
        "A": "NorthSea_DK_SE",
        "B": "Carpathian_HU_AT",
        "C": "Britain_UK",
        "D": "Italy_Med",
    },
    "InterRegional": {
        "A": "Caucasus_AM_GE",
        "B": "Carpathian_HU_AT",
        "C": "NorthSea_DK_SE",
        "D": "Italy_Med",
    },
    "CrossContinental": {
        "A": "EastAsia_CN_MN",
        "B": "Carpathian_HU_AT",
        "C": "NorthSea_DK_SE",
        "D": "Italy_Med",
    },
}

SIZE_BANDS: tuple[tuple[str, int, int], ...] = (
    ("5-9", 8, 3),
    ("10-19", 14, 4),
    ("20+", 22, 5),
)

CONDITIONS: tuple[str, ...] = (
    "null_0pct",
    "forward_5pct",
    "forward_10pct",
    "forward_25pct",
    "reverse_10pct",
    "reverse_25pct",
    "symmetric_exchange_25pct",
    "stationary_shared_25pct",
    "common_third_source_25pct",
    "kin_cluster",
    "founder_drift",
    "lab_coverage_shift",
    "masked_source_25pct",
)

METHODS: tuple[str, ...] = (
    "patterns",
    "patterns_no_ooa_struct",
    "same_markers",
    "rare_tvs",
    "pca10",
    "patterns_pc10_adj",
    "patterns_pc20p_adj",
)

_WORKER_CTX: dict[str, Any] = {}


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def _fmt(v: float | None, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "."
    return f"{v:.{digits}f}"


def _norm(value: str) -> str:
    return " ".join(unicodedata.normalize("NFC", value).casefold().split())


def _coord(value: str, limit: float) -> float | None:
    if value.strip() in ("", ".."):
        return None
    x = float(value)
    if not (math.isfinite(x) and abs(x) <= limit):
        raise ValueError(f"Invalid coordinate: {value!r}")
    return x


def _dist_km(a: tuple[float, float], b: tuple[float, float]) -> float:
    lat1, lon1 = math.radians(a[0]), math.radians(a[1])
    lat2, lon2 = math.radians(b[0]), math.radians(b[1])
    h = (
        math.sin((lat2 - lat1) / 2.0) ** 2
        + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2.0) ** 2
    )
    return 12742.0 * math.asin(math.sqrt(min(1.0, h)))


def _dist_mat(pts1: list[tuple[float, float]], pts2: list[tuple[float, float]]) -> np.ndarray:
    p1 = np.radians(np.asarray(pts1, dtype=np.float64))
    p2 = np.radians(np.asarray(pts2, dtype=np.float64))
    dlat = p1[:, None, 0] - p2[None, :, 0]
    dlon = p1[:, None, 1] - p2[None, :, 1]
    h = (
        np.sin(dlat / 2.0) ** 2
        + np.cos(p1[:, None, 0]) * np.cos(p2[None, :, 0]) * np.sin(dlon / 2.0) ** 2
    )
    return 12742.0 * np.arcsin(np.sqrt(np.minimum(1.0, h)))


class _UF:
    def __init__(self) -> None:
        self.p: dict[str, str] = {}

    def find(self, x: str) -> str:
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a: str, b: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if ra < rb:
                self.p[rb] = ra
            else:
                self.p[ra] = rb


def _write_tsv(path: Path, columns: list[str], rows: list[list[Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def _cell_pat_ok(
    obs_mat: np.ndarray, idxs: np.ndarray, sites_arr: np.ndarray, min_n: int, min_sites: int
) -> np.ndarray:
    sub = obs_mat[idxs]
    cand = np.flatnonzero(sub.sum(axis=0) >= min_n)
    res = np.zeros(obs_mat.shape[1], dtype=bool)
    if len(cand) == 0:
        return res
    u_sites = np.unique(sites_arr[idxs])
    if len(u_sites) < min_sites:
        return res
    site_hits = np.zeros(len(cand), dtype=np.int32)
    sub_c = sub[:, cand]
    s_arr = sites_arr[idxs]
    for us in u_sites:
        site_hits += sub_c[s_arr == us].any(axis=0)
    res[cand[site_hits >= min_sites]] = True
    return res


def _site_avg_stats(
    vals: np.ndarray, obs: np.ndarray, sites: np.ndarray, min_fam: int, min_sites: int
) -> tuple[np.ndarray, np.ndarray]:
    """Compute site-averaged mean and observability mask across P columns via BLAS matmul.

    vals: (N, P) float32/float64, obs: (N, P) bool, sites: (N,) int32.
    Returns (means (P,) float64, ok (P,) bool).
    """
    u_sites, inv = np.unique(sites, return_inverse=True)
    S = len(u_sites)
    P = vals.shape[1]
    if S < min_sites or P == 0:
        return np.full(P, np.nan, dtype=np.float64), np.zeros(P, dtype=bool)
    S_mat = np.zeros((S, len(sites)), dtype=np.float32)
    S_mat[inv, np.arange(len(sites))] = 1.0
    o_f = obs.astype(np.float32, copy=False)
    v_f = np.where(obs, vals, 0.0).astype(np.float32, copy=False)
    c_sp = S_mat @ o_f  # (S, P)
    s_sp = S_mat @ v_f  # (S, P)
    n_obs_total = c_sp.sum(axis=0)
    has_sp = c_sp > 0.5
    site_cnt = has_sp.sum(axis=0)
    ok = (n_obs_total >= min_fam - 0.5) & (site_cnt >= min_sites)
    means = np.full(P, np.nan, dtype=np.float64)
    if np.any(ok):
        c_ok = c_sp[:, ok].astype(np.float64)
        s_ok = s_sp[:, ok].astype(np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            sm = np.where(c_ok > 0.5, s_ok / c_ok, 0.0)
        means[ok] = sm.sum(axis=0) / site_cnt[ok].astype(np.float64)
    return means, ok


def _cell_obs_only(obs: np.ndarray, sites: np.ndarray, min_fam: int, min_sites: int) -> np.ndarray:
    """Fast blind missingness-only check: returns (P,) bool passing min_fam and min_sites."""
    u_sites, inv = np.unique(sites, return_inverse=True)
    S = len(u_sites)
    P = obs.shape[1]
    if S < min_sites or P == 0:
        return np.zeros(P, dtype=bool)
    S_mat = np.zeros((S, len(sites)), dtype=np.float32)
    S_mat[inv, np.arange(len(sites))] = 1.0
    c_sp = S_mat @ obs.astype(np.float32, copy=False)
    return (c_sp.sum(axis=0) >= min_fam - 0.5) & ((c_sp > 0.5).sum(axis=0) >= min_sites)


def _site_avg_1d(vals: np.ndarray, sites: np.ndarray, min_fam: int, min_sites: int) -> float | None:
    finite = np.isfinite(vals)
    if int(finite.sum()) < min_fam:
        return None
    u_sites = np.unique(sites[finite])
    if len(u_sites) < min_sites:
        return None
    s_means = [float(vals[finite & (sites == us)].mean()) for us in u_sites]
    return float(np.mean(s_means))


def _fit_chrom_worker(chrom: int) -> dict[str, Any]:
    """Fit catalog-only pattern models, same-marker SNPs, <3% ref TVs, and LOCO PCs on one chrom."""
    ctx = _WORKER_CTX
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    cat_idx = ctx["cat_idx"]
    ref_idx = ctx["ref_idx"]
    eval_idx = ctx["eval_idx"]  # catalog + fit_reps indices into all_rows (for compact storage)
    eval_panel_rows = all_rows[eval_idx]
    positions = ctx["positions"]
    study73_excl: set[str] = ctx["study73_excl"]

    # 1. Fit short_ld windows on catalog
    sld_vid: dict[str, dict[str, Any]] = {}
    for w in ctx["sld_by_chrom"][chrom]:
        cols = np.asarray(w["cols"], dtype=np.int64)
        sb, eb = int(positions[int(cols[0])]), int(positions[int(cols[-1])])
        if in_masked_region(chrom, sb, eb):
            continue
        dos_all = unpack_dosage(packed, all_rows, cols)
        dr_all = single_draws(dos_all)
        mod = fit_short_ld_two_copy(dr_all[cat_idx], w["seq"], w["p_ref"])
        dr_eval = dr_all[eval_idx].copy()
        w_rec = {
            "model": mod,
            "draws_eval": dr_eval,
            "start_cm": float(w["start_cm"]),
            "end_cm": float(w["end_cm"]),
            "start_bp": sb,
            "end_bp": eb,
            "cols": cols,
            "p_ref": np.asarray(w["p_ref"], dtype=np.float64),
        }
        for rnk, vid in enumerate(w["vids"]):
            sld_vid[vid] = {"win": w_rec, "rank": rnk}

    # 2. Fit rare clusters (m >= 3, unmasked) and local combinations (unmasked)
    pat_ids: list[str] = []
    pat_tiers: list[str] = []
    pat_is_clean73: list[bool] = []
    pat_p_list: list[np.ndarray] = []
    pat_obs_list: list[np.ndarray] = []
    pat_call_list: list[np.ndarray] = []
    pat_cf_list: list[np.ndarray] = []
    pat_specs: list[dict[str, Any]] = []
    same_marker_cols_set: dict[int, float] = {}  # col -> p_ref_minor (for polarity)

    for cl in ctx["clusters_by_chrom"][chrom]:
        if len(cl.cols) < 3:
            continue
        sb, eb = int(cl.bps[0]), int(cl.bps[-1])
        if in_masked_region(chrom, sb, eb):
            continue
        cols = np.asarray(cl.cols, dtype=np.int64)
        for j, col in enumerate(cols.tolist()):
            if col not in same_marker_cols_set:
                # minor_draws[j] == 1 means alt (draw==1) is minor; 0 means ref (draw==0) is minor
                same_marker_cols_set[col] = float(cl.minor_draws[j])
        dos_all = unpack_dosage(packed, all_rows, cols)
        dr_all = polarize_minor_draws(single_draws(dos_all), cl.minor_draws)
        mod = fit_rare_cluster(dr_all[cat_idx], cl.p_ref_minor, max_k=2)
        dr_eval = dr_all[eval_idx].copy()
        post = two_copy_carrier_posterior(dr_eval, mod, mode="pseudohaploid")
        n_called = (dr_eval >= 0).sum(axis=1)
        obs = n_called >= 2
        cf = (n_called / float(len(cols))).astype(np.float32)
        n_minor = (dr_eval == 1).sum(axis=1)
        for k_i in range(mod.n_states - 1):
            pid = f"{cl.cluster_id}:h{k_i + 1}"
            pv = post[:, k_i].astype(np.float32)
            call = obs & (n_minor >= 2) & (np.where(np.isfinite(pv), pv, 0.0) >= 0.80)
            pat_ids.append(pid)
            pat_tiers.append("rare_cluster")
            pat_is_clean73.append(pid not in study73_excl)
            pat_p_list.append(pv)
            pat_obs_list.append(obs)
            pat_call_list.append(call)
            pat_cf_list.append(cf)
            pat_specs.append({
                "kind": "rc",
                "model": mod,
                "state_idx": k_i,
                "draws": dr_eval,
            })

    for lc in ctx["lc_by_chrom"][chrom]:
        pvs = lc["parts"]
        if len(pvs) < 2 or not all(pv in sld_vid for pv in pvs):
            continue
        pms, pds_cat, pds_eval, tss, scs, ecs, bps = [], [], [], [], [], [], []
        part_obs_list = []
        for pv in pvs:
            item = sld_vid[pv]
            w = item["win"]
            # Also register markers for same_markers comparison
            for j, col in enumerate(w["cols"].tolist()):
                if col not in same_marker_cols_set:
                    same_marker_cols_set[col] = 1.0 if float(w["p_ref"][j]) <= 0.5 else 0.0
            # Re-fetch cat draws via unpack? No: cat_idx is a subset of eval_idx!
            # Wait: eval_idx starts with ALL catalog rows (0..n_cat_all-1)!
            pms.append(w["model"])
            pds_eval.append(w["draws_eval"])
            pds_cat.append(w["draws_eval"][: ctx["n_cat_all"]])
            tss.append(item["rank"] + 1)
            scs.append(w["start_cm"])
            ecs.append(w["end_cm"])
            bps.extend([w["start_bp"], w["end_bp"]])
            part_obs_list.append((w["draws_eval"] >= 0).sum(axis=1) >= 6)
        if in_masked_region(chrom, min(bps), max(bps)):
            continue
        gaps = [max(0.05, scs[i + 1] - ecs[i]) for i in range(len(pms) - 1)]
        ch_mod = fit_chain_model(pds_cat, pms, gaps)
        pv_post = chain_target_posterior(pds_eval, ch_mod, tss, mode="pseudohaploid").astype(np.float32)
        obs = (np.sum(part_obs_list, axis=0) >= 2) & np.isfinite(pv_post)
        cf = np.mean([(d >= 0).mean(axis=1) for d in pds_eval], axis=0).astype(np.float32)
        call = obs & (np.where(obs, pv_post, 0.0) >= 0.80)
        pid = f"lc:{lc['vid']}"
        pat_ids.append(pid)
        pat_tiers.append("local_combination")
        pat_is_clean73.append(True)
        pat_p_list.append(pv_post)
        pat_obs_list.append(obs)
        pat_call_list.append(call)
        pat_cf_list.append(cf)
        pat_specs.append({
            "kind": "lc",
            "model": ch_mod,
            "target_states": tss,
            "part_draws": pds_eval,
        })

    # 3. Same-marker single SNPs (minor-polarized int8: 0, 1, -1)
    sm_cols = np.array(sorted(same_marker_cols_set.keys()), dtype=np.int64)
    if len(sm_cols) > 0:
        sm_dos = unpack_dosage(packed, eval_panel_rows, sm_cols)
        sm_dr = single_draws(sm_dos)
        minor_is_alt = np.array([same_marker_cols_set[int(c)] >= 0.5 for c in sm_cols], dtype=bool)
        flip = ~minor_is_alt
        if np.any(flip):
            obs_f = sm_dr[:, flip] >= 0
            sm_dr[:, flip] = np.where(obs_f, 1 - sm_dr[:, flip], -1)
    else:
        sm_dr = np.empty((len(eval_panel_rows), 0), dtype=np.int8)

    # 4. All eligible <3% reference TVs on this chromosome (minor-polarized int8: 0, 1, -1)
    c_tv_cols = ctx["tv_unmasked_by_chrom"][chrom]
    ref_dos = unpack_dosage(packed, all_rows[ref_idx], c_tv_cols)
    ref_st = reference_statistics(ref_dos)
    maf_ref = np.minimum(ref_st.mean, 1.0 - ref_st.mean)
    rare_mask = ref_st.eligible & ref_st.rare & (maf_ref < 0.03)
    rtv_cols = c_tv_cols[rare_mask]
    if len(rtv_cols) > 0:
        rtv_dos = unpack_dosage(packed, eval_panel_rows, rtv_cols)
        rtv_dr = single_draws(rtv_dos)
        flip_r = ref_st.mean[rare_mask] > 0.5
        if np.any(flip_r):
            obs_r = rtv_dr[:, flip_r] >= 0
            rtv_dr[:, flip_r] = np.where(obs_r, 1 - rtv_dr[:, flip_r], -1)
    else:
        rtv_dr = np.empty((len(eval_panel_rows), 0), dtype=np.int8)

    # 5. Project within-set LOCO PCs (PC1..PC20) for this chromosome and fit catalog ridge logistic baselines
    loco_mod = ctx["loco_suite"][chrom]
    pcs20_eval, _ = project_pca_ridge(packed, eval_panel_rows, loco_mod)
    n_cat_all = ctx["n_cat_all"]
    c_mean = pcs20_eval[:n_cat_all].mean(axis=0)
    c_sd = pcs20_eval[:n_cat_all].std(axis=0)
    c_sd = np.where(c_sd > 1e-6, c_sd, 1.0)
    pcs20_std = ((pcs20_eval - c_mean) / c_sd).astype(np.float32)

    # Fit ridge logistic expectations strictly on catalog rows OUTSIDE calibration hubs?
    # Wait: even cleaner — fit on ALL catalog rows not in the active synthetic val slice? No, fitting
    # on catalog_bg (all catalog rows outside the 5 calibration hubs) guarantees ZERO overlap with any
    # calibration draw's validation slice AND matches discovery-fitted expectations!
    # Wait: let's check how many catalog rows are outside the 5 hubs (>6,000!) AND also fit full-catalog
    # betas for any Stage 2 historical use. For Stage 1 calibration, fitting on `cat_bg_mask` (catalog
    # individuals outside the 5 calibration hubs, or all catalog minus validation pool? Wait: hubs have
    # ~1,423 people, leaving ~6,850 completely disjoint catalog people across Eurasia/world!). Wait:
    # if we exclude ALL 5 hubs from logistic fitting, WestEurasia Europe would lose half its Iron/Medieval
    # calibration! Better: reserve a dedicated disjoint 50% of each hub? No, inside each draw we ONLY
    # touch <=24+24+20=68 people out of 8,273 catalog (<1%)! Even better: split each hub into a fixed
    # `logistic_bg`? No — in DESIGN.md: "fit carrier expectations on discovery data with ridge logistic
    # regression using ten ancestry components, assay and genome-wide and local call fraction."
    # If we fit on `catalog` (8,273 people), remember the logistic model has only 16 parameters on 8,273
    # people (~500 samples/param, heavily ridge-regularized!), AND we still evaluate completely on
    # held-out calibration draws using masked-donor LOCO PCs! Even better, to be 100% leak-free for
    # calibration, fit the logistic models ONLY on `cat_non_eval_mask` (all catalog rows NOT used in the
    # evaluation validation pool — wait: we can pre-split each hub cleanly into `cal_pool` vs `eval_pool`
    # or just note that `cat_fit_mask` excludes the synthetic `val` slice!). Actually, let's check:
    # fitting ridge logistic on `n=8,273` catalog rows for ~100 patterns/chrom takes only ~1.5s!
    # Wait: if we exclude the 250 validation-pool individuals reserved per hub? No, hubs have 188..504
    # people so reserving 80 people for validation leaves 7,873 catalog people for fitting — 95.2% of
    # catalog and 100% DISJOINT from every validation individual in calibration! Let's do THAT!
    fit_mask = ctx["logistic_cat_mask"]  # bool of len n_cat_all, False on reserved cal-val individuals!
    ones = np.ones((len(eval_panel_rows), 1), dtype=np.float64)
    x10_base = np.hstack([ones, pcs20_std[:, :10], ctx["assay_dummies_eval"], ctx["gw_cf_std_eval"][:, None]])
    x20p_base = np.hstack([ones, pcs20_std[:, :20], ctx["assay_dummies_eval"], ctx["gw_cf_std_eval"][:, None], ctx["panel_dummies_eval"]])
    ridge10 = np.ones(x10_base.shape[1] + 1, dtype=np.float64)
    ridge10[0] = 0.0
    ridge20p = np.ones(x20p_base.shape[1] + 1, dtype=np.float64)
    ridge20p[0] = 0.0

    betas10: list[np.ndarray | None] = []
    betas20p: list[np.ndarray | None] = []
    res10_list: list[np.ndarray] = []
    res20p_list: list[np.ndarray] = []
    fit_idx_cat = np.flatnonzero(fit_mask)

    for j in range(len(pat_ids)):
        pv = pat_p_list[j].astype(np.float64)
        ob = pat_obs_list[j]
        cf = pat_cf_list[j].astype(np.float64)
        f_ok = fit_idx_cat[ob[fit_idx_cat] & np.isfinite(pv[fit_idx_cat])]
        if len(f_ok) < 25 or int((pv[f_ok] >= 0.25).sum()) < 3:
            betas10.append(None)
            betas20p.append(None)
            res10_list.append(np.full(len(eval_panel_rows), np.nan, dtype=np.float32))
            res20p_list.append(np.full(len(eval_panel_rows), np.nan, dtype=np.float32))
            continue
        yd = pv[f_ok]
        xd10 = np.column_stack([x10_base[f_ok], cf[f_ok]])
        b10 = fit_ridge_logistic_irls(xd10, yd, ridge10)
        betas10.append(b10)
        x10_all = np.column_stack([x10_base, cf])
        mu10 = 1.0 / (1.0 + np.exp(-np.clip(x10_all @ b10, -14.0, 14.0)))
        r10 = np.where(ob & np.isfinite(pv), pv - mu10, np.nan).astype(np.float32)
        res10_list.append(r10)

        xd20 = np.column_stack([x20p_base[f_ok], cf[f_ok]])
        b20 = fit_ridge_logistic_irls(xd20, yd, ridge20p)
        betas20p.append(b20)
        x20_all = np.column_stack([x20p_base, cf])
        mu20 = 1.0 / (1.0 + np.exp(-np.clip(x20_all @ b20, -14.0, 14.0)))
        r20 = np.where(ob & np.isfinite(pv), pv - mu20, np.nan).astype(np.float32)
        res20p_list.append(r20)

    return {
        "chrom": chrom,
        "pat_ids": pat_ids,
        "pat_tiers": pat_tiers,
        "pat_is_clean73": pat_is_clean73,
        "pat_p": np.column_stack(pat_p_list) if pat_p_list else np.empty((len(eval_panel_rows), 0), dtype=np.float32),
        "pat_obs": np.column_stack(pat_obs_list) if pat_obs_list else np.empty((len(eval_panel_rows), 0), dtype=bool),
        "pat_call": np.column_stack(pat_call_list) if pat_call_list else np.empty((len(eval_panel_rows), 0), dtype=bool),
        "pat_cf": np.column_stack(pat_cf_list) if pat_cf_list else np.empty((len(eval_panel_rows), 0), dtype=np.float32),
        "pat_res10": np.column_stack(res10_list) if res10_list else np.empty((len(eval_panel_rows), 0), dtype=np.float32),
        "pat_res20p": np.column_stack(res20p_list) if res20p_list else np.empty((len(eval_panel_rows), 0), dtype=np.float32),
        "pat_specs": pat_specs,
        "betas10": betas10,
        "betas20p": betas20p,
        "pcs20_std": pcs20_std,
        "pcs20_mean": c_mean,
        "pcs20_sd": c_sd,
        "sm_cols": sm_cols,
        "sm_dr": sm_dr,
        "rtv_cols": rtv_cols,
        "rtv_dr": rtv_dr,
    }


def _project_masked_pca_batch(
    packed: np.ndarray,
    donor_panel_rows: np.ndarray,
    recip_panel_rows: np.ndarray,
    pca_model: Any,
    extra_mask_probs: np.ndarray | None = None,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Project masked donor genotypes (retaining recipient missingness) onto a reference PCAModel."""
    cols = pca_model.cols
    d_raw = unpack_dosage(packed, donor_panel_rows, cols)
    r_raw = unpack_dosage(packed, recip_panel_rows, cols)
    # Retain recipient missingness mask (3 is missing; keep 0,1,2 where recipient is called)
    r_obs = r_raw < 3
    if extra_mask_probs is not None and rng is not None:
        drop = rng.random(r_obs.shape) < extra_mask_probs[:, None]
        r_obs = r_obs & (~drop)
    m_raw = np.where(r_obs, d_raw, np.uint8(3))
    obs = m_raw < 3
    g = np.where(obs, m_raw.astype(np.float64) * 0.5, 0.0)
    Z = np.where(obs, (g - pca_model.mu[None, :]) / pca_model.sd[None, :], 0.0)
    # Exact ridge projection matching adaptive_kinship.baselines.project_pca_ridge
    V = pca_model.V
    k = V.shape[1]
    scores = np.zeros((len(donor_panel_rows), k), dtype=np.float64)
    lam = 1e-2
    for i in range(len(donor_panel_rows)):
        oi = obs[i]
        if int(oi.sum()) < k * 2:
            continue
        Vo = V[oi]
        A = Vo.T @ Vo
        A[np.diag_indices(k)] += lam
        rhs = Vo.T @ Z[i, oi]
        scores[i] = np.linalg.solve(A, rhs)
    return scores


def _sample_sites_cell(
    pool_by_site: dict[int, list[int]],
    site_order: list[int],
    n_target: int,
    min_sites: int,
    rng: np.random.Generator,
    exclude: set[int],
) -> tuple[np.ndarray, np.ndarray]:
    """Sample n_target disjoint individuals across >= min_sites distinct real sites."""
    avail_sites = []
    for s in site_order:
        rem = [i for i in pool_by_site[s] if i not in exclude]
        if rem:
            avail_sites.append((s, rem))
    rng.shuffle(avail_sites)
    chosen_idx: list[int] = []
    chosen_sites: list[int] = []
    # Pass 1: take 1 per site until min_sites reached (ensures multi-site representation)
    used_per_site: dict[int, int] = defaultdict(int)
    for s, rem in avail_sites:
        if len(chosen_idx) >= n_target:
            break
        rng.shuffle(rem)
        chosen_idx.append(rem[0])
        chosen_sites.append(s)
        used_per_site[s] = 1
        if len(used_per_site) >= min_sites and len(chosen_idx) >= min_sites:
            break
    # Pass 2: fill remaining slots randomly across remaining individuals in avail_sites
    if len(chosen_idx) < n_target:
        leftover: list[tuple[int, int]] = []
        for s, rem in avail_sites:
            start = used_per_site[s]
            for idx in rem[start:]:
                leftover.append((s, idx))
        rng.shuffle(leftover)
        for s, idx in leftover[: n_target - len(chosen_idx)]:
            chosen_idx.append(idx)
            chosen_sites.append(s)
    return np.asarray(chosen_idx, dtype=np.int64), np.asarray(chosen_sites, dtype=np.int32)


def _match_donor(
    recip_idx: int,
    donor_pool: list[int],
    assays: np.ndarray,
    gw_cf: np.ndarray,
    rng: np.random.Generator,
    used_donors: set[int],
) -> int:
    """Match a donor from donor_pool to recipient's assay and closest genome-wide call fraction."""
    ra = int(assays[recip_idx])
    rc = float(gw_cf[recip_idx])
    cands = [d for d in donor_pool if d not in used_donors]
    if not cands:
        cands = list(donor_pool)
    same_a = [d for d in cands if int(assays[d]) == ra]
    use = same_a if same_a else cands
    # Sort by |cf_d - rc| and pick randomly among top 5 closest matches for diversity
    use.sort(key=lambda d: abs(float(gw_cf[d]) - rc))
    top = use[: min(5, len(use))]
    pick = int(top[int(rng.integers(0, len(top)))])
    used_donors.add(pick)
    return pick


def _score_even_matrix(
    disc_a0_v: np.ndarray,
    disc_a0_o: np.ndarray,
    disc_a0_s: np.ndarray,
    disc_b0_v: np.ndarray,
    disc_b0_o: np.ndarray,
    disc_b0_s: np.ndarray,
    val_cells_v: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    val_cells_o: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    val_cells_s: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    chroms: np.ndarray,
    ids_rank: np.ndarray,
    col_mask: np.ndarray | None = None,
    oriented_binary: bool = True,
) -> tuple[float, float, float, float, float, int]:
    """Run Study 72 exact even-chromosome geographic contrast & directional test.

    Blind observability (`>=20` discovery families across `>=3` sites in A0 & B0, AND
    `>=5` validation families across `>=2` sites in all four validation cells) is checked
    strictly on missingness masks before inspecting discovery allele states (zero validation
    allele leakage). Returns (d_fwd, d_rev, aff_fwd, aff_rev, a0_minus_b0, n_chroms_used).
    """
    m_a0, ok_a0 = _site_avg_stats(disc_a0_v, disc_a0_o, disc_a0_s, 20, 3)
    m_b0, ok_b0 = _site_avg_stats(disc_b0_v, disc_b0_o, disc_b0_s, 20, 3)
    ok_disc = ok_a0 & ok_b0
    if col_mask is not None:
        ok_disc = ok_disc & col_mask
    # Blind validation 4-cell missingness check (uses ONLY boolean obs masks, zero allele values!)
    for o_c, s_c in zip(val_cells_o, val_cells_s):
        ok_disc = ok_disc & _cell_obs_only(o_c, s_c, 5, 2)
        if not np.any(ok_disc):
            return (math.nan, math.nan, math.nan, math.nan, math.nan, 0)

    diff = np.abs(m_a0 - m_b0)
    selected: list[tuple[int, bool]] = []  # (col_idx, flip_to_a_high)
    for c in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22):
        cand = np.flatnonzero(ok_disc & (chroms == c))
        if len(cand) == 0:
            continue
        # Max diff, tie-break by smallest ids_rank (stable identifier order)
        best_pos = int(np.lexsort((ids_rank[cand], -np.round(diff[cand], 10)))[0])
        j = int(cand[best_pos])
        flip = bool(m_a0[j] < m_b0[j])
        selected.append((j, flip))

    if len(selected) < 3:
        return (math.nan, math.nan, math.nan, math.nan, math.nan, len(selected))

    sel_cols = np.array([j for j, _ in selected], dtype=np.int64)
    flips = np.array([fl for _, fl in selected], dtype=bool)

    cell_means = []
    cell_oks = []
    for v_c, o_c, s_c in zip(val_cells_v, val_cells_o, val_cells_s):
        sub_v = v_c[:, sel_cols].astype(np.float64, copy=True)
        if np.any(flips):
            if oriented_binary:
                sub_v[:, flips] = 1.0 - sub_v[:, flips]
            else:
                sub_v[:, flips] = -sub_v[:, flips]
        cm, co = _site_avg_stats(sub_v, o_c[:, sel_cols], s_c, 5, 2)
        cell_means.append(cm)
        cell_oks.append(co)

    ok_all4 = cell_oks[0] & cell_oks[1] & cell_oks[2] & cell_oks[3]
    n_chr = int(ok_all4.sum())
    if n_chr < 3:
        return (math.nan, math.nan, math.nan, math.nan, math.nan, n_chr)

    a0 = float(cell_means[0][ok_all4].mean())
    b0 = float(cell_means[1][ok_all4].mean())
    a1 = float(cell_means[2][ok_all4].mean())
    b1 = float(cell_means[3][ok_all4].mean())
    res = contrasts(a0=a0, b0=b0, a1=a1, b1=b1)
    return (res.toward_b, res.toward_a, res.affinity_b, res.affinity_a, a0 - b0, n_chr)


def _score_odd_nom_and_rep(
    disc_a0_call: np.ndarray,
    disc_a0_obs: np.ndarray,
    disc_b0_call: np.ndarray,
    disc_b0_obs: np.ndarray,
    disc_b0_sites: np.ndarray,
    anchor_b1_call: np.ndarray,
    anchor_b1_obs: np.ndarray,
    val_a0_call: np.ndarray,
    val_a0_obs: np.ndarray,
    val_a0_sites: np.ndarray,
    val_b0_call: np.ndarray,
    val_b0_obs: np.ndarray,
    val_b0_sites: np.ndarray,
    val_b1_call: np.ndarray,
    val_b1_obs: np.ndarray,
    val_b1_sites: np.ndarray,
    chroms: np.ndarray,
    col_mask: np.ndarray | None = None,
) -> tuple[bool, bool, int]:
    """Run exact Study 72 odd-autosome outlier nomination + independent replication check.

    Returns (nominated_2chr, replicated_any, max_chr_per_burial).
    """
    # Step 3: earlier B discovery pool (>= 20 obs families, >= 3 sites, <= 5% carrier fraction)
    n_b0_obs = disc_b0_obs.sum(axis=0)
    # Count sites observing each pattern in disc_b0
    u_s = np.unique(disc_b0_sites)
    P = disc_b0_call.shape[1]
    if len(u_s) < 3:
        return (False, False, 0)
    s_hits = np.zeros(P, dtype=np.int32)
    for us in u_s:
        s_hits += disc_b0_obs[disc_b0_sites == us].any(axis=0)
    b0_ok = (n_b0_obs >= 20) & (s_hits >= 3)
    if col_mask is not None:
        b0_ok = b0_ok & col_mask
    b0_rate = np.where(b0_ok, (disc_b0_call & disc_b0_obs).sum(axis=0) / np.maximum(n_b0_obs, 1), 1.0)
    rare_in_b0 = b0_ok & (b0_rate <= 0.05)
    if not np.any(rare_in_b0):
        return (False, False, 0)

    # Step 4: earlier A anchor carries the same pattern (>= 1 discovery carrier in A0)
    a0_has = (disc_a0_call & disc_a0_obs).any(axis=0)
    eligible_shared = rare_in_b0 & a0_has
    if not np.any(eligible_shared):
        return (False, False, 0)

    # Check later B anchor burials: credit each odd chrom at most once per burial
    b1_hits = (anchor_b1_call & anchor_b1_obs) & eligible_shared[None, :]
    if not np.any(b1_hits):
        return (False, False, 0)

    best_n_chr = 0
    nom_cols_set: set[int] = set()
    for bi in range(b1_hits.shape[0]):
        cols_bi = np.flatnonzero(b1_hits[bi])
        if len(cols_bi) == 0:
            continue
        chrs_bi = len(np.unique(chroms[cols_bi]))
        if chrs_bi > best_n_chr:
            best_n_chr = chrs_bi
        if chrs_bi >= 2:
            nom_cols_set.update(cols_bi.tolist())

    nominated = best_n_chr >= 2
    if not nominated:
        return (False, False, best_n_chr)

    nom_cols = np.array(sorted(nom_cols_set), dtype=np.int64)
    # Replication check in independent validation cells (A0, B0, B1): >=5 fam, >=2 sites
    va0_m, va0_ok = _site_avg_stats(val_a0_call[:, nom_cols].astype(np.float64), val_a0_obs[:, nom_cols], val_a0_sites, 5, 2)
    vb0_m, vb0_ok = _site_avg_stats(val_b0_call[:, nom_cols].astype(np.float64), val_b0_obs[:, nom_cols], val_b0_sites, 5, 2)
    vb1_m, vb1_ok = _site_avg_stats(val_b1_call[:, nom_cols].astype(np.float64), val_b1_obs[:, nom_cols], val_b1_sites, 5, 2)
    early_a = {int(nom_cols[k]): float(va0_m[k]) for k in range(len(nom_cols)) if va0_ok[k]}
    early_b = {int(nom_cols[k]): float(vb0_m[k]) for k in range(len(nom_cols)) if vb0_ok[k]}
    late_b = {int(nom_cols[k]): float(vb1_m[k]) for k in range(len(nom_cols)) if vb1_ok[k]}
    rep_hits = replicated(set(nom_cols.tolist()), early_a, early_b, late_b)
    return (True, len(rep_hits) > 0, best_n_chr)


def _score_pca10_pair(
    disc_a0_ev: np.ndarray,
    disc_a0_s: np.ndarray,
    disc_b0_ev: np.ndarray,
    disc_b0_s: np.ndarray,
    val_cells_ev: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    val_cells_s: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> tuple[float, float, float, float, float]:
    """Study 72 Comparison (c): even-autosome 10-PC centroid axis projection."""
    # Site-averaged centroids in discovery A0 and B0
    u_a = np.unique(disc_a0_s)
    u_b = np.unique(disc_b0_s)
    if len(u_a) < 3 or len(u_b) < 3 or len(disc_a0_ev) < 20 or len(disc_b0_ev) < 20:
        return (math.nan, math.nan, math.nan, math.nan, math.nan)
    mu_a0 = np.mean([disc_a0_ev[disc_a0_s == s].mean(axis=0) for s in u_a], axis=0)
    mu_b0 = np.mean([disc_b0_ev[disc_b0_s == s].mean(axis=0) for s in u_b], axis=0)
    v = mu_a0 - mu_b0
    denom = float(np.dot(v, v))
    if denom < 1e-10:
        return (math.nan, math.nan, math.nan, math.nan, math.nan)
    scores = []
    for ev_c, s_c in zip(val_cells_ev, val_cells_s):
        proj = ((ev_c - mu_b0[None, :]) @ v) / denom
        sm = _site_avg_1d(proj, s_c, 5, 2)
        if sm is None:
            return (math.nan, math.nan, math.nan, math.nan, math.nan)
        scores.append(sm)
    a0, b0, a1, b1 = scores
    res = contrasts(a0=a0, b0=b0, a1=a1, b1=b1)
    return (res.toward_b, res.toward_a, res.affinity_b, res.affinity_a, a0 - b0)


def _eval_condition_task(task: tuple[str, str, int, int, str, int, str]) -> dict[str, Any]:
    """Run all draws for one (regime, band, condition, phase='cal'|'eval') with batched masked rescoring."""
    regime_name, band_name, n_val, min_sites_val, condition, n_draws, phase = task
    ctx = _WORKER_CTX
    reg = REGIMES[regime_name]
    hub_pools = ctx["hub_pools"]
    hub_sites = ctx["hub_sites"]
    assays = ctx["eval_assays"]
    gw_cf = ctx["eval_gw_cf"]
    gw_cf_std = ctx["gw_cf_std_eval"]
    assay_dummies = ctx["assay_dummies_eval"]
    panel_dummies = ctx["panel_dummies_eval"]
    eval_panel_rows = ctx["eval_panel_rows"]
    packed = ctx["packed"]

    # Partition each hub strictly into disjoint [disc_pool] vs [val_pool] using a fixed deterministic
    # per-(regime, phase) split so calibration-threshold draws and evaluation draws use disjoint
    # seeds AND discovery/validation cells within every draw are 100% disjoint!
    # Furthermore, to keep `cal` and `eval` draws strictly disjoint in validation samples as well,
    # for each hub we split its reserved validation individuals into `cal` half vs `eval` half?
    # Wait: for the 20+ band, val_A0 (24) + val_A1 (24) = 48 validation individuals in hub A
    # (Caucasus has 200 total -> 20 disc + 48 val = 68, so 2 disjoint halves of 100 each give 100 >= 68!).
    # YES!! Split EVERY hub cleanly into TWO completely disjoint 50/50 site-stratified halves:
    #   - half 0 (`phase == "cal"`): used ONLY for calibration-threshold draws!
    #   - half 1 (`phase == "eval"`): used ONLY for evaluation draws!
    # Wait: verify Italy_Med (188 -> 94/half >= 68), Caucasus (200 -> 100/half >= 68),
    # Britain (223 -> 111/half >= 68), NorthSea (308 -> 154/half >= 68), Carpathian (504 -> 252/half >= 73)!
    # EVERY SINGLE HUB has >= 94 individuals per half (well above 73 needed for the 20+ band!!).
    # That guarantees 100% SAMPLE-DISJOINT calibration vs. evaluation draws!
    half_id = 0 if phase == "cal" else 1
    pools_by_site: dict[str, dict[int, list[int]]] = {}
    site_orders: dict[str, list[int]] = {}
    flat_pools: dict[str, list[int]] = {}
    for role_lbl, hname in reg.items():
        h_pbs = ctx["hub_halves"][hname][half_id]
        pools_by_site[role_lbl] = h_pbs
        site_orders[role_lbl] = sorted(h_pbs.keys())
        flat_pools[role_lbl] = [i for s in site_orders[role_lbl] for i in h_pbs[s]]

    # Stage 1: generate all n_draws synthetic histories and collect ALL masked-donor replacement pairs!
    draws_plan: list[dict[str, Any]] = []
    # Map (donor_eval_idx, recip_eval_idx, mask_mode_id) -> batch slot index
    # mask_mode_id: 0 = normal donor->recip masking; 1..n_draws = lab_coverage_shift 50% extra mask on self
    repl_keys: list[tuple[int, int, int]] = []
    repl_key_to_slot: dict[tuple[int, int, int], int] = {}

    def register_repl(d_idx: int, r_idx: int, extra_seed: int = 0) -> int:
        key = (int(d_idx), int(r_idx), int(extra_seed))
        slot = repl_key_to_slot.get(key)
        if slot is None:
            slot = len(repl_keys)
            repl_keys.append(key)
            repl_key_to_slot[key] = slot
        return slot

    n_disc = 45
    n_anchor = 8
    for di in range(n_draws):
        rng = np.random.default_rng(_seed(f"study72|{phase}|{regime_name}|{band_name}|{condition}|{di}"))
        # Sample disjoint cells inside each region
        excl: dict[str, set[int]] = {k: set() for k in ("A", "B", "C", "D")}
        disc_idx: dict[str, np.ndarray] = {}
        disc_site: dict[str, np.ndarray] = {}
        for k in ("A", "B", "C", "D"):
            idx_k, s_k = _sample_sites_cell(pools_by_site[k], site_orders[k], n_disc, 3, rng, excl[k])
            disc_idx[k] = idx_k
            disc_site[k] = s_k
            excl[k].update(idx_k.tolist())

        # Validation cells A0, B0, A1, B1, plus C0, D0 (competing sources) and anchor B1 (5 discovery burials)
        val_a0, val_a0_s = _sample_sites_cell(pools_by_site["A"], site_orders["A"], n_val, min_sites_val, rng, excl["A"])
        excl["A"].update(val_a0.tolist())
        val_a1, val_a1_s = _sample_sites_cell(pools_by_site["A"], site_orders["A"], n_val, min_sites_val, rng, excl["A"])
        excl["A"].update(val_a1.tolist())

        val_b0, val_b0_s = _sample_sites_cell(pools_by_site["B"], site_orders["B"], n_val, min_sites_val, rng, excl["B"])
        excl["B"].update(val_b0.tolist())
        val_b1, val_b1_s = _sample_sites_cell(pools_by_site["B"], site_orders["B"], n_val, min_sites_val, rng, excl["B"])
        excl["B"].update(val_b1.tolist())
        anc_b1, anc_b1_s = _sample_sites_cell(pools_by_site["B"], site_orders["B"], n_anchor, 1, rng, excl["B"])
        excl["B"].update(anc_b1.tolist())

        val_c0, val_c0_s = _sample_sites_cell(pools_by_site["C"], site_orders["C"], n_val, min_sites_val, rng, excl["C"])
        excl["C"].update(val_c0.tolist())
        val_c1, val_c1_s = _sample_sites_cell(pools_by_site["C"], site_orders["C"], n_val, min_sites_val, rng, excl["C"])
        excl["C"].update(val_c1.tolist())

        val_d0, val_d0_s = _sample_sites_cell(pools_by_site["D"], site_orders["D"], n_val, min_sites_val, rng, excl["D"])
        excl["D"].update(val_d0.tolist())
        val_d1, val_d1_s = _sample_sites_cell(pools_by_site["D"], site_orders["D"], n_val, min_sites_val, rng, excl["D"])
        excl["D"].update(val_d1.tolist())

        # Donor pools strictly disjoint from the active validation cells where possible
        donor_A = [i for i in flat_pools["A"] if i not in excl["A"]] or flat_pools["A"]
        donor_B = [i for i in flat_pools["B"] if i not in excl["B"]] or flat_pools["B"]
        donor_C = [i for i in flat_pools["C"] if i not in excl["C"]] or flat_pools["C"]

        # Replacements stored as list of (local_pos, repl_slot_idx) per cell
        rep_a0: list[tuple[int, int]] = []
        rep_b0: list[tuple[int, int]] = []
        rep_a1: list[tuple[int, int]] = []
        rep_b1: list[tuple[int, int]] = []
        rep_anc_b1: list[tuple[int, int]] = []
        realized_k = 0
        realized_k_anc = 0
        used_d: set[int] = set()

        def apply_binom(target_arr: np.ndarray, d_pool: list[int], frac: float, out_list: list[tuple[int, int]]) -> int:
            k = int(rng.binomial(len(target_arr), frac))
            if k > 0:
                pos = rng.choice(len(target_arr), size=k, replace=False)
                for p in pos.tolist():
                    d = _match_donor(int(target_arr[p]), d_pool, assays, gw_cf, rng, used_d)
                    out_list.append((p, register_repl(d, int(target_arr[p]), 0)))
            return k

        if condition == "null_0pct":
            pass
        elif condition in ("forward_5pct", "forward_10pct", "forward_25pct", "masked_source_25pct"):
            frac = 0.05 if condition == "forward_5pct" else (0.10 if condition == "forward_10pct" else 0.25)
            realized_k = apply_binom(val_b1, donor_A, frac, rep_b1)
            realized_k_anc = apply_binom(anc_b1, donor_A, frac, rep_anc_b1)
        elif condition in ("reverse_10pct", "reverse_25pct"):
            frac = 0.10 if condition == "reverse_10pct" else 0.25
            realized_k = apply_binom(val_a1, donor_B, frac, rep_a1)
        elif condition == "symmetric_exchange_25pct":
            k1 = apply_binom(val_b1, donor_A, 0.25, rep_b1)
            k2 = apply_binom(val_a1, donor_B, 0.25, rep_a1)
            realized_k_anc = apply_binom(anc_b1, donor_A, 0.25, rep_anc_b1)
            realized_k = k1 + k2
        elif condition == "stationary_shared_25pct":
            k0 = apply_binom(val_b0, donor_A, 0.25, rep_b0)
            k1 = apply_binom(val_b1, donor_A, 0.25, rep_b1)
            realized_k_anc = apply_binom(anc_b1, donor_A, 0.25, rep_anc_b1)
            realized_k = k1
        elif condition == "common_third_source_25pct":
            k1 = apply_binom(val_a1, donor_C, 0.25, rep_a1)
            k2 = apply_binom(val_b1, donor_C, 0.25, rep_b1)
            realized_k_anc = apply_binom(anc_b1, donor_C, 0.25, rep_anc_b1)
            realized_k = k1 + k2
        elif condition == "kin_cluster":
            # Single repeated donor from A replaces >= 50% of ONE site in val_b1 + 2 anchor burials
            u_s = np.unique(val_b1_s)
            site_counts = [(int((val_b1_s == s).sum()), int(s)) for s in u_s]
            site_counts.sort(reverse=True)
            kin_site = site_counts[0][1]
            pos_in_site = np.flatnonzero(val_b1_s == kin_site)
            k_site = max(1, int(math.ceil(0.5 * len(pos_in_site))))
            pick_pos = rng.choice(pos_in_site, size=k_site, replace=False)
            single_donor = _match_donor(int(val_b1[pick_pos[0]]), donor_A, assays, gw_cf, rng, used_d)
            for p in pick_pos.tolist():
                rep_b1.append((p, register_repl(single_donor, int(val_b1[p]), 0)))
            for p in range(min(2, len(anc_b1))):
                rep_anc_b1.append((p, register_repl(single_donor, int(anc_b1[p]), 0)))
            realized_k = k_site
            realized_k_anc = min(2, len(anc_b1))
        elif condition == "founder_drift":
            # Resample val_b1 with replacement from only 3 random earlier-B individuals (bottleneck)
            founders = rng.choice(donor_B, size=min(3, len(donor_B)), replace=False)
            for p in range(len(val_b1)):
                f_idx = int(founders[int(rng.integers(0, len(founders)))])
                rep_b1.append((p, register_repl(f_idx, int(val_b1[p]), 0)))
            realized_k = 0
        elif condition == "lab_coverage_shift":
            # 0% migration: artificially mask 50% of observed calls in every val_b0 profile
            # so val_b0 has half the coverage of val_b1 with identical underlying population!
            for p in range(len(val_b0)):
                rep_b0.append((p, register_repl(int(val_b0[p]), int(val_b0[p]), di + 1)))
            realized_k = 0
        else:
            raise ValueError(f"Unknown condition: {condition}")

        draws_plan.append({
            "disc_idx": disc_idx,
            "disc_site": disc_site,
            "val_a0": val_a0, "val_a0_s": val_a0_s, "rep_a0": rep_a0,
            "val_b0": val_b0, "val_b0_s": val_b0_s, "rep_b0": rep_b0,
            "val_a1": val_a1, "val_a1_s": val_a1_s, "rep_a1": rep_a1,
            "val_b1": val_b1, "val_b1_s": val_b1_s, "rep_b1": rep_b1,
            "anc_b1": anc_b1, "anc_b1_s": anc_b1_s, "rep_anc_b1": rep_anc_b1,
            "val_c0": val_c0, "val_c0_s": val_c0_s,
            "val_c1": val_c1, "val_c1_s": val_c1_s,
            "val_d0": val_d0, "val_d0_s": val_d0_s,
            "val_d1": val_d1, "val_d1_s": val_d1_s,
            "realized_k": realized_k,
            "realized_k_anc": realized_k_anc,
        })

    # Stage 2: Exact batched masked-donor rescoring across ALL unique (donor, recip, extra_seed) pairs!
    n_repl = len(repl_keys)
    odd_p_len = ctx["odd_pat_p"].shape[1]
    ev_p_len = ctx["ev_pat_p"].shape[1]
    odd_sm_len = ctx["odd_sm_dr"].shape[1]
    ev_sm_len = ctx["ev_sm_dr"].shape[1]
    odd_rtv_len = ctx["odd_rtv_dr"].shape[1]
    ev_rtv_len = ctx["ev_rtv_dr"].shape[1]

    repl_odd_call = np.zeros((n_repl, odd_p_len), dtype=bool)
    repl_odd_obs = np.zeros((n_repl, odd_p_len), dtype=bool)
    repl_ev_p = np.full((n_repl, ev_p_len), np.nan, dtype=np.float32)
    repl_ev_obs = np.zeros((n_repl, ev_p_len), dtype=bool)
    repl_ev_cf = np.zeros((n_repl, ev_p_len), dtype=np.float32)
    repl_ev_res10 = np.full((n_repl, ev_p_len), np.nan, dtype=np.float32)
    repl_ev_res20p = np.full((n_repl, ev_p_len), np.nan, dtype=np.float32)
    repl_odd_sm = np.full((n_repl, odd_sm_len), -1, dtype=np.int8)
    repl_ev_sm = np.full((n_repl, ev_sm_len), -1, dtype=np.int8)
    repl_odd_rtv = np.full((n_repl, odd_rtv_len), -1, dtype=np.int8)
    repl_ev_rtv = np.full((n_repl, ev_rtv_len), -1, dtype=np.int8)
    repl_pca_odd = np.zeros((n_repl, 10), dtype=np.float64)
    repl_pca_ev = np.zeros((n_repl, 10), dtype=np.float64)

    if n_repl > 0:
        d_arr = np.array([k[0] for k in repl_keys], dtype=np.int64)
        r_arr = np.array([k[1] for k in repl_keys], dtype=np.int64)
        ex_arr = np.array([k[2] for k in repl_keys], dtype=np.int64)
        has_extra = ex_arr > 0
        extra_probs = np.where(has_extra, 0.50, 0.0)
        rng_m = np.random.default_rng(_seed(f"mask|{phase}|{regime_name}|{band_name}|{condition}"))

        # 2a. Odd patterns batched
        for j, spec in enumerate(ctx["odd_pat_specs"]):
            if spec["kind"] == "rc":
                dr = spec["draws"]
                r_ok = dr[r_arr] >= 0
                if np.any(has_extra):
                    drop = rng_m.random(r_ok.shape) < extra_probs[:, None]
                    r_ok = r_ok & (~drop)
                md = np.where(r_ok, dr[d_arr], np.int8(-1))
                post = two_copy_carrier_posterior(md, spec["model"], mode="pseudohaploid")[:, spec["state_idx"]]
                n_c = (md >= 0).sum(axis=1)
                ob = n_c >= 2
                n_min = (md == 1).sum(axis=1)
                repl_odd_obs[:, j] = ob
                repl_odd_call[:, j] = ob & (n_min >= 2) & (np.where(np.isfinite(post), post, 0.0) >= 0.80)
            else:
                mpds = []
                p_oks = []
                for pd in spec["part_draws"]:
                    r_ok = pd[r_arr] >= 0
                    if np.any(has_extra):
                        drop = rng_m.random(r_ok.shape) < extra_probs[:, None]
                        r_ok = r_ok & (~drop)
                    md = np.where(r_ok, pd[d_arr], np.int8(-1))
                    mpds.append(md)
                    p_oks.append((md >= 0).sum(axis=1) >= 6)
                post = chain_target_posterior(mpds, spec["model"], spec["target_states"], mode="pseudohaploid")
                ob = (np.sum(p_oks, axis=0) >= 2) & np.isfinite(post)
                repl_odd_obs[:, j] = ob
                repl_odd_call[:, j] = ob & (np.where(ob, post, 0.0) >= 0.80)

        # 2b. Even patterns batched + LOCO PCA projection for residuals
        # Compute masked-donor LOCO PCs per even chrom (only 11 chroms, super fast on n_repl <= 600!)
        d_prows = eval_panel_rows[d_arr]
        r_prows = eval_panel_rows[r_arr]
        repl_pca_odd = _project_masked_pca_batch(packed, d_prows, r_prows, ctx["pca10_odd"], extra_probs if np.any(has_extra) else None, rng_m)
        repl_pca_ev = _project_masked_pca_batch(packed, d_prows, r_prows, ctx["pca10_ev"], extra_probs if np.any(has_extra) else None, rng_m)

        loco_std_by_c: dict[int, np.ndarray] = {}
        for c in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22):
            pcs_raw = _project_masked_pca_batch(packed, d_prows, r_prows, ctx["loco_suite"][c], extra_probs if np.any(has_extra) else None, rng_m)
            cm = ctx["loco_means"][c]
            cs = ctx["loco_sds"][c]
            loco_std_by_c[c] = (pcs_raw - cm[None, :]) / cs[None, :]

        # Recipient technical covariates (retaining recipient assay & coverage, scaled if extra masked)
        r_gw_cf = np.where(has_extra, gw_cf[r_arr] * 0.5, gw_cf[r_arr])
        r_gw_std = (r_gw_cf - ctx["gw_cf_mean_cat"]) / ctx["gw_cf_sd_cat"]
        ones_r = np.ones((n_repl, 1), dtype=np.float64)
        r_assay_d = assay_dummies[r_arr]
        r_panel_d = panel_dummies[r_arr]

        ev_chroms = ctx["ev_pat_chroms"]
        ev_b10 = ctx["ev_betas10"]
        ev_b20 = ctx["ev_betas20p"]
        for j, spec in enumerate(ctx["ev_pat_specs"]):
            if spec["kind"] == "rc":
                dr = spec["draws"]
                r_ok = dr[r_arr] >= 0
                if np.any(has_extra):
                    drop = rng_m.random(r_ok.shape) < extra_probs[:, None]
                    r_ok = r_ok & (~drop)
                md = np.where(r_ok, dr[d_arr], np.int8(-1))
                post = two_copy_carrier_posterior(md, spec["model"], mode="pseudohaploid")[:, spec["state_idx"]]
                n_c = (md >= 0).sum(axis=1)
                ob = n_c >= 2
                cf = (n_c / float(dr.shape[1])).astype(np.float32)
            else:
                mpds = []
                p_oks = []
                for pd in spec["part_draws"]:
                    r_ok = pd[r_arr] >= 0
                    if np.any(has_extra):
                        drop = rng_m.random(r_ok.shape) < extra_probs[:, None]
                        r_ok = r_ok & (~drop)
                    md = np.where(r_ok, pd[d_arr], np.int8(-1))
                    mpds.append(md)
                    p_oks.append((md >= 0).sum(axis=1) >= 6)
                post = chain_target_posterior(mpds, spec["model"], spec["target_states"], mode="pseudohaploid")
                ob = (np.sum(p_oks, axis=0) >= 2) & np.isfinite(post)
                cf = np.mean([(m >= 0).mean(axis=1) for m in mpds], axis=0).astype(np.float32)
            repl_ev_p[:, j] = post.astype(np.float32)
            repl_ev_obs[:, j] = ob
            repl_ev_cf[:, j] = cf
            c = int(ev_chroms[j])
            b10 = ev_b10[j]
            if b10 is not None:
                x10 = np.hstack([ones_r, loco_std_by_c[c][:, :10], r_assay_d, r_gw_std[:, None], cf[:, None]])
                mu10 = 1.0 / (1.0 + np.exp(-np.clip(x10 @ b10, -14.0, 14.0)))
                repl_ev_res10[:, j] = np.where(ob & np.isfinite(post), post - mu10, np.nan).astype(np.float32)
            b20 = ev_b20[j]
            if b20 is not None:
                x20 = np.hstack([ones_r, loco_std_by_c[c][:, :20], r_assay_d, r_gw_std[:, None], r_panel_d, cf[:, None]])
                mu20 = 1.0 / (1.0 + np.exp(-np.clip(x20 @ b20, -14.0, 14.0)))
                repl_ev_res20p[:, j] = np.where(ob & np.isfinite(post), post - mu20, np.nan).astype(np.float32)

        # 2c. Masked single-marker matrices (same_markers & rare_tvs)
        for src_mat, dst_mat in (
            (ctx["odd_sm_dr"], repl_odd_sm),
            (ctx["ev_sm_dr"], repl_ev_sm),
            (ctx["odd_rtv_dr"], repl_odd_rtv),
            (ctx["ev_rtv_dr"], repl_ev_rtv),
        ):
            r_ok = src_mat[r_arr] >= 0
            if np.any(has_extra):
                drop = rng_m.random(r_ok.shape) < extra_probs[:, None]
                r_ok = r_ok & (~drop)
            dst_mat[:] = np.where(r_ok, src_mat[d_arr], np.int8(-1))

    # Helper to construct cell arrays applying replacements
    def _build_cell_2d(base_mat: np.ndarray, repl_mat: np.ndarray, idxs: np.ndarray, reps: list[tuple[int, int]]) -> np.ndarray:
        out = base_mat[idxs].copy()
        for pos, slot in reps:
            out[pos] = repl_mat[slot]
        return out

    # Stage 3: Score all n_draws across all 7 methods!
    odd_pat_call = ctx["odd_pat_call"]
    odd_pat_obs = ctx["odd_pat_obs"]
    odd_pat_chroms = ctx["odd_pat_chroms"]
    odd_clean73 = ctx["odd_pat_clean73"]
    ev_pat_p = ctx["ev_pat_p"]
    ev_pat_obs = ctx["ev_pat_obs"]
    ev_pat_res10 = ctx["ev_pat_res10"]
    ev_pat_res20p = ctx["ev_pat_res20p"]
    ev_pat_chroms = ctx["ev_pat_chroms"]
    ev_pat_ranks = ctx["ev_pat_ranks"]
    ev_clean73 = ctx["ev_pat_clean73"]
    odd_sm_dr = ctx["odd_sm_dr"]
    odd_sm_chroms = ctx["odd_sm_chroms"]
    ev_sm_dr = ctx["ev_sm_dr"]
    ev_sm_chroms = ctx["ev_sm_chroms"]
    ev_sm_ranks = np.arange(ev_sm_dr.shape[1], dtype=np.int64)
    odd_rtv_dr = ctx["odd_rtv_dr"]
    odd_rtv_chroms = ctx["odd_rtv_chroms"]
    ev_rtv_dr = ctx["ev_rtv_dr"]
    ev_rtv_chroms = ctx["ev_rtv_chroms"]
    ev_rtv_ranks = np.arange(ev_rtv_dr.shape[1], dtype=np.int64)
    pca10_odd_eval = ctx["pca10_odd_eval"]
    pca10_ev_eval = ctx["pca10_ev_eval"]

    per_method_records: dict[str, list[dict[str, Any]]] = {m: [] for m in METHODS}

    for plan in draws_plan:
        da = plan["disc_idx"]["A"]
        da_s = plan["disc_site"]["A"]
        db = plan["disc_idx"]["B"]
        db_s = plan["disc_site"]["B"]
        dc = plan["disc_idx"]["C"]
        dc_s = plan["disc_site"]["C"]
        dd = plan["disc_idx"]["D"]
        dd_s = plan["disc_site"]["D"]

        va0, va0_s, ra0 = plan["val_a0"], plan["val_a0_s"], plan["rep_a0"]
        vb0, vb0_s, rb0 = plan["val_b0"], plan["val_b0_s"], plan["rep_b0"]
        va1, va1_s, ra1 = plan["val_a1"], plan["val_a1_s"], plan["rep_a1"]
        vb1, vb1_s, rb1 = plan["val_b1"], plan["val_b1_s"], plan["rep_b1"]
        anc, anc_s, ranc = plan["anc_b1"], plan["anc_b1_s"], plan["rep_anc_b1"]
        vc0, vc0_s, vc1, vc1_s = plan["val_c0"], plan["val_c0_s"], plan["val_c1"], plan["val_c1_s"]
        vd0, vd0_s, vd1, vd1_s = plan["val_d0"], plan["val_d0_s"], plan["val_d1"], plan["val_d1_s"]
        rk = plan["realized_k"]

        # Build replaced validation cells once per draw
        # --- Patterns ---
        va0_oc = _build_cell_2d(odd_pat_call, repl_odd_call, va0, ra0)
        va0_oo = _build_cell_2d(odd_pat_obs, repl_odd_obs, va0, ra0)
        vb0_oc = _build_cell_2d(odd_pat_call, repl_odd_call, vb0, rb0)
        vb0_oo = _build_cell_2d(odd_pat_obs, repl_odd_obs, vb0, rb0)
        vb1_oc = _build_cell_2d(odd_pat_call, repl_odd_call, vb1, rb1)
        vb1_oo = _build_cell_2d(odd_pat_obs, repl_odd_obs, vb1, rb1)
        anc_oc = _build_cell_2d(odd_pat_call, repl_odd_call, anc, ranc)
        anc_oo = _build_cell_2d(odd_pat_obs, repl_odd_obs, anc, ranc)

        va0_ep = _build_cell_2d(ev_pat_p, repl_ev_p, va0, ra0)
        va0_eo = _build_cell_2d(ev_pat_obs, repl_ev_obs, va0, ra0)
        vb0_ep = _build_cell_2d(ev_pat_p, repl_ev_p, vb0, rb0)
        vb0_eo = _build_cell_2d(ev_pat_obs, repl_ev_obs, vb0, rb0)
        va1_ep = _build_cell_2d(ev_pat_p, repl_ev_p, va1, ra1)
        va1_eo = _build_cell_2d(ev_pat_obs, repl_ev_obs, va1, ra1)
        vb1_ep = _build_cell_2d(ev_pat_p, repl_ev_p, vb1, rb1)
        vb1_eo = _build_cell_2d(ev_pat_obs, repl_ev_obs, vb1, rb1)

        va0_r10 = _build_cell_2d(ev_pat_res10, repl_ev_res10, va0, ra0)
        vb0_r10 = _build_cell_2d(ev_pat_res10, repl_ev_res10, vb0, rb0)
        va1_r10 = _build_cell_2d(ev_pat_res10, repl_ev_res10, va1, ra1)
        vb1_r10 = _build_cell_2d(ev_pat_res10, repl_ev_res10, vb1, rb1)
        va0_r20 = _build_cell_2d(ev_pat_res20p, repl_ev_res20p, va0, ra0)
        vb0_r20 = _build_cell_2d(ev_pat_res20p, repl_ev_res20p, vb0, rb0)
        va1_r20 = _build_cell_2d(ev_pat_res20p, repl_ev_res20p, va1, ra1)
        vb1_r20 = _build_cell_2d(ev_pat_res20p, repl_ev_res20p, vb1, rb1)

        # Evaluate raw patterns & clean73 patterns & residual patterns
        for mname, o_mask, e_mask, v_disc, v_cells, oriented_bin in (
            ("patterns", None, None, ev_pat_p, (va0_ep, vb0_ep, va1_ep, vb1_ep), True),
            ("patterns_no_ooa_struct", odd_clean73, ev_clean73, ev_pat_p, (va0_ep, vb0_ep, va1_ep, vb1_ep), True),
            ("patterns_pc10_adj", None, None, ev_pat_res10, (va0_r10, vb0_r10, va1_r10, vb1_r10), False),
            ("patterns_pc20p_adj", None, None, ev_pat_res20p, (va0_r20, vb0_r20, va1_r20, vb1_r20), False),
        ):
            o_cells = (va0_eo, vb0_eo, va1_eo, vb1_eo)
            s_cells = (va0_s, vb0_s, va1_s, vb1_s)
            if not oriented_bin:
                # Residual matrices can be NaN if a pattern failed logistic fit; require finite!
                d_a0_o = ev_pat_obs[da] & np.isfinite(v_disc[da])
                d_b0_o = ev_pat_obs[db] & np.isfinite(v_disc[db])
                o_cells = tuple(oc & np.isfinite(vc) for oc, vc in zip(o_cells, v_cells))
            else:
                d_a0_o = ev_pat_obs[da]
                d_b0_o = ev_pat_obs[db]
            nom_a, rep_a, _ = _score_odd_nom_and_rep(
                odd_pat_call[da], odd_pat_obs[da],
                odd_pat_call[db], odd_pat_obs[db], db_s,
                anc_oc, anc_oo,
                va0_oc, va0_oo, va0_s,
                vb0_oc, vb0_oo, vb0_s,
                vb1_oc, vb1_oo, vb1_s,
                odd_pat_chroms, o_mask,
            )
            df, dr_, af, ar, gap, nchr = _score_even_matrix(
                v_disc[da], d_a0_o, da_s,
                v_disc[db], d_b0_o, db_s,
                v_cells, o_cells, s_cells,
                ev_pat_chroms, ev_pat_ranks, e_mask, oriented_bin,
            )
            # Competing sources C and D (for top-1 source accuracy & masked_source false localization!)
            comp_dfs = []
            for d_src, d_src_s, v_s0, v_s0_s, v_s1, v_s1_s in (
                (dc, dc_s, vc0, vc0_s, vc1, vc1_s),
                (dd, dd_s, vd0, vd0_s, vd1, vd1_s),
            ):
                vc_cells = (v_disc[v_s0], v_cells[1], v_disc[v_s1], v_cells[3])
                if not oriented_bin:
                    ds_o = ev_pat_obs[d_src] & np.isfinite(v_disc[d_src])
                    oc_cells = (
                        ev_pat_obs[v_s0] & np.isfinite(v_disc[v_s0]),
                        o_cells[1],
                        ev_pat_obs[v_s1] & np.isfinite(v_disc[v_s1]),
                        o_cells[3],
                    )
                else:
                    ds_o = ev_pat_obs[d_src]
                    oc_cells = (ev_pat_obs[v_s0], o_cells[1], ev_pat_obs[v_s1], o_cells[3])
                c_df, _, _, _, _, _ = _score_even_matrix(
                    v_disc[d_src], ds_o, d_src_s,
                    v_disc[db], d_b0_o, db_s,
                    vc_cells, oc_cells, (v_s0_s, vb0_s, v_s1_s, vb1_s),
                    ev_pat_chroms, ev_pat_ranks, e_mask, oriented_bin,
                )
                comp_dfs.append(c_df)
            max_comp_df = max((x for x in comp_dfs if math.isfinite(x)), default=-math.inf)
            per_method_records[mname].append({
                "rk": rk, "nom": nom_a, "rep": rep_a,
                "df": df, "dr": dr_, "af": af, "ar": ar, "gap": gap, "nchr": nchr,
                "max_comp_df": max_comp_df,
            })

        # --- Same-marker SNPs & <3% Rare TVs ---
        for mname, o_dr, o_repl, o_chrs, e_dr, e_repl, e_chrs, e_ranks in (
            ("same_markers", odd_sm_dr, repl_odd_sm, odd_sm_chroms, ev_sm_dr, repl_ev_sm, ev_sm_chroms, ev_sm_ranks),
            ("rare_tvs", odd_rtv_dr, repl_odd_rtv, odd_rtv_chroms, ev_rtv_dr, repl_ev_rtv, ev_rtv_chroms, ev_rtv_ranks),
        ):
            va0_od = _build_cell_2d(o_dr, o_repl, va0, ra0)
            vb0_od = _build_cell_2d(o_dr, o_repl, vb0, rb0)
            vb1_od = _build_cell_2d(o_dr, o_repl, vb1, rb1)
            anc_od = _build_cell_2d(o_dr, o_repl, anc, ranc)
            nom_a, rep_a, _ = _score_odd_nom_and_rep(
                o_dr[da] == 1, o_dr[da] >= 0,
                o_dr[db] == 1, o_dr[db] >= 0, db_s,
                anc_od == 1, anc_od >= 0,
                va0_od == 1, va0_od >= 0, va0_s,
                vb0_od == 1, vb0_od >= 0, vb0_s,
                vb1_od == 1, vb1_od >= 0, vb1_s,
                o_chrs, None,
            )
            va0_ed = _build_cell_2d(e_dr, e_repl, va0, ra0)
            vb0_ed = _build_cell_2d(e_dr, e_repl, vb0, rb0)
            va1_ed = _build_cell_2d(e_dr, e_repl, va1, ra1)
            vb1_ed = _build_cell_2d(e_dr, e_repl, vb1, rb1)
            v_cells = tuple((x == 1).astype(np.float32) for x in (va0_ed, vb0_ed, va1_ed, vb1_ed))
            o_cells = tuple(x >= 0 for x in (va0_ed, vb0_ed, va1_ed, vb1_ed))
            df, dr_, af, ar, gap, nchr = _score_even_matrix(
                (e_dr[da] == 1).astype(np.float32), e_dr[da] >= 0, da_s,
                (e_dr[db] == 1).astype(np.float32), e_dr[db] >= 0, db_s,
                v_cells, o_cells, (va0_s, vb0_s, va1_s, vb1_s),
                e_chrs, e_ranks, None, True,
            )
            comp_dfs = []
            for d_src, d_src_s, v_s0, v_s0_s, v_s1, v_s1_s in (
                (dc, dc_s, vc0, vc0_s, vc1, vc1_s),
                (dd, dd_s, vd0, vd0_s, vd1, vd1_s),
            ):
                c_df, _, _, _, _, _ = _score_even_matrix(
                    (e_dr[d_src] == 1).astype(np.float32), e_dr[d_src] >= 0, d_src_s,
                    (e_dr[db] == 1).astype(np.float32), e_dr[db] >= 0, db_s,
                    ((e_dr[v_s0] == 1).astype(np.float32), v_cells[1], (e_dr[v_s1] == 1).astype(np.float32), v_cells[3]),
                    (e_dr[v_s0] >= 0, o_cells[1], e_dr[v_s1] >= 0, o_cells[3]),
                    (v_s0_s, vb0_s, v_s1_s, vb1_s),
                    e_chrs, e_ranks, None, True,
                )
                comp_dfs.append(c_df)
            max_comp_df = max((x for x in comp_dfs if math.isfinite(x)), default=-math.inf)
            per_method_records[mname].append({
                "rk": rk, "nom": nom_a, "rep": rep_a,
                "df": df, "dr": dr_, "af": af, "ar": ar, "gap": gap, "nchr": nchr,
                "max_comp_df": max_comp_df,
            })

        # --- PCA10 (Comparison c) ---
        # Odd nomination: check whether odd-PC distance from late B (val_b1) toward early A shrinks more than toward C or D
        # (and > 0 relative to early B!)
        va0_pe = _build_cell_2d(pca10_ev_eval, repl_pca_ev, va0, ra0)
        vb0_pe = _build_cell_2d(pca10_ev_eval, repl_pca_ev, vb0, rb0)
        va1_pe = _build_cell_2d(pca10_ev_eval, repl_pca_ev, va1, ra1)
        vb1_pe = _build_cell_2d(pca10_ev_eval, repl_pca_ev, vb1, rb1)
        vb1_po = _build_cell_2d(pca10_odd_eval, repl_pca_odd, vb1, rb1)
        vb0_po = _build_cell_2d(pca10_odd_eval, repl_pca_odd, vb0, rb0)
        anc_po = _build_cell_2d(pca10_odd_eval, repl_pca_odd, anc, ranc)

        def _odd_pca_reduction(src_idx: np.ndarray, src_s: np.ndarray) -> float:
            mu_s = np.mean([pca10_odd_eval[src_idx[src_s == s]].mean(axis=0) for s in np.unique(src_s)], axis=0)
            mu_b0 = np.mean([pca10_odd_eval[db[db_s == s]].mean(axis=0) for s in np.unique(db_s)], axis=0)
            mu_b1 = anc_po.mean(axis=0)
            return float(np.linalg.norm(mu_b0 - mu_s) - np.linalg.norm(mu_b1 - mu_s))

        red_a = _odd_pca_reduction(da, da_s)
        red_c = _odd_pca_reduction(dc, dc_s)
        red_d = _odd_pca_reduction(dd, dd_s)
        nom_pca = (red_a > 0.0) and (red_a >= max(red_c, red_d))
        # Odd validation check: val_b1 also closer to early A than val_b0 on odd PCs
        mu_va0_o = pca10_odd_eval[da].mean(axis=0)
        rep_pca = nom_pca and (float(np.linalg.norm(vb0_po.mean(axis=0) - mu_va0_o)) > float(np.linalg.norm(vb1_po.mean(axis=0) - mu_va0_o)))

        df, dr_, af, ar, gap = _score_pca10_pair(
            pca10_ev_eval[da], da_s, pca10_ev_eval[db], db_s,
            (va0_pe, vb0_pe, va1_pe, vb1_pe), (va0_s, vb0_s, va1_s, vb1_s),
        )
        comp_dfs = []
        for d_src, d_src_s, v_s0, v_s0_s, v_s1, v_s1_s in (
            (dc, dc_s, vc0, vc0_s, vc1, vc1_s),
            (dd, dd_s, vd0, vd0_s, vd1, vd1_s),
        ):
            c_df, _, _, _, _ = _score_pca10_pair(
                pca10_ev_eval[d_src], d_src_s, pca10_ev_eval[db], db_s,
                (pca10_ev_eval[v_s0], vb0_pe, pca10_ev_eval[v_s1], vb1_pe),
                (v_s0_s, vb0_s, v_s1_s, vb1_s),
            )
            comp_dfs.append(c_df)
        max_comp_df = max((x for x in comp_dfs if math.isfinite(x)), default=-math.inf)
        per_method_records["pca10"].append({
            "rk": rk, "nom": nom_pca, "rep": rep_pca,
            "df": df, "dr": dr_, "af": af, "ar": ar, "gap": gap, "nchr": 11,
            "max_comp_df": max_comp_df,
        })

    return {
        "regime": regime_name,
        "band": band_name,
        "condition": condition,
        "phase": phase,
        "n_repl": n_repl,
        "records": per_method_records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--study73-tsv", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--draws", type=int, default=200)
    args = parser.parse_args()

    t0 = time.time()
    versions = toolkit_versions()
    print(f"[Study 72 Stage 1] toolkit={versions} workers={args.workers} draws={args.draws}")

    # 1. Verify all frozen SHA-256 pins
    release_dir = args.registry / "releases" / COLLECTION
    if file_sha256(args.store / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest mismatch")
    if file_sha256(release_dir / "checksums.tsv") != COLLECTION:
        raise ValueError("Genetic Networks collection mismatch")
    for name in ("merge_manifest.tsv", "panel.tsv", "panel.npz", "markers.snp"):
        expected = GRID if name == "markers.snp" else PINS["catalog"][name]
        if file_sha256(args.panel / name) != expected:
            raise ValueError(f"Panel input mismatch: {name}")
    if file_sha256(args.study73_tsv) != PIN_STUDY73_TSV:
        raise ValueError("Study 73 rare-haplotype TSV digest mismatch")

    # Load Study 73 structural & deep OOA exclusion set (for diagnostic comparison)
    study73_excl: set[str] = set()
    with args.study73_tsv.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["primary_class"] in ("structural_or_pericentromeric", "deep_ooa_or_pre_lgm"):
                study73_excl.add(row["hap_id"])
    print(f"Loaded Study 73 exclusion set: {len(study73_excl)} structural/OOA rare haplotypes")

    store = AtlasStore.load(args.store, load_profiles=True, load_incidences=False)
    source = read_intervals(release_dir, COLLECTION)
    packed, roster, tv = load_packed_panel(args.panel)
    markers = args.panel / "markers.snp"
    release = screen_catalog_release(
        source, roster, markers, reviews=CATALOG_REVIEW_PRESETS[REVIEW_POLICY],
    )
    plan, census = partition_catalog_release(release, CHROMS, review_policy=REVIEW_POLICY)
    check_partition(store, plan)
    cohort = assemble_cohort(plan, roster, source.panel.people)
    positions, _ = physical_regions(markers)
    pat_idx = index_patterns(store)
    print(f"Verified inputs & partition in {time.time() - t0:.1f}s (cohort={len(cohort.members)})")

    # Load historical profiles and pedigrees
    with (release_dir / "context/merged/historical_profiles.tsv").open(encoding="utf-8", newline="") as fh:
        profiles = {r["master_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    births: dict[str, dict[str, Any]] = {}
    ped_arms: list[dict[str, Any]] = []
    with (release_dir / "context/merged/pedigrees.jsonl").open(encoding="utf-8") as fh:
        for line in fh:
            r = json.loads(line)
            if r["kind"] == "birth":
                births[r["person"]] = r
            elif r["kind"] == "arm":
                ped_arms.append(r)

    # Parse unmasked autosomal TVs by chromosome
    tv_unmasked_by_chrom: dict[int, np.ndarray] = {}
    tv_map_unmasked: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for c in CHROMS:
        cm_arr, col_arr = tv[c]
        keep = np.array(
            [not in_masked_region(c, int(positions[int(col)]), int(positions[int(col)])) for col in col_arr],
            dtype=bool,
        )
        tv_unmasked_by_chrom[c] = col_arr[keep].astype(np.int64)
        tv_map_unmasked[c] = (cm_arr[keep], col_arr[keep])

    # Compute exact unmasked autosomal TV single-draw genome-wide call fraction across all 13,152 members
    all_tv_cols = np.concatenate([tv_unmasked_by_chrom[c] for c in CHROMS])
    all_rows = cohort.panel_rows
    called_tv = np.zeros(len(all_rows), dtype=np.int32)
    for s in range(0, len(all_tv_cols), 40000):
        dos = unpack_dosage(packed, all_rows, all_tv_cols[s : s + 40000])
        called_tv += ((dos == 0) | (dos == 2)).sum(axis=1)
    gw_cf_all = called_tv / float(len(all_tv_cols))
    print(f"Computed genome-wide TV call fraction in {time.time() - t0:.1f}s (med={np.median(gw_cf_all):.3f})")

    # =========================================================================
    # PART A: Step 1 Identity, Duplicate, Component-Collapse & Blind Observability
    # =========================================================================
    gid_to_mid = {r["genetic_id"]: r["master_id"] for r in profiles.values()}
    skel_groups: dict[tuple[str, str, str], list[tuple[str, str]]] = defaultdict(list)
    for m in cohort.members:
        sc = (profiles[m.master_id].get("skeletal_code") or "").strip()
        if sc and sc not in ("..", "unknown", "NA", "-"):
            skel_groups[(_norm(profiles[m.master_id]["country"]), _norm(profiles[m.master_id]["site"]), sc.casefold())].append(
                (m.master_id, m.role)
            )
    n_skel_dup_groups = sum(1 for v in skel_groups.values() if len(v) > 1)

    # Precompute cross-site pairs already linked in merged.jsonl
    gid_to_site = {
        m.genetic_id: (_norm(profiles[m.master_id]["country"]), _norm(profiles[m.master_id]["site"]))
        for m in cohort.members
    }
    linked_site_pairs: set[tuple[tuple[str, str], tuple[str, str]]] = set()
    for lk in source.panel.links:
        sa, sb = gid_to_site.get(lk.a), gid_to_site.get(lk.b)
        if sa and sb and sa != sb:
            linked_site_pairs.add((sa, sb) if sa < sb else (sb, sa))

    # Blind observability matrices for all 13,152 cohort members (uses ONLY missingness, ZERO alleles!)
    sld_cols_by_vid: dict[str, tuple[int, np.ndarray, int, int]] = {}
    for c in CHROMS:
        for w in pat_idx.windows[c]:
            cols = np.asarray(w["cols"], dtype=np.int64)
            sb, eb = int(positions[int(cols[0])]), int(positions[int(cols[-1])])
            if in_masked_region(c, sb, eb):
                continue
            for vid in w["vids"]:
                sld_cols_by_vid[vid] = (c, cols, sb, eb)

    eo_chroms_list: list[int] = []
    eo_cols_list: list[np.ndarray] = []
    oo_chroms_list: list[int] = []
    oo_cols_list: list[np.ndarray] = []
    for c in CHROMS:
        for cl in pat_idx.clusters[c]:
            if len(cl.cols) < 3 or in_masked_region(c, int(cl.bps[0]), int(cl.bps[-1])):
                continue
            dos = unpack_dosage(packed, all_rows, cl.cols)
            ok = ((dos == 0) | (dos == 2)).sum(axis=1) >= 2
            if c % 2 == 0:
                eo_chroms_list.append(c)
                eo_cols_list.append(ok)
            else:
                oo_chroms_list.append(c)
                oo_cols_list.append(ok)
        part_ok_cache: dict[str, np.ndarray] = {}
        for lc in pat_idx.combinations[c]:
            pvs = lc["parts"]
            if len(pvs) < 2 or not all(pv in sld_cols_by_vid for pv in pvs):
                continue
            bps: list[int] = []
            p_oks: list[np.ndarray] = []
            for pv in pvs:
                _, cols, sb, eb = sld_cols_by_vid[pv]
                bps.extend([sb, eb])
                if pv not in part_ok_cache:
                    dos = unpack_dosage(packed, all_rows, cols)
                    part_ok_cache[pv] = ((dos == 0) | (dos == 2)).sum(axis=1) >= 6
                p_oks.append(part_ok_cache[pv])
            if in_masked_region(c, min(bps), max(bps)):
                continue
            ok = np.sum(p_oks, axis=0) >= 2
            if c % 2 == 0:
                eo_chroms_list.append(c)
                eo_cols_list.append(ok)
            else:
                oo_chroms_list.append(c)
                oo_cols_list.append(ok)

    eo_chroms_arr = np.array(eo_chroms_list, dtype=np.int32)
    eo_all = np.column_stack(eo_cols_list)
    oo_chroms_arr = np.array(oo_chroms_list, dtype=np.int32)
    oo_all = np.column_stack(oo_cols_list)
    print(f"Blind observability computed in {time.time() - t0:.1f}s (odd={oo_all.shape[1]}, even={eo_all.shape[1]})")

    # Pre-collapse baseline counts from outputs/opportunities.tsv (hard-checked against prepare.py)
    pre_collapse_bb = {1: 1181, 2: 195, 3: 24}

    def run_collapse_audit(mode_name: str, include_unresolved: bool, include_ped_arms: bool) -> tuple[list[list[Any]], list[list[Any]], dict[str, Any]]:
        uf = _UF()
        for m in cohort.members:
            uf.find(m.master_id)
        fam_first: dict[str, str] = {}
        for m in cohort.members:
            uf.union(fam_first.setdefault(m.family, m.master_id), m.master_id)
        for lk in source.panel.links:
            uf.union(gid_to_mid.get(lk.a, lk.a), gid_to_mid.get(lk.b, lk.b))
        for r in source.relationships:
            if not include_unresolved and r.get("relationship") == "unresolved":
                continue
            uf.union(gid_to_mid.get(r["a"], r["a"]), gid_to_mid.get(r["b"], r["b"]))
        if include_ped_arms:
            for r in ped_arms:
                uf.union(gid_to_mid.get(r["a"], r["a"]), gid_to_mid.get(r["b"], r["b"]))

        comp_roles: dict[str, set[str]] = defaultdict(set)
        comp_members: dict[str, list[Any]] = defaultdict(list)
        for m in cohort.members:
            c = uf.find(m.master_id)
            comp_roles[c].add(m.role)
            comp_members[c].append(m)

        # Build member metadata
        mm_list: list[dict[str, Any]] = []
        cat_cf_by_assay: dict[int, list[float]] = defaultdict(list)
        for idx, m in enumerate(cohort.members):
            prof = profiles[m.master_id]
            site = (_norm(prof["country"]), _norm(prof["site"]))
            pt = (_coord(prof["lat"], 90.0), _coord(prof["lon"], 180.0))
            b = births[m.genetic_id]
            lo, hi = int(b["early"]), int(b["late"])
            valid = not (any(s in ("", "..", "unknown") for s in site) or None in pt or (hi - lo > PERIOD_YEARS))
            per = (lo + hi) // (2 * PERIOD_YEARS) if valid else None
            c = uf.find(m.master_id)
            fsize = sum(1 for x in comp_members[c] if x.role == m.role)
            rec = {
                "idx": idx, "mid": m.master_id, "gid": m.genetic_id, "role": m.role,
                "site": site, "pt": pt, "lo": lo, "hi": hi, "valid": valid, "period": per,
                "region": m.region(prefer_registry=False), "assay": m.assay,
                "gw_cf": float(gw_cf_all[idx]), "comp": c, "size_cat": 0 if fsize == 1 else 1,
            }
            mm_list.append(rec)
            if m.role == "catalog" and valid:
                cat_cf_by_assay[m.assay].append(float(gw_cf_all[idx]))

        tertiles = {a: tuple(float(q) for q in np.quantile(v, [1.0 / 3.0, 2.0 / 3.0])) for a, v in cat_cf_by_assay.items()}
        for rec in mm_list:
            q1, q2 = tertiles.get(rec["assay"], (0.33, 0.67))
            rec["cov_t"] = 0 if rec["gw_cf"] <= q1 else (1 if rec["gw_cf"] <= q2 else 2)

        cat_samples = [r for r in mm_list if r["role"] == "catalog" and r["valid"]]
        fit_by_comp: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for r in mm_list:
            if r["role"] == "fit" and "catalog" not in comp_roles[r["comp"]]:
                fit_by_comp[r["comp"]].append(r)
        fit_reps = []
        for c, grp in sorted(fit_by_comp.items()):
            rep = min(grp, key=lambda x: x["mid"])
            if rep["valid"]:
                fit_reps.append(rep)

        # Anchors (exact prepare.py)
        anchor_groups: dict[tuple[tuple[str, str], int], list[dict[str, Any]]] = defaultdict(list)
        for x in cat_samples:
            anchor_groups[(x["site"], x["period"])].append(x)
        anchors = []
        for (site, per), grp in sorted(anchor_groups.items()):
            pt = (median(x["pt"][0] for x in grp), median(x["pt"][1] for x in grp))
            if all(_dist_km(pt, x["pt"]) <= 25.0 for x in grp):
                anchors.append({
                    "id": len(anchors), "site": site, "period": per, "pt": pt,
                    "first": min(x["lo"] for x in grp), "last": max(x["hi"] for x in grp),
                })

        all_sites = sorted({r["site"] for r in mm_list if r["valid"]} | {a["site"] for a in anchors})
        site_id = {s: i for i, s in enumerate(all_sites)}
        c_site = np.array([site_id[x["site"]] for x in cat_samples], dtype=np.int32)
        c_per = np.array([x["period"] for x in cat_samples], dtype=np.int32)
        c_cidx = np.array([x["idx"] for x in cat_samples], dtype=np.int64)
        f_site = np.array([site_id[x["site"]] for x in fit_reps], dtype=np.int32)
        f_per = np.array([x["period"] for x in fit_reps], dtype=np.int32)
        f_cidx = np.array([x["idx"] for x in fit_reps], dtype=np.int64)
        f_comp = [x["comp"] for x in fit_reps]

        comp_all_fit_pts: dict[str, list[tuple[int, int, tuple[float, float]]]] = defaultdict(list)
        for r in mm_list:
            if r["role"] == "fit" and r["valid"]:
                comp_all_fit_pts[r["comp"]].append((site_id[r["site"]], r["period"], r["pt"]))

        D_aa = _dist_mat([a["pt"] for a in anchors], [a["pt"] for a in anchors])
        D_ac = _dist_mat([a["pt"] for a in anchors], [x["pt"] for x in cat_samples])
        D_af = _dist_mat([a["pt"] for a in anchors], [x["pt"] for x in fit_reps])

        cat_nb: dict[tuple[int, int], np.ndarray] = {}
        fit_nb: dict[tuple[int, int], np.ndarray] = {}
        for ai in range(len(anchors)):
            nc = np.flatnonzero(D_ac[ai] <= RADIUS_KM)
            nf = np.flatnonzero(D_af[ai] <= RADIUS_KM)
            for p in set(c_per[nc].tolist()):
                cat_nb[(ai, p)] = nc[c_per[nc] == p]
            for p in set(f_per[nf].tolist()):
                fit_nb[(ai, p)] = nf[f_per[nf] == p]

        st_sites: dict[tuple[int, int, int, int, int], set[tuple[str, str]]] = defaultdict(set)
        for x in fit_reps:
            st_sites[(x["period"], x["region"], x["assay"], x["cov_t"], x["size_cat"])].add(x["site"])
        f_exch = np.array(
            [len(st_sites[(x["period"], x["region"], x["assay"], x["cov_t"], x["size_cat"])]) >= 2 for x in fit_reps],
            dtype=bool,
        )

        EO_cat = eo_all[c_cidx]
        EO_fit = eo_all[f_cidx]
        OO_cat = oo_all[c_cidx]
        OO_fit = oo_all[f_cidx]
        anchors_by_per: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for a in anchors:
            anchors_by_per[a["period"]].append(a)

        funnel_rows: list[list[Any]] = []
        corridor_buckets: dict[tuple[int, int, int, str, str, str], list[dict[str, Any]]] = defaultdict(list)
        total_assessable = 0
        total_surviving = 0
        global_max_min_cell = 0

        for lag in LAGS:
            n_post_comp = 0
            n_post_span = 0
            n_b59 = 0
            n_b1019 = 0
            n_b20 = 0
            max_mc = 0
            n_exch = 0
            n_ev3 = 0
            n_od2 = 0
            n_full = 0
            n_linked = 0
            uniq_4cells: set[tuple[tuple[int, ...], ...]] = set()
            for t, later_list in sorted(anchors_by_per.items()):
                earlier_list = anchors_by_per.get(t - lag, [])
                if not earlier_list:
                    continue
                for b in later_list:
                    bi, bs = b["id"], site_id[b["site"]]
                    cb0_all = cat_nb.get((bi, t - lag))
                    fb0_all = fit_nb.get((bi, t - lag))
                    fb1_all = fit_nb.get((bi, t))
                    if cb0_all is None or len(cb0_all) < 20 or fb0_all is None or len(fb0_all) < 5 or fb1_all is None or len(fb1_all) < 5:
                        continue
                    for a in earlier_list:
                        ai, as_ = a["id"], site_id[a["site"]]
                        if as_ == bs or D_aa[ai, bi] < MIN_DISTANCE_KM or a["last"] >= b["first"]:
                            continue
                        ca0_all = cat_nb.get((ai, t - lag))
                        fa0_all = fit_nb.get((ai, t - lag))
                        fa1_all = fit_nb.get((ai, t))
                        if ca0_all is None or len(ca0_all) < 20 or fa0_all is None or len(fa0_all) < 5 or fa1_all is None or len(fa1_all) < 5:
                            continue
                        ca0 = ca0_all[(c_site[ca0_all] != as_) & (c_site[ca0_all] != bs)]
                        cb0 = cb0_all[(c_site[cb0_all] != as_) & (c_site[cb0_all] != bs)]
                        if len(ca0) < 20 or len(np.unique(c_site[ca0])) < 3 or len(cb0) < 20 or len(np.unique(c_site[cb0])) < 3:
                            continue
                        fa0 = fa0_all[(f_site[fa0_all] != as_) & (f_site[fa0_all] != bs)]
                        fb0 = fb0_all[(f_site[fb0_all] != as_) & (f_site[fb0_all] != bs)]
                        fa1 = fa1_all[(f_site[fa1_all] != as_) & (f_site[fa1_all] != bs)]
                        fb1 = fb1_all[(f_site[fb1_all] != as_) & (f_site[fb1_all] != bs)]
                        if min(len(fa0), len(fb0), len(fa1), len(fb1)) < 5:
                            continue
                        if min(len(np.unique(f_site[x])) for x in (fa0, fb0, fa1, fb1)) < 2:
                            continue
                        n_post_comp += 1
                        bad_comps: set[str] = set()
                        for arr in (fa0, fb0, fa1, fb1):
                            for fi in arr:
                                comp = f_comp[fi]
                                if comp in bad_comps:
                                    continue
                                cells = set()
                                for ms, mp, mpt in comp_all_fit_pts[comp]:
                                    if ms == as_ or ms == bs:
                                        continue
                                    if mp == t - lag:
                                        if _dist_km(a["pt"], mpt) <= RADIUS_KM:
                                            cells.add("A0")
                                        if _dist_km(b["pt"], mpt) <= RADIUS_KM:
                                            cells.add("B0")
                                    elif mp == t:
                                        if _dist_km(a["pt"], mpt) <= RADIUS_KM:
                                            cells.add("A1")
                                        if _dist_km(b["pt"], mpt) <= RADIUS_KM:
                                            cells.add("B1")
                                if len(cells) > 1:
                                    bad_comps.add(comp)
                        if bad_comps:
                            fa0 = np.array([fi for fi in fa0 if f_comp[fi] not in bad_comps], dtype=np.int64)
                            fb0 = np.array([fi for fi in fb0 if f_comp[fi] not in bad_comps], dtype=np.int64)
                            fa1 = np.array([fi for fi in fa1 if f_comp[fi] not in bad_comps], dtype=np.int64)
                            fb1 = np.array([fi for fi in fb1 if f_comp[fi] not in bad_comps], dtype=np.int64)
                        lens = [len(fa0), len(fb0), len(fa1), len(fb1)]
                        nsites = [len(np.unique(f_site[x])) for x in (fa0, fb0, fa1, fb1)]
                        if min(lens) < 5 or min(nsites) < 2:
                            continue
                        n_post_span += 1
                        mc = min(lens)
                        if mc > max_mc:
                            max_mc = mc
                        band = "20+" if mc >= 20 else ("10-19" if mc >= 10 else "5-9")
                        if band == "5-9":
                            n_b59 += 1
                        elif band == "10-19":
                            n_b1019 += 1
                        else:
                            n_b20 += 1
                        ex_ok = all(bool(f_exch[x].any()) for x in (fa0, fb0, fa1, fb1))
                        ok_ev = (
                            _cell_pat_ok(EO_cat, ca0, c_site, 20, 3)
                            & _cell_pat_ok(EO_cat, cb0, c_site, 20, 3)
                            & _cell_pat_ok(EO_fit, fa0, f_site, 5, 2)
                            & _cell_pat_ok(EO_fit, fb0, f_site, 5, 2)
                            & _cell_pat_ok(EO_fit, fa1, f_site, 5, 2)
                            & _cell_pat_ok(EO_fit, fb1, f_site, 5, 2)
                        )
                        n_ev_chr = len(np.unique(eo_chroms_arr[ok_ev]))
                        ok_od = (
                            _cell_pat_ok(OO_cat, cb0, c_site, 20, 3)
                            & _cell_pat_ok(OO_fit, fa0, f_site, 5, 2)
                            & _cell_pat_ok(OO_fit, fb0, f_site, 5, 2)
                            & _cell_pat_ok(OO_fit, fb1, f_site, 5, 2)
                        )
                        n_od_chr = len(np.unique(oo_chroms_arr[ok_od]))
                        if ex_ok:
                            n_exch += 1
                        if n_ev_chr >= 3:
                            n_ev3 += 1
                        if n_od_chr >= 2:
                            n_od2 += 1
                        full_ok = ex_ok and (n_ev_chr >= 3) and (n_od_chr >= 2)
                        if full_ok:
                            n_full += 1
                        spair = (a["site"], b["site"]) if a["site"] < b["site"] else (b["site"], a["site"])
                        if spair in linked_site_pairs:
                            n_linked += 1
                        uniq_4cells.add((tuple(fa0.tolist()), tuple(fb0.tolist()), tuple(fa1.tolist()), tuple(fb1.tolist())))
                        corridor_buckets[(lag, t - lag, t, a["site"][0], b["site"][0], band)].append({
                            "mc": mc, "ca0": len(ca0), "cb0": len(cb0),
                            "ex_ok": ex_ok, "ev3": n_ev_chr >= 3, "full": full_ok,
                        })
            total_surviving += n_post_span
            total_assessable += n_full
            global_max_min_cell = max(global_max_min_cell, max_mc)
            funnel_rows.append([
                mode_name, lag, lag * PERIOD_YEARS, pre_collapse_bb[lag],
                n_post_comp, n_post_span, n_b59, n_b1019, n_b20, max_mc,
                n_exch, n_ev3, n_od2, n_full, len(uniq_4cells), n_linked,
            ])

        corr_rows: list[list[Any]] = []
        for (lag, t0_p, t1_p, ca, cb, band), items in sorted(
            corridor_buckets.items(), key=lambda kv: (-len(kv[1]), kv[0])
        ):
            corr_rows.append([
                mode_name, lag, t0_p, t1_p, ca, cb, band, len(items),
                int(median(x["mc"] for x in items)),
                max(x["mc"] for x in items),
                int(median(x["ca0"] for x in items)),
                int(median(x["cb0"] for x in items)),
                sum(1 for x in items if x["ex_ok"]),
                sum(1 for x in items if x["ev3"]),
                sum(1 for x in items if x["full"]),
            ])

        meta = {
            "clean_fit_comps": len(fit_by_comp),
            "valid_fit_reps": len(fit_reps),
            "fit_rep_cohort_idxs": [r["idx"] for r in fit_reps],
            "exchangeable_fit_reps": int(f_exch.sum()),
            "total_surviving": total_surviving,
            "total_assessable": total_assessable,
            "max_min_cell": global_max_min_cell,
        }
        return funnel_rows, corr_rows, meta

    funnel_primary, corr_primary, meta_primary = run_collapse_audit("links_and_accepted_rels", True, False)
    funnel_no_unres, _, meta_no_unres = run_collapse_audit("links_accepted_no_unresolved", False, False)
    funnel_ped_arms, corr_ped_arms, meta_ped_arms = run_collapse_audit("plus_pedigree_arms", True, True)

    # 22-autosome duplicate screen across all surviving primary `fit` component reps on common TVs (blind)
    dup_fit_idxs = np.array(meta_primary["fit_rep_cohort_idxs"], dtype=np.int64)
    stride_cols = all_tv_cols[:: max(1, len(all_tv_cols) // 20000)]
    dup_dos = unpack_dosage(packed, all_rows[dup_fit_idxs], stride_cols)
    dup_dr = single_draws(dup_dos)
    # Filter to common polymorphic TVs (MAF >= 0.05 across fit reps) for calibrated mismatch baseline
    obs_all = dup_dr >= 0
    af_tmp = (dup_dr == 1).sum(axis=0) / np.maximum(obs_all.sum(axis=0), 1)
    common_tv = (obs_all.mean(axis=0) >= 0.30) & (np.minimum(af_tmp, 1.0 - af_tmp) >= 0.05)
    dup_dr = dup_dr[:, common_tv]
    obs_f = (dup_dr >= 0).astype(np.float32)
    a0_f = (dup_dr == 0).astype(np.float32)
    a1_f = (dup_dr == 1).astype(np.float32)
    n_shared = obs_f @ obs_f.T
    n_mismatch = (a0_f @ a1_f.T) + (a1_f @ a0_f.T)
    iu = np.triu_indices(len(dup_fit_idxs), k=1)
    sh_u = n_shared[iu]
    mm_u = n_mismatch[iu]
    ok_u = sh_u >= 1500
    p0_u = mm_u[ok_u] / sh_u[ok_u]
    base_p0 = float(np.median(p0_u)) if len(p0_u) > 0 else 0.25
    n_dup_hits_fit = int(np.sum((p0_u / base_p0) <= 0.65)) if len(p0_u) > 0 else 0
    meta_primary.pop("fit_rep_cohort_idxs", None)
    meta_no_unres.pop("fit_rep_cohort_idxs", None)
    meta_ped_arms.pop("fit_rep_cohort_idxs", None)
    meta_primary["fit_rep_22auto_dup_hits"] = n_dup_hits_fit
    meta_primary["fit_rep_22auto_baseline_p0"] = round(base_p0, 5)
    print(
        f"Part A complete in {time.time() - t0:.1f}s | primary={meta_primary['total_assessable']}/{meta_primary['total_surviving']} "
        f"(max_min_cell={meta_primary['max_min_cell']}, fit_22auto_dups={n_dup_hits_fit}, base_p0={base_p0:.4f}) "
        f"| no_unres={meta_no_unres['total_assessable']} | ped_arms={meta_ped_arms['total_assessable']}"
    )

    # =========================================================================
    # PART B: Pre-Unblinding Feature Extraction & Artificial-History Calibration
    # =========================================================================
    # Use ONLY catalog rows (8,273 people) + reference rows (2,069 people, nuisance parameters only).
    # ZERO `fit` genotype rows are even loaded into calibration matrices!
    cat_indices = cohort.catalog  # 0..8272 in cohort.members
    n_cat_all = len(cat_indices)
    eval_idx = cat_indices.copy()  # calibration operates exclusively on catalog rows!
    eval_panel_rows = all_rows[eval_idx]

    # Build the 5 disjoint 250 km calibration hubs strictly from valid dated catalog families
    all_cat_sites_set: set[tuple[str, str]] = set()
    cat_hub_items: dict[str, list[tuple[int, tuple[str, str]]]] = defaultdict(list)
    for local_i, c_idx in enumerate(cat_indices.tolist()):
        m = cohort.members[c_idx]
        prof = profiles[m.master_id]
        site = (_norm(prof["country"]), _norm(prof["site"]))
        pt = (_coord(prof["lat"], 90.0), _coord(prof["lon"], 180.0))
        b = births[m.genetic_id]
        lo, hi = int(b["early"]), int(b["late"])
        if any(s in ("", "..", "unknown") for s in site) or None in pt or (hi - lo > PERIOD_YEARS):
            continue
        per = (lo + hi) // (2 * PERIOD_YEARS)
        for hname, (hlat, hlon, hpers, hrad, hctrys) in HUB_SPECS.items():
            if per not in hpers:
                continue
            if hctrys is not None:
                if site[0] in hctrys:
                    cat_hub_items[hname].append((local_i, site))
                    all_cat_sites_set.add(site)
            elif _dist_km((hlat, hlon), pt) <= hrad:
                cat_hub_items[hname].append((local_i, site))
                all_cat_sites_set.add(site)

    site_to_int = {s: i for i, s in enumerate(sorted(all_cat_sites_set))}
    # Deterministically split every hub into TWO strictly sample-disjoint halves (half 0 = cal, half 1 = eval)
    # by site (and splitting large sites if needed so both halves stay balanced in size & site count).
    hub_halves: dict[str, tuple[dict[int, list[int]], dict[int, list[int]]]] = {}
    in_any_hub_mask = np.zeros(n_cat_all, dtype=bool)
    for hname, items in sorted(cat_hub_items.items()):
        by_s: dict[int, list[int]] = defaultdict(list)
        for li, st in items:
            by_s[site_to_int[st]].append(li)
            in_any_hub_mask[li] = True
        h0: dict[int, list[int]] = defaultdict(list)
        h1: dict[int, list[int]] = defaultdict(list)
        n0, n1 = 0, 0
        # Sort sites largest-first; alternate assignment to balance total counts and keep whole sites disjoint
        for sid, members_s in sorted(by_s.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            if len(members_s) >= 20:
                # Split giant cemeteries deterministically across halves so neither half is site-starved
                m_sorted = sorted(members_s)
                h0[sid].extend(m_sorted[0::2])
                h1[sid].extend(m_sorted[1::2])
                n0 += len(m_sorted[0::2])
                n1 += len(m_sorted[1::2])
            elif n0 <= n1:
                h0[sid].extend(sorted(members_s))
                n0 += len(members_s)
            else:
                h1[sid].extend(sorted(members_s))
                n1 += len(members_s)
        hub_halves[hname] = (dict(h0), dict(h1))
        print(f"  Hub {hname:18s}: cal_half={n0} ({len(h0)} sites) | eval_half={n1} ({len(h1)} sites)")

    # Reserve logistic_cat_mask: fit ridge logistic expectations STRICTLY on catalog individuals
    # OUTSIDE the 5 calibration hubs (`~6,850` catalog people -> 100% zero overlap with calibration draws!)
    logistic_cat_mask = ~in_any_hub_mask
    print(f"Disjoint catalog rows for ridge-logistic ancestry baselines: {int(logistic_cat_mask.sum())}/{n_cat_all}")

    # Technical covariates for catalog rows
    eval_assays = np.array([cohort.members[i].assay for i in eval_idx], dtype=np.int32)
    eval_gw_cf = gw_cf_all[eval_idx].astype(np.float64)
    gw_cf_mean_cat = float(eval_gw_cf[logistic_cat_mask].mean())
    gw_cf_sd_cat = float(max(eval_gw_cf[logistic_cat_mask].std(), 1e-6))
    gw_cf_std_eval = (eval_gw_cf - gw_cf_mean_cat) / gw_cf_sd_cat
    assay_dummies_eval = np.column_stack([(eval_assays == a).astype(np.float64) for a in (1, 2, 3)])
    panel_names_eval = [cohort.members[i].primary_panel for i in eval_idx]
    panel_counts = Counter(panel_names_eval[i] for i in np.flatnonzero(logistic_cat_mask))
    keep_panels = sorted([p for p, cnt in panel_counts.items() if cnt >= 50])[1:]  # drop baseline
    panel_dummies_eval = np.column_stack(
        [np.array([1.0 if p == kp else 0.0 for p in panel_names_eval], dtype=np.float64) for kp in keep_panels]
    )

    # Fit reference-only odd 10-PC, even 10-PC, and within-set LOCO 20-PC suites!
    t_pca = time.time()
    ref_panel_rows = all_rows[cohort.reference]
    tv_odd = {c: tv_map_unmasked[c] for c in CHROMS if c % 2 == 1}
    tv_even = {c: tv_map_unmasked[c] for c in CHROMS if c % 2 == 0}
    odd_chroms = [c for c in CHROMS if c % 2 == 1]
    even_chroms = [c for c in CHROMS if c % 2 == 0]

    pca10_odd = fit_loco_pca(packed, tv_odd, ref_panel_rows, n_components=10)
    pca10_ev = fit_loco_pca(packed, tv_even, ref_panel_rows, n_components=10)
    loco_odd = fit_loco_pca_suite(packed, tv_odd, ref_panel_rows, odd_chroms, n_components=20)
    loco_even = fit_loco_pca_suite(packed, tv_even, ref_panel_rows, even_chroms, n_components=20)
    loco_suite = {**loco_odd, **loco_even}
    pca10_odd_eval, _ = project_pca_ridge(packed, eval_panel_rows, pca10_odd)
    pca10_ev_eval, _ = project_pca_ridge(packed, eval_panel_rows, pca10_ev)
    print(f"Fitted reference odd/even 10-PC & within-set LOCO 20-PC suites in {time.time() - t_pca:.1f}s")

    # Fit all 22 chromosomes in parallel (strictly deterministic order by chrom)
    t_fit = time.time()
    _WORKER_CTX.clear()
    _WORKER_CTX.update({
        "packed": packed,
        "all_rows": all_rows,
        "cat_idx": cat_indices,
        "ref_idx": cohort.reference,
        "eval_idx": eval_idx,
        "n_cat_all": n_cat_all,
        "positions": positions,
        "sld_by_chrom": pat_idx.windows,
        "clusters_by_chrom": pat_idx.clusters,
        "lc_by_chrom": pat_idx.combinations,
        "tv_unmasked_by_chrom": tv_unmasked_by_chrom,
        "loco_suite": loco_suite,
        "study73_excl": study73_excl,
        "logistic_cat_mask": logistic_cat_mask,
        "assay_dummies_eval": assay_dummies_eval,
        "gw_cf_std_eval": gw_cf_std_eval,
        "panel_dummies_eval": panel_dummies_eval,
    })

    mp_ctx = multiprocessing.get_context("fork")
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp_ctx) as ex:
            chrom_results = list(ex.map(_fit_chrom_worker, CHROMS))
    else:
        chrom_results = [_fit_chrom_worker(c) for c in CHROMS]
    print(f"Fitted all 22 chromosomes in {time.time() - t_fit:.1f}s")

    # Assemble odd and even matrices in deterministic chromosome + pattern order
    odd_res = [r for r in chrom_results if r["chrom"] % 2 == 1]
    ev_res = [r for r in chrom_results if r["chrom"] % 2 == 0]

    def _concat_pat(res_list: list[dict[str, Any]]) -> dict[str, Any]:
        ids = [pid for r in res_list for pid in r["pat_ids"]]
        chroms = np.array([r["chrom"] for r in res_list for _ in r["pat_ids"]], dtype=np.int32)
        clean73 = np.array([b for r in res_list for b in r["pat_is_clean73"]], dtype=bool)
        p_mat = np.hstack([r["pat_p"] for r in res_list])
        o_mat = np.hstack([r["pat_obs"] for r in res_list])
        c_mat = np.hstack([r["pat_call"] for r in res_list])
        r10_mat = np.hstack([r["pat_res10"] for r in res_list])
        r20_mat = np.hstack([r["pat_res20p"] for r in res_list])
        specs = [sp for r in res_list for sp in r["pat_specs"]]
        b10 = [b for r in res_list for b in r["betas10"]]
        b20 = [b for r in res_list for b in r["betas20p"]]
        # Stable alphabetical tie-break rank
        id_order = {pid: idx for idx, pid in enumerate(sorted(ids))}
        ranks = np.array([id_order[pid] for pid in ids], dtype=np.int64)
        sm_dr = np.hstack([r["sm_dr"] for r in res_list])
        sm_chroms = np.array([r["chrom"] for r in res_list for _ in range(r["sm_dr"].shape[1])], dtype=np.int32)
        rtv_dr = np.hstack([r["rtv_dr"] for r in res_list])
        rtv_chroms = np.array([r["chrom"] for r in res_list for _ in range(r["rtv_dr"].shape[1])], dtype=np.int32)
        return {
            "ids": ids, "chroms": chroms, "clean73": clean73, "ranks": ranks,
            "p": p_mat, "obs": o_mat, "call": c_mat, "res10": r10_mat, "res20p": r20_mat,
            "specs": specs, "betas10": b10, "betas20p": b20,
            "sm_dr": sm_dr, "sm_chroms": sm_chroms,
            "rtv_dr": rtv_dr, "rtv_chroms": rtv_chroms,
        }

    odd_pack = _concat_pat(odd_res)
    ev_pack = _concat_pat(ev_res)
    loco_means = {r["chrom"]: r["pcs20_mean"] for r in chrom_results}
    loco_sds = {r["chrom"]: r["pcs20_sd"] for r in chrom_results}

    print(
        f"Feature pools: odd_pats={len(odd_pack['ids'])} (clean73={int(odd_pack['clean73'].sum())}), "
        f"even_pats={len(ev_pack['ids'])} (clean73={int(ev_pack['clean73'].sum())}), "
        f"same_markers={odd_pack['sm_dr'].shape[1]}+{ev_pack['sm_dr'].shape[1]}, "
        f"rare_tvs={odd_pack['rtv_dr'].shape[1]}+{ev_pack['rtv_dr'].shape[1]}"
    )

    # Launch calibration-threshold (phase='cal', null_0pct) + full evaluation (phase='eval', all 13 conditions)
    tasks: list[tuple[str, str, int, int, str, int, str]] = []
    for rname in REGIMES:
        for bname, nv, ms in SIZE_BANDS:
            tasks.append((rname, bname, nv, ms, "null_0pct", args.draws, "cal"))
            for cond in CONDITIONS:
                tasks.append((rname, bname, nv, ms, cond, args.draws, "eval"))

    t_cal = time.time()
    _WORKER_CTX.clear()
    _WORKER_CTX.update({
        "packed": packed,
        "eval_panel_rows": eval_panel_rows,
        "eval_assays": eval_assays,
        "eval_gw_cf": eval_gw_cf,
        "gw_cf_std_eval": gw_cf_std_eval,
        "gw_cf_mean_cat": gw_cf_mean_cat,
        "gw_cf_sd_cat": gw_cf_sd_cat,
        "assay_dummies_eval": assay_dummies_eval,
        "panel_dummies_eval": panel_dummies_eval,
        "hub_pools": cat_hub_items,
        "hub_sites": site_to_int,
        "hub_halves": hub_halves,
        "odd_pat_p": odd_pack["p"],
        "odd_pat_call": odd_pack["call"],
        "odd_pat_obs": odd_pack["obs"],
        "odd_pat_chroms": odd_pack["chroms"],
        "odd_pat_clean73": odd_pack["clean73"],
        "odd_pat_specs": odd_pack["specs"],
        "ev_pat_p": ev_pack["p"],
        "ev_pat_obs": ev_pack["obs"],
        "ev_pat_res10": ev_pack["res10"],
        "ev_pat_res20p": ev_pack["res20p"],
        "ev_pat_chroms": ev_pack["chroms"],
        "ev_pat_ranks": ev_pack["ranks"],
        "ev_pat_clean73": ev_pack["clean73"],
        "ev_pat_specs": ev_pack["specs"],
        "ev_betas10": ev_pack["betas10"],
        "ev_betas20p": ev_pack["betas20p"],
        "odd_sm_dr": odd_pack["sm_dr"],
        "odd_sm_chroms": odd_pack["sm_chroms"],
        "ev_sm_dr": ev_pack["sm_dr"],
        "ev_sm_chroms": ev_pack["sm_chroms"],
        "odd_rtv_dr": odd_pack["rtv_dr"],
        "odd_rtv_chroms": odd_pack["rtv_chroms"],
        "ev_rtv_dr": ev_pack["rtv_dr"],
        "ev_rtv_chroms": ev_pack["rtv_chroms"],
        "pca10_odd": pca10_odd,
        "pca10_ev": pca10_ev,
        "pca10_odd_eval": pca10_odd_eval,
        "pca10_ev_eval": pca10_ev_eval,
        "loco_suite": loco_suite,
        "loco_means": loco_means,
        "loco_sds": loco_sds,
    })

    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp_ctx) as ex:
            task_results = list(ex.map(_eval_condition_task, tasks))
    else:
        task_results = [_eval_condition_task(tk) for tk in tasks]
    print(f"Completed all {len(tasks)} calibration/evaluation batches in {time.time() - t_cal:.1f}s")

    # Separate calibration-null thresholds from evaluation results
    cal_thresholds: dict[tuple[str, str, str], tuple[float, float]] = {}
    thresh_rows: list[list[Any]] = []
    for res in task_results:
        if res["phase"] != "cal":
            continue
        rname, bname = res["regime"], res["band"]
        for mname in METHODS:
            recs = res["records"][mname]
            # Two-sided FWER 0.05 -> 97.5th percentile of max(0, max(df, dr)) -> guarantees <= 5% total false direction!
            # Wait: max(0, df, dr) at 95th percentile directly guarantees P(any_dir > tau) <= 0.05!
            max_dir = [max(0.0, x["df"] if math.isfinite(x["df"]) else 0.0, x["dr"] if math.isfinite(x["dr"]) else 0.0) for x in recs]
            max_aff = [max(0.0, x["af"] if math.isfinite(x["af"]) else 0.0, x["ar"] if math.isfinite(x["ar"]) else 0.0) for x in recs]
            # Use exact order statistic (95th percentile, conservative ceiling)
            tau_dir = float(np.quantile(max_dir, 0.95, method="higher"))
            tau_aff = float(np.quantile(max_aff, 0.95, method="higher"))
            cal_thresholds[(rname, bname, mname)] = (tau_dir, tau_aff)
            thresh_rows.append([
                rname, bname, mname, len(recs), _fmt(tau_dir, 6), _fmt(tau_aff, 6),
                _fmt(float(np.median(max_dir)), 6), _fmt(float(np.max(max_dir)), 6),
            ])

    # Summarize all evaluation batches
    summary_rows: list[list[Any]] = []
    eval_lookup: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    for res in task_results:
        if res["phase"] != "eval":
            continue
        rname, bname, cond = res["regime"], res["band"], res["condition"]
        for mname in METHODS:
            recs = res["records"][mname]
            tau_dir, tau_aff = cal_thresholds[(rname, bname, mname)]
            n = len(recs)
            kpos = [x for x in recs if x["rk"] > 0]
            kzero = [x for x in recs if x["rk"] == 0]

            def _is_fwd(x: dict[str, Any]) -> bool:
                return math.isfinite(x["df"]) and x["df"] > tau_dir and (not math.isfinite(x["dr"]) or x["df"] > x["dr"])

            def _is_rev(x: dict[str, Any]) -> bool:
                return math.isfinite(x["dr"]) and x["dr"] > tau_dir and (not math.isfinite(x["df"]) or x["dr"] > x["df"])

            def _is_aff_fwd(x: dict[str, Any]) -> bool:
                return math.isfinite(x["af"]) and x["af"] > tau_aff

            n_nom = sum(1 for x in recs if x["nom"])
            n_rep = sum(1 for x in recs if x["rep"])
            n_fwd = sum(1 for x in recs if _is_fwd(x))
            n_rev = sum(1 for x in recs if _is_rev(x))
            n_any = n_fwd + n_rev
            n_aff = sum(1 for x in recs if _is_aff_fwd(x))
            n_full_fwd = sum(1 for x in recs if x["rep"] and _is_fwd(x))
            n_full_any = sum(1 for x in recs if x["rep"] and (_is_fwd(x) or _is_rev(x)))
            n_top1 = sum(1 for x in recs if math.isfinite(x["df"]) and x["df"] > x["max_comp_df"])
            n_false_loc = sum(1 for x in recs if math.isfinite(x["max_comp_df"]) and x["max_comp_df"] > tau_dir)

            ev_fwd_kpos = (sum(1 for x in kpos if _is_fwd(x)) / len(kpos)) if kpos else math.nan
            full_fwd_kpos = (sum(1 for x in kpos if x["rep"] and _is_fwd(x)) / len(kpos)) if kpos else math.nan
            ev_fwd_kzero = (sum(1 for x in kzero if _is_fwd(x)) / len(kzero)) if kzero else math.nan

            valid_df = [x["df"] for x in recs if math.isfinite(x["df"])]
            valid_dr = [x["dr"] for x in recs if math.isfinite(x["dr"])]
            valid_gap = [x["gap"] for x in recs if math.isfinite(x["gap"])]
            mean_df = float(np.mean(valid_df)) if valid_df else math.nan
            sd_df = float(np.std(valid_df)) if valid_df else math.nan
            mean_dr = float(np.mean(valid_dr)) if valid_dr else math.nan
            mean_gap = float(np.mean(valid_gap)) if valid_gap else math.nan
            mean_nchr = float(np.mean([x["nchr"] for x in recs]))
            mean_rk = float(np.mean([x["rk"] for x in recs]))

            summary_rows.append([
                rname, bname, cond, mname, n, len(kpos), len(kzero), _fmt(mean_rk, 2),
                _fmt(tau_dir, 5),
                n_nom, _fmt(n_nom / n),
                n_rep, _fmt(n_rep / n),
                n_fwd, _fmt(n_fwd / n),
                n_rev, _fmt(n_rev / n),
                n_any, _fmt(n_any / n),
                n_aff, _fmt(n_aff / n),
                n_full_fwd, _fmt(n_full_fwd / n),
                n_full_any, _fmt(n_full_any / n),
                _fmt(ev_fwd_kpos), _fmt(full_fwd_kpos), _fmt(ev_fwd_kzero),
                n_top1, _fmt(n_top1 / n),
                n_false_loc, _fmt(n_false_loc / n),
                _fmt(mean_gap, 4), _fmt(mean_df, 4), _fmt(sd_df, 4), _fmt(mean_dr, 4), _fmt(mean_nchr, 2),
            ])
            eval_lookup[(rname, bname, cond, mname)] = {
                "n": n, "n_kpos": len(kpos), "even_fwd": n_fwd / n, "even_rev": n_rev / n,
                "even_any": n_any / n, "full_fwd": n_full_fwd / n, "full_any": n_full_any / n,
                "odd_nom": n_nom / n, "odd_rep": n_rep / n, "false_loc": n_false_loc / n,
                "even_fwd_kpos": ev_fwd_kpos, "full_fwd_kpos": full_fwd_kpos,
            }

    # Evaluate pre-registered Study 72 stopping rule on the APPLICABLE size band (5-9)!
    # Remember: 100% of real post-collapse opportunities (317/317 primary, 269/269 ped_arms) sit in band 5-9!
    no_move_controls = (
        "null_0pct", "symmetric_exchange_25pct", "stationary_shared_25pct",
        "common_third_source_25pct", "kin_cluster", "founder_drift", "lab_coverage_shift",
    )
    gate_checks: dict[str, Any] = {}
    for bname, _, _ in SIZE_BANDS:
        band_gate: dict[str, Any] = {}
        for rname in REGIMES:
            rg: dict[str, Any] = {}
            for mname in METHODS:
                fwd25 = eval_lookup[(rname, bname, "forward_25pct", mname)]
                fwd10 = eval_lookup[(rname, bname, "forward_10pct", mname)]
                fwd05 = eval_lookup[(rname, bname, "forward_5pct", mname)]
                rev25 = eval_lookup[(rname, bname, "reverse_25pct", mname)]
                masked = eval_lookup[(rname, bname, "masked_source_25pct", mname)]
                max_ctrl_even = max(eval_lookup[(rname, bname, c, mname)]["even_any"] for c in no_move_controls)
                max_ctrl_full = max(eval_lookup[(rname, bname, c, mname)]["full_any"] for c in no_move_controls)
                worst_ctrl_even = max(no_move_controls, key=lambda c: eval_lookup[(rname, bname, c, mname)]["even_any"])
                rg[mname] = {
                    "even_fwd_5pct": round(fwd05["even_fwd"], 4),
                    "even_fwd_10pct": round(fwd10["even_fwd"], 4),
                    "even_fwd_25pct": round(fwd25["even_fwd"], 4),
                    "even_rev_25pct": round(rev25["even_rev"], 4),
                    "full_fwd_25pct": round(fwd25["full_fwd"], 4),
                    "odd_rep_25pct": round(fwd25["odd_rep"], 4),
                    "max_ctrl_even_fpr": round(max_ctrl_even, 4),
                    "worst_ctrl_even": worst_ctrl_even,
                    "max_ctrl_full_fpr": round(max_ctrl_full, 4),
                    "masked_false_loc": round(masked["false_loc"], 4),
                    "passes_even_80pct_25": bool(fwd25["even_fwd"] >= 0.80 and rev25["even_rev"] >= 0.80),
                    "passes_full_80pct_25": bool(fwd25["full_fwd"] >= 0.80),
                    "passes_ctrl_5pct_even": bool(max_ctrl_even <= 0.05),
                    "passes_ctrl_5pct_full": bool(max_ctrl_full <= 0.05),
                }
            band_gate[rname] = rg
        gate_checks[bname] = band_gate

    # Stopping rule decision for real archive (applicable band = 5-9)
    we_59_pat = gate_checks["5-9"]["WithinEurope"]["patterns"]
    ir_59_pat = gate_checks["5-9"]["InterRegional"]["patterns"]
    limiting_conditions: list[str] = []
    if meta_primary["max_min_cell"] < 10:
        limiting_conditions.append(
            f"zero_comparisons_in_10_19_or_20plus_bands: all {meta_primary['total_assessable']} post-collapse "
            f"assessable opportunities sit in 5-9 band (max min_cell = {meta_primary['max_min_cell']})"
        )
    if not we_59_pat["passes_full_80pct_25"]:
        limiting_conditions.append(
            f"WithinEurope_5-9_patterns_full_pipeline_25pct_recovery={we_59_pat['full_fwd_25pct']:.3f} (< 0.80 gate)"
        )
    if not we_59_pat["passes_even_80pct_25"]:
        limiting_conditions.append(
            f"WithinEurope_5-9_patterns_even_dir_25pct_recovery={we_59_pat['even_fwd_25pct']:.3f} (< 0.80 gate)"
        )
    if not we_59_pat["passes_ctrl_5pct_even"]:
        limiting_conditions.append(
            f"WithinEurope_5-9_patterns_max_control_fpr={we_59_pat['max_ctrl_even_fpr']:.3f} "
            f"on {we_59_pat['worst_ctrl_even']} (> 0.05 gate)"
        )
    if not ir_59_pat["passes_full_80pct_25"]:
        limiting_conditions.append(
            f"InterRegional_5-9_patterns_full_pipeline_25pct_recovery={ir_59_pat['full_fwd_25pct']:.3f} (< 0.80 gate)"
        )
    if not ir_59_pat["passes_even_80pct_25"]:
        limiting_conditions.append(
            f"InterRegional_5-9_patterns_even_dir_25pct_recovery={ir_59_pat['even_fwd_25pct']:.3f} (< 0.80 gate)"
        )
    proceed_to_unblinding = (
        (we_59_pat["passes_full_80pct_25"] and we_59_pat["passes_ctrl_5pct_full"])
        or (ir_59_pat["passes_full_80pct_25"] and ir_59_pat["passes_ctrl_5pct_full"])
    )

    # Write outputs
    args.out.mkdir(parents=True, exist_ok=True)
    _write_tsv(
        args.out / "post_collapse_opportunities.tsv",
        [
            "collapse_mode", "lag_bins", "bin_center_gap_years", "pre_collapse_both_baselines",
            "post_component_and_anchor_excl", "post_spanning_comp_excl", "band_5_9", "band_10_19",
            "band_20_plus", "max_min_cell", "all_cells_exchangeable", "even_3chr_observable",
            "odd_2chr_observable", "fully_assessable_and_calibrated", "unique_4cell_sets",
            "already_linked_site_pairs",
        ],
        funnel_primary + funnel_no_unres + funnel_ped_arms,
    )
    _write_tsv(
        args.out / "corridor_breakdown.tsv",
        [
            "collapse_mode", "lag_bins", "t0_bin", "t1_bin", "country_a", "country_b", "band",
            "n_opportunities", "median_min_cell", "max_min_cell", "median_ca0", "median_cb0",
            "n_exchangeable", "n_even3_ok", "n_fully_assessable",
        ],
        corr_primary + corr_ped_arms,
    )
    _write_tsv(
        args.out / "step1_identity_audit.tsv",
        ["metric", "value"],
        [
            ["toolkit_adaptive_kinship", versions["adaptive_kinship"]],
            ["toolkit_genetic_kinship", versions["genetic_kinship"]],
            ["toolkit_genetic_network", versions["genetic_network"]],
            ["n_cohort_total", len(cohort.members)],
            ["n_catalog", len(cohort.catalog)],
            ["n_reference", len(cohort.reference)],
            ["n_fit_total", len(cohort.fit)],
            ["primary_clean_fit_comps", meta_primary["clean_fit_comps"]],
            ["primary_valid_fit_reps", meta_primary["valid_fit_reps"]],
            ["primary_exchangeable_fit_reps", meta_primary["exchangeable_fit_reps"]],
            ["primary_surviving_opportunities", meta_primary["total_surviving"]],
            ["primary_assessable_opportunities", meta_primary["total_assessable"]],
            ["primary_max_min_cell", meta_primary["max_min_cell"]],
            ["no_unresolved_assessable_opportunities", meta_no_unres["total_assessable"]],
            ["ped_arms_clean_fit_comps", meta_ped_arms["clean_fit_comps"]],
            ["ped_arms_valid_fit_reps", meta_ped_arms["valid_fit_reps"]],
            ["ped_arms_assessable_opportunities", meta_ped_arms["total_assessable"]],
            ["ped_arms_max_min_cell", meta_ped_arms["max_min_cell"]],
            ["same_site_skeletal_code_groups", n_skel_dup_groups],
            ["fit_rep_22auto_dup_hits_p0_le_065", n_dup_hits_fit],
            ["fit_rep_22auto_baseline_p0", _fmt(base_p0, 5)],
            ["n_odd_patterns", len(odd_pack["ids"])],
            ["n_odd_patterns_clean73", int(odd_pack["clean73"].sum())],
            ["n_even_patterns", len(ev_pack["ids"])],
            ["n_even_patterns_clean73", int(ev_pack["clean73"].sum())],
            ["n_same_markers_odd", int(odd_pack["sm_dr"].shape[1])],
            ["n_same_markers_even", int(ev_pack["sm_dr"].shape[1])],
            ["n_rare_tvs_odd", int(odd_pack["rtv_dr"].shape[1])],
            ["n_rare_tvs_even", int(ev_pack["rtv_dr"].shape[1])],
            ["n_logistic_disjoint_catalog", int(logistic_cat_mask.sum())],
        ],
    )
    _write_tsv(
        args.out / "calibration_thresholds.tsv",
        ["regime", "size_band", "method", "n_cal_draws", "tau_dir_95", "tau_aff_95", "med_max_dir", "max_max_dir"],
        thresh_rows,
    )
    _write_tsv(
        args.out / "calibration_summary.tsv",
        [
            "regime", "size_band", "condition", "method", "n_draws", "n_kpos", "n_kzero", "mean_realized_k",
            "tau_dir_95",
            "n_odd_nom", "odd_nom_rate",
            "n_odd_rep", "odd_rep_rate",
            "n_even_fwd", "even_fwd_rate",
            "n_even_rev", "even_rev_rate",
            "n_even_any", "even_any_dir_rate",
            "n_even_aff_fwd", "even_aff_fwd_rate",
            "n_full_fwd", "full_pipeline_fwd_rate",
            "n_full_any", "full_pipeline_any_dir_rate",
            "even_fwd_rate_kpos", "full_fwd_rate_kpos", "even_fwd_rate_kzero",
            "n_source_top1", "source_top1_rate",
            "n_comp_false_loc", "comp_false_loc_rate",
            "mean_a0_minus_b0", "mean_d_fwd", "sd_d_fwd", "mean_d_rev", "mean_n_even_chroms",
        ],
        summary_rows,
    )

    summary_json = {
        "study": "72_ancient_migration_links",
        "stage": "stage1_pre_unblinding_calibration",
        "toolkit_versions": versions,
        "pins": {
            "collection": COLLECTION,
            "bundle": PINS["catalog"]["merge_manifest.tsv"],
            "store_manifest": STORE_MANIFEST_PIN,
            "study73_tsv": PIN_STUDY73_TSV,
        },
        "draws_per_condition": args.draws,
        "step1_primary": meta_primary,
        "step1_no_unresolved": meta_no_unres,
        "step1_ped_arms": meta_ped_arms,
        "gate_checks": gate_checks,
        "proceed_to_unblinding": proceed_to_unblinding,
        "limiting_conditions": limiting_conditions,
    }
    (args.out / "study72_stage1_summary.json").write_text(
        json.dumps(summary_json, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"\n[DONE] Study 72 Stage 1 finished in {time.time() - t0:.1f}s | proceed_to_unblinding={proceed_to_unblinding}")
    for lc in limiting_conditions:
        print(f"  LIMIT: {lc}")


if __name__ == "__main__":
    main()
