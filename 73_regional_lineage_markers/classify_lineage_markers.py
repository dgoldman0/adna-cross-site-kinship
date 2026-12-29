#!/usr/bin/env python3
"""Study 73: Classify all 3,204 rare-cluster haplotypes in atlas-catalog using two-copy EM.

Separates candidate post-LGM / Holocene regional autosomal lineage markers ("mini-Y"
candidates) from pericentromeric/structural/recombination-desert blocks, deep
Out-of-Africa or pre-LGM ancestral blocks, and pan-continental diffuse patterns, while
explicitly tagging pooled-<3%-reference ascertainment effects.

Strictly separates catalog discovery (8,273 people) from held-out fit+reference family
representatives (3,915 people; fit_only 1,853 sensitivity) and reproduces BIOGRAPHIES.md
deep_persistent counts (1,903 -> 1,537 Global; 1,386 -> 1,092 WestEurasia) as an internal
parity anchor.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
import json
import math
import multiprocessing
import os
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

# Allow importing pattern_atlas from --atlas-repo or PYTHONPATH
def _ensure_atlas_import(atlas_repo: Path | None) -> None:
    if atlas_repo is not None:
        p = str(atlas_repo.resolve())
        if p not in sys.path:
            sys.path.insert(0, p)


# Frozen input pins (matching Genetic Pattern Atlas BIOGRAPHIES.md)
STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
COLLECTION_PIN = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
BUNDLE_PINS = {
    "merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
    "markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
}

ERAS: tuple[tuple[str, float, float], ...] = (
    ("Paleo_Meso", -1e9, -6000.0),
    ("Neolithic_CA", -6000.0, -3000.0),
    ("Bronze_Age", -3000.0, -1000.0),
    ("Iron_Age", -1000.0, 0.0),
    ("Roman_LateAnt", 0.0, 500.0),
    ("Early_Med", 500.0, 1000.0),
    ("High_Late_Med", 1000.0, 1500.0),
    ("Post_Med", 1500.0, 2100.0),
)
N_ERAS = len(ERAS)

BIO_MACRO_REGIONS = ("WestEurasia", "EastEurasia_CentralAsia", "Americas", "Oceania", "Africa")
_WEST_EURASIA_PANELS = frozenset({
    "aegean_anatolia_ba", "anatolia_levant_early_neolithic", "balkans_adriatic_ia",
    "carpathian_migration", "central_europe_neolithic_ca", "central_europe_steppe_ba",
    "europe_paleo_meso", "iron_age_nw_europe", "jewish", "lake_sevan",
    "late_medieval_early_modern_europe", "medieval_mediterranean", "medieval_nw_europe",
    "mediterranean", "middle_east", "pontic_volga_steppe_ba", "punic_greek_med",
    "roman_anatolia", "roman_balkans", "roman_iberia", "roman_italy",
    "sarmatian_wielbark", "south_caucasus", "viking_scandinavia",
})
_EAST_EURASIA_PANELS = frozenset({
    "central_asia_bmac_steppe", "dulan", "east_asia_plains_ne_jp_kr", "east_asia_tibet_sw",
    "iron_age_kazakhstan", "kazakh_elite_nomads", "mainland_se_asia", "siberia_far_east",
    "south_asia_himalayas", "steppe_altai", "xinjiang", "xiongnu_mongolia",
})
_AFRICA_PANELS = frozenset({"maghreb_canaries", "nubia_kulubnarti", "sub_saharan_africa", "swahili_coast"})
_AMERICAS_PANELS = frozenset({"americas"})
_OCEANIA_PANELS = frozenset({"oceania_australia_ext", "oceania_isea", "pacific"})
_WEST_EUR_COUNTRIES = frozenset({"Germany", "Croatia", "Poland", "Ukraine", "Latvia"})

REGIONS_12: tuple[str, ...] = (
    "Europe_and_PonticSteppe",
    "Americas",
    "CentralAsia_Steppe_Xinjiang",
    "East_SE_Asia",
    "Anatolia_Aegean",
    "South_Caucasus",
    "Siberia_FarEast",
    "Oceania_Pacific_ISEA",
    "Levant_NearEast_Iran",
    "SubSaharan_Nubia_Swahili",
    "South_Asia_Himalayas",
    "North_Africa_Canaries",
)
REGION_TO_IDX = {r: i for i, r in enumerate(REGIONS_12)}
SSA_IDX = REGION_TO_IDX["SubSaharan_Nubia_Swahili"]
NAFR_IDX = REGION_TO_IDX["North_Africa_Canaries"]
EURO_IDX = REGION_TO_IDX["Europe_and_PonticSteppe"]

EURO_HORIZONS: tuple[str, ...] = (
    "Paleo_Meso_HG",
    "Neolithic_CA",
    "Steppe_BronzeAge",
    "IronAge_NW_Balkans",
    "Roman_Punic_Greek_Med",
    "Carpathian_Migration",
    "Slavic_Viking_Medieval_NW",
)
EURO_HORIZON_MAP = {
    "europe_paleo_meso": "Paleo_Meso_HG",
    "central_europe_neolithic_ca": "Neolithic_CA",
    "pontic_volga_steppe_ba": "Steppe_BronzeAge",
    "central_europe_steppe_ba": "Steppe_BronzeAge",
    "iron_age_nw_europe": "IronAge_NW_Balkans",
    "balkans_adriatic_ia": "IronAge_NW_Balkans",
    "sarmatian_wielbark": "IronAge_NW_Balkans",
    "roman_italy": "Roman_Punic_Greek_Med",
    "roman_iberia": "Roman_Punic_Greek_Med",
    "roman_balkans": "Roman_Punic_Greek_Med",
    "punic_greek_med": "Roman_Punic_Greek_Med",
    "mediterranean": "Roman_Punic_Greek_Med",
    "medieval_mediterranean": "Roman_Punic_Greek_Med",
    "carpathian_migration": "Carpathian_Migration",
    "slavic_period": "Slavic_Viking_Medieval_NW",
    "viking_scandinavia": "Slavic_Viking_Medieval_NW",
    "medieval_nw_europe": "Slavic_Viking_Medieval_NW",
    "late_medieval_early_modern_europe": "Slavic_Viking_Medieval_NW",
}

# GRCh37 centromere & heterochromatin gap intervals (bp, verified directly against markers.snp)
# Acrocentric chr13, 14, 15, 21, 22 begin on the proximal q-arm; start=0 marks proximal p/centromere.
GRCH37_CENTROMERE_GAPS: dict[int, tuple[int, int]] = {
    1: (121_300_000, 144_650_000),
    2: (92_150_000, 95_450_000),
    3: (90_400_000, 93_550_000),
    4: (49_050_000, 52_750_000),
    5: (46_250_000, 49_600_000),
    6: (58_750_000, 62_000_000),
    7: (57_800_000, 61_900_000),
    8: (43_750_000, 46_950_000),
    9: (39_100_000, 71_050_000),
    10: (39_100_000, 42_500_000),
    11: (51_500_000, 54_900_000),
    12: (34_800_000, 37_900_000),
    13: (0, 19_250_000),
    14: (0, 20_250_000),
    15: (0, 22_800_000),
    16: (35_200_000, 46_550_000),
    17: (22_150_000, 25_400_000),
    18: (15_200_000, 18_600_000),
    19: (24_450_000, 27_850_000),
    20: (26_300_000, 29_550_000),
    21: (0, 14_650_000),
    22: (0, 16_900_000),
}
CENTROMERE_BUFFER_BP = 3_000_000
CHR17Q21_INV = (43_500_000, 45_000_000)


def _era_index(ce: float) -> int:
    for i, (_, lo, hi) in enumerate(ERAS):
        if lo <= ce < hi:
            return i
    raise ValueError(f"Calendar date {ce} outside era bounds")


def _classify_bio_region(nets: list[str], owning_panel: str, country: str) -> int:
    candidates = list(nets)
    if owning_panel:
        candidates.extend(x.strip() for x in owning_panel.split(",") if x.strip())
    for n in candidates:
        if n in _AMERICAS_PANELS:
            return 2
        if n in _OCEANIA_PANELS:
            return 3
        if n in _AFRICA_PANELS:
            return 4
        if n in _EAST_EURASIA_PANELS:
            return 1
        if n in _WEST_EURASIA_PANELS:
            return 0
    if country in _WEST_EUR_COUNTRIES:
        return 0
    raise ValueError(f"Unmapped bio region: nets={nets}, owning_panel={owning_panel!r}, country={country!r}")


def _classify_region_12(owning_panel: str, country: str) -> int:
    op = owning_panel
    ctry = country
    if ctry in ("Israel", "Jordan", "Lebanon", "Syria", "Iraq", "Iran", "Yemen", "Saudi Arabia", "Oman", "UAE", "Palestine"):
        return REGION_TO_IDX["Levant_NearEast_Iran"]
    if ctry in ("Egypt", "Tunisia", "Morocco", "Algeria", "Libya", "Canary Islands") or "maghreb" in op:
        return REGION_TO_IDX["North_Africa_Canaries"]
    if ctry in ("Kenya", "Tanzania", "South Africa", "Botswana", "Cameroon", "Malawi", "Ethiopia", "Sudan", "Nigeria", "Mali", "Zambia", "Congo", "Uganda") or any(k in op for k in ("sub_saharan", "swahili", "nubia")):
        return REGION_TO_IDX["SubSaharan_Nubia_Swahili"]
    if ctry in ("Armenia", "Georgia", "Azerbaijan") or "Armenia_" in ctry or any(k in op for k in ("south_caucasus", "lake_sevan")):
        return REGION_TO_IDX["South_Caucasus"]
    if ctry == "Turkey" or "anatolia" in op:
        return REGION_TO_IDX["Anatolia_Aegean"]
    if ctry in ("India", "Pakistan", "Nepal", "Afghanistan", "Sri Lanka", "Bangladesh") or "south_asia" in op:
        return REGION_TO_IDX["South_Asia_Himalayas"]
    if ctry in ("China", "Japan", "Republic of Korea", "Taiwan", "Thailand", "Vietnam", "Laos", "Cambodia", "Myanmar", "Indonesia", "Philippines", "Malaysia") or any(k in op for k in ("east_asia", "mainland_se_asia", "dulan")):
        if "xinjiang" in op:
            return REGION_TO_IDX["CentralAsia_Steppe_Xinjiang"]
        if "oceania_isea" in op:
            return REGION_TO_IDX["Oceania_Pacific_ISEA"]
        return REGION_TO_IDX["East_SE_Asia"]
    if ctry in ("Kazakhstan", "Uzbekistan", "Turkmenistan", "Kyrgyzstan", "Tajikistan", "Mongolia") or "Kazakhstan_" in ctry or any(k in op for k in ("central_asia", "steppe_altai", "xinjiang", "kazakh", "xiongnu")):
        return REGION_TO_IDX["CentralAsia_Steppe_Xinjiang"]
    if "siberia_far_east" in op:
        return REGION_TO_IDX["Siberia_FarEast"]
    if "americas" in op or ctry in ("Argentina", "Colombia", "USA", "Dominican Republic", "Mexico", "Peru", "Brazil", "Cuba", "Bahamas", "Belize", "Bolivia", "Puerto Rico", "Chile", "Canada", "Venezuela", "Uruguay", "Haiti", "Panama", "Ecuador", "Guatemala", "Greenland"):
        return REGION_TO_IDX["Americas"]
    if any(k in op for k in ("oceania", "pacific")) or any(k in ctry for k in ("Guam", "Fiji", "Vanuatu", "Papua", "Mariana", "Australia", "Micronesia", "Tonga", "Solomon", "Polynesia", "Samoa", "New Zealand")):
        return REGION_TO_IDX["Oceania_Pacific_ISEA"]
    return REGION_TO_IDX["Europe_and_PonticSteppe"]


def _classify_euro_horizon(region12_idx: int, owning_panel: str, ce: float) -> int:
    if region12_idx != EURO_IDX:
        return -1
    for part in owning_panel.split(","):
        p = part.strip()
        if p in EURO_HORIZON_MAP:
            return EURO_HORIZONS.index(EURO_HORIZON_MAP[p])
    if ce < -6000.0:
        return EURO_HORIZONS.index("Paleo_Meso_HG")
    if ce < -3000.0:
        return EURO_HORIZONS.index("Neolithic_CA")
    if ce < -1000.0:
        return EURO_HORIZONS.index("Steppe_BronzeAge")
    if ce < 0.0:
        return EURO_HORIZONS.index("IronAge_NW_Balkans")
    if ce < 500.0:
        return EURO_HORIZONS.index("Roman_Punic_Greek_Med")
    return EURO_HORIZONS.index("Slavic_Viking_Medieval_NW")


def _load_genetic_map(markers_snp: Path) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Return {chrom: (bps_sorted, cms_sorted)} from GRCh37 markers.snp."""
    by_chr_bp: dict[int, list[int]] = defaultdict(list)
    by_chr_cm: dict[int, list[float]] = defaultdict(list)
    with open(markers_snp, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.split()
            ch = int(parts[1])
            if 1 <= ch <= 22:
                by_chr_cm[ch].append(float(parts[2]) * 100.0)
                by_chr_bp[ch].append(int(parts[3]))
    return {
        ch: (np.array(by_chr_bp[ch], dtype=np.int64), np.array(by_chr_cm[ch], dtype=np.float64))
        for ch in range(1, 23)
    }


def _local_cm_per_mb(bps_map: np.ndarray, cms_map: np.ndarray, bp_start: int, bp_end: int) -> float:
    mid = 0.5 * (bp_start + bp_end)
    lo_bp = max(float(bps_map[0]), mid - 1_000_000.0)
    hi_bp = min(float(bps_map[-1]), mid + 1_000_000.0)
    if hi_bp <= lo_bp:
        return 0.0
    cm_lo = float(np.interp(lo_bp, bps_map, cms_map))
    cm_hi = float(np.interp(hi_bp, bps_map, cms_map))
    return (cm_hi - cm_lo) / ((hi_bp - lo_bp) / 1e6)


def _em_freq_subset(draws: np.ndarray, base_model: Any, alpha_pi: float = 0.25) -> np.ndarray:
    """Exact frozen-theta two-copy EM frequency matching audits/biographies.py:_em_era_freq."""
    from pattern_atlas.models.recognition import _run_two_copy_em

    s = base_model.n_states
    if len(draws) == 0 or not (draws >= 0).any():
        return np.zeros(s - 1, dtype=np.float64)
    prior_pi = np.full(s, 1e-4, dtype=np.float64)
    prior_pi[0] = 1.0 - 1e-4 * (s - 1)
    init_pi = np.full(s, 0.05 / max(s - 1, 1), dtype=np.float64)
    init_pi[0] = 0.95
    mod, _, _ = _run_two_copy_em(
        draws,
        theta_init=base_model.theta,
        pi_init=init_pi,
        p_bg_prior=base_model.theta[0],
        error=base_model.error,
        n_iter=15,
        update_theta=False,
        update_bg=False,
        pi_prior=prior_pi,
        alpha_pi=alpha_pi,
    )
    return mod.pi[1:]


@dataclass
class StudyState:
    packed: np.ndarray
    all_rows: np.ndarray
    cat_idx: np.ndarray
    held_all_idx: np.ndarray
    fit_only_idx: np.ndarray
    mean_ce: np.ndarray
    era_id: np.ndarray
    bio_reg_id: np.ndarray
    reg12_id: np.ndarray
    euro_hor_id: np.ndarray
    countries: list[str]
    sites: list[str]
    master_ids: list[str]
    clusters_by_chrom: dict[int, list[Any]]
    gmap: dict[int, tuple[np.ndarray, np.ndarray]]


_STATE: StudyState | None = None


def _run_chrom(chrom: int) -> list[dict[str, Any]]:
    from pattern_atlas.adapters.discovery import unpack_dosage
    from pattern_atlas.models.recognition import (
        fit_rare_cluster,
        polarize_minor_draws,
        two_copy_carrier_posterior,
    )
    from pattern_atlas.models.short_ld import single_draws

    st = _STATE
    assert st is not None
    clusters = st.clusters_by_chrom[chrom]
    if not clusters:
        return []

    n_all = len(st.all_rows)
    unique_cols = sorted({int(c) for cl in clusters for c in cl.cols.tolist()})
    col_to_u = {c: i for i, c in enumerate(unique_cols)}
    raw_all = single_draws(unpack_dosage(st.packed, st.all_rows, np.array(unique_cols, dtype=np.int64)))

    bps_map, cms_map = st.gmap[chrom]
    cen_lo, cen_hi = GRCH37_CENTROMERE_GAPS[chrom]

    # Precompute subsets for exact two-copy EM
    splits = {
        "catalog": st.cat_idx,
        "heldout_all": st.held_all_idx,
        "fit_only": st.fit_only_idx,
    }
    # Bio era subsets (Global & WestEurasia) for exact biographies.json deep_persistent parity
    bio_era_subs: dict[tuple[str, str], list[np.ndarray]] = {}
    for sname, sidx in (("catalog", st.cat_idx), ("heldout_all", st.held_all_idx)):
        bio_era_subs[("Global", sname)] = [sidx[st.era_id[sidx] == e] for e in range(N_ERAS)]
        we = sidx[st.bio_reg_id[sidx] == 0]
        bio_era_subs[("WestEurasia", sname)] = [we[st.era_id[we] == e] for e in range(N_ERAS)]

    # 12-region subsets for catalog, heldout_all, fit_only
    reg12_subs: dict[str, list[np.ndarray]] = {}
    reg12_rest: dict[str, list[np.ndarray]] = {}
    for sname, sidx in splits.items():
        reg12_subs[sname] = [sidx[st.reg12_id[sidx] == r] for r in range(len(REGIONS_12))]
        reg12_rest[sname] = [sidx[st.reg12_id[sidx] != r] for r in range(len(REGIONS_12))]

    # European 7-horizon subsets
    eh_subs: dict[str, list[np.ndarray]] = {}
    eh_rest: dict[str, list[np.ndarray]] = {}
    for sname in ("catalog", "heldout_all"):
        sidx = splits[sname]
        euro_s = sidx[st.reg12_id[sidx] == EURO_IDX]
        eh_subs[sname] = [euro_s[st.euro_hor_id[euro_s] == h] for h in range(len(EURO_HORIZONS))]
        eh_rest[sname] = [euro_s[st.euro_hor_id[euro_s] != h] for h in range(len(EURO_HORIZONS))]

    # Pre-LGM (< -18,000 BCE) masks
    pre_lgm_cat = st.cat_idx[st.mean_ce[st.cat_idx] < -18_000.0]
    pre_lgm_held = st.held_all_idx[st.mean_ce[st.held_all_idx] < -18_000.0]

    rows: list[dict[str, Any]] = []

    for cl in clusters:
        u_idx = np.array([col_to_u[int(c)] for c in cl.cols.tolist()], dtype=np.int64)
        draws_all = polarize_minor_draws(raw_all[:, u_idx], cl.minor_draws)
        mod = fit_rare_cluster(draws_all[st.cat_idx], cl.p_ref_minor, max_k=2)
        p_carry = two_copy_carrier_posterior(draws_all, mod)  # (N_all, K)
        n_minor = (draws_all == 1).sum(axis=1)
        k_haps = mod.n_states - 1

        bp_start = int(cl.bps[0])
        bp_end = int(cl.bps[-1])
        span_bp = max(0, bp_end - bp_start)
        span_cm = float(cl.span_cm)
        local_rate = _local_cm_per_mb(bps_map, cms_map, bp_start, bp_end)
        cluster_rate = (span_cm / (span_bp / 1e6)) if span_bp > 0 else local_rate

        # Step A flags (map-only, independent of carrier data)
        flag_pericentromeric = bool(
            (bp_end >= max(0, cen_lo - CENTROMERE_BUFFER_BP)) and (bp_start <= cen_hi + CENTROMERE_BUFFER_BP)
        )
        flag_known_inversion = bool(chrom == 17 and bp_end >= CHR17Q21_INV[0] and bp_start <= CHR17Q21_INV[1])
        flag_recomb_desert = bool(local_rate < 0.20 or (span_bp >= 500_000 and cluster_rate < 0.25))

        ref_mafs = np.asarray(cl.p_ref_minor, dtype=np.float64)
        ref_max_maf = float(ref_mafs.max())
        ref_med_maf = float(np.median(ref_mafs))

        # Era EM for exact biographies.json deep_persistent parity
        bio_era_em: dict[tuple[str, str], np.ndarray] = {}
        for key, esubs in bio_era_subs.items():
            mat = np.zeros((N_ERAS, k_haps), dtype=np.float64)
            for e in range(N_ERAS):
                mat[e] = _em_freq_subset(draws_all[esubs[e]], mod)
            bio_era_em[key] = mat

        # 12-region EM frequencies (in-region & rest-of-world) for catalog, heldout_all, fit_only
        reg_em_in: dict[str, np.ndarray] = {}
        reg_em_out: dict[str, np.ndarray] = {}
        for sname in ("catalog", "heldout_all", "fit_only"):
            m_in = np.zeros((len(REGIONS_12), k_haps), dtype=np.float64)
            m_out = np.zeros((len(REGIONS_12), k_haps), dtype=np.float64)
            for r in range(len(REGIONS_12)):
                m_in[r] = _em_freq_subset(draws_all[reg12_subs[sname][r]], mod)
                m_out[r] = _em_freq_subset(draws_all[reg12_rest[sname][r]], mod)
            reg_em_in[sname] = m_in
            reg_em_out[sname] = m_out

        # European 7-horizon EM frequencies
        eh_em_in: dict[str, np.ndarray] = {}
        eh_em_out: dict[str, np.ndarray] = {}
        for sname in ("catalog", "heldout_all"):
            m_in = np.zeros((len(EURO_HORIZONS), k_haps), dtype=np.float64)
            m_out = np.zeros((len(EURO_HORIZONS), k_haps), dtype=np.float64)
            for h in range(len(EURO_HORIZONS)):
                m_in[h] = _em_freq_subset(draws_all[eh_subs[sname][h]], mod)
                m_out[h] = _em_freq_subset(draws_all[eh_rest[sname][h]], mod)
            eh_em_in[sname] = m_in
            eh_em_out[sname] = m_out

        for k in range(k_haps):
            pk = np.nan_to_num(p_carry[:, k], nan=0.0)
            cat_conf = st.cat_idx[pk[st.cat_idx] >= 0.80]
            held_conf = st.held_all_idx[pk[st.held_all_idx] >= 0.80]
            fit_conf = st.fit_only_idx[pk[st.fit_only_idx] >= 0.80]

            cat_exp_chroms = round(float(2.0 * np.nansum(p_carry[st.cat_idx, k])), 2)
            held_exp_chroms = round(float(2.0 * np.nansum(p_carry[st.held_all_idx, k])), 2)

            # Exact biographies.py deep_persistent replication check
            def _span(idxs: np.ndarray) -> float | None:
                if len(idxs) == 0:
                    return None
                ds = st.mean_ce[idxs]
                return round(float(ds.max() - ds.min()), 1)

            cat_span_yr = _span(cat_conf)
            held_span_yr = _span(held_conf)
            bio_eligible = (cat_exp_chroms >= 10.0 and held_exp_chroms >= 5.0)

            def _dp_flags(scope: str) -> tuple[bool, bool]:
                if not bio_eligible:
                    return False, False
                ec = [round(float(x), 6) for x in bio_era_em[(scope, "catalog")][:, k]]
                eh = [round(float(x), 6) for x in bio_era_em[(scope, "heldout_all")][:, k]]
                early_c = max(ec[0], ec[1])
                med_c = max(ec[5], ec[6])
                early_h = max(eh[0], eh[1])
                med_h = max(eh[5], eh[6])
                nom = bool(early_c >= 0.01 and med_c >= 0.01 and cat_span_yr is not None and cat_span_yr >= 6000.0)
                rep = bool(nom and early_h >= 0.005 and med_h >= 0.005 and held_span_yr is not None and held_span_yr >= 4500.0)
                return nom, rep

            dp_glob_nom, dp_glob_rep = _dp_flags("Global")
            dp_we_nom, dp_we_rep = _dp_flags("WestEurasia")

            # Per-region confident carrier counts (catalog, heldout_all, fit_only)
            cat_r_conf = np.bincount(st.reg12_id[cat_conf], minlength=len(REGIONS_12))
            held_r_conf = np.bincount(st.reg12_id[held_conf], minlength=len(REGIONS_12))
            fit_r_conf = np.bincount(st.reg12_id[fit_conf], minlength=len(REGIONS_12))

            # Step B flags: Out-of-Africa shared & Pre-LGM (< -18,000 BCE)
            pi_cat_ssa = float(reg_em_in["catalog"][SSA_IDX, k])
            pi_cat_nonssa = float(reg_em_out["catalog"][SSA_IDX, k])
            n_cat_ssa_conf = int(cat_r_conf[SSA_IDX])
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

            # Identify peak region on catalog (among regions meeting min confident carrier floor)
            best_r = -1
            best_pi_cat = -1.0
            for r in range(len(REGIONS_12)):
                min_c = 2 if r == NAFR_IDX else 3
                if int(cat_r_conf[r]) >= min_c:
                    pi_r = float(reg_em_in["catalog"][r, k])
                    if pi_r > best_pi_cat:
                        best_pi_cat = pi_r
                        best_r = r
            if best_r == -1:
                # Fallback descriptive peak region (max EM freq on catalog)
                best_r = int(np.argmax(reg_em_in["catalog"][:, k]))
                best_pi_cat = float(reg_em_in["catalog"][best_r, k])

            pi_cat_rest = float(reg_em_out["catalog"][best_r, k])
            enrich_cat = best_pi_cat / max(pi_cat_rest, 1e-4)
            share_cat = int(cat_r_conf[best_r]) / max(len(cat_conf), 1)

            pi_held_peak = float(reg_em_in["heldout_all"][best_r, k])
            pi_held_rest = float(reg_em_out["heldout_all"][best_r, k])
            enrich_held = pi_held_peak / max(pi_held_rest, 1e-4)
            share_held = int(held_r_conf[best_r]) / max(len(held_conf), 1)

            pi_fit_peak = float(reg_em_in["fit_only"][best_r, k])
            pi_fit_rest = float(reg_em_out["fit_only"][best_r, k])
            enrich_fit = pi_fit_peak / max(pi_fit_rest, 1e-4)

            # Step A -> B -> C Primary Class Assignment
            is_structural = flag_pericentromeric or flag_known_inversion or flag_recomb_desert
            is_ooa_prelgm = flag_ooa_shared or flag_pre_lgm_cat

            min_cat_global = 2 if best_r == NAFR_IDX else 3
            powered_step_c = bio_eligible and (len(cat_conf) >= min_cat_global)

            cat_regional_nom = False
            if powered_step_c:
                min_r_c = 2 if best_r == NAFR_IDX else 3
                if int(cat_r_conf[best_r]) >= min_r_c and best_pi_cat >= 0.01:
                    if enrich_cat >= 5.0 or (best_r == EURO_IDX and share_cat >= 0.80 and enrich_cat >= 3.0):
                        cat_regional_nom = True

            held_regional_rep = False
            if cat_regional_nom:
                min_r_h = 1 if best_r == NAFR_IDX else 2
                if int(held_r_conf[best_r]) >= min_r_h and pi_held_peak >= 0.005:
                    if enrich_held >= 2.5 or (best_r == EURO_IDX and share_held >= 0.65):
                        held_regional_rep = True

            # Held-out carriers inside peak region for regional temporal span
            held_in_reg = held_conf[st.reg12_id[held_conf] == best_r]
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
                    cl.n_markers >= 3
                    and len(pre_held_m2) == 0
                    and (
                        (held_reg_span_yr is not None and held_reg_span_yr >= 2000.0)
                        or (held_span_yr is not None and held_span_yr >= 2000.0)
                        or dp_glob_rep
                    )
                )
                tier = "tier1_mini_y" if is_tier1 else "tier2_regional"

            # Secondary within-Europe horizon classification if peak region is Europe
            euro_top_horizon = ""
            euro_hor_enrich_cat = 0.0
            euro_hor_enrich_held = 0.0
            if best_r == EURO_IDX:
                cat_e_conf = cat_conf[st.reg12_id[cat_conf] == EURO_IDX]
                eh_counts = np.bincount(st.euro_hor_id[cat_e_conf], minlength=len(EURO_HORIZONS)) if len(cat_e_conf) else np.zeros(len(EURO_HORIZONS), dtype=int)
                best_h = -1
                best_h_rat = 0.0
                for h in range(len(EURO_HORIZONS)):
                    if int(eh_counts[h]) >= 3:
                        rat = float(eh_em_in["catalog"][h, k]) / max(float(eh_em_out["catalog"][h, k]), 1e-4)
                        if rat > best_h_rat:
                            best_h_rat = rat
                            best_h = h
                if best_h != -1:
                    euro_top_horizon = EURO_HORIZONS[best_h]
                    euro_hor_enrich_cat = best_h_rat
                    euro_hor_enrich_held = float(eh_em_in["heldout_all"][best_h, k]) / max(float(eh_em_out["heldout_all"][best_h, k]), 1e-4)

            ascertainment_class = "regionally_common_pooled_rare" if best_pi_cat >= 0.05 else "regionally_rare"

            # Earliest & latest held-out carriers (globally and within peak region)
            def _end_carriers(idxs: np.ndarray) -> tuple[str, float | None, str, str, float | None, str]:
                if len(idxs) == 0:
                    return "", None, "", "", None, ""
                ord_i = idxs[np.argsort(st.mean_ce[idxs], kind="mergesort")]
                i0, i1 = int(ord_i[0]), int(ord_i[-1])
                return (
                    st.master_ids[i0], round(float(st.mean_ce[i0]), 1), st.countries[i0],
                    st.master_ids[i1], round(float(st.mean_ce[i1]), 1), st.countries[i1],
                )

            h_e_id, h_e_ce, h_e_ctry, h_l_id, h_l_ce, h_l_ctry = _end_carriers(held_conf)
            hr_e_id, hr_e_ce, hr_e_ctry, hr_l_id, hr_l_ce, hr_l_ctry = _end_carriers(held_in_reg)
            c_e_id, c_e_ce, c_e_ctry, c_l_id, c_l_ce, c_l_ctry = _end_carriers(cat_conf)

            # Top 3 held-out countries
            top_h_ctry = ";".join(
                f"{c}:{v}" for c, v in Counter(st.countries[int(i)] for i in held_conf.tolist()).most_common(4)
            )
            top_c_ctry = ";".join(
                f"{c}:{v}" for c, v in Counter(st.countries[int(i)] for i in cat_conf.tolist()).most_common(4)
            )

            rows.append({
                "hap_id": f"{cl.cluster_id}:h{k + 1}",
                "cluster_id": cl.cluster_id,
                "chrom": chrom,
                "bp_start": bp_start,
                "bp_end": bp_end,
                "span_bp": span_bp,
                "span_cm": round(span_cm, 5),
                "n_markers": int(cl.n_markers),
                "k_in_cluster": int(k_haps),
                "local_cm_per_mb": round(local_rate, 4),
                "cluster_cm_per_mb": round(cluster_rate, 4),
                "ref_max_maf": round(ref_max_maf, 5),
                "ref_median_maf": round(ref_med_maf, 5),
                "primary_class": primary_class,
                "regional_tier": tier,
                "peak_region": REGIONS_12[best_r],
                "ascertainment_class": ascertainment_class,
                "flag_pericentromeric": int(flag_pericentromeric),
                "flag_known_inversion": int(flag_known_inversion),
                "flag_recomb_desert": int(flag_recomb_desert),
                "flag_ooa_shared": int(flag_ooa_shared),
                "flag_pre_lgm_cat": int(flag_pre_lgm_cat),
                "flag_pre_lgm_held": int(flag_pre_lgm_held),
                "n_pre_lgm_cat_m2": int(len(pre_cat_m2)),
                "n_pre_lgm_held_m2": int(len(pre_held_m2)),
                "bio_deep_persistent_global_nom": int(dp_glob_nom),
                "bio_deep_persistent_global_rep": int(dp_glob_rep),
                "bio_deep_persistent_we_nom": int(dp_we_nom),
                "bio_deep_persistent_we_rep": int(dp_we_rep),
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
                "cat_span_yr": cat_span_yr if cat_span_yr is not None else "",
                "held_span_yr": held_span_yr if held_span_yr is not None else "",
                "held_peak_region_span_yr": held_reg_span_yr if held_reg_span_yr is not None else "",
                "cat_earliest": f"{c_e_id}|{c_e_ctry}|{c_e_ce}" if c_e_id else "",
                "cat_latest": f"{c_l_id}|{c_l_ctry}|{c_l_ce}" if c_l_id else "",
                "held_earliest": f"{h_e_id}|{h_e_ctry}|{h_e_ce}" if h_e_id else "",
                "held_latest": f"{h_l_id}|{h_l_ctry}|{h_l_ce}" if h_l_id else "",
                "held_reg_earliest": f"{hr_e_id}|{hr_e_ctry}|{hr_e_ce}" if hr_e_id else "",
                "held_reg_latest": f"{hr_l_id}|{hr_l_ctry}|{hr_l_ce}" if hr_l_id else "",
                "cat_top_countries": top_c_ctry,
                "held_top_countries": top_h_ctry,
                "euro_top_horizon": euro_top_horizon,
                "euro_hor_enrich_cat": round(euro_hor_enrich_cat, 2) if euro_top_horizon else "",
                "euro_hor_enrich_held": round(euro_hor_enrich_held, 2) if euro_top_horizon else "",
            })

    return rows


def _parallel(fn: Any, items: list[int], workers: int) -> list[Any]:
    if workers <= 1:
        return [fn(x) for x in items]
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        return list(ex.map(fn, items))


def main() -> None:
    global _STATE
    ap = argparse.ArgumentParser(description="Study 73: Global regional autosomal lineage marker classifier")
    ap.add_argument("--store", type=Path, required=True, help="Frozen atlas-catalog store directory")
    ap.add_argument("--panel-dir", type=Path, required=True, help="Verified 45-panel genotype bundle directory")
    ap.add_argument("--release-dir", type=Path, required=True, help="Verified genetic-networks release directory")
    ap.add_argument("--atlas-repo", type=Path, default=None, help="Optional path to genetic-pattern-atlas repo")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for TSVs and JSON summary")
    ap.add_argument("--workers", type=int, default=8, help="Parallel chromosome workers (1..16)")
    args = ap.parse_args()

    if not 1 <= args.workers <= 16:
        raise ValueError("Expected --workers in 1..16")

    _ensure_atlas_import(args.atlas_repo)

    from pattern_atlas import AtlasStore, __version__ as atlas_ver
    from pattern_atlas.adapters.discovery import file_sha256, load_packed_panel, read_intervals, toolkit_versions
    from pattern_atlas.builders.partition import build_catalog_partition
    from pattern_atlas.builders.populate import CHROMS, COLLECTION, check_partition, representative_rows
    from pattern_atlas.models.recognition import extract_rare_clusters

    t0 = time.time()
    tk_vers = toolkit_versions()
    print(f"[0.0s] Study 73 starting | pattern_atlas={atlas_ver} | toolkit={tk_vers} | numpy={np.__version__}", flush=True)

    # Verify frozen input digests
    store_sha = file_sha256(args.store / "manifest.json")
    if store_sha != STORE_MANIFEST_PIN:
        raise ValueError(f"Store manifest mismatch: {store_sha} != {STORE_MANIFEST_PIN}")
    input_digests: list[tuple[str, str, str]] = [
        ("atlas_catalog_manifest", "manifest.json", store_sha),
        ("genetic_networks_collection", COLLECTION_PIN, COLLECTION_PIN),
    ]
    for fname, expected in BUNDLE_PINS.items():
        got = file_sha256(args.panel_dir / fname)
        if got != expected:
            raise ValueError(f"Bundle input mismatch for {fname}: {got} != {expected}")
        input_digests.append((f"bundle_{fname}", fname, got))

    print(f"[{time.time()-t0:.1f}s] Loading AtlasStore, partition, release dates, and panel.npz...", flush=True)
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
    packed, roster, _ = load_packed_panel(args.panel_dir)
    gmap = _load_genetic_map(args.panel_dir / "markers.snp")

    roles = plan["roles"]
    cat_entries = roles["catalog"]
    ref_entries = roles["reference"]
    fit_entries = roles["fit"]
    all_entries = cat_entries + ref_entries + fit_entries
    n_cat, n_ref, n_fit = len(cat_entries), len(ref_entries), len(fit_entries)
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)

    pid_to_all = {r[5]: i for i, r in enumerate(all_entries)}
    cat_idx = np.arange(0, n_cat, dtype=np.int64)
    ref_reps = representative_rows(ref_entries)
    fit_reps = representative_rows(fit_entries)
    ref_rep_idx = np.array([pid_to_all[r[5]] for r in ref_reps], dtype=np.int64)
    fit_only_idx = np.array([pid_to_all[r[5]] for r in fit_reps], dtype=np.int64)
    held_all_idx = np.r_[ref_rep_idx, fit_only_idx]

    mean_ce = np.empty(len(all_entries), dtype=np.float64)
    era_id = np.empty(len(all_entries), dtype=np.int8)
    bio_reg_id = np.empty(len(all_entries), dtype=np.int8)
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
        nets = list(p_meta.get("source_networks") or [])
        mean_ce[i] = ce
        era_id[i] = _era_index(ce)
        bio_reg_id[i] = _classify_bio_region(nets, op, ctry)
        r12 = _classify_region_12(op, ctry)
        reg12_id[i] = r12
        euro_hor_id[i] = _classify_euro_horizon(r12, op, ce)
        countries.append(ctry)
        sites.append(site)
        master_ids.append(pid)

    clusters = extract_rare_clusters(store)
    clusters_by_chrom: dict[int, list[Any]] = {c: [] for c in CHROMS}
    for cl in clusters:
        clusters_by_chrom[cl.chrom].append(cl)

    _STATE = StudyState(
        packed=packed, all_rows=all_rows, cat_idx=cat_idx, held_all_idx=held_all_idx,
        fit_only_idx=fit_only_idx, mean_ce=mean_ce, era_id=era_id, bio_reg_id=bio_reg_id,
        reg12_id=reg12_id, euro_hor_id=euro_hor_id, countries=countries, sites=sites,
        master_ids=master_ids, clusters_by_chrom=clusters_by_chrom, gmap=gmap,
    )

    print(f"[{time.time()-t0:.1f}s] Scoring {len(clusters)} rare clusters across 22 autosomes ({args.workers} workers)...", flush=True)
    chrom_results = _parallel(_run_chrom, list(CHROMS), args.workers)
    _STATE = None

    all_rows_out = [row for chunk in chrom_results for row in chunk]
    all_rows_out.sort(key=lambda r: (r["chrom"], r["bp_start"], r["hap_id"]))

    # Verify exact biographies.json parity anchor
    n_total = len(all_rows_out)
    dp_g_nom = sum(r["bio_deep_persistent_global_nom"] for r in all_rows_out)
    dp_g_rep = sum(r["bio_deep_persistent_global_rep"] for r in all_rows_out)
    dp_w_nom = sum(r["bio_deep_persistent_we_nom"] for r in all_rows_out)
    dp_w_rep = sum(r["bio_deep_persistent_we_rep"] for r in all_rows_out)
    print(
        f"[{time.time()-t0:.1f}s] Parity check: total={n_total} (exp 3204) | "
        f"Global deep_persistent={dp_g_nom}->{dp_g_rep} (exp 1903->1537) | "
        f"WE deep_persistent={dp_w_nom}->{dp_w_rep} (exp 1386->1092)",
        flush=True,
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Write inputs.tsv
    with open(args.out_dir / "inputs.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["input_key", "artifact_name", "sha256"])
        for row in input_digests:
            w.writerow(row)

    # 2. Write all_rare_haplotypes.tsv
    cols = list(all_rows_out[0].keys())
    with open(args.out_dir / "all_rare_haplotypes.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(all_rows_out)

    # 3. Write regional_mini_y_catalog.tsv (replicated regional_lineage_marker rows, sorted by region, tier, markers, heldout enrichment)
    reg_markers = [r for r in all_rows_out if r["primary_class"] == "regional_lineage_marker"]
    reg_markers.sort(
        key=lambda r: (
            REGIONS_12.index(r["peak_region"]),
            0 if r["regional_tier"] == "tier1_mini_y" else 1,
            -r["n_markers"],
            -(r["held_peak_region_span_yr"] if r["held_peak_region_span_yr"] != "" else 0.0),
            -r["enrich_held"],
            r["hap_id"],
        )
    )
    with open(args.out_dir / "regional_mini_y_catalog.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(reg_markers)

    # 4. Write region_summary.tsv
    reg_summary_rows = []
    for ridx, rname in enumerate(REGIONS_12):
        n_c = int((reg12_id[cat_idx] == ridx).sum())
        n_h = int((reg12_id[held_all_idx] == ridx).sum())
        n_f = int((reg12_id[fit_only_idx] == ridx).sum())
        n_ref_r = int((reg12_id[n_cat : n_cat + n_ref] == ridx).sum())
        sub_all = [r for r in all_rows_out if r["peak_region"] == rname]
        sub_reg = [r for r in reg_markers if r["peak_region"] == rname]
        t1 = [r for r in sub_reg if r["regional_tier"] == "tier1_mini_y"]
        t2 = [r for r in sub_reg if r["regional_tier"] == "tier2_regional"]
        t1_rare = [r for r in t1 if r["ascertainment_class"] == "regionally_rare"]
        t1_comm = [r for r in t1 if r["ascertainment_class"] == "regionally_common_pooled_rare"]
        sub_reg_rare = [r for r in sub_reg if r["ascertainment_class"] == "regionally_rare"]
        sub_reg_comm = [r for r in sub_reg if r["ascertainment_class"] == "regionally_common_pooled_rare"]
        sub_dp_rep = [r for r in sub_reg if r["bio_deep_persistent_global_rep"] == 1]
        reg_summary_rows.append({
            "region": rname,
            "n_total": int((reg12_id == ridx).sum()),
            "n_catalog": n_c,
            "n_heldout_reps": n_h,
            "n_fit_reps": n_f,
            "n_reference": n_ref_r,
            "ref_share_pct": round(100.0 * n_ref_r / n_ref, 2),
            "peak_all_haplotypes": len(sub_all),
            "regional_lineage_total": len(sub_reg),
            "tier1_mini_y": len(t1),
            "tier2_regional": len(t2),
            "regional_of_global_deep_persistent": len(sub_dp_rep),
            "regional_rare_lt5pct": len(sub_reg_rare),
            "regional_common_ge5pct": len(sub_reg_comm),
            "tier1_rare_lt5pct": len(t1_rare),
            "tier1_common_ge5pct": len(t1_comm),
            "unreplicated_nominated": sum(1 for r in sub_all if r["primary_class"] == "regional_unreplicated"),
        })
    with open(args.out_dir / "region_summary.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(reg_summary_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(reg_summary_rows)

    # 5. Build study73_summary.json
    def _class_breakdown(subset: list[dict[str, Any]]) -> dict[str, int]:
        c = Counter(r["primary_class"] for r in subset)
        return {k: int(c[k]) for k in sorted(c)}

    dp_glob_rows = [r for r in all_rows_out if r["bio_deep_persistent_global_rep"] == 1]
    dp_we_rows = [r for r in all_rows_out if r["bio_deep_persistent_we_rep"] == 1]

    by_id = {r["hap_id"]: r for r in all_rows_out}
    controls = {}
    for cid_key in (
        "rcl_cdc6304067ed8d6f:h1",
        "rcl_c0320066f77f841e:h1",
        "rcl_b61c16b0f72a6a52:h1",
        "rcl_9e9d471ea40c50db:h1",
        "rcl_6ee0dcf87b91a2e7:h1",
    ):
        r = by_id.get(cid_key)
        controls[cid_key] = (
            {
                "primary_class": r["primary_class"],
                "regional_tier": r["regional_tier"],
                "peak_region": r["peak_region"],
                "ascertainment_class": r["ascertainment_class"],
                "flag_pericentromeric": r["flag_pericentromeric"],
                "flag_recomb_desert": r["flag_recomb_desert"],
                "flag_ooa_shared": r["flag_ooa_shared"],
                "flag_pre_lgm_cat": r["flag_pre_lgm_cat"],
                "pi_em_cat_peak": r["pi_em_cat_peak"],
                "pi_em_held_peak": r["pi_em_held_peak"],
                "enrich_cat": r["enrich_cat"],
                "enrich_held": r["enrich_held"],
            }
            if r
            else None
        )

    chr17_inv_rows = [r["hap_id"] for r in all_rows_out if r["flag_known_inversion"] == 1]

    euro_hor_summary = Counter(
        r["euro_top_horizon"]
        for r in reg_markers
        if r["peak_region"] == "Europe_and_PonticSteppe" and r["euro_top_horizon"]
    )

    top_by_region: dict[str, list[dict[str, Any]]] = {}
    for rname in REGIONS_12:
        sub = [r for r in reg_markers if r["peak_region"] == rname][:5]
        top_by_region[rname] = [
            {
                "hap_id": r["hap_id"],
                "chrom": r["chrom"],
                "bp": f"{r['bp_start']}-{r['bp_end']}",
                "n_markers": r["n_markers"],
                "span_cm": r["span_cm"],
                "local_cm_per_mb": r["local_cm_per_mb"],
                "tier": r["regional_tier"],
                "ascertainment": r["ascertainment_class"],
                "dp_global": r["bio_deep_persistent_global_rep"],
                "pi_cat": r["pi_em_cat_peak"],
                "pi_held": r["pi_em_held_peak"],
                "enrich_cat": r["enrich_cat"],
                "enrich_held": r["enrich_held"],
                "n_held_peak": r["n_conf_held_peak"],
                "held_reg_span_yr": r["held_peak_region_span_yr"],
                "held_reg_earliest": r["held_reg_earliest"],
                "held_reg_latest": r["held_reg_latest"],
                "held_top_countries": r["held_top_countries"],
                "euro_top_horizon": r["euro_top_horizon"],
            }
            for r in sub
        ]

    summary = {
        "study": "73_regional_lineage_markers",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": atlas_ver,
            "toolkit": tk_vers,
        },
        "pins": {
            "store_manifest": STORE_MANIFEST_PIN,
            "collection": COLLECTION_PIN,
            **BUNDLE_PINS,
        },
        "parity_with_biographies_json": {
            "n_rare_haplotypes": n_total,
            "expected_n_rare_haplotypes": 3204,
            "global_deep_persistent_nom": dp_g_nom,
            "global_deep_persistent_rep": dp_g_rep,
            "expected_global_deep_persistent": [1903, 1537],
            "we_deep_persistent_nom": dp_w_nom,
            "we_deep_persistent_rep": dp_w_rep,
            "expected_we_deep_persistent": [1386, 1092],
            "exact_parity": (
                n_total == 3204
                and (dp_g_nom, dp_g_rep) == (1903, 1537)
                and (dp_w_nom, dp_w_rep) == (1386, 1092)
            ),
        },
        "roster": {
            "total": len(all_entries),
            "catalog": n_cat,
            "reference": n_ref,
            "fit": n_fit,
            "heldout_all_reps": len(held_all_idx),
            "fit_only_reps": len(fit_only_idx),
        },
        "class_counts_all_3204": _class_breakdown(all_rows_out),
        "class_counts_global_deep_persistent_1537": _class_breakdown(dp_glob_rows),
        "class_counts_we_deep_persistent_1092": _class_breakdown(dp_we_rows),
        "tier_counts_regional_lineage_marker": dict(Counter(r["regional_tier"] for r in reg_markers)),
        "ascertainment_counts_regional_lineage_marker": dict(Counter(r["ascertainment_class"] for r in reg_markers)),
        "structural_subflag_counts": {
            "flag_pericentromeric": sum(r["flag_pericentromeric"] for r in all_rows_out),
            "flag_known_inversion_chr17q21": len(chr17_inv_rows),
            "flag_recomb_desert": sum(r["flag_recomb_desert"] for r in all_rows_out),
            "chr17q21_hap_ids": chr17_inv_rows,
        },
        "ooa_prelgm_subflag_counts_non_structural": {
            "ooa_shared_only": sum(
                1 for r in all_rows_out
                if r["primary_class"] == "deep_ooa_or_pre_lgm" and r["flag_ooa_shared"] and not r["flag_pre_lgm_cat"]
            ),
            "pre_lgm_only": sum(
                1 for r in all_rows_out
                if r["primary_class"] == "deep_ooa_or_pre_lgm" and not r["flag_ooa_shared"] and r["flag_pre_lgm_cat"]
            ),
            "both_ooa_and_pre_lgm": sum(
                1 for r in all_rows_out
                if r["primary_class"] == "deep_ooa_or_pre_lgm" and r["flag_ooa_shared"] and r["flag_pre_lgm_cat"]
            ),
        },
        "positive_controls": controls,
        "europe_horizon_counts_regional_markers": dict(euro_hor_summary.most_common()),
        "region_summary": reg_summary_rows,
        "top_regional_markers_by_region": top_by_region,
    }

    (args.out_dir / "study73_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"[{time.time()-t0:.1f}s] Done. Wrote outputs to {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
