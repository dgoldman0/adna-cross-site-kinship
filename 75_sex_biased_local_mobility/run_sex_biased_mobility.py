#!/usr/bin/env python3
"""Study 75: Atlas-wide sex-biased local-combination exogamy and regional mobility benchmark.

Tests across all 164 cemeteries with >=5 M and >=5 F in frozen atlas-catalog (4,647 individuals)
whether site-rare 1-2.5 cM local_combinations and outside-region Study 73 rare lineage markers
detect sex-biased residence and exogamy beyond close kinship, benchmarked against 10 documented
patrilocal controls, 2 matrilocal/maternal-line controls, 5 bilateral/urban controls, independent
uniparental (H_mt - H_Y) and IBD (ibd_mm - ibd_ff) patrilocality indices, and two negative-control
pattern sets (common >=25% local_combinations and Study 73 deep_ooa_or_pre_lgm clusters).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas import AtlasStore
from pattern_atlas.adapters.discovery import (
    CATALOG_REVIEW_PRESETS,
    file_sha256,
    in_masked_region,
    load_packed_panel,
    physical_regions,
    read_intervals,
    screen_catalog_release,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID, PINS
from pattern_atlas.builders.partition import check_partition, partition_catalog_release
from pattern_atlas.models.recognition import (
    chain_target_posterior,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.cohorts import assemble_cohort
from pattern_atlas.research.inputs import CatalogInputs, REVIEW_POLICY, STORE_MANIFEST_PIN, catalog_pins
from pattern_atlas.research.patterns import index_patterns

PIN_STUDY73_TSV = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"

# Pre-registered control cemetery site prefixes (exact match or prefix on canonical site string)
PATRILOCAL_CONTROLS = (
    ("Mödling-An der Goldenen Stiege", "Mödling"),
    ("Rákóczifalva-Bagi-földek", "Rákóczifalva"),
    ("Niederwünsch", "Niederwünsch"),
    ("Leobersdorf", "Leobersdorf"),
    ("Csokorgasse", "Csokorgasse"),
    ("Kunszállás-Fülöpjakab", "Kunszállás"),
    ("Leubingen-1", "Leubingen-1"),
    ("Steuden", "Steuden"),
    ("Aghitu-3", "Aghitu-3"),
    ("Koszyce-3", "Koszyce-3"),
)
MATRILOCAL_CONTROLS = (
    ("Winterbourne Kingston", "Winterbourne Kingston"),
    ("Çatalhöyük", "Çatalhöyük"),
)
BILATERAL_URBAN_CONTROLS = (
    ("Polgár-Basatanya", "Polgár-Basatanya"),
    ("Isola Sacra", "Isola Sacra"),
    ("Mtwapa", "Mtwapa"),
    ("St Rombout's", "St Rombout's"),
    ("Cambridgeshire", "Cambridgeshire"),
)

# Exact Study 73 12-region assignment rules (reused verbatim from Study 73)
_WEST_EURASIA_EU_PANELS = frozenset({
    "balkans_adriatic_ia", "carpathian_migration", "central_europe_neolithic_ca",
    "central_europe_steppe_ba", "europe_paleo_meso", "iron_age_nw_europe", "jewish",
    "late_medieval_early_modern_europe", "medieval_mediterranean", "medieval_nw_europe",
    "pontic_volga_steppe_ba", "roman_balkans", "roman_iberia", "roman_italy",
    "sarmatian_wielbark", "slavic_period", "viking_scandinavia",
})
_ANATOLIA_COUNTRIES = frozenset({"Turkey", "Greece", "Cyprus"})
_LEVANT_COUNTRIES = frozenset({"Israel", "Jordan", "Lebanon", "Syria", "Iran", "Iraq", "Oman", "Yemen", "Saudi Arabia", "Palestine"})
_CAUCASUS_COUNTRIES = frozenset({"Armenia", "Georgia", "Azerbaijan"})
_NAFR_COUNTRIES = frozenset({"Morocco", "Tunisia", "Algeria", "Egypt", "Canary Islands", "Libya"})
_SSA_COUNTRIES = frozenset({"Cameroon", "Kenya", "Tanzania", "Sudan", "Ethiopia", "South Africa", "Botswana", "Malawi", "Zambia", "Congo", "Democratic Republic of the Congo", "Nigeria", "Ghana", "Saint Helena"})
_CA_COUNTRIES = frozenset({"Kazakhstan", "Kyrgyzstan", "Uzbekistan", "Turkmenistan", "Tajikistan", "Mongolia"})
_EASE_COUNTRIES = frozenset({"China", "Japan", "South Korea", "Korea", "Taiwan", "Thailand", "Vietnam", "Laos", "Cambodia", "Myanmar", "Malaysia", "Philippines", "Indonesia"})
_SA_COUNTRIES = frozenset({"Pakistan", "India", "Nepal", "Sri Lanka", "Bangladesh", "Bhutan"})
_OCE_COUNTRIES = frozenset({"Vanuatu", "Tonga", "Fiji", "Samoa", "Guam", "Papua New Guinea", "Australia", "New Zealand", "French Polynesia", "Northern Mariana Islands", "Micronesia", "Solomon Islands"})

_WORKER_CTX: dict[str, Any] = {}


def _fmt(v: float | None, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "."
    return f"{v:.{digits}f}"


def _classify_region12(owning_panel: str, country: str) -> str:
    p = owning_panel.split(",")[0].strip() if owning_panel else ""
    c = (country or "").strip()
    if p == "americas":
        return "Americas"
    if p in ("pacific", "oceania_isea", "oceania_australia_ext") or c in _OCE_COUNTRIES or "Guam" in c or "Mariana" in c:
        return "Oceania_Pacific_ISEA"
    if p in ("sub_saharan_africa", "swahili_coast", "nubia_kulubnarti") or c in _SSA_COUNTRIES:
        return "SubSaharan_Nubia_Swahili"
    if p == "maghreb_canaries" or c in _NAFR_COUNTRIES:
        return "North_Africa_Canaries"
    if p == "south_asia_himalayas" or c in _SA_COUNTRIES:
        return "South_Asia_Himalayas"
    if p in ("south_caucasus", "lake_sevan") or c in _CAUCASUS_COUNTRIES:
        return "South_Caucasus"
    if p == "siberia_far_east":
        return "Siberia_FarEast"
    if p in ("east_asia_plains_ne_jp_kr", "east_asia_tibet_sw", "mainland_se_asia", "dulan") or c in _EASE_COUNTRIES:
        return "East_SE_Asia"
    if p in ("central_asia_bmac_steppe", "iron_age_kazakhstan", "kazakh_elite_nomads", "steppe_altai", "xinjiang", "xiongnu_mongolia") or c in _CA_COUNTRIES:
        return "CentralAsia_Steppe_Xinjiang"
    if p == "middle_east" or c in _LEVANT_COUNTRIES:
        return "Levant_NearEast_Iran"
    if p in ("aegean_anatolia_ba", "roman_anatolia") or c in _ANATOLIA_COUNTRIES:
        return "Anatolia_Aegean"
    if p == "anatolia_levant_early_neolithic":
        return "Levant_NearEast_Iran" if c in _LEVANT_COUNTRIES else "Anatolia_Aegean"
    if p in ("punic_greek_med", "mediterranean"):
        if c in _NAFR_COUNTRIES:
            return "North_Africa_Canaries"
        if c in _LEVANT_COUNTRIES:
            return "Levant_NearEast_Iran"
        if c in _ANATOLIA_COUNTRIES:
            return "Anatolia_Aegean"
        return "Europe_and_PonticSteppe"
    if p in _WEST_EURASIA_EU_PANELS:
        return "Europe_and_PonticSteppe"
    return "Europe_and_PonticSteppe"


def _control_group(site: str) -> tuple[str, str]:
    for pref, short in PATRILOCAL_CONTROLS:
        if site == pref or site.startswith(pref + " ") or site.startswith(pref + "("):
            return "patrilocal_control", short
    for pref, short in MATRILOCAL_CONTROLS:
        if site == pref or site.startswith(pref + " ") or site.startswith(pref + "("):
            return "matrilocal_control", short
    for pref, short in BILATERAL_URBAN_CONTROLS:
        if site == pref or site.startswith(pref + " ") or site.startswith(pref + "("):
            return "bilateral_urban_control", short
    return "atlas_other", site[:42]


def _exact_binom_p(k: int, n: int) -> float | None:
    if n <= 0:
        return None
    m = min(k, n - k)
    num = sum(math.comb(n, i) for i in range(m + 1))
    return float(min(1.0, 2.0 * math.exp(math.log(num) - n * math.log(2.0))))


def _normal_two_sided_p(z: float) -> float:
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def _wilcoxon_signed_rank_p(diffs: list[float]) -> float | None:
    nz = [d for d in diffs if abs(d) > 1e-12]
    n = len(nz)
    if n == 0:
        return None
    abs_vals = [abs(d) for d in nz]
    order = sorted(range(n), key=lambda i: abs_vals[i])
    ranks = [0.0] * n
    i = 0
    tie_adj = 0.0
    while i < n:
        j = i
        while j + 1 < n and abs(abs_vals[order[j + 1]] - abs_vals[order[i]]) <= 1e-12:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for idx in range(i, j + 1):
            ranks[order[idx]] = avg
        t = j - i + 1
        if t > 1:
            tie_adj += t * (t * t - 1)
        i = j + 1
    w_pos = sum(ranks[idx] for idx in range(n) if nz[idx] > 0)
    w_neg = sum(ranks[idx] for idx in range(n) if nz[idx] < 0)
    w = min(w_pos, w_neg)
    if n <= 16 and tie_adj == 0:
        total = 1 << n
        ir = [int(round(r)) for r in ranks]
        cnt = sum(1 for mask in range(total) if sum(ir[b] for b in range(n) if (mask >> b) & 1) <= w + 1e-9)
        return min(1.0, 2.0 * cnt / total)
    mean_w = n * (n + 1) / 4.0
    var_w = (n * (n + 1) * (2 * n + 1) - 0.5 * tie_adj) / 24.0
    if var_w <= 0.0:
        return 1.0
    z = max(0.0, (abs(w_pos - mean_w) - 0.5) / math.sqrt(var_w))
    return float(math.erfc(z / math.sqrt(2.0)))


def _rankdata(arr: np.ndarray) -> np.ndarray:
    n = len(arr)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and arr[order[j + 1]] == arr[order[i]]:
            j += 1
        ranks[order[i : j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return ranks


def _spearman_corr_perm(x: list[float], y: list[float], n_perm: int = 2000, seed: int = 20261230) -> tuple[float | None, float | None, int]:
    pts = [(a, b) for a, b in zip(x, y) if a is not None and b is not None and math.isfinite(a) and math.isfinite(b)]
    n = len(pts)
    if n < 5:
        return None, None, n
    xa = _rankdata(np.array([p[0] for p in pts], dtype=np.float64))
    ya = _rankdata(np.array([p[1] for p in pts], dtype=np.float64))
    xa -= xa.mean()
    ya -= ya.mean()
    dx, dy = float(np.linalg.norm(xa)), float(np.linalg.norm(ya))
    if dx <= 1e-12 or dy <= 1e-12:
        return 0.0, 1.0, n
    r_obs = float(np.dot(xa, ya) / (dx * dy))
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        yp = rng.permutation(ya)
        rp = float(np.dot(xa, yp) / (dx * dy))
        if abs(rp) >= abs(r_obs) - 1e-12:
            ge += 1
    return r_obs, (ge + 1) / (n_perm + 1), n


def _nei_diversity(labels: list[str]) -> float | None:
    n = len(labels)
    if n < 5:
        return None
    cnts = Counter(labels)
    ss = sum((c / n) ** 2 for c in cnts.values())
    return float((n / (n - 1)) * (1.0 - ss))


def _ols_female_effect(y: np.ndarray, is_f: np.ndarray, cf: np.ndarray, assay: np.ndarray, tvg: np.ndarray) -> tuple[float | None, float | None, float | None]:
    """Within-site OLS of y on [1, is_female, cf, non-constant assay/tvg controls]."""
    ok = np.isfinite(y) & np.isfinite(cf)
    y = y[ok]
    is_f = is_f[ok]
    cf = cf[ok]
    assay = assay[ok]
    tvg = tvg[ok]
    n = len(y)
    if n < 6 or is_f.sum() < 2 or (n - is_f.sum()) < 2:
        return None, None, None
    cols = [np.ones(n, dtype=np.float64), is_f.astype(np.float64)]
    if float(np.std(cf)) > 1e-8:
        cols.append((cf - cf.mean()) / float(np.std(cf)))
    if len(np.unique(tvg)) > 1:
        cols.append(tvg.astype(np.float64))
    uniq_a = sorted(np.unique(assay).tolist())
    if len(uniq_a) > 1:
        for ua in uniq_a[1:]:
            cols.append((assay == ua).astype(np.float64))
    X = np.column_stack(cols)
    # Drop collinear columns via QR/SVD if rank-deficient
    p = X.shape[1]
    if n <= p + 1:
        X = X[:, : min(3, n - 2)]
        p = X.shape[1]
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    if rank < 2 or n <= rank:
        return None, None, None
    resid = y - X @ beta
    s2 = float(np.dot(resid, resid) / max(n - rank, 1))
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = math.sqrt(max(float(cov[1, 1]), 0.0))
    b = float(beta[1])
    t_stat = b / se if se > 1e-12 else 0.0
    return b, se, t_stat


def _greedy_cf_matched_diff(y: np.ndarray, is_f: np.ndarray, cf: np.ndarray, tvg: np.ndarray, mids: list[str], tol: float = 0.05) -> tuple[float | None, int]:
    """Deterministic 1-to-1 greedy call_fraction matching (|cf_F - cf_M| <= tol, same tv_only_guard)."""
    f_idx = sorted([i for i in range(len(y)) if is_f[i] and math.isfinite(y[i]) and math.isfinite(cf[i])], key=lambda i: (cf[i], mids[i]))
    m_idx = sorted([i for i in range(len(y)) if (not is_f[i]) and math.isfinite(y[i]) and math.isfinite(cf[i])], key=lambda i: (cf[i], mids[i]))
    used_m: set[int] = set()
    diffs: list[float] = []
    for fi in f_idx:
        best_mi = None
        best_d = tol + 1e-9
        for mi in m_idx:
            if mi in used_m or tvg[mi] != tvg[fi]:
                continue
            d = abs(float(cf[fi] - cf[mi]))
            if d <= tol + 1e-12 and d < best_d:
                best_d = d
                best_mi = mi
        if best_mi is not None:
            used_m.add(best_mi)
            diffs.append(float(y[fi] - y[best_mi]))
    if not diffs:
        return None, 0
    return float(np.mean(diffs)), len(diffs)


def load_verified_catalog(store_dir: Path, panel_dir: Path, release_dir: Path) -> CatalogInputs:
    versions = toolkit_versions()
    if file_sha256(store_dir / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest mismatch")
    if file_sha256(release_dir / "checksums.tsv") != COLLECTION:
        raise ValueError("Genetic Networks collection mismatch")
    for name in ("merge_manifest.tsv", "panel.tsv", "panel.npz", "markers.snp"):
        expected = GRID if name == "markers.snp" else PINS["catalog"][name]
        if file_sha256(panel_dir / name) != expected:
            raise ValueError(f"Panel input mismatch: {name}")
    store = AtlasStore.load(store_dir, load_profiles=True, load_incidences=False)
    source = read_intervals(release_dir, COLLECTION)
    packed, roster, tv = load_packed_panel(panel_dir)
    markers = panel_dir / "markers.snp"
    release = screen_catalog_release(
        source, roster, markers, reviews=CATALOG_REVIEW_PRESETS[REVIEW_POLICY],
    )
    plan, census = partition_catalog_release(release, CHROMS, review_policy=REVIEW_POLICY)
    check_partition(store, plan)
    cohort = assemble_cohort(plan, roster, source.panel.people)
    positions, regions = physical_regions(markers)
    return CatalogInputs(store, plan, census, cohort, packed, tv, positions, regions, versions)


def _score_chrom(chrom: int) -> dict[str, Any]:
    ctx = _WORKER_CTX
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    cat_idx = ctx["cat_idx"]
    positions = ctx["positions"]

    sld_vid_to_sf: dict[str, tuple[dict[str, Any], int]] = {}
    for entry in ctx["sld_by_chrom"][chrom]:
        cols = entry["cols"]
        s_bp = int(positions[int(cols[0])])
        e_bp = int(positions[int(cols[-1])])
        dos = unpack_dosage(packed, all_rows, cols)
        draws = single_draws(dos)
        mod = fit_short_ld_two_copy(draws[cat_idx], entry["seq"], entry["p_ref"])
        sf_rec = {
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": float(entry["start_cm"]),
            "end_cm": float(entry["end_cm"]),
            "n_markers": int(len(cols)),
            "draws": draws,
            "model": mod,
        }
        for rnk, vid in enumerate(entry["vids"]):
            sld_vid_to_sf[vid] = (sf_rec, rnk)

    rare_out: list[dict[str, Any]] = []
    for cl in ctx["clusters_by_chrom"][chrom]:
        cols = cl.cols
        s_bp, e_bp = int(cl.bps[0]), int(cl.bps[-1])
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        dos = unpack_dosage(packed, all_rows, cols)
        draws = polarize_minor_draws(single_draws(dos), cl.minor_draws)
        mod = fit_rare_cluster(draws[cat_idx], cl.p_ref_minor, max_k=2)
        post = two_copy_carrier_posterior(draws, mod, mode="pseudohaploid")
        obs = (draws >= 0).any(axis=1)
        cf = (draws >= 0).mean(axis=1).astype(np.float32)
        n_minor = (draws == 1).sum(axis=1).astype(np.int16)
        for k_i in range(mod.n_states - 1):
            pid = f"{cl.cluster_id}:h{k_i + 1}"
            p_vec = np.where(obs, post[:, k_i], np.nan).astype(np.float32)
            rare_out.append({"pattern_id": pid, "p": p_vec, "obs": obs, "cf": cf, "n_minor": n_minor})

    lc_out: list[dict[str, Any]] = []
    for lc in ctx["lc_by_chrom"][chrom]:
        part_vids = lc["parts"]
        if not all(pv in sld_vid_to_sf for pv in part_vids) or len(part_vids) < 2:
            continue
        part_models, part_draws, target_states = [], [], []
        starts_cm, ends_cm, all_bp = [], [], []
        for pvid in part_vids:
            sf, rnk = sld_vid_to_sf[pvid]
            part_models.append(sf["model"])
            part_draws.append(sf["draws"])
            target_states.append(rnk + 1)
            starts_cm.append(sf["start_cm"])
            ends_cm.append(sf["end_cm"])
            all_bp.extend([sf["start_bp"], sf["end_bp"]])
        s_bp, e_bp = min(all_bp), max(all_bp)
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        gaps = [max(0.05, starts_cm[i + 1] - ends_cm[i]) for i in range(len(part_models) - 1)]
        ch_mod = fit_chain_model([d[cat_idx] for d in part_draws], part_models, gaps)
        p_vec = chain_target_posterior(part_draws, ch_mod, target_states, mode="pseudohaploid")
        obs = np.isfinite(p_vec)
        cf = np.mean([(d >= 0).mean(axis=1) for d in part_draws], axis=0).astype(np.float32)
        lc_out.append({"pattern_id": f"lc:{lc['vid']}", "p": np.where(obs, p_vec, np.nan).astype(np.float32), "obs": obs, "cf": cf})

    return {"chrom": chrom, "rare": rare_out, "lc": lc_out}


def run_study(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    s73_sha = file_sha256(args.study73_tsv)
    if s73_sha != PIN_STUDY73_TSV:
        raise ValueError(f"Study 73 TSV digest mismatch: {s73_sha}")

    data = load_verified_catalog(args.store, args.panel_dir, args.release_dir)
    cohort = data.cohort
    idx_by_mid = cohort.index_by_person
    n_all = len(cohort.members)
    print(f"[{time.monotonic()-t0:.1f}s] Loaded pinned catalog: {n_all} people", flush=True)

    # Load Study 73 rare-haplotype metadata
    s73_meta: dict[str, dict[str, str]] = {}
    with args.study73_tsv.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            s73_meta[row["hap_id"]] = row
    if len(s73_meta) != 3204:
        raise ValueError(f"Expected 3,204 Study 73 haplotypes, got {len(s73_meta)}")

    # Load individual metadata (sex, site, panel, country, region12, assay, tv_only_guard, y, mt, family)
    sex_by_mid: dict[str, str] = {}
    site_by_mid: dict[str, str] = {}
    panel_by_mid: dict[str, str] = {}
    country_by_mid: dict[str, str] = {}
    region12_by_mid: dict[str, str] = {}
    assay_by_mid: dict[str, int] = {}
    tvg_by_mid: dict[str, int] = {}
    role_by_mid: dict[str, str] = {}
    family_by_mid: dict[str, str] = {}
    y_by_mid: dict[str, str] = {}
    mt_by_mid: dict[str, str] = {}

    for m in cohort.members:
        mid = m.master_id
        role_by_mid[mid] = m.role
        family_by_mid[mid] = m.family
        assay_by_mid[mid] = m.assay
        tvg_by_mid[mid] = 1 if (m.roster.get("tv_only_guard") or "").strip() == "1" else 0
        pan = m.primary_panel
        ctry = m.country(prefer_registry=True)
        panel_by_mid[mid] = pan
        country_by_mid[mid] = ctry
        region12_by_mid[mid] = _classify_region12(pan, ctry)
        site_by_mid[mid] = str(m.registry.get("site") or m.roster.get("site") or "").strip()
        s = (m.roster.get("sex") or "").strip()
        if s in ("M", "F"):
            sex_by_mid[mid] = s
        yv = (m.roster.get("y") or "").strip()
        if yv and yv not in ("..", "n/a", "NA", "unknown"):
            y_by_mid[mid] = yv
        mv = (m.roster.get("mt") or "").strip()
        if mv and mv not in ("..", "n/a", "NA", "unknown"):
            mt_by_mid[mid] = mv

    with (args.release_dir / "regional_annotations.tsv").open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            mid = r["master_id"]
            if mid not in idx_by_mid:
                continue
            if mid not in sex_by_mid and r.get("sex") in ("M", "F"):
                sex_by_mid[mid] = r["sex"]
            if mid not in y_by_mid and r.get("y") and r["y"] not in ("..", "n/a", "NA", ""):
                y_by_mid[mid] = r["y"].strip()
            if mid not in mt_by_mid and r.get("mt") and r["mt"] not in ("..", "n/a", "NA", ""):
                mt_by_mid[mid] = r["mt"].strip()

    # Build direct genetic kinship graph AND connected IBD/pedigree components
    gid_to_mid: dict[str, str] = {}
    direct_kin: dict[str, set[str]] = defaultdict(set)
    with (args.release_dir / "merged.jsonl").open() as f:
        for line in f:
            d = json.loads(line)
            k = d.get("kind")
            if k == "person":
                mid = d.get("master_id") or d["id"]
                gid_to_mid[d["id"]] = mid
            elif k == "link":
                a, b = gid_to_mid.get(d["a"], d["a"]), gid_to_mid.get(d["b"], d["b"])
                if a in idx_by_mid and b in idx_by_mid and a != b:
                    direct_kin[a].add(b)
                    direct_kin[b].add(a)

    arm_files = sorted(
        list((args.release_dir / "evidence").glob("*.jsonl"))
        + [p for p in args.release_dir.glob("*.jsonl") if p.name != "merged.jsonl"]
    )
    for path in arm_files:
        with path.open() as f:
            for line in f:
                d = json.loads(line)
                if d.get("kind") != "arm" or d.get("evidence") == "hold":
                    continue
                a, b = d.get("a"), d.get("b")
                if not a or not b:
                    continue
                ma, mb = gid_to_mid.get(a, a), gid_to_mid.get(b, b)
                if ma in idx_by_mid and mb in idx_by_mid and ma != mb:
                    direct_kin[ma].add(mb)
                    direct_kin[mb].add(ma)

    # Also unite individuals sharing the same atlas-catalog family_unit
    by_fam: dict[str, list[str]] = defaultdict(list)
    for mid, fam in family_by_mid.items():
        by_fam[fam].append(mid)
    for mems in by_fam.values():
        if len(mems) > 1:
            for i in range(len(mems)):
                for j in range(i + 1, len(mems)):
                    direct_kin[mems[i]].add(mems[j])
                    direct_kin[mems[j]].add(mems[i])

    # Connected components across direct_kin
    comp_of: dict[str, int] = {}
    cid = 0
    for mid in sorted(idx_by_mid):
        if mid in comp_of:
            continue
        stack = [mid]
        comp_of[mid] = cid
        while stack:
            cur = stack.pop()
            for nb in sorted(direct_kin.get(cur, ())):
                if nb not in comp_of:
                    comp_of[nb] = cid
                    stack.append(nb)
        cid += 1

    # Group sexed individuals by canonical site
    site_members: dict[str, list[str]] = defaultdict(list)
    for mid, s in sorted(sex_by_mid.items()):
        st = site_by_mid.get(mid, "")
        if st:
            site_members[st].append(mid)
    elig_sites = sorted(
        st for st, ms in site_members.items()
        if sum(1 for m in ms if sex_by_mid[m] == "M") >= 5
        and sum(1 for m in ms if sex_by_mid[m] == "F") >= 5
    )
    print(
        f"[{time.monotonic()-t0:.1f}s] Sexed people={len(sex_by_mid)}, eligible sites (>=5M,>=5F)={len(elig_sites)} "
        f"(total people={sum(len(site_members[s]) for s in elig_sites)})",
        flush=True,
    )

    # Parallel per-chromosome exact catalog-fitted scoring
    pidx = index_patterns(data.store)
    _WORKER_CTX.clear()
    _WORKER_CTX.update(
        packed=data.packed,
        all_rows=cohort.panel_rows,
        cat_idx=cohort.catalog,
        positions=data.positions,
        sld_by_chrom=pidx.windows,
        clusters_by_chrom=pidx.clusters,
        lc_by_chrom=pidx.combinations,
    )
    if args.workers > 1:
        with ProcessPoolExecutor(
            max_workers=args.workers,
            mp_context=multiprocessing.get_context("fork"),
        ) as pool:
            chrom_results = list(pool.map(_score_chrom, CHROMS))
    else:
        chrom_results = [_score_chrom(c) for c in CHROMS]
    _WORKER_CTX.clear()
    print(f"[{time.monotonic()-t0:.1f}s] Scored all 22 chromosomes", flush=True)

    # Assemble LC (919) and Rare (3,204) matrices
    lc_ids, lc_p, lc_o, lc_cf = [], [], [], []
    rare_ids, rare_p, rare_o, rare_cf, rare_min = [], [], [], [], []
    for res in chrom_results:
        for item in res["lc"]:
            lc_ids.append(item["pattern_id"])
            lc_p.append(item["p"])
            lc_o.append(item["obs"])
            lc_cf.append(item["cf"])
        for item in res["rare"]:
            rare_ids.append(item["pattern_id"])
            rare_p.append(item["p"])
            rare_o.append(item["obs"])
            rare_cf.append(item["cf"])
            rare_min.append(item["n_minor"])

    if len(rare_ids) != 3204:
        raise ValueError(f"Expected 3,204 rare haplotypes, got {len(rare_ids)}")

    lc_p_mat = np.column_stack(lc_p)      # (N_all, 919)
    lc_o_mat = np.column_stack(lc_o)
    lc_cf_mat = np.column_stack(lc_cf)
    lc_hi = lc_o_mat & (lc_cf_mat >= 0.50)
    lc_flg = lc_hi & (np.where(lc_hi, lc_p_mat, 0.0) >= 0.80)
    lc_p_clean = np.where(lc_hi, lc_p_mat, 0.0)

    r_p_mat = np.column_stack(rare_p)     # (N_all, 3204)
    r_o_mat = np.column_stack(rare_o)
    r_cf_mat = np.column_stack(rare_cf)
    r_min_mat = np.column_stack(rare_min)
    r_hi = r_o_mat & (r_cf_mat >= 0.50)
    r_flg = r_hi & ((np.where(r_hi, r_p_mat, 0.0) >= 0.80) | (r_min_mat >= 2))
    r_p_clean = np.where(r_hi, r_p_mat, 0.0)

    # Index Study 73 classes among the 3,204 rare haplotypes
    s73_reg_cols = np.array([i for i, h in enumerate(rare_ids) if s73_meta[h]["primary_class"] == "regional_lineage_marker"], dtype=np.int64)
    s73_ooa_cols = np.array([i for i, h in enumerate(rare_ids) if s73_meta[h]["primary_class"] == "deep_ooa_or_pre_lgm"], dtype=np.int64)
    s73_reg_peaks = [s73_meta[rare_ids[i]]["peak_region"] for i in s73_reg_cols]

    # Per-individual mean call fractions (for OLS & greedy 1-to-1 matching)
    mean_cf_lc = lc_cf_mat.mean(axis=1)
    mean_cf_s73 = r_cf_mat[:, s73_reg_cols].mean(axis=1)
    mean_cf_ooa = r_cf_mat[:, s73_ooa_cols].mean(axis=1)

    # ------------------------------------------------------------------
    # Evaluate every eligible cemetery (n = 164)
    # ------------------------------------------------------------------
    site_rows: list[dict[str, Any]] = []
    heldout_site_rows: list[dict[str, Any]] = []

    def _compute_site_metrics(
        st_name: str,
        mids: list[str],
        *,
        compute_dissim: bool = True,
    ) -> dict[str, Any]:
        n = len(mids)
        rows = np.array([idx_by_mid[m] for m in mids], dtype=np.int64)
        is_f = np.array([sex_by_mid[m] == "F" for m in mids], dtype=bool)
        n_f = int(is_f.sum())
        n_m = n - n_f
        cf_lc_v = mean_cf_lc[rows]
        cf_s73_v = mean_cf_s73[rows]
        cf_ooa_v = mean_cf_ooa[rows]
        assay_v = np.array([assay_by_mid[m] for m in mids], dtype=np.int64)
        tvg_v = np.array([tvg_by_mid[m] for m in mids], dtype=np.int64)

        reg_mode = Counter(region12_by_mid[m] for m in mids).most_common(1)[0][0]
        pan_mode = Counter(panel_by_mid[m] for m in mids).most_common(1)[0][0]
        ctry_mode = Counter(country_by_mid[m] for m in mids).most_common(1)[0][0]
        ctrl_grp, short_name = _control_group(st_name)

        # Slice LC (n, 919) and S73 reg (n, 452) and OOA (n, 2103)
        L_hi = lc_hi[rows]
        L_flg = lc_flg[rows]
        L_p = lc_p_clean[rows]

        R_hi = r_hi[rows][:, s73_reg_cols]
        R_flg = r_flg[rows][:, s73_reg_cols]
        R_p = r_p_clean[rows][:, s73_reg_cols]

        O_hi = r_hi[rows][:, s73_ooa_cols]
        O_flg = r_flg[rows][:, s73_ooa_cols]
        O_p = r_p_clean[rows][:, s73_ooa_cols]

        # Build within-site direct-kin adjacency matrix (n, n) including self, and component matrix (n, n)
        mid_to_loc = {m: i for i, m in enumerate(mids)}
        kin_mat = np.eye(n, dtype=np.float32)
        for i, m in enumerate(mids):
            for nb in direct_kin.get(m, ()):
                j = mid_to_loc.get(nb)
                if j is not None:
                    kin_mat[i, j] = 1.0
        comps_site = np.array([comp_of[m] for m in mids], dtype=np.int64)
        comp_mat = (comps_site[:, None] == comps_site[None, :]).astype(np.float32)

        # 1. All-burials site frequency on LC
        s_obs_L = L_hi.sum(axis=0)
        s_flg_L = L_flg.sum(axis=0)
        rate_all_L = np.where(s_obs_L >= 5, s_flg_L / np.maximum(s_obs_L, 1), np.nan)
        rare10_all_L = (s_obs_L >= 5) & (rate_all_L < 0.10)
        comm25_all_L = (s_obs_L >= 5) & (rate_all_L >= 0.25)

        # 2. Leave-direct-kin-out (lfo_kin) & leave-component-out (lfo_comp) frequencies on LC & S73
        L_hi_f = L_hi.astype(np.float32)
        L_flg_f = L_flg.astype(np.float32)
        lfo_kin_obs_L = s_obs_L[None, :] - (kin_mat @ L_hi_f)
        lfo_kin_flg_L = s_flg_L[None, :] - (kin_mat @ L_flg_f)
        lfo_kin_rate_L = np.where(lfo_kin_obs_L >= 5, lfo_kin_flg_L / np.maximum(lfo_kin_obs_L, 1), np.nan)
        rare10_lfo_kin_L = (lfo_kin_obs_L >= 5) & (lfo_kin_rate_L < 0.10)
        rare05_lfo_kin_L = (lfo_kin_obs_L >= 5) & (lfo_kin_rate_L < 0.05)
        rare15_lfo_kin_L = (lfo_kin_obs_L >= 5) & (lfo_kin_rate_L < 0.15)

        lfo_comp_obs_L = s_obs_L[None, :] - (comp_mat @ L_hi_f)
        lfo_comp_flg_L = s_flg_L[None, :] - (comp_mat @ L_flg_f)
        lfo_comp_rate_L = np.where(lfo_comp_obs_L >= 5, lfo_comp_flg_L / np.maximum(lfo_comp_obs_L, 1), np.nan)
        rare10_lfo_comp_L = (lfo_comp_obs_L >= 5) & (lfo_comp_rate_L < 0.10)

        # S73 regional lfo_kin (<10%) and outside-region S73
        s_obs_R = R_hi.sum(axis=0)
        s_flg_R = R_flg.sum(axis=0)
        lfo_kin_obs_R = s_obs_R[None, :] - (kin_mat @ R_hi.astype(np.float32))
        lfo_kin_flg_R = s_flg_R[None, :] - (kin_mat @ R_flg.astype(np.float32))
        lfo_kin_rate_R = np.where(lfo_kin_obs_R >= 5, lfo_kin_flg_R / np.maximum(lfo_kin_obs_R, 1), np.nan)
        rare10_lfo_kin_R = (lfo_kin_obs_R >= 5) & (lfo_kin_rate_R < 0.10)
        outside_mask_R = np.array([pk != reg_mode for pk in s73_reg_peaks], dtype=bool)

        def _rates(hi_m: np.ndarray, flg_m: np.ndarray, p_m: np.ndarray, sel_m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            elig = hi_m & sel_m
            den = elig.sum(axis=1)
            f_r = np.where(den >= 10, 100.0 * (flg_m & elig).sum(axis=1) / np.maximum(den, 1), np.nan)
            p_r = np.where(den >= 10, 100.0 * (p_m * elig).sum(axis=1) / np.maximum(den, 1), np.nan)
            return f_r, p_r

        # Per-person normalized rates (flags per 100 callable loci & mean posterior * 100)
        y_lc_all_f, y_lc_all_p = _rates(L_hi, L_flg, L_p, rare10_all_L[None, :])
        y_lc_lfo_k_f, y_lc_lfo_k_p = _rates(L_hi, L_flg, L_p, rare10_lfo_kin_L)
        y_lc_lfo_05_f, y_lc_lfo_05_p = _rates(L_hi, L_flg, L_p, rare05_lfo_kin_L)
        y_lc_lfo_15_f, y_lc_lfo_15_p = _rates(L_hi, L_flg, L_p, rare15_lfo_kin_L)
        y_lc_lfo_c_f, y_lc_lfo_c_p = _rates(L_hi, L_flg, L_p, rare10_lfo_comp_L)
        y_s73_lfo_f, y_s73_lfo_p = _rates(R_hi, R_flg, R_p, rare10_lfo_kin_R)
        y_s73_out_f, y_s73_out_p = _rates(R_hi, R_flg, R_p, outside_mask_R[None, :])
        # Negative controls
        y_lc_comm_f, y_lc_comm_p = _rates(L_hi, L_flg, L_p, comm25_all_L[None, :])
        y_ooa_f, y_ooa_p = _rates(O_hi, O_flg, O_p, np.ones_like(O_hi, dtype=bool))

        # One-rep-per-component subset (at most 1 highest-cf male & 1 highest-cf female per component!)
        keep_one_comp = np.zeros(n, dtype=bool)
        by_cs: dict[tuple[int, bool], list[int]] = defaultdict(list)
        for i in range(n):
            by_cs[(int(comps_site[i]), bool(is_f[i]))].append(i)
        for idxs in by_cs.values():
            best = max(idxs, key=lambda i: (round(float(cf_lc_v[i]), 6), mids[i]))
            keep_one_comp[best] = True

        # Fit within-site OLS & 1-to-1 cf-matched F-M for every metric
        res_out: dict[str, Any] = {
            "site": st_name,
            "short_name": short_name,
            "control_group": ctrl_grp,
            "panel": pan_mode,
            "region12": reg_mode,
            "country": ctry_mode,
            "n_total": n,
            "n_male": n_m,
            "n_female": n_f,
            "n_comp_male": int((keep_one_comp & (~is_f)).sum()),
            "n_comp_female": int((keep_one_comp & is_f).sum()),
            "n_udg_minus": int(tvg_v.sum()),
            "mean_cf_male": _fmt(float(cf_lc_v[~is_f].mean()), 3),
            "mean_cf_female": _fmt(float(cf_lc_v[is_f].mean()), 3),
            "n_rare10_lc_all": int(rare10_all_L.sum()),
            "n_comm25_lc_all": int(comm25_all_L.sum()),
        }

        specs = [
            ("lc_all_flg", y_lc_all_f, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_all_post", y_lc_all_p, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_lfokin_flg", y_lc_lfo_k_f, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_lfokin_post", y_lc_lfo_k_p, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_lfo05_post", y_lc_lfo_05_p, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_lfo15_post", y_lc_lfo_15_p, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_lfocomp_flg", y_lc_lfo_c_f, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_lfocomp_post", y_lc_lfo_c_p, cf_lc_v, np.ones(n, dtype=bool)),
            ("lc_onecomp_flg", y_lc_lfo_c_f, cf_lc_v, keep_one_comp),
            ("lc_onecomp_post", y_lc_lfo_c_p, cf_lc_v, keep_one_comp),
            ("s73_lfokin_flg", y_s73_lfo_f, cf_s73_v, np.ones(n, dtype=bool)),
            ("s73_lfokin_post", y_s73_lfo_p, cf_s73_v, np.ones(n, dtype=bool)),
            ("s73_outside_flg", y_s73_out_f, cf_s73_v, np.ones(n, dtype=bool)),
            ("s73_outside_post", y_s73_out_p, cf_s73_v, np.ones(n, dtype=bool)),
            ("neg_comm_lc_flg", y_lc_comm_f, cf_lc_v, np.ones(n, dtype=bool)),
            ("neg_comm_lc_post", y_lc_comm_p, cf_lc_v, np.ones(n, dtype=bool)),
            ("neg_ooa_flg", y_ooa_f, cf_ooa_v, np.ones(n, dtype=bool)),
            ("neg_ooa_post", y_ooa_p, cf_ooa_v, np.ones(n, dtype=bool)),
        ]
        for sname, yv, cfv, sub in specs:
            b, se, tstat = _ols_female_effect(yv[sub], is_f[sub], cfv[sub], assay_v[sub], tvg_v[sub])
            res_out[f"{sname}_beta"] = _fmt(b, 4)
            res_out[f"{sname}_se"] = _fmt(se, 4)
            if sname in ("lc_all_post", "lc_lfokin_post", "lc_lfocomp_post", "lc_onecomp_post", "s73_outside_post", "neg_comm_lc_post", "neg_ooa_post"):
                md, mpairs = _greedy_cf_matched_diff(yv[sub], is_f[sub], cfv[sub], tvg_v[sub], [mids[i] for i in range(n) if sub[i]])
                res_out[f"{sname}_cfmatch"] = _fmt(md, 4)
                if sname == "lc_lfokin_post":
                    res_out["n_cfmatch_pairs"] = mpairs

        # External benchmark 1: Within-site IBD kinship sex asymmetry (ibd_mm_rate - ibd_ff_rate)
        m_idxs = [i for i in range(n) if not is_f[i]]
        f_idxs = [i for i in range(n) if is_f[i]]
        mm_tot = len(m_idxs) * (len(m_idxs) - 1) // 2
        ff_tot = len(f_idxs) * (len(f_idxs) - 1) // 2
        mm_kin = sum(1 for a_i in range(len(m_idxs)) for b_i in range(a_i + 1, len(m_idxs)) if kin_mat[m_idxs[a_i], m_idxs[b_i]] > 0.5)
        ff_kin = sum(1 for a_i in range(len(f_idxs)) for b_i in range(a_i + 1, len(f_idxs)) if kin_mat[f_idxs[a_i], f_idxs[b_i]] > 0.5)
        mm_rate = mm_kin / mm_tot if mm_tot > 0 else None
        ff_rate = ff_kin / ff_tot if ff_tot > 0 else None
        res_out["ibd_mm_rate"] = _fmt(mm_rate, 4)
        res_out["ibd_ff_rate"] = _fmt(ff_rate, 4)
        res_out["ibd_pat_asym"] = _fmt((mm_rate - ff_rate) if (mm_rate is not None and ff_rate is not None) else None, 4)

        # External benchmark 2: Uniparental patrilocality index (H_mt - H_Y), full labels & 3-char prefix
        y_vals = [y_by_mid[mids[i]] for i in m_idxs if mids[i] in y_by_mid]
        mt_vals_all = [mt_by_mid[mids[i]] for i in range(n) if mids[i] in mt_by_mid]
        mt_vals_f = [mt_by_mid[mids[i]] for i in f_idxs if mids[i] in mt_by_mid]
        hy_full, hmt_full = _nei_diversity(y_vals), _nei_diversity(mt_vals_all)
        hy_p3 = _nei_diversity([v[:3] for v in y_vals])
        hmt_p3 = _nei_diversity([v[:3] for v in mt_vals_all])
        hmt_f_full = _nei_diversity(mt_vals_f)
        res_out["n_y_calls"] = len(y_vals)
        res_out["n_mt_calls"] = len(mt_vals_all)
        res_out["hy_full"] = _fmt(hy_full, 4)
        res_out["hmt_full"] = _fmt(hmt_full, 4)
        res_out["unip_pat_full"] = _fmt((hmt_full - hy_full) if (hmt_full is not None and hy_full is not None) else None, 4)
        res_out["unip_pat_pref3"] = _fmt((hmt_p3 - hy_p3) if (hmt_p3 is not None and hy_p3 is not None) else None, 4)
        res_out["unip_pat_f_mt"] = _fmt((hmt_f_full - hy_full) if (hmt_f_full is not None and hy_full is not None) else None, 4)

        # Pairwise unrelated F-F vs M-M local_combination dissimilarity (D_FF - D_MM, excluding direct kin!)
        if compute_dissim:
            # Site-centered LC posteriors (zero where cf < 0.50)
            mu_L = np.where(s_obs_L > 0, (L_p * L_hi).sum(axis=0) / np.maximum(s_obs_L, 1), 0.0)
            X_c = np.where(L_hi, L_p - mu_L[None, :], 0.0).astype(np.float64)
            norms = np.linalg.norm(X_c, axis=1)
            ok_v = norms > 1e-8
            X_u = np.where(ok_v[:, None], X_c / np.maximum(norms[:, None], 1e-12), 0.0)
            cos_mat = X_u @ X_u.T
            dist_mat = 1.0 - np.clip(cos_mat, -1.0, 1.0)
            # Require jointly callable >= 50 LC loci & NOT direct kin
            joint_hi = (L_hi.astype(np.int32) @ L_hi.astype(np.int32).T) >= 50
            valid_pair = joint_hi & (kin_mat < 0.5) & ok_v[:, None] & ok_v[None, :]
            np.fill_diagonal(valid_pair, False)
            # Also track strict non-same-component pairs
            valid_nocomp = valid_pair & (comp_mat < 0.5)

            def _mean_within_sex(vp: np.ndarray, f_mask: np.ndarray) -> tuple[float | None, float | None, int, int]:
                fi = np.where(f_mask)[0]
                mi = np.where(~f_mask)[0]
                ff_sub = vp[np.ix_(fi, fi)]
                mm_sub = vp[np.ix_(mi, mi)]
                ff_tri = np.triu(ff_sub, k=1)
                mm_tri = np.triu(mm_sub, k=1)
                n_ff, n_mm = int(ff_tri.sum()), int(mm_tri.sum())
                d_ff = float(dist_mat[np.ix_(fi, fi)][ff_tri].mean()) if n_ff >= 3 else None
                d_mm = float(dist_mat[np.ix_(mi, mi)][mm_tri].mean()) if n_mm >= 3 else None
                return d_ff, d_mm, n_ff, n_mm

            d_ff, d_mm, n_ff_u, n_mm_u = _mean_within_sex(valid_pair, is_f)
            d_ff_nc, d_mm_nc, _, _ = _mean_within_sex(valid_nocomp, is_f)
            diff_d = (d_ff - d_mm) if (d_ff is not None and d_mm is not None) else None
            diff_d_nc = (d_ff_nc - d_mm_nc) if (d_ff_nc is not None and d_mm_nc is not None) else None
            # Quick within-site sex-label permutation p (200 draws per site; deterministic per site)
            perm_p = None
            if diff_d is not None:
                rng_p = np.random.default_rng(int.from_bytes(st_name.encode("utf-8")[:8].ljust(8, b"0"), "little"))
                ge = 0
                n_perm_s = 200
                for _ in range(n_perm_s):
                    fp = rng_p.permutation(is_f)
                    pf, pm, _, _ = _mean_within_sex(valid_pair, fp)
                    if pf is not None and pm is not None and abs(pf - pm) >= abs(diff_d) - 1e-12:
                        ge += 1
                perm_p = (ge + 1) / (n_perm_s + 1)
            res_out["dissim_ff_unrel"] = _fmt(d_ff, 4)
            res_out["dissim_mm_unrel"] = _fmt(d_mm, 4)
            res_out["dissim_diff_ff_minus_mm"] = _fmt(diff_d, 4)
            res_out["dissim_diff_nocomp"] = _fmt(diff_d_nc, 4)
            res_out["dissim_perm_p"] = _fmt(perm_p, 4)
            res_out["n_unrel_ff_pairs"] = n_ff_u
            res_out["n_unrel_mm_pairs"] = n_mm_u

        return res_out

    for st_name in elig_sites:
        mids = sorted(site_members[st_name])
        site_rows.append(_compute_site_metrics(st_name, mids, compute_dissim=True))
        # Held-out (fit + reference) split sensitivity on qualifying sites
        ho_mids = [m for m in mids if role_by_mid[m] != "catalog"]
        if sum(1 for m in ho_mids if sex_by_mid[m] == "M") >= 5 and sum(1 for m in ho_mids if sex_by_mid[m] == "F") >= 5:
            heldout_site_rows.append(_compute_site_metrics(st_name, ho_mids, compute_dissim=True))

    print(f"[{time.monotonic()-t0:.1f}s] Evaluated {len(site_rows)} atlas sites and {len(heldout_site_rows)} held-out sites", flush=True)

    # ------------------------------------------------------------------
    # Pooled Group Meta-Analyses (Controls, High-Power, Held-out, UDG, Regions)
    # ------------------------------------------------------------------
    def _f(v: str) -> float | None:
        return None if v in ("", ".") else float(v)

    metric_cols = [
        ("lc_all_post", "lc_all_post_beta", "lc_all_post_se"),
        ("lc_all_flg", "lc_all_flg_beta", "lc_all_flg_se"),
        ("lc_lfokin_post", "lc_lfokin_post_beta", "lc_lfokin_post_se"),
        ("lc_lfokin_flg", "lc_lfokin_flg_beta", "lc_lfokin_flg_se"),
        ("lc_lfokin_cfmatch", "lc_lfokin_post_cfmatch", None),
        ("lc_lfo05_post", "lc_lfo05_post_beta", "lc_lfo05_post_se"),
        ("lc_lfo15_post", "lc_lfo15_post_beta", "lc_lfo15_post_se"),
        ("lc_lfocomp_post", "lc_lfocomp_post_beta", "lc_lfocomp_post_se"),
        ("lc_onecomp_post", "lc_onecomp_post_beta", "lc_onecomp_post_se"),
        ("lc_onecomp_cfmatch", "lc_onecomp_post_cfmatch", None),
        ("dissim_ff_minus_mm", "dissim_diff_ff_minus_mm", None),
        ("dissim_nocomp", "dissim_diff_nocomp", None),
        ("s73_lfokin_post", "s73_lfokin_post_beta", "s73_lfokin_post_se"),
        ("s73_outside_post", "s73_outside_post_beta", "s73_outside_post_se"),
        ("s73_outside_cfmatch", "s73_outside_post_cfmatch", None),
        ("neg_comm_lc_post", "neg_comm_lc_post_beta", "neg_comm_lc_post_se"),
        ("neg_comm_lc_cfmatch", "neg_comm_lc_post_cfmatch", None),
        ("neg_ooa_post", "neg_ooa_post_beta", "neg_ooa_post_se"),
        ("neg_ooa_cfmatch", "neg_ooa_post_cfmatch", None),
    ]

    groups_to_pool: list[tuple[str, list[dict[str, Any]]]] = [
        ("Patrilocal_10_controls", [r for r in site_rows if r["control_group"] == "patrilocal_control"]),
        ("Matrilocal_2_controls", [r for r in site_rows if r["control_group"] == "matrilocal_control"]),
        ("Bilateral_Urban_5_controls", [r for r in site_rows if r["control_group"] == "bilateral_urban_control"]),
        ("All_164_sites", site_rows),
        ("HighPower_8M8F_sites", [r for r in site_rows if r["n_male"] >= 8 and r["n_female"] >= 8]),
        ("HeldOut_FitRef_sites", heldout_site_rows),
        ("HeldOut_Patrilocal_controls", [r for r in heldout_site_rows if r["control_group"] == "patrilocal_control"]),
        ("UDG_treated_sites_only", [r for r in site_rows if r["n_udg_minus"] == 0]),
        ("UDG_minus_heavy_sites", [r for r in site_rows if r["n_udg_minus"] >= 0.5 * r["n_total"]]),
        ("Uniparental_patrilocal_topQ", [r for r in site_rows if (_f(r["unip_pat_full"]) or -9) > 0.15]),
        ("Uniparental_nonpat_bottom", [r for r in site_rows if _f(r["unip_pat_full"]) is not None and _f(r["unip_pat_full"]) <= 0.0]),
        ("IBD_patrilocal_sites", [r for r in site_rows if (_f(r["ibd_pat_asym"]) or -9) > 0.01]),
        ("IBD_matrilocal_sites", [r for r in site_rows if _f(r["ibd_pat_asym"]) is not None and _f(r["ibd_pat_asym"]) < -0.01]),
    ]
    # Add major macro-regions & European panels with >= 5 sites
    by_reg = defaultdict(list)
    by_pan = defaultdict(list)
    for r in site_rows:
        by_reg[r["region12"]].append(r)
        by_pan[r["panel"]].append(r)
    for reg, rs in sorted(by_reg.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(rs) >= 5:
            groups_to_pool.append((f"Region:{reg}", rs))
    for pan, rs in sorted(by_pan.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(rs) >= 5:
            groups_to_pool.append((f"Panel:{pan}", rs))

    meta_rows: list[dict[str, Any]] = []
    for gname, rs in groups_to_pool:
        for mname, bcol, secol in metric_cols:
            vals, ses = [], []
            for r in rs:
                bv = _f(r[bcol])
                sv = _f(r[secol]) if secol else None
                if bv is None:
                    continue
                if secol and (sv is None or sv <= 1e-9):
                    continue
                vals.append(bv)
                if secol:
                    ses.append(sv)
            ns = len(vals)
            if ns == 0:
                continue
            n_pos = sum(1 for v in vals if v > 0)
            n_neg = sum(1 for v in vals if v < 0)
            mean_v = float(np.mean(vals))
            med_v = float(np.median(vals))
            p_sign = _exact_binom_p(n_pos, n_pos + n_neg)
            p_wilc = _wilcoxon_signed_rank_p(vals)
            ivw_est = ivw_se = ivw_p = None
            if secol and ses:
                w = np.array([1.0 / (s * s) for s in ses], dtype=np.float64)
                ivw_est = float(np.sum(w * np.array(vals)) / np.sum(w))
                ivw_se = float(1.0 / math.sqrt(float(np.sum(w))))
                ivw_p = _normal_two_sided_p(ivw_est / ivw_se)
            meta_rows.append({
                "group": gname,
                "metric": mname,
                "n_sites": ns,
                "n_pos_f_gt_m": n_pos,
                "n_neg_m_gt_f": n_neg,
                "mean_diff": _fmt(mean_v, 4),
                "median_diff": _fmt(med_v, 4),
                "ivw_beta": _fmt(ivw_est, 4),
                "ivw_se": _fmt(ivw_se, 4),
                "ivw_p": _fmt(ivw_p, 5),
                "sign_p": _fmt(p_sign, 5),
                "wilcoxon_p": _fmt(p_wilc, 5),
            })

    # ------------------------------------------------------------------
    # Cross-site Spearman correlations vs external uniparental & IBD patrilocality
    # ------------------------------------------------------------------
    corr_rows: list[dict[str, Any]] = []
    ext_benchmarks = [
        ("unip_pat_full", "H_mt - H_Y (full labels)"),
        ("unip_pat_pref3", "H_mt - H_Y (3-char prefix)"),
        ("unip_pat_f_mt", "H_mt_female - H_Y"),
        ("ibd_pat_asym", "IBD M-M minus F-F rate"),
    ]
    auto_metrics = [
        ("lc_all_post_beta", "site_rare_lc_all_post"),
        ("lc_lfokin_post_beta", "site_rare_lc_lfokin_post"),
        ("lc_lfokin_post_cfmatch", "site_rare_lc_lfokin_cfmatch"),
        ("lc_lfocomp_post_beta", "site_rare_lc_lfocomp_post"),
        ("lc_onecomp_post_beta", "site_rare_lc_onecomp_post"),
        ("dissim_diff_ff_minus_mm", "pairwise_dissim_FF_minus_MM"),
        ("dissim_diff_nocomp", "pairwise_dissim_nocomp"),
        ("s73_lfokin_post_beta", "site_rare_s73_lfokin_post"),
        ("s73_outside_post_beta", "outside_region_s73_post"),
        ("neg_comm_lc_post_beta", "neg_ctrl_common_lc_post"),
        ("neg_ooa_post_beta", "neg_ctrl_deep_ooa_post"),
    ]
    for scope_name, rs_sub in (
        ("All_164_sites", site_rows),
        ("HighPower_8M8F_sites", [r for r in site_rows if r["n_male"] >= 8 and r["n_female"] >= 8]),
        ("HeldOut_FitRef_sites", heldout_site_rows),
    ):
        for ek, elab in ext_benchmarks:
            for ak, alab in auto_metrics:
                xv = [_f(r[ek]) for r in rs_sub]
                yv = [_f(r[ak]) for r in rs_sub]
                rho, pval, n_pts = _spearman_corr_perm(xv, yv, n_perm=2000, seed=20261230)
                corr_rows.append({
                    "scope": scope_name,
                    "external_benchmark": ek,
                    "autosomal_metric": alab,
                    "n_sites": n_pts,
                    "spearman_rho": _fmt(rho, 4),
                    "perm_p_two_sided": _fmt(pval, 5),
                })

    # Also record the internal external-vs-external correlation (uniparental vs IBD) as a ground-truth check!
    for scope_name, rs_sub in (("All_164_sites", site_rows), ("HighPower_8M8F_sites", [r for r in site_rows if r["n_male"] >= 8 and r["n_female"] >= 8])):
        rho, pval, n_pts = _spearman_corr_perm([_f(r["unip_pat_full"]) for r in rs_sub], [_f(r["ibd_pat_asym"]) for r in rs_sub], n_perm=2000, seed=20261230)
        corr_rows.append({
            "scope": scope_name,
            "external_benchmark": "unip_pat_full",
            "autosomal_metric": "CHECK_ibd_pat_asym",
            "n_sites": n_pts,
            "spearman_rho": _fmt(rho, 4),
            "perm_p_two_sided": _fmt(pval, 5),
        })

    # ------------------------------------------------------------------
    # Write tracked TSVs + inputs.tsv + study75_summary.json
    # ------------------------------------------------------------------
    def _write_tsv(path: Path, rows: list[dict[str, Any]]) -> str:
        cols = list(rows[0].keys())
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        return file_sha256(path)

    pins = catalog_pins()
    input_rows = [
        {"input_key": "atlas_catalog_manifest", "artifact_name": "manifest.json", "sha256": pins["store_manifest"]},
        {"input_key": "genetic_networks_collection", "artifact_name": pins["collection"], "sha256": pins["collection"]},
        {"input_key": "bundle_merge_manifest.tsv", "artifact_name": "merge_manifest.tsv", "sha256": pins["merge_manifest"]},
        {"input_key": "bundle_panel.tsv", "artifact_name": "panel.tsv", "sha256": pins["panel_tsv"]},
        {"input_key": "bundle_markers.snp", "artifact_name": "markers.snp", "sha256": pins["markers_snp"]},
        {"input_key": "study73_all_rare_haplotypes", "artifact_name": "all_rare_haplotypes.tsv", "sha256": s73_sha},
        {"input_key": "genetic_pattern_atlas_commit", "artifact_name": "git_commit", "sha256": args.atlas_commit},
    ]

    ctrl_only_rows = [r for r in site_rows if r["control_group"] != "atlas_other"]
    output_digests = {
        "inputs.tsv": _write_tsv(out_dir / "inputs.tsv", input_rows),
        "site_sex_mobility.tsv": _write_tsv(out_dir / "site_sex_mobility.tsv", site_rows),
        "control_cemeteries.tsv": _write_tsv(out_dir / "control_cemeteries.tsv", ctrl_only_rows),
        "heldout_site_sex_mobility.tsv": _write_tsv(out_dir / "heldout_site_sex_mobility.tsv", heldout_site_rows),
        "group_meta_summary.tsv": _write_tsv(out_dir / "group_meta_summary.tsv", meta_rows),
        "benchmark_correlations.tsv": _write_tsv(out_dir / "benchmark_correlations.tsv", corr_rows),
    }

    meta_map = {(r["group"], r["metric"]): r for r in meta_rows}
    neg_ooa_all = _f(meta_map[("All_164_sites", "neg_ooa_post")]["mean_diff"])
    neg_comm_all = _f(meta_map[("All_164_sites", "neg_comm_lc_post")]["mean_diff"])
    pat_all = meta_map[("Patrilocal_10_controls", "lc_all_post")]
    pat_lfok = meta_map[("Patrilocal_10_controls", "lc_lfokin_post")]
    pat_one = meta_map[("Patrilocal_10_controls", "lc_onecomp_post")]

    controls = {
        "c1_negative_ctrl_ooa_centered": (neg_ooa_all is not None and abs(neg_ooa_all) < 0.15),
        "c1_negative_ctrl_common_lc_centered": (neg_comm_all is not None and abs(neg_comm_all) < 0.15),
        "c2_all_17_prereg_controls_present": (len(ctrl_only_rows) == 17),
        "c3_patrilocal_lc_all_positive": ((_f(pat_all["ivw_beta"]) or 0.0) > 0.0),
        "c3_patrilocal_lc_lfokin_positive": ((_f(pat_lfok["ivw_beta"]) or 0.0) > 0.0),
        "c3_patrilocal_lc_onecomp_positive": ((_f(pat_one["ivw_beta"]) or 0.0) > 0.0),
    }

    summary = {
        "study": "75_sex_biased_local_mobility",
        "versions": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "toolkit": data.versions,
            "atlas_commit": args.atlas_commit,
        },
        "pins": {r["input_key"]: r["sha256"] for r in input_rows},
        "counts": {
            "n_catalog_people": n_all,
            "n_sex_typed": len(sex_by_mid),
            "n_eligible_sites_5M5F": len(site_rows),
            "n_eligible_people_5M5F": sum(r["n_total"] for r in site_rows),
            "n_highpower_sites_8M8F": sum(1 for r in site_rows if r["n_male"] >= 8 and r["n_female"] >= 8),
            "n_heldout_sites_5M5F": len(heldout_site_rows),
            "n_patrilocal_controls": sum(1 for r in ctrl_only_rows if r["control_group"] == "patrilocal_control"),
            "n_matrilocal_controls": sum(1 for r in ctrl_only_rows if r["control_group"] == "matrilocal_control"),
            "n_bilateral_controls": sum(1 for r in ctrl_only_rows if r["control_group"] == "bilateral_urban_control"),
            "n_local_combinations": len(lc_ids),
            "n_rare_haplotypes": len(rare_ids),
        },
        "controls": controls,
        "output_sha256": output_digests,
    }
    (out_dir / "study75_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(f"[{time.monotonic()-t0:.1f}s] Done. Controls: {controls}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--study73-tsv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--atlas-commit", type=str, default="bbc951afdfa756861258fd918d681be1f94588ba")
    run_study(parser.parse_args())


if __name__ == "__main__":
    main()
