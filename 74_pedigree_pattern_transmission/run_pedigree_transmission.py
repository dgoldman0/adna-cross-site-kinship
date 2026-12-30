#!/usr/bin/env python3
"""Study 74: Pedigree transmission, multi-chromosome dissolution, and sex-biased entry
of autosomal patterns and empirical biographies across 621 directed ancient parent-child pairs.

Strictly read-only on pinned public archives:
- atlas-catalog store (manifest SHA-256 91f503e7...)
- cumulative biography history graph (graph.json SHA-256 f7734405...)
- genetic-networks release 5b5f6c49... & 45-panel bundle 8baa81f0...
- Study 73 classified rare haplotypes (all_rare_haplotypes.tsv SHA-256 66fc51eb...)
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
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
from pattern_atlas.components import catalog_members
from pattern_atlas.history import Catalog, HistoryGraph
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


def load_verified_catalog(store_dir: Path, panel_dir: Path, release_dir: Path) -> CatalogInputs:
    """Verify every frozen SHA-256 pin and load atlas-catalog with exact role isolation."""
    versions = toolkit_versions()
    if file_sha256(store_dir / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest mismatch")
    if file_sha256(release_dir / "checksums.tsv") != COLLECTION:
        raise ValueError("Genetic Networks collection mismatch")
    for name in ("merge_manifest.tsv", "panel.tsv", "panel.npz", "markers.snp"):
        expected = GRID if name == "markers.snp" else PINS["catalog"][name]
        if file_sha256(panel_dir / name) != expected:
            raise ValueError(f"Panel input mismatch: {name}")
    store = AtlasStore.load(store_dir, load_profiles=True, load_incidences=True)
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

# Frozen Study 74 SHA-256 pins
PIN_HISTORY_GRAPH = "f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f"
PIN_STUDY73_TSV = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"
PIN_BIO_SUMMARY = "c741fd49bbc06e897d87bde45ece96a08e1e58ff03691c0e6dbf7ba759bd4a59"

AVAR_SITES = {
    "Rákóczifalva": "Rákóczifalva",
    "Mödling": "Mödling",
    "Kunszállás": "Kunszállás",
    "Leobersdorf": "Leobersdorf",
}

PATRILOCAL_SITE_PREFIXES = (
    "Rákóczifalva",
    "Mödling",
    "Leobersdorf",
    "Kunszállás",
    "Niederwünsch",
    "Leubingen",
    "Koszyce",
)

CARPATHIAN_BRANCH_CLUSTERS = {
    "rcl_4ef5e5240f14fac0:h1": "chr20_siberian_branch",
    "rcl_dced8c105a7e93c5:h1": "chr21_ne_asian_branch",
}

# Shared read-only worker context (populated before fork)
_WORKER_CTX: dict[str, Any] = {}


def _fmt(v: float | None, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "."
    return f"{v:.{digits}f}"


def _exact_binom_p_two_sided(k: int, n: int) -> float | None:
    if n <= 0:
        return None
    m = min(k, n - k)
    # Exact sum of C(n, i) / 2^n using integer arithmetic
    num = sum(math.comb(n, i) for i in range(m + 1))
    # Divide carefully for large n
    p = min(1.0, 2.0 * math.exp(math.log(num) - n * math.log(2.0)))
    return float(p)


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
        avg_rank = 0.5 * (i + j) + 1.0
        for idx in range(i, j + 1):
            ranks[order[idx]] = avg_rank
        t = j - i + 1
        if t > 1:
            tie_adj += t * (t * t - 1)
        i = j + 1
    w_pos = sum(ranks[idx] for idx in range(n) if nz[idx] > 0)
    w_neg = sum(ranks[idx] for idx in range(n) if nz[idx] < 0)
    w = min(w_pos, w_neg)
    if n <= 16 and tie_adj == 0:
        # Exact enumeration over 2^n sign assignments
        total = 1 << n
        count = 0
        int_ranks = [int(round(r)) for r in ranks]
        for mask in range(total):
            s = 0
            for b in range(n):
                if (mask >> b) & 1:
                    s += int_ranks[b]
            if s <= w + 1e-9:
                count += 1
        return min(1.0, 2.0 * count / total)
    mean_w = n * (n + 1) / 4.0
    var_w = (n * (n + 1) * (2 * n + 1) - 0.5 * tie_adj) / 24.0
    if var_w <= 0.0:
        return 1.0
    z = (abs(w_pos - mean_w) - 0.5) / math.sqrt(var_w)
    z = max(0.0, z)
    return float(math.erfc(z / math.sqrt(2.0)))


def _site_bucket(site: str) -> str:
    for prefix, label in AVAR_SITES.items():
        if site.startswith(prefix):
            return label
    if site.startswith("Niederwünsch"):
        return "Niederwünsch"
    if site.startswith("Leubingen"):
        return "Leubingen-1"
    if site.startswith("Koszyce"):
        return "Koszyce-3"
    if site.startswith("Winterbourne Kingston") or site.startswith("Winterborne Kingston"):
        return "Winterbourne Kingston"
    if site.startswith("Polgár-Basatanya"):
        return "Polgár-Basatanya"
    if site.startswith("Erfurt"):
        return "Erfurt"
    return site or "Unknown"


def _is_patrilocal_site(site: str) -> bool:
    return any(site.startswith(p) for p in PATRILOCAL_SITE_PREFIXES)


def _score_chrom(chrom: int) -> dict[str, Any]:
    """Fit exact catalog-only two-copy & chain models on one chromosome and score all 13,152 people."""
    ctx = _WORKER_CTX
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    cat_idx = ctx["cat_idx"]
    positions = ctx["positions"]
    bio_sld_needed: set[str] = ctx["bio_sld_needed"]
    cross_sld_needed: set[str] = ctx["cross_sld_needed"]
    eval_rows: np.ndarray = ctx["eval_rows"]

    # 1. Fit all short_ld windows on this chromosome
    sld_vid_to_sf: dict[str, tuple[dict[str, Any], int]] = {}
    cross_sld_out: dict[str, tuple[np.ndarray, np.ndarray]] = {}  # vid -> (p_eval, cf_eval)
    bio_sld_out: list[dict[str, Any]] = []

    for entry in ctx["sld_by_chrom"][chrom]:
        cols = entry["cols"]
        s_bp = int(positions[int(cols[0])])
        e_bp = int(positions[int(cols[-1])])
        dos = unpack_dosage(packed, all_rows, cols)
        draws = single_draws(dos)
        mod = fit_short_ld_two_copy(draws[cat_idx], entry["seq"], entry["p_ref"])
        post = two_copy_carrier_posterior(draws, mod, mode="pseudohaploid")
        obs = (draws >= 0).any(axis=1)
        cf = (draws >= 0).mean(axis=1).astype(np.float32)
        masked = in_masked_region(chrom, s_bp, e_bp)
        sf_rec = {
            "vid": entry["vids"][0],
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": float(entry["start_cm"]),
            "end_cm": float(entry["end_cm"]),
            "n_markers": int(len(cols)),
            "draws": draws,
            "model": mod,
            "post": post,
            "obs": obs,
            "cf": cf,
            "masked": masked,
        }
        for rnk, vid in enumerate(entry["vids"]):
            sld_vid_to_sf[vid] = (sf_rec, rnk)
            if vid in cross_sld_needed:
                p_v = np.where(obs, post[:, rnk], np.nan).astype(np.float32)
                cross_sld_out[vid] = (p_v[eval_rows].copy(), cf[eval_rows].copy())
            bio_tok = f"sld:{entry['vids'][0]}:s{rnk + 1}"
            if bio_tok in bio_sld_needed:
                p_vec = np.where(obs, post[:, rnk], np.nan).astype(np.float32)
                pi_cat = float(mod.pi[rnk + 1])
                bio_sld_out.append({
                    "pattern_id": bio_tok,
                    "chrom": chrom,
                    "tier": "short_ld",
                    "n_markers": int(len(cols)),
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "start_cm": float(entry["start_cm"]),
                    "end_cm": float(entry["end_cm"]),
                    "pi_cat": pi_cat,
                    "p": p_vec,
                    "obs": obs,
                    "cf": cf,
                    "n_minor": None,
                })

    # 2. All connected rare_pair clusters (3,131 clusters -> 3,204 haplotypes)
    rare_out: list[dict[str, Any]] = []
    for cl in ctx["clusters_by_chrom"][chrom]:
        cols = cl.cols
        s_bp = int(cl.bps[0])
        e_bp = int(cl.bps[-1])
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
            rare_out.append({
                "pattern_id": pid,
                "chrom": chrom,
                "tier": "rare_pair",
                "n_markers": int(len(cols)),
                "start_bp": s_bp,
                "end_bp": e_bp,
                "start_cm": float(cl.start_cm),
                "end_cm": float(cl.end_cm),
                "pi_cat": float(mod.pi[k_i + 1]),
                "p": p_vec,
                "obs": obs,
                "cf": cf,
                "n_minor": n_minor,
            })

    # 3. All local_combination chains
    lc_out: list[dict[str, Any]] = []
    for lc in ctx["lc_by_chrom"][chrom]:
        part_vids = lc["parts"]
        if not all(pv in sld_vid_to_sf for pv in part_vids) or len(part_vids) < 2:
            continue
        part_models, part_draws, target_states = [], [], []
        starts_cm, ends_cm, all_bp = [], [], []
        n_mk = 0
        for pvid in part_vids:
            sf, rnk = sld_vid_to_sf[pvid]
            part_models.append(sf["model"])
            part_draws.append(sf["draws"])
            target_states.append(rnk + 1)
            starts_cm.append(sf["start_cm"])
            ends_cm.append(sf["end_cm"])
            all_bp.extend([sf["start_bp"], sf["end_bp"]])
            n_mk += sf["n_markers"]
        s_bp, e_bp = min(all_bp), max(all_bp)
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        gaps = [max(0.05, starts_cm[i + 1] - ends_cm[i]) for i in range(len(part_models) - 1)]
        ch_mod = fit_chain_model([d[cat_idx] for d in part_draws], part_models, gaps)
        p_vec = chain_target_posterior(part_draws, ch_mod, target_states, mode="pseudohaploid")
        obs = np.isfinite(p_vec)
        cf = np.mean([(d >= 0).mean(axis=1) for d in part_draws], axis=0).astype(np.float32)
        p_path = float(ch_mod.part_models[0].pi[target_states[0]])
        for ti in range(len(part_models) - 1):
            p_path *= float(ch_mod.transitions[ti][target_states[ti], target_states[ti + 1]])
        lc_out.append({
            "pattern_id": f"lc:{lc['vid']}",
            "chrom": chrom,
            "tier": "local_combination",
            "n_markers": int(n_mk),
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": float(min(starts_cm)),
            "end_cm": float(max(ends_cm)),
            "pi_cat": p_path,
            "p": np.where(obs, p_vec, np.nan).astype(np.float32),
            "obs": obs,
            "cf": cf,
            "n_minor": None,
        })

    return {
        "chrom": chrom,
        "rare": rare_out,
        "lc": lc_out,
        "bio_sld": bio_sld_out,
        "cross_sld": cross_sld_out,
    }


def extract_pedigrees(
    release_dir: Path,
    panel_dir: Path,
    cohort,
) -> dict[str, Any]:
    """Extract verified directed parent-child DAG, full siblings, trios, chains, and matched site controls."""
    idx_by_mid = cohort.index_by_person
    n_all = len(cohort.members)

    # Load sex, snps_1240k, tv_only_guard from panel.tsv + fallback sex from regional_annotations.tsv
    sex_by_mid: dict[str, str] = {}
    snps_by_mid: dict[str, int] = {}
    tv_guard_by_mid: dict[str, int] = {}
    country_by_mid: dict[str, str] = {}
    site_by_mid: dict[str, str] = {}
    panel_by_mid: dict[str, str] = {}
    family_by_mid: dict[str, str] = {}

    for m in cohort.members:
        mid = m.master_id
        family_by_mid[mid] = m.family
        country_by_mid[mid] = m.country(prefer_registry=True)
        site_by_mid[mid] = str(m.registry.get("site") or m.roster.get("site") or "")
        panel_by_mid[mid] = m.primary_panel
        s = (m.roster.get("sex") or "").strip()
        if s in ("M", "F"):
            sex_by_mid[mid] = s
        snps_raw = (m.roster.get("snps_1240k") or "").strip()
        snps_by_mid[mid] = int(float(snps_raw)) if snps_raw and snps_raw not in ("..", "NA") else 0
        tv_guard_by_mid[mid] = 1 if (m.roster.get("tv_only_guard") or "").strip() == "1" else 0

    with (release_dir / "regional_annotations.tsv").open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            mid = r["master_id"]
            if mid not in sex_by_mid and r.get("sex") in ("M", "F"):
                sex_by_mid[mid] = r["sex"]

    # Map genetic_id -> master_id and record all measured IBD links in merged.jsonl
    gid_to_mid: dict[str, str] = {}
    linked_pairs: set[tuple[str, str]] = set()
    with (release_dir / "merged.jsonl").open() as f:
        for line in f:
            d = json.loads(line)
            k = d.get("kind")
            if k == "person":
                mid = d.get("master_id") or d["id"]
                gid_to_mid[d["id"]] = mid
            elif k == "link":
                a = gid_to_mid.get(d["a"], d["a"])
                b = gid_to_mid.get(d["b"], d["b"])
                if a != b:
                    linked_pairs.add((min(a, b), max(a, b)))

    directed_pc: dict[tuple[str, str], str] = {}
    undirected_pc: set[tuple[str, str]] = set()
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
                pair_sorted = (min(ma, mb), max(ma, mb))
                linked_pairs.add(pair_sorted)
                par = d.get("parent")
                src = str(d.get("source") or "")
                if ev == "parent_child":
                    if par in (a, b):
                        pm = gid_to_mid.get(par, par)
                        cm = mb if par == a else ma
                        if (cm, pm) in directed_pc:
                            raise ValueError(f"Opposite-direction parent_child conflict: {pm} <-> {cm}")
                        directed_pc[(pm, cm)] = path.name
                    else:
                        undirected_pc.add(pair_sorted)
                elif "full_sibling" in src or "VERIFIED_FULL_SIB" in src:
                    full_sibs[pair_sorted] = path.name

    # Filter to catalog universe (13,152)
    pc_edges = sorted((p, c) for (p, c) in directed_pc if p in idx_by_mid and c in idx_by_mid)
    sib_edges = sorted((a, b) for (a, b) in full_sibs if a in idx_by_mid and b in idx_by_mid)

    # DAG & leakage integrity assertions
    for p, c in pc_edges:
        rp, rc = cohort.members[idx_by_mid[p]].role, cohort.members[idx_by_mid[c]].role
        if rp == "catalog" or rc == "catalog":
            raise ValueError(f"Catalog leakage in directed PC pair: {p}({rp}) -> {c}({rc})")
    for a, b in sib_edges:
        ra, rb = cohort.members[idx_by_mid[a]].role, cohort.members[idx_by_mid[b]].role
        if ra == "catalog" or rb == "catalog":
            raise ValueError(f"Catalog leakage in full-sibling pair: {a}({ra}) - {b}({rb})")

    parents_of: dict[str, set[str]] = defaultdict(set)
    children_of: dict[str, set[str]] = defaultdict(set)
    for p, c in pc_edges:
        parents_of[c].add(p)
        children_of[p].add(c)

    # Verify <= 2 parents, 0 same-sex conflicts, 0 directed cycles
    for c, ps in parents_of.items():
        if len(ps) > 2:
            raise ValueError(f"Child {c} has >2 parents: {ps}")
        if len(ps) == 2:
            p1, p2 = sorted(ps)
            s1, s2 = sex_by_mid.get(p1), sex_by_mid.get(p2)
            if s1 in ("M", "F") and s2 in ("M", "F") and s1 == s2:
                raise ValueError(f"Same-sex 2-parent conflict on {c}: {p1}({s1}), {p2}({s2})")

    vis: dict[str, int] = {}

    def _dfs(u: str) -> None:
        vis[u] = 1
        for v in sorted(children_of[u]):
            if vis.get(v) == 1:
                raise ValueError(f"Directed cycle detected at {u} -> {v}")
            if vis.get(v, 0) == 0:
                _dfs(v)
        vis[u] = 2

    for u in sorted(children_of):
        if vis.get(u, 0) == 0:
            _dfs(u)

    # Build trios (140 M+F + 6 unannotated = 146 total), couples, multi-gen chains, pedigree components
    mf_trios: list[tuple[str, str, str]] = []  # (father, mother, child)
    all_trios: list[tuple[str, str, str]] = []  # (p1, p2, child)
    couples: dict[tuple[str, str], list[str]] = defaultdict(list)
    for c in sorted(parents_of):
        ps = sorted(parents_of[c])
        if len(ps) == 2:
            p1, p2 = ps
            s1, s2 = sex_by_mid.get(p1), sex_by_mid.get(p2)
            if {s1, s2} == {"M", "F"}:
                father, mother = (p1, p2) if s1 == "M" else (p2, p1)
                mf_trios.append((father, mother, c))
                all_trios.append((father, mother, c))
                couples[(father, mother)].append(c)
            else:
                all_trios.append((p1, p2, c))

    chains3 = sorted((gp, p, c) for (gp, p) in pc_edges for c in sorted(children_of[p]))
    chains4 = sorted((ggp, gp, p, c) for (ggp, gp, p) in chains3 for c in sorted(children_of[p]))

    # Connected pedigree components (for family-clustered bootstrap resampling!)
    adj: dict[str, set[str]] = defaultdict(set)
    for p, c in pc_edges:
        adj[p].add(c)
        adj[c].add(p)
    for a, b in sib_edges:
        adj[a].add(b)
        adj[b].add(a)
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

    # Same-site unrelated baseline pairs for sites containing directed PC pairs
    pc_sites = {site_by_mid[c] for _, c in pc_edges if site_by_mid.get(c)}
    by_site: dict[str, list[str]] = defaultdict(list)
    for m in cohort.members:
        s = site_by_mid[m.master_id]
        if s in pc_sites:
            by_site[s].append(m.master_id)

    unrel_pairs_by_site: dict[str, list[tuple[str, str]]] = {}
    rng_u = np.random.default_rng(20261230)
    all_unrel_pairs: list[tuple[str, str, str]] = []  # (site, a, b)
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
        # Cap at 500 deterministic pairs per huge site so huge sites don't dominate memory/time
        if len(cands) > 500:
            pick = sorted(rng_u.choice(len(cands), size=500, replace=False).tolist())
            cands = [cands[k] for k in pick]
        unrel_pairs_by_site[s] = cands
        for a, b in cands:
            all_unrel_pairs.append((s, a, b))

    return {
        "pc_edges": pc_edges,
        "sib_edges": sib_edges,
        "mf_trios": mf_trios,
        "all_trios": all_trios,
        "couples": dict(couples),
        "chains3": chains3,
        "chains4": chains4,
        "parents_of": dict(parents_of),
        "children_of": dict(children_of),
        "comp_of": comp_of,
        "n_components": cid,
        "sex": sex_by_mid,
        "snps": snps_by_mid,
        "tv_guard": tv_guard_by_mid,
        "country": country_by_mid,
        "site": site_by_mid,
        "panel": panel_by_mid,
        "family": family_by_mid,
        "linked_pairs": linked_pairs,
        "unrel_pairs_by_site": unrel_pairs_by_site,
        "all_unrel_pairs": all_unrel_pairs,
        "by_site_all": {s: sorted(v) for s, v in by_site.items()},
    }


def _bootstrap_ratio_ci(
    cluster_ids: np.ndarray,
    num: np.ndarray,
    den: np.ndarray,
    *,
    n_boot: int = 1000,
    seed: int = 20261230,
) -> tuple[float | None, float | None]:
    """Family-component-clustered bootstrap 95% CI for sum(num) / sum(den)."""
    if len(cluster_ids) == 0 or float(den.sum()) <= 0.0:
        return None, None
    uniq, inv = np.unique(cluster_ids, return_inverse=True)
    k = len(uniq)
    if k < 2:
        return None, None
    c_num = np.bincount(inv, weights=num, minlength=k)
    c_den = np.bincount(inv, weights=den, minlength=k)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, k, size=(n_boot, k))
    b_den = c_den[idx].sum(axis=1)
    b_num = c_num[idx].sum(axis=1)
    ok = b_den > 0
    if ok.sum() < 20:
        return None, None
    ratios = b_num[ok] / b_den[ok]
    lo, hi = np.quantile(ratios, [0.025, 0.975])
    return float(lo), float(hi)


def run_study(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify pinned SHA-256 digests before loading
    graph_sha = file_sha256(args.history_dir / "graph.json")
    if graph_sha != PIN_HISTORY_GRAPH:
        raise ValueError(f"Cumulative biography history graph SHA mismatch: {graph_sha}")
    s73_sha = file_sha256(args.study73_tsv)
    if s73_sha != PIN_STUDY73_TSV:
        raise ValueError(f"Study 73 all_rare_haplotypes.tsv SHA mismatch: {s73_sha}")

    data = load_verified_catalog(args.store, args.panel_dir, args.release_dir)
    cohort = data.cohort
    idx_by_mid = cohort.index_by_person
    n_all = len(cohort.members)
    print(f"[{time.monotonic()-t0:.1f}s] Loaded pinned catalog: {n_all} people, {len(data.store.vertices)} vertices", flush=True)

    # 2. Load 28 wired empirical biographies from cumulative history graph
    cat_view = Catalog(STORE_MANIFEST_PIN, catalog_members(data.store))
    history = HistoryGraph.load(args.history_dir, cat_view)
    bio_timelines = sorted(
        [t for t in history.timelines.values() if t.context.startswith("biographies:")],
        key=lambda t: (t.context, t.pattern_id),
    )
    if len(bio_timelines) != 28:
        raise ValueError(f"Expected 28 wired empirical biographies, got {len(bio_timelines)}")

    biographies: list[dict[str, Any]] = []
    bio_members_all: set[str] = set()
    for t in bio_timelines:
        scope = t.context.split(":", 1)[1]
        mems = sorted(history.patterns[t.pattern_id], key=lambda m: history.catalog.members[m].chrom)
        bio_members_all.update(mems)
        biographies.append({
            "pattern_id": t.pattern_id,
            "context": t.context,
            "scope": scope,
            "members": mems,
            "chroms": [history.catalog.members[m].chrom for m in mems],
        })
    if len(bio_members_all) != 132:
        raise ValueError(f"Expected 132 distinct biography constituents, got {len(bio_members_all)}")
    bio_sld_needed = {m for m in bio_members_all if m.startswith("sld:")}
    print(f"[{time.monotonic()-t0:.1f}s] Verified 28 biographies ({len(bio_members_all)} constituents, {len(bio_sld_needed)} short_ld)", flush=True)

    # 3. Load Study 73 rare-haplotype taxonomy
    s73_meta: dict[str, dict[str, str]] = {}
    with args.study73_tsv.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            s73_meta[row["hap_id"]] = row
    if len(s73_meta) != 3204:
        raise ValueError(f"Expected 3,204 rows in Study 73 TSV, got {len(s73_meta)}")

    # 4. Extract pedigrees & matched site controls
    ped = extract_pedigrees(args.release_dir, args.panel_dir, cohort)
    print(
        f"[{time.monotonic()-t0:.1f}s] Pedigrees verified: "
        f"directed_pc={len(ped['pc_edges'])}, full_sibs={len(ped['sib_edges'])}, "
        f"mf_trios={len(ped['mf_trios'])} ({len(ped['couples'])} couples), "
        f"all_trios={len(ped['all_trios'])}, chains3={len(ped['chains3'])}, chains4={len(ped['chains4'])}, "
        f"site_unrel_pairs={len(ped['all_unrel_pairs'])}",
        flush=True,
    )

    # 5. Collect ibd_clade incidences & cross-scale edges for pedigree individuals (Module 4)
    ped_people: set[str] = set()
    for p, c in ped["pc_edges"]:
        ped_people.add(p)
        ped_people.add(c)
    for a, b in ped["sib_edges"]:
        ped_people.add(a)
        ped_people.add(b)
    eval_people_set = set(ped_people)
    for _, a, b in ped["all_unrel_pairs"]:
        eval_people_set.add(a)
        eval_people_set.add(b)
    eval_mids = sorted(eval_people_set)
    eval_rows = np.array([idx_by_mid[m] for m in eval_mids], dtype=np.int64)
    eval_pos_by_mid = {m: i for i, m in enumerate(eval_mids)}

    ibd_by_person: dict[str, set[str]] = defaultdict(set)
    for mid in ped_people:
        for inc in data.store.person_incidences(mid, supported_only=True):
            ibd_by_person[mid].add(inc.vertex_id)
    ped_ibd_vids = {v for vs in ibd_by_person.values() for v in vs}

    ibd_interior_edges: dict[str, list[tuple[str, float]]] = defaultdict(list)
    ibd_flank_edges: dict[str, list[tuple[str, str, float]]] = defaultdict(list)
    cross_sld_needed: set[str] = set()
    v_meta = data.store.vertices
    for e in data.store.edges.values():
        if e.src_vertex_id not in ped_ibd_vids:
            continue
        if e.relation == "contains_scale":
            src_v = v_meta[e.src_vertex_id]
            dst_v = v_meta[e.dst_vertex_id]
            # Distance inside core from nearest boundary
            dist = min(abs(dst_v.start_cm - src_v.start_cm), abs(src_v.end_cm - dst_v.end_cm))
            ibd_interior_edges[e.src_vertex_id].append((e.dst_vertex_id, float(dist)))
            cross_sld_needed.add(e.dst_vertex_id)
        elif e.relation in ("flank_short_ld_left", "flank_short_ld_right"):
            src_v = v_meta[e.src_vertex_id]
            dst_v = v_meta[e.dst_vertex_id]
            gap = (
                max(0.0, float(src_v.start_cm) - float(dst_v.end_cm))
                if e.relation == "flank_short_ld_left"
                else max(0.0, float(dst_v.start_cm) - float(src_v.end_cm))
            )
            ibd_flank_edges[e.src_vertex_id].append((e.dst_vertex_id, e.relation, gap))
            cross_sld_needed.add(e.dst_vertex_id)
    print(
        f"[{time.monotonic()-t0:.1f}s] Module 4 cross-scale index: "
        f"{len(ped_ibd_vids)} ped ibd_clade cores, {len(cross_sld_needed)} unique attached short_ld templates",
        flush=True,
    )

    # 6. Parallel per-chromosome exact catalog-fitted scoring (deterministic order chrom=1..22)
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
        bio_sld_needed=bio_sld_needed,
        cross_sld_needed=cross_sld_needed,
        eval_rows=eval_rows,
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
    print(f"[{time.monotonic()-t0:.1f}s] Scored all 22 chromosomes across {n_all} individuals", flush=True)

    # Assemble deterministic pattern tables
    patterns: list[dict[str, Any]] = []
    p_cols: list[np.ndarray] = []
    o_cols: list[np.ndarray] = []
    cf_cols: list[np.ndarray] = []
    minor_cols: list[np.ndarray] = []
    cross_sld_scores: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    zero_minor = np.zeros(n_all, dtype=np.int16)
    for res in chrom_results:
        for bucket in ("rare", "lc", "bio_sld"):
            for item in res[bucket]:
                patterns.append({
                    "pattern_id": item["pattern_id"],
                    "chrom": item["chrom"],
                    "tier": item["tier"],
                    "n_markers": item["n_markers"],
                    "start_bp": item["start_bp"],
                    "end_bp": item["end_bp"],
                    "start_cm": item["start_cm"],
                    "end_cm": item["end_cm"],
                    "pi_cat": item["pi_cat"],
                })
                p_cols.append(item["p"])
                o_cols.append(item["obs"])
                cf_cols.append(item["cf"])
                minor_cols.append(item["n_minor"] if item["n_minor"] is not None else zero_minor)
        cross_sld_scores.update(res["cross_sld"])

    pat_idx = {p["pattern_id"]: i for i, p in enumerate(patterns)}
    n_rare = sum(1 for p in patterns if p["tier"] == "rare_pair")
    n_lc = sum(1 for p in patterns if p["tier"] == "local_combination")
    n_bio_sld = sum(1 for p in patterns if p["tier"] == "short_ld")
    if n_rare != 3204:
        raise ValueError(f"Expected 3,204 rare haplotypes, got {n_rare}")
    missing_bio = [m for m in sorted(bio_members_all) if m not in pat_idx]
    if missing_bio:
        raise ValueError(f"Missing biography constituents from scored matrices: {missing_bio[:5]}")
    missing_s73 = [h for h in s73_meta if h not in pat_idx]
    if missing_s73:
        raise ValueError(f"Missing Study 73 haplotypes: {missing_s73[:5]}")

    p_mat = np.column_stack(p_cols)       # (N_all, M) float32
    o_mat = np.column_stack(o_cols)       # (N_all, M) bool
    cf_mat = np.column_stack(cf_cols)     # (N_all, M) float32
    minor_mat = np.column_stack(minor_cols)  # (N_all, M) int16
    is_rare_col = np.array([p["tier"] == "rare_pair" for p in patterns], dtype=bool)

    # Precompute exact carrier / non-carrier boolean matrices
    post_ge80 = o_mat & (np.where(o_mat, p_mat, 0.0) >= 0.80)
    minor_ge2 = o_mat & is_rare_col[None, :] & (minor_mat >= 2)
    flag_mat = post_ge80 | minor_ge2
    non_carrier_mat = (
        o_mat
        & (cf_mat >= 0.50)
        & (np.where(o_mat, p_mat, 1.0) <= 0.05)
        & ((~is_rare_col[None, :]) | (minor_mat == 0))
    )
    print(
        f"[{time.monotonic()-t0:.1f}s] Matrices ready: {len(patterns)} patterns "
        f"(rare={n_rare}, lc={n_lc}, bio_sld={n_bio_sld})",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Output 1: pedigree_inventory.tsv
    # ------------------------------------------------------------------
    inv_rows: list[dict[str, Any]] = []
    # Summarize overall + by top panel + by top site
    def _inv_row(scope_type: str, label: str, pc_sub, sib_sub, trio_sub, c3_sub, c4_sub, unrel_n: int) -> dict[str, Any]:
        c_set = {(f, m) for f, m, _ in trio_sub if ped["sex"].get(f) == "M" and ped["sex"].get(m) == "F"}
        mf_sub = [(f, m, c) for f, m, c in trio_sub if ped["sex"].get(f) == "M" and ped["sex"].get(m) == "F"]
        shared_ibd = sum(1 for p, c in pc_sub if ibd_by_person[p] & ibd_by_person[c])
        return {
            "scope_type": scope_type,
            "label": label,
            "n_directed_pc": len(pc_sub),
            "n_mother_child": sum(1 for p, _ in pc_sub if ped["sex"].get(p) == "F"),
            "n_father_child": sum(1 for p, _ in pc_sub if ped["sex"].get(p) == "M"),
            "n_sex_unknown_parent": sum(1 for p, _ in pc_sub if ped["sex"].get(p) not in ("M", "F")),
            "n_all_trios": len(trio_sub),
            "n_mf_trios": len(mf_sub),
            "n_mf_couples": len(c_set),
            "n_full_sibs": len(sib_sub),
            "n_3gen_chains": len(c3_sub),
            "n_4gen_chains": len(c4_sub),
            "n_pc_shared_ibd_clade": shared_ibd,
            "n_same_site_unrel_pairs": unrel_n,
        }

    inv_rows.append(_inv_row(
        "global", "ALL_DIRECTED_PEDIGREES",
        ped["pc_edges"], ped["sib_edges"], ped["all_trios"],
        ped["chains3"], ped["chains4"], len(ped["all_unrel_pairs"]),
    ))
    panel_pc = defaultdict(list)
    for p, c in ped["pc_edges"]:
        panel_pc[ped["panel"][c] or "unassigned"].append((p, c))
    for pan, pcs in sorted(panel_pc.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        s_set = {ped["site"][c] for _, c in pcs}
        inv_rows.append(_inv_row(
            "panel", pan, pcs,
            [(a, b) for a, b in ped["sib_edges"] if (ped["panel"][a] or "unassigned") == pan],
            [t for t in ped["all_trios"] if (ped["panel"][t[2]] or "unassigned") == pan],
            [ch for ch in ped["chains3"] if (ped["panel"][ch[2]] or "unassigned") == pan],
            [ch for ch in ped["chains4"] if (ped["panel"][ch[3]] or "unassigned") == pan],
            sum(len(ped["unrel_pairs_by_site"].get(s, [])) for s in s_set),
        ))
    site_pc = defaultdict(list)
    for p, c in ped["pc_edges"]:
        site_pc[_site_bucket(ped["site"][c])].append((p, c))
    for sb, pcs in sorted(site_pc.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:15]:
        raw_sites = {ped["site"][c] for _, c in pcs}
        inv_rows.append(_inv_row(
            "top_site", sb, pcs,
            [(a, b) for a, b in ped["sib_edges"] if _site_bucket(ped["site"][a]) == sb],
            [t for t in ped["all_trios"] if _site_bucket(ped["site"][t[2]]) == sb],
            [ch for ch in ped["chains3"] if _site_bucket(ped["site"][ch[2]]) == sb],
            [ch for ch in ped["chains4"] if _site_bucket(ped["site"][ch[3]]) == sb],
            sum(len(ped["unrel_pairs_by_site"].get(s, [])) for s in raw_sites),
        ))

    # ------------------------------------------------------------------
    # MODULE 1: Physical Mendelian Transmission & Trans-Phase Audit
    # ------------------------------------------------------------------
    pattern_groups: dict[str, np.ndarray] = {}
    all_idx = np.arange(len(patterns))
    pattern_groups["all_rare_pair"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair"], dtype=np.int64)
    pattern_groups["rare_m2"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and p["n_markers"] == 2], dtype=np.int64)
    pattern_groups["rare_m3plus"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and p["n_markers"] >= 3], dtype=np.int64)
    pattern_groups["study73_regional"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and s73_meta[p["pattern_id"]]["primary_class"] == "regional_lineage_marker"], dtype=np.int64)
    pattern_groups["study73_regional_tier1"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and s73_meta[p["pattern_id"]]["regional_tier"] == "tier1_mini_y"], dtype=np.int64)
    pattern_groups["study73_deep_ooa"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and s73_meta[p["pattern_id"]]["primary_class"] == "deep_ooa_or_pre_lgm"], dtype=np.int64)
    pattern_groups["study73_structural"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and s73_meta[p["pattern_id"]]["primary_class"] == "structural_or_pericentromeric"], dtype=np.int64)
    pattern_groups["study73_diffuse"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "rare_pair" and s73_meta[p["pattern_id"]]["primary_class"] == "pan_continental_diffuse"], dtype=np.int64)
    pattern_groups["local_combination"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "local_combination"], dtype=np.int64)
    pattern_groups["biography_short_ld"] = np.array([i for i, p in enumerate(patterns) if p["tier"] == "short_ld"], dtype=np.int64)
    pattern_groups["biography_all_132"] = np.array(sorted(pat_idx[m] for m in bio_members_all), dtype=np.int64)

    # Pre-index row arrays for trios, PC pairs, siblings, and unrelated site controls
    trio_p1 = np.array([idx_by_mid[p1] for p1, p2, c in ped["all_trios"]], dtype=np.int64)
    trio_p2 = np.array([idx_by_mid[p2] for p1, p2, c in ped["all_trios"]], dtype=np.int64)
    trio_ch = np.array([idx_by_mid[c] for p1, p2, c in ped["all_trios"]], dtype=np.int64)
    trio_comp = np.array([ped["comp_of"][c] for _, _, c in ped["all_trios"]], dtype=np.int64)
    trio_udg_minus = np.array([
        int(ped["tv_guard"][p1] or ped["tv_guard"][p2] or ped["tv_guard"][c])
        for p1, p2, c in ped["all_trios"]
    ], dtype=bool)
    trio_is_mf = np.array([
        ped["sex"].get(p1) == "M" and ped["sex"].get(p2) == "F"
        for p1, p2, _ in ped["all_trios"]
    ], dtype=bool)

    pc_p = np.array([idx_by_mid[p] for p, c in ped["pc_edges"]], dtype=np.int64)
    pc_c = np.array([idx_by_mid[c] for p, c in ped["pc_edges"]], dtype=np.int64)
    pc_comp = np.array([ped["comp_of"][c] for _, c in ped["pc_edges"]], dtype=np.int64)
    pc_udg_minus = np.array([int(ped["tv_guard"][p] or ped["tv_guard"][c]) for p, c in ped["pc_edges"]], dtype=bool)

    sib_a = np.array([idx_by_mid[a] for a, b in ped["sib_edges"]], dtype=np.int64)
    sib_b = np.array([idx_by_mid[b] for a, b in ped["sib_edges"]], dtype=np.int64)
    sib_udg_minus = np.array([int(ped["tv_guard"][a] or ped["tv_guard"][b]) for a, b in ped["sib_edges"]], dtype=bool)

    unrel_a = np.array([idx_by_mid[a] for _, a, b in ped["all_unrel_pairs"]], dtype=np.int64)
    unrel_b = np.array([idx_by_mid[b] for _, a, b in ped["all_unrel_pairs"]], dtype=np.int64)
    unrel_udg_minus = np.array([int(ped["tv_guard"][a] or ped["tv_guard"][b]) for _, a, b in ped["all_unrel_pairs"]], dtype=bool)

    pi_cat_arr = np.array([p["pi_cat"] for p in patterns], dtype=np.float64)

    m1_rows: list[dict[str, Any]] = []
    call_rules = [
        ("flag_default", flag_mat),
        ("post_only_080", post_ge80),
        ("minor2_only", minor_ge2),
    ]
    udg_strata = [
        ("all", None),
        ("both_udg_treated", False),
        ("any_udg_minus", True),
    ]

    for gname, cols in pattern_groups.items():
        is_rare_group = gname not in ("local_combination", "biography_short_ld", "biography_all_132")
        for rname, cmat in call_rules:
            if rname == "minor2_only" and not is_rare_group:
                continue
            for uname, uval in udg_strata:
                if rname != "flag_default" and uname != "all":
                    continue
                t_mask = np.ones(len(trio_ch), dtype=bool) if uval is None else (trio_udg_minus == uval)
                p_mask = np.ones(len(pc_c), dtype=bool) if uval is None else (pc_udg_minus == uval)
                s_mask = np.ones(len(sib_a), dtype=bool) if uval is None else (sib_udg_minus == uval)
                u_mask = np.ones(len(unrel_a), dtype=bool) if uval is None else (unrel_udg_minus == uval)

                # Slice matrices cleanly
                tp1, tp2, tch = trio_p1[t_mask], trio_p2[t_mask], trio_ch[t_mask]
                tcomp = trio_comp[t_mask]
                tmf = trio_is_mf[t_mask]

                f1 = cmat[tp1][:, cols]
                f2 = cmat[tp2][:, cols]
                fc = cmat[tch][:, cols]
                nc1 = non_carrier_mat[tp1][:, cols]
                nc2 = non_carrier_mat[tp2][:, cols]
                cf_c = cf_mat[tch][:, cols]
                o_c = o_mat[tch][:, cols]
                p_c = p_mat[tch][:, cols]
                ch_hi = o_c & (cf_c >= 0.50)

                # T0: both parents non_carrier, child high cf
                m_t0 = nc1 & nc2 & ch_hi
                n_t0 = int(m_t0.sum())
                k_t0 = int((m_t0 & fc).sum())

                # Decompose T0 for rare_pair: (1+0) single-parent 1-minor (pseudohaploid parent dropout)
                # vs (1+1) both-parents >=1 minor (true trans-phase chimera test)
                nc1_p05 = o_mat[tp1][:, cols] & (cf_mat[tp1][:, cols] >= 0.50) & (np.where(o_mat[tp1][:, cols], p_mat[tp1][:, cols], 1.0) <= 0.05) & (~f1)
                nc2_p05 = o_mat[tp2][:, cols] & (cf_mat[tp2][:, cols] >= 0.50) & (np.where(o_mat[tp2][:, cols], p_mat[tp2][:, cols], 1.0) <= 0.05) & (~f2)
                m1_min = minor_mat[tp1][:, cols]
                m2_min = minor_mat[tp2][:, cols]
                m_t0_trans = nc1_p05 & nc2_p05 & ch_hi & ((m1_min + m2_min) >= 1)
                m_t0_1plus0 = nc1_p05 & nc2_p05 & ch_hi & (((m1_min >= 1) & (m2_min == 0)) | ((m2_min >= 1) & (m1_min == 0)))
                m_t0_1plus1 = nc1_p05 & nc2_p05 & ch_hi & (m1_min >= 1) & (m2_min >= 1)
                n_t0_trans = int(m_t0_trans.sum())
                k_t0_trans = int((m_t0_trans & fc).sum())
                n_t0_1plus0 = int(m_t0_1plus0.sum())
                k_t0_1plus0 = int((m_t0_1plus0 & fc).sum())
                n_t0_1plus1 = int(m_t0_1plus1.sum())
                k_t0_1plus1 = int((m_t0_1plus1 & fc).sum())

                # T1: exactly one carrier parent, other parent non_carrier, child high cf
                m_t1_p1 = f1 & nc2 & ch_hi
                m_t1_p2 = f2 & nc1 & ch_hi
                m_t1 = m_t1_p1 | m_t1_p2
                n_t1 = int(m_t1.sum())
                k_t1 = int((m_t1 & fc).sum())
                t1_mean_p = float(np.nanmean(p_c[m_t1])) if n_t1 > 0 else None
                # Theoretical Mendelian expectation for 1-carrier parent: 1 / (2 - pi_cat)
                hwe_vec = 1.0 / np.maximum(2.0 - pi_cat_arr[cols], 1.0)
                t1_exp_hwe = float(np.broadcast_to(hwe_vec[None, :], m_t1.shape)[m_t1].mean()) if n_t1 > 0 else None

                # Family-clustered bootstrap CI on T1 and T0
                t1_lo, t1_hi = _bootstrap_ratio_ci(tcomp, (m_t1 & fc).sum(axis=1).astype(float), m_t1.sum(axis=1).astype(float))
                t0_lo, t0_hi = _bootstrap_ratio_ci(tcomp, (m_t0 & fc).sum(axis=1).astype(float), m_t0.sum(axis=1).astype(float))

                # Sex-symmetry check on T1 in M+F trios (p1=father, p2=mother)
                m_t1_pat = m_t1_p1 & tmf[:, None]
                m_t1_mat = m_t1_p2 & tmf[:, None]
                n_t1_pat, k_t1_pat = int(m_t1_pat.sum()), int((m_t1_pat & fc).sum())
                n_t1_mat, k_t1_mat = int(m_t1_mat.sum()), int((m_t1_mat & fc).sum())

                # T2: both parents carriers, child high cf
                m_t2 = f1 & f2 & ch_hi
                n_t2 = int(m_t2.sum())
                k_t2 = int((m_t2 & fc).sum())

                # All directed PC pairs: P(child_flag | parent_flag, child cf>=0.50)
                pp_r, pc_r = pc_p[p_mask], pc_c[p_mask]
                pf_pc = cmat[pp_r][:, cols]
                cf_pc_ch = o_mat[pc_r][:, cols] & (cf_mat[pc_r][:, cols] >= 0.50)
                m_pc = pf_pc & cf_pc_ch
                n_pc = int(m_pc.sum())
                k_pc = int((m_pc & cmat[pc_r][:, cols]).sum())
                pc_lo, pc_hi = _bootstrap_ratio_ci(
                    pc_comp[p_mask],
                    (m_pc & cmat[pc_r][:, cols]).sum(axis=1).astype(float),
                    m_pc.sum(axis=1).astype(float),
                )

                # Full siblings (symmetrized A->B and B->A)
                sa_r, sb_r = sib_a[s_mask], sib_b[s_mask]
                fa_s, fb_s = cmat[sa_r][:, cols], cmat[sb_r][:, cols]
                hi_a_s = o_mat[sa_r][:, cols] & (cf_mat[sa_r][:, cols] >= 0.50)
                hi_b_s = o_mat[sb_r][:, cols] & (cf_mat[sb_r][:, cols] >= 0.50)
                n_sib = int((fa_s & hi_b_s).sum() + (fb_s & hi_a_s).sum())
                k_sib = int((fa_s & fb_s & hi_b_s).sum() + (fb_s & fa_s & hi_a_s).sum())

                # Same-site unrelated pairs (symmetrized) + marginal carrier rate U_site
                ua_r, ub_r = unrel_a[u_mask], unrel_b[u_mask]
                if len(ua_r) > 0:
                    fa_u, fb_u = cmat[ua_r][:, cols], cmat[ub_r][:, cols]
                    hi_a_u = o_mat[ua_r][:, cols] & (cf_mat[ua_r][:, cols] >= 0.50)
                    hi_b_u = o_mat[ub_r][:, cols] & (cf_mat[ub_r][:, cols] >= 0.50)
                    n_unrel_cond = int((fa_u & hi_b_u).sum() + (fb_u & hi_a_u).sum())
                    k_unrel_cond = int((fa_u & fb_u & hi_b_u).sum() + (fb_u & fa_u & hi_a_u).sum())
                    n_unrel_marg = int(hi_a_u.sum() + hi_b_u.sum())
                    k_unrel_marg = int((fa_u & hi_a_u).sum() + (fb_u & hi_b_u).sum())
                else:
                    n_unrel_cond = k_unrel_cond = n_unrel_marg = k_unrel_marg = 0

                m1_rows.append({
                    "pattern_group": gname,
                    "n_patterns": len(cols),
                    "call_rule": rname,
                    "udg_stratum": uname,
                    "t0_k": k_t0,
                    "t0_n": n_t0,
                    "t0_rate": _fmt(k_t0 / n_t0 if n_t0 else None, 5),
                    "t0_ci_lo": _fmt(t0_lo, 5),
                    "t0_ci_hi": _fmt(t0_hi, 5),
                    "t0_parent_1minor_k": k_t0_trans,
                    "t0_parent_1minor_n": n_t0_trans,
                    "t0_parent_1minor_rate": _fmt(k_t0_trans / n_t0_trans if n_t0_trans else None, 5),
                    "t0_1plus0_k": k_t0_1plus0,
                    "t0_1plus0_n": n_t0_1plus0,
                    "t0_1plus1_k": k_t0_1plus1,
                    "t0_1plus1_n": n_t0_1plus1,
                    "t1_k": k_t1,
                    "t1_n": n_t1,
                    "t1_rate": _fmt(k_t1 / n_t1 if n_t1 else None, 4),
                    "t1_ci_lo": _fmt(t1_lo, 4),
                    "t1_ci_hi": _fmt(t1_hi, 4),
                    "t1_mean_p": _fmt(t1_mean_p, 4),
                    "t1_exp_hwe": _fmt(t1_exp_hwe, 4),
                    "t1_pat_k": k_t1_pat,
                    "t1_pat_n": n_t1_pat,
                    "t1_pat_rate": _fmt(k_t1_pat / n_t1_pat if n_t1_pat else None, 4),
                    "t1_mat_k": k_t1_mat,
                    "t1_mat_n": n_t1_mat,
                    "t1_mat_rate": _fmt(k_t1_mat / n_t1_mat if n_t1_mat else None, 4),
                    "t2_k": k_t2,
                    "t2_n": n_t2,
                    "t2_rate": _fmt(k_t2 / n_t2 if n_t2 else None, 4),
                    "pc_cond_k": k_pc,
                    "pc_cond_n": n_pc,
                    "pc_cond_rate": _fmt(k_pc / n_pc if n_pc else None, 4),
                    "pc_ci_lo": _fmt(pc_lo, 4),
                    "pc_ci_hi": _fmt(pc_hi, 4),
                    "sib_cond_k": k_sib,
                    "sib_cond_n": n_sib,
                    "sib_cond_rate": _fmt(k_sib / n_sib if n_sib else None, 4),
                    "unrel_site_cond_k": k_unrel_cond,
                    "unrel_site_cond_n": n_unrel_cond,
                    "unrel_site_cond_rate": _fmt(k_unrel_cond / n_unrel_cond if n_unrel_cond else None, 4),
                    "unrel_site_marg_rate": _fmt(k_unrel_marg / n_unrel_marg if n_unrel_marg else None, 5),
                })

    print(f"[{time.monotonic()-t0:.1f}s] Module 1 complete ({len(m1_rows)} stratified rows)", flush=True)

    # Module 1B (Follow-up diagnostic): Exact pseudohaploid Mendelian curve by observed child marker count m_obs
    # Under single-copy transmission (0.5) and independent pseudohaploid random-read sampling (0.5 per site),
    # a heterozygous child with m_obs called markers exhibits >=2 minor alleles with probability
    # T1_pseudo(m) = 0.5 * (1 - (1 + m) * 2^-m), and a true heterozygous parent drops to 0 minor calls with 2^-m.
    rare_cols = pattern_groups["all_rare_pair"]
    n_mk_rare = np.array([patterns[i]["n_markers"] for i in rare_cols], dtype=np.int64)
    m_obs_ch = np.rint(cf_mat[trio_ch][:, rare_cols] * n_mk_rare[None, :]).astype(np.int64)
    m_obs_p1 = np.rint(cf_mat[trio_p1][:, rare_cols] * n_mk_rare[None, :]).astype(np.int64)
    m_obs_p2 = np.rint(cf_mat[trio_p2][:, rare_cols] * n_mk_rare[None, :]).astype(np.int64)
    f1_r = minor_ge2[trio_p1][:, rare_cols]
    f2_r = minor_ge2[trio_p2][:, rare_cols]
    fc_r = minor_ge2[trio_ch][:, rare_cols]
    f1_d = flag_mat[trio_p1][:, rare_cols]
    f2_d = flag_mat[trio_p2][:, rare_cols]
    fc_d = flag_mat[trio_ch][:, rare_cols]
    nc1_r = non_carrier_mat[trio_p1][:, rare_cols]
    nc2_r = non_carrier_mat[trio_p2][:, rare_cols]

    m1_curve_rows: list[dict[str, Any]] = []
    bins = [
        ("m_obs=2", lambda m: m == 2, 2.0),
        ("m_obs=3", lambda m: m == 3, 3.0),
        ("m_obs=4", lambda m: m == 4, 4.0),
        ("m_obs=5", lambda m: m == 5, 5.0),
        ("m_obs=6-7", lambda m: (m >= 6) & (m <= 7), 6.5),
        ("m_obs>=8", lambda m: m >= 8, 9.0),
    ]
    for blab, bfn, _ in bins:
        bm = bfn(m_obs_ch)
        # minor2_only rule
        m1_m = ((f1_r & nc2_r) | (f2_r & nc1_r)) & bm
        n1_m = int(m1_m.sum())
        k1_m = int((m1_m & fc_r).sum())
        # Exact mean analytical pseudohaploid prediction over actual m_obs in this bin
        if n1_m > 0:
            ms = m_obs_ch[m1_m].astype(np.float64)
            t1_pred = float(np.mean(0.5 * (1.0 - (1.0 + ms) * (0.5 ** ms))))
        else:
            t1_pred = None
        # flag_default rule
        m1_d = ((f1_d & nc2_r) | (f2_d & nc1_r)) & bm
        n1_d = int(m1_d.sum())
        k1_d = int((m1_d & fc_d).sum())
        # T0 both parents non_carrier (zero minor calls) in same m_obs bin (also requiring both parents m_obs in bin!)
        m0_d = nc1_r & nc2_r & bm
        n0_d = int(m0_d.sum())
        k0_d = int((m0_d & fc_d).sum())
        # Fraction of child carriers (fc_r) whose parents were BOTH non_carrier (carrier-parent dropout check!)
        # Require both parents observed at >=2 markers (matching bin on parent)
        both_p_in_bin = bfn(m_obs_p1) & bfn(m_obs_p2)
        ch_car_bin = fc_r & both_p_in_bin
        n_ch_car = int(ch_car_bin.sum())
        k_both_nc_given_ch = int((ch_car_bin & nc1_r & nc2_r).sum())
        k_any_p_flag_given_ch = int((ch_car_bin & (f1_r | f2_r)).sum())
        if n_ch_car > 0:
            # Expected carrier-parent 0-minor dropout: mean of 0.5^m_obs across parent markers
            mp_avg = 0.5 * (m_obs_p1[ch_car_bin] + m_obs_p2[ch_car_bin]).astype(np.float64)
            drop_pred = float(np.mean(0.5 ** mp_avg))
        else:
            drop_pred = None
        m1_curve_rows.append({
            "m_obs_bin": blab,
            "t1_minor2_k": k1_m,
            "t1_minor2_n": n1_m,
            "t1_minor2_rate": _fmt(k1_m / n1_m if n1_m else None, 4),
            "t1_pseudo_exact_pred": _fmt(t1_pred, 4),
            "t1_flag_k": k1_d,
            "t1_flag_n": n1_d,
            "t1_flag_rate": _fmt(k1_d / n1_d if n1_d else None, 4),
            "t0_flag_k": k0_d,
            "t0_flag_n": n0_d,
            "t0_flag_rate": _fmt(k0_d / n0_d if n0_d else None, 5),
            "child_car_n": n_ch_car,
            "parent_flagged_given_ch_rate": _fmt(k_any_p_flag_given_ch / n_ch_car if n_ch_car else None, 4),
            "both_parents_nc_given_ch_rate": _fmt(k_both_nc_given_ch / n_ch_car if n_ch_car else None, 4),
            "parent_zero_dropout_pred": _fmt(drop_pred, 4),
        })
    print(f"[{time.monotonic()-t0:.1f}s] Module 1B pseudohaploid curve complete ({len(m1_curve_rows)} bins)", flush=True)

    # ------------------------------------------------------------------
    # MODULE 2: Empirical Mendelian Dissolution of the 28 Biographies
    # ------------------------------------------------------------------
    # Precompute site-level background carrier rate per biography constituent
    site_rows_map = {s: np.array([idx_by_mid[m] for m in ms], dtype=np.int64) for s, ms in ped["by_site_all"].items()}

    m2_rows: list[dict[str, Any]] = []
    pool_accum = {
        "Global_all25": defaultdict(float),
        "WestEurasia_all3": defaultdict(float),
        "Pooled_28": defaultdict(float),
    }

    for bio in biographies:
        bcols = np.array([pat_idx[m] for m in bio["members"]], dtype=np.int64)
        L = len(bcols)
        bf = flag_mat[:, bcols]
        bo = o_mat[:, bcols]
        n_flag_all = bf.sum(axis=1)

        # Site background frequency for each locus
        site_bg = {}
        for s, r_idx in site_rows_map.items():
            obs_s = bo[r_idx].sum(axis=0)
            flg_s = bf[r_idx].sum(axis=0)
            site_bg[s] = np.where(obs_s > 0, flg_s / np.maximum(obs_s, 1), 0.0)

        # Parent -> child
        pc_p_ge2 = pc_c_stays_ge2 = 0
        pc_p_ge4 = pc_c_stays_ge4 = pc_c_drop_lt2_from4 = 0
        pc_shared_num_ge2 = pc_shared_den_ge2 = 0
        pc_shared_num_ge4 = pc_shared_den_ge4 = 0
        pc_exp_num_ge2 = 0.0

        for p, c in ped["pc_edges"]:
            ip, ic = idx_by_mid[p], idx_by_mid[c]
            fp, fc, oc = bf[ip], bf[ic], bo[ic]
            np_f = int(fp.sum())
            nc_f = int(fc.sum())
            if np_f >= 2:
                pc_p_ge2 += 1
                if nc_f >= 2:
                    pc_c_stays_ge2 += 1
                elig = fp & oc
                den = int(elig.sum())
                num = int((elig & fc).sum())
                pc_shared_num_ge2 += num
                pc_shared_den_ge2 += den
                bg = site_bg.get(ped["site"][c], np.zeros(L))
                # Independent unlinked expectation: 0.5 + 0.5 * bg
                pc_exp_num_ge2 += float((0.5 + 0.5 * bg[elig]).sum())
            if np_f >= 4:
                pc_p_ge4 += 1
                if nc_f >= 4:
                    pc_c_stays_ge4 += 1
                if nc_f < 2:
                    pc_c_drop_lt2_from4 += 1
                elig = fp & oc
                pc_shared_num_ge4 += int((elig & fc).sum())
                pc_shared_den_ge4 += int(elig.sum())

        # Trio assortative (both >= 2) vs mixed (one >= 2, other == 0)
        trio_both_ge2 = trio_both_ch_ge2 = trio_both_ch_ge4 = 0
        trio_mix_ge2 = trio_mix_ch_ge2 = trio_mix_ch_ge4 = 0
        trio_mix_ret_num = trio_mix_ret_den = 0
        trio_both_ret_num = trio_both_ret_den = 0
        for p1, p2, c in ped["all_trios"]:
            i1, i2, ic = idx_by_mid[p1], idx_by_mid[p2], idx_by_mid[c]
            f1, f2, fc, oc = bf[i1], bf[i2], bf[ic], bo[ic]
            n1, n2, nc = int(f1.sum()), int(f2.sum()), int(fc.sum())
            if n1 >= 2 and n2 >= 2:
                trio_both_ge2 += 1
                if nc >= 2:
                    trio_both_ch_ge2 += 1
                if nc >= 4:
                    trio_both_ch_ge4 += 1
                elig = (f1 | f2) & oc
                trio_both_ret_num += int((elig & fc).sum())
                trio_both_ret_den += int(elig.sum())
            elif (n1 >= 2 and n2 == 0) or (n2 >= 2 and n1 == 0):
                trio_mix_ge2 += 1
                if nc >= 2:
                    trio_mix_ch_ge2 += 1
                if nc >= 4:
                    trio_mix_ch_ge4 += 1
                f_car = f1 if n1 >= 2 else f2
                elig = f_car & oc
                trio_mix_ret_num += int((elig & fc).sum())
                trio_mix_ret_den += int(elig.sum())

        # Full siblings divergence
        sib_any_ge2 = sib_disc_ge2 = 0
        sib_any_ge4 = sib_disc_ge4 = 0
        sib_jacc_sum = 0.0
        for a, b in ped["sib_edges"]:
            ia, ib = idx_by_mid[a], idx_by_mid[b]
            fa, fb = bf[ia], bf[ib]
            both_obs = bo[ia] & bo[ib]
            na, nb = int(fa.sum()), int(fb.sum())
            if na >= 2 or nb >= 2:
                sib_any_ge2 += 1
                if (na >= 2) != (nb >= 2):
                    sib_disc_ge2 += 1
                u = int(((fa | fb) & both_obs).sum())
                inter = int((fa & fb & both_obs).sum())
                sib_jacc_sum += (inter / u) if u > 0 else 0.0
            if na >= 4 or nb >= 4:
                sib_any_ge4 += 1
                if (na >= 4) != (nb >= 4):
                    sib_disc_ge4 += 1

        # 3-generation chains (G0 -> G1 -> G2), both all-observed and high-cf (>=0.50)
        c3_g0_ge2 = c3_g1_num = c3_g1_den = c3_g2_num = c3_g2_den = 0
        c3_g1_hi_num = c3_g1_hi_den = c3_g2_hi_num = c3_g2_hi_den = 0
        c3_g0_ge4 = c3_g2_ge4 = c3_g2_lt2_with_surv = 0
        bcf = cf_mat[:, bcols]
        for g0, g1, g2 in ped["chains3"]:
            i0, i1, i2 = idx_by_mid[g0], idx_by_mid[g1], idx_by_mid[g2]
            f0, f1, f2 = bf[i0], bf[i1], bf[i2]
            o1, o2 = bo[i1], bo[i2]
            hi1, hi2 = o1 & (bcf[i1] >= 0.50), o2 & (bcf[i2] >= 0.50)
            n0 = int(f0.sum())
            n2 = int(f2.sum())
            if n0 >= 2:
                c3_g0_ge2 += 1
                e1 = f0 & o1
                e2 = f0 & o2
                c3_g1_num += int((e1 & f1).sum())
                c3_g1_den += int(e1.sum())
                c3_g2_num += int((e2 & f2).sum())
                c3_g2_den += int(e2.sum())
                eh1 = f0 & hi1
                eh2 = f0 & hi2
                c3_g1_hi_num += int((eh1 & f1).sum())
                c3_g1_hi_den += int(eh1.sum())
                c3_g2_hi_num += int((eh2 & f2).sum())
                c3_g2_hi_den += int(eh2.sum())
            if n0 >= 4:
                c3_g0_ge4 += 1
                if n2 >= 4:
                    c3_g2_ge4 += 1
                if n2 < 2 and int((f0 & f2).sum()) >= 1:
                    c3_g2_lt2_with_surv += 1

        # 4-generation chains (G0 -> G1 -> G2 -> G3)
        c4_g0_ge2 = c4_g3_num = c4_g3_den = 0
        c4_g0_ge4 = c4_g3_ge4 = c4_g3_lt2_with_surv = 0
        for g0, g1, g2, g3 in ped["chains4"]:
            i0, i3 = idx_by_mid[g0], idx_by_mid[g3]
            f0, f3, o3 = bf[i0], bf[i3], bo[i3]
            n0, n3 = int(f0.sum()), int(f3.sum())
            if n0 >= 2:
                c4_g0_ge2 += 1
                e3 = f0 & o3
                c4_g3_num += int((e3 & f3).sum())
                c4_g3_den += int(e3.sum())
            if n0 >= 4:
                c4_g0_ge4 += 1
                if n3 >= 4:
                    c4_g3_ge4 += 1
                if n3 < 2 and int((f0 & f3).sum()) >= 1:
                    c4_g3_lt2_with_surv += 1

        row_m2 = {
            "pattern_id": bio["pattern_id"],
            "scope": bio["scope"],
            "n_members": L,
            "n_pc_parent_ge2": pc_p_ge2,
            "pc_child_stays_ge2": pc_c_stays_ge2,
            "pc_stay_ge2_rate": _fmt(pc_c_stays_ge2 / pc_p_ge2 if pc_p_ge2 else None),
            "pc_ret_num_ge2": pc_shared_num_ge2,
            "pc_ret_den_ge2": pc_shared_den_ge2,
            "pc_ret_rate_ge2": _fmt(pc_shared_num_ge2 / pc_shared_den_ge2 if pc_shared_den_ge2 else None),
            "pc_exp_indep_ret_ge2": _fmt(pc_exp_num_ge2 / pc_shared_den_ge2 if pc_shared_den_ge2 else None),
            "n_pc_parent_ge4": pc_p_ge4,
            "pc_child_stays_ge4": pc_c_stays_ge4,
            "pc_child_drop_lt2_from4": pc_c_drop_lt2_from4,
            "pc_ret_rate_ge4": _fmt(pc_shared_num_ge4 / pc_shared_den_ge4 if pc_shared_den_ge4 else None),
            "trio_both_ge2": trio_both_ge2,
            "trio_both_ch_ge2": trio_both_ch_ge2,
            "trio_both_ret_rate": _fmt(trio_both_ret_num / trio_both_ret_den if trio_both_ret_den else None),
            "trio_mix_ge2": trio_mix_ge2,
            "trio_mix_ch_ge2": trio_mix_ch_ge2,
            "trio_mix_ret_rate": _fmt(trio_mix_ret_num / trio_mix_ret_den if trio_mix_ret_den else None),
            "sib_any_ge2": sib_any_ge2,
            "sib_disc_ge2": sib_disc_ge2,
            "sib_disc_ge2_rate": _fmt(sib_disc_ge2 / sib_any_ge2 if sib_any_ge2 else None),
            "sib_mean_jaccard_ge2": _fmt(sib_jacc_sum / sib_any_ge2 if sib_any_ge2 else None),
            "sib_any_ge4": sib_any_ge4,
            "sib_disc_ge4": sib_disc_ge4,
            "c3_g0_ge2": c3_g0_ge2,
            "c3_ret_g1": _fmt(c3_g1_num / c3_g1_den if c3_g1_den else None),
            "c3_ret_g2": _fmt(c3_g2_num / c3_g2_den if c3_g2_den else None),
            "c3_ret_g1_hi_cf": _fmt(c3_g1_hi_num / c3_g1_hi_den if c3_g1_hi_den else None),
            "c3_ret_g2_hi_cf": _fmt(c3_g2_hi_num / c3_g2_hi_den if c3_g2_hi_den else None),
            "c3_g0_ge4": c3_g0_ge4,
            "c3_g2_ge4": c3_g2_ge4,
            "c3_g2_lt2_with_survivor": c3_g2_lt2_with_surv,
            "c4_g0_ge2": c4_g0_ge2,
            "c4_ret_g3": _fmt(c4_g3_num / c4_g3_den if c4_g3_den else None),
            "c4_g0_ge4": c4_g0_ge4,
            "c4_g3_ge4": c4_g3_ge4,
            "c4_g3_lt2_with_survivor": c4_g3_lt2_with_surv,
        }
        m2_rows.append(row_m2)

        # Accumulate scope pools
        pools = ["Pooled_28", "Global_all25" if bio["scope"] == "Global" else "WestEurasia_all3"]
        for pname in pools:
            acc = pool_accum[pname]
            acc["pc_p_ge2"] += pc_p_ge2
            acc["pc_c_stays_ge2"] += pc_c_stays_ge2
            acc["pc_shared_num_ge2"] += pc_shared_num_ge2
            acc["pc_shared_den_ge2"] += pc_shared_den_ge2
            acc["pc_exp_num_ge2"] += pc_exp_num_ge2
            acc["pc_p_ge4"] += pc_p_ge4
            acc["pc_c_stays_ge4"] += pc_c_stays_ge4
            acc["pc_c_drop_lt2_from4"] += pc_c_drop_lt2_from4
            acc["pc_shared_num_ge4"] += pc_shared_num_ge4
            acc["pc_shared_den_ge4"] += pc_shared_den_ge4
            acc["trio_both_ge2"] += trio_both_ge2
            acc["trio_both_ch_ge2"] += trio_both_ch_ge2
            acc["trio_both_ret_num"] += trio_both_ret_num
            acc["trio_both_ret_den"] += trio_both_ret_den
            acc["trio_mix_ge2"] += trio_mix_ge2
            acc["trio_mix_ch_ge2"] += trio_mix_ch_ge2
            acc["trio_mix_ret_num"] += trio_mix_ret_num
            acc["trio_mix_ret_den"] += trio_mix_ret_den
            acc["sib_any_ge2"] += sib_any_ge2
            acc["sib_disc_ge2"] += sib_disc_ge2
            acc["sib_jacc_sum"] += sib_jacc_sum
            acc["sib_any_ge4"] += sib_any_ge4
            acc["sib_disc_ge4"] += sib_disc_ge4
            acc["c3_g0_ge2"] += c3_g0_ge2
            acc["c3_g1_num"] += c3_g1_num
            acc["c3_g1_den"] += c3_g1_den
            acc["c3_g2_num"] += c3_g2_num
            acc["c3_g2_den"] += c3_g2_den
            acc["c3_g1_hi_num"] += c3_g1_hi_num
            acc["c3_g1_hi_den"] += c3_g1_hi_den
            acc["c3_g2_hi_num"] += c3_g2_hi_num
            acc["c3_g2_hi_den"] += c3_g2_hi_den
            acc["c3_g0_ge4"] += c3_g0_ge4
            acc["c3_g2_ge4"] += c3_g2_ge4
            acc["c3_g2_lt2_with_surv"] += c3_g2_lt2_with_surv
            acc["c4_g0_ge2"] += c4_g0_ge2
            acc["c4_g3_num"] += c4_g3_num
            acc["c4_g3_den"] += c4_g3_den
            acc["c4_g0_ge4"] += c4_g0_ge4
            acc["c4_g3_ge4"] += c4_g3_ge4
            acc["c4_g3_lt2_with_surv"] += c4_g3_lt2_with_surv

    for pname in ("Global_all25", "WestEurasia_all3", "Pooled_28"):
        a = pool_accum[pname]
        m2_rows.append({
            "pattern_id": pname,
            "scope": pname,
            "n_members": 0,
            "n_pc_parent_ge2": int(a["pc_p_ge2"]),
            "pc_child_stays_ge2": int(a["pc_c_stays_ge2"]),
            "pc_stay_ge2_rate": _fmt(a["pc_c_stays_ge2"] / a["pc_p_ge2"] if a["pc_p_ge2"] else None),
            "pc_ret_num_ge2": int(a["pc_shared_num_ge2"]),
            "pc_ret_den_ge2": int(a["pc_shared_den_ge2"]),
            "pc_ret_rate_ge2": _fmt(a["pc_shared_num_ge2"] / a["pc_shared_den_ge2"] if a["pc_shared_den_ge2"] else None),
            "pc_exp_indep_ret_ge2": _fmt(a["pc_exp_num_ge2"] / a["pc_shared_den_ge2"] if a["pc_shared_den_ge2"] else None),
            "n_pc_parent_ge4": int(a["pc_p_ge4"]),
            "pc_child_stays_ge4": int(a["pc_c_stays_ge4"]),
            "pc_child_drop_lt2_from4": int(a["pc_c_drop_lt2_from4"]),
            "pc_ret_rate_ge4": _fmt(a["pc_shared_num_ge4"] / a["pc_shared_den_ge4"] if a["pc_shared_den_ge4"] else None),
            "trio_both_ge2": int(a["trio_both_ge2"]),
            "trio_both_ch_ge2": int(a["trio_both_ch_ge2"]),
            "trio_both_ret_rate": _fmt(a["trio_both_ret_num"] / a["trio_both_ret_den"] if a["trio_both_ret_den"] else None),
            "trio_mix_ge2": int(a["trio_mix_ge2"]),
            "trio_mix_ch_ge2": int(a["trio_mix_ch_ge2"]),
            "trio_mix_ret_rate": _fmt(a["trio_mix_ret_num"] / a["trio_mix_ret_den"] if a["trio_mix_ret_den"] else None),
            "sib_any_ge2": int(a["sib_any_ge2"]),
            "sib_disc_ge2": int(a["sib_disc_ge2"]),
            "sib_disc_ge2_rate": _fmt(a["sib_disc_ge2"] / a["sib_any_ge2"] if a["sib_any_ge2"] else None),
            "sib_mean_jaccard_ge2": _fmt(a["sib_jacc_sum"] / a["sib_any_ge2"] if a["sib_any_ge2"] else None),
            "sib_any_ge4": int(a["sib_any_ge4"]),
            "sib_disc_ge4": int(a["sib_disc_ge4"]),
            "c3_g0_ge2": int(a["c3_g0_ge2"]),
            "c3_ret_g1": _fmt(a["c3_g1_num"] / a["c3_g1_den"] if a["c3_g1_den"] else None),
            "c3_ret_g2": _fmt(a["c3_g2_num"] / a["c3_g2_den"] if a["c3_g2_den"] else None),
            "c3_ret_g1_hi_cf": _fmt(a["c3_g1_hi_num"] / a["c3_g1_hi_den"] if a["c3_g1_hi_den"] else None),
            "c3_ret_g2_hi_cf": _fmt(a["c3_g2_hi_num"] / a["c3_g2_hi_den"] if a["c3_g2_hi_den"] else None),
            "c3_g0_ge4": int(a["c3_g0_ge4"]),
            "c3_g2_ge4": int(a["c3_g2_ge4"]),
            "c3_g2_lt2_with_survivor": int(a["c3_g2_lt2_with_surv"]),
            "c4_g0_ge2": int(a["c4_g0_ge2"]),
            "c4_ret_g3": _fmt(a["c4_g3_num"] / a["c4_g3_den"] if a["c4_g3_den"] else None),
            "c4_g0_ge4": int(a["c4_g0_ge4"]),
            "c4_g3_ge4": int(a["c4_g3_ge4"]),
            "c4_g3_lt2_with_survivor": int(a["c4_g3_lt2_with_surv"]),
        })

    # Carpathian & Niederwünsch site breakdown for hpat_685c92bd9ef3 and hpat_e7a7b55f1bc9
    bio_by_id = {b["pattern_id"]: b for b in biographies}
    m2_carp_rows: list[dict[str, Any]] = []
    focal_sites = ["Rákóczifalva", "Kunszállás", "Leobersdorf", "Mödling", "Niederwünsch"]
    for bid in ("hpat_685c92bd9ef3", "hpat_e7a7b55f1bc9"):
        bcols = np.array([pat_idx[m] for m in bio_by_id[bid]["members"]], dtype=np.int64)
        bf = flag_mat[:, bcols]
        bo = o_mat[:, bcols]
        for sb in focal_sites:
            # All unique pedigree people at site
            s_pcs = [(p, c) for p, c in ped["pc_edges"] if _site_bucket(ped["site"][c]) == sb]
            s_people = sorted({x for pair in s_pcs for x in pair})
            s_idx = np.array([idx_by_mid[x] for x in s_people], dtype=np.int64)
            counts_p = bf[s_idx].sum(axis=1) if len(s_idx) else np.array([], dtype=int)
            p_ge2 = sum(1 for p, c in s_pcs if int(bf[idx_by_mid[p]].sum()) >= 2)
            c_stay = sum(1 for p, c in s_pcs if int(bf[idx_by_mid[p]].sum()) >= 2 and int(bf[idx_by_mid[c]].sum()) >= 2)
            ret_n = sum(int((bf[idx_by_mid[p]] & bo[idx_by_mid[c]] & bf[idx_by_mid[c]]).sum()) for p, c in s_pcs if int(bf[idx_by_mid[p]].sum()) >= 2)
            ret_d = sum(int((bf[idx_by_mid[p]] & bo[idx_by_mid[c]]).sum()) for p, c in s_pcs if int(bf[idx_by_mid[p]].sum()) >= 2)
            # Couples at site
            s_couples = [(f, m) for (f, m), cs in ped["couples"].items() if _site_bucket(ped["site"][cs[0]]) == sb]
            f_ge2 = sum(1 for f, m in s_couples if int(bf[idx_by_mid[f]].sum()) >= 2)
            m_ge2 = sum(1 for f, m in s_couples if int(bf[idx_by_mid[m]].sum()) >= 2)
            both_ge2 = sum(1 for f, m in s_couples if int(bf[idx_by_mid[f]].sum()) >= 2 and int(bf[idx_by_mid[m]].sum()) >= 2)
            f_mean = float(np.mean([int(bf[idx_by_mid[f]].sum()) for f, m in s_couples])) if s_couples else None
            m_mean = float(np.mean([int(bf[idx_by_mid[m]].sum()) for f, m in s_couples])) if s_couples else None
            m2_carp_rows.append({
                "biography_id": bid,
                "site": sb,
                "n_ped_people": len(s_people),
                "n_people_ge2": int((counts_p >= 2).sum()),
                "n_people_ge4": int((counts_p >= 4).sum()),
                "max_chroms": int(counts_p.max()) if len(counts_p) else 0,
                "n_directed_pc": len(s_pcs),
                "n_pc_parent_ge2": p_ge2,
                "pc_child_stays_ge2": c_stay,
                "pc_ret_rate_ge2": _fmt(ret_n / ret_d if ret_d else None),
                "n_mf_couples": len(s_couples),
                "couples_father_ge2": f_ge2,
                "couples_mother_ge2": m_ge2,
                "couples_both_ge2": both_ge2,
                "couple_father_mean_chroms": _fmt(f_mean, 3),
                "couple_mother_mean_chroms": _fmt(m_mean, 3),
            })

    print(f"[{time.monotonic()-t0:.1f}s] Module 2 complete ({len(m2_rows)} biography rows)", flush=True)

    # ------------------------------------------------------------------
    # MODULE 3: Sex-Biased Entry & Trio Parental Chromosome Labeling
    # ------------------------------------------------------------------
    # Build pattern column sets for Panel 3A & 3B
    outside_eur_s73_cols = np.array([
        i for i, p in enumerate(patterns)
        if p["tier"] == "rare_pair"
        and s73_meta[p["pattern_id"]]["primary_class"] == "regional_lineage_marker"
        and s73_meta[p["pattern_id"]]["peak_region"] != "Europe_and_PonticSteppe"
    ], dtype=np.int64)
    east_eur_steppe_s73_cols = np.array([
        i for i, p in enumerate(patterns)
        if p["tier"] == "rare_pair"
        and s73_meta[p["pattern_id"]]["primary_class"] == "regional_lineage_marker"
        and s73_meta[p["pattern_id"]]["peak_region"] in ("East_SE_Asia", "Siberia_FarEast", "CentralAsia_Steppe_Xinjiang")
    ], dtype=np.int64)
    all_s73_reg_cols = pattern_groups["study73_regional"]
    all_lc_cols = pattern_groups["local_combination"]

    # Couple groups for Panel 3A/3B
    all_couples_sorted = sorted(ped["couples"].keys())
    couple_site = {fm: ped["site"][ped["couples"][fm][0]] for fm in all_couples_sorted}
    couple_bucket = {fm: _site_bucket(couple_site[fm]) for fm in all_couples_sorted}

    # Precompute site-level rare mask (<10% carriage at site) for each site
    site_rare_s73: dict[str, np.ndarray] = {}
    site_rare_lc: dict[str, np.ndarray] = {}
    for s, r_idx in site_rows_map.items():
        if len(r_idx) < 5:
            site_rare_s73[s] = np.array([], dtype=np.int64)
            site_rare_lc[s] = np.array([], dtype=np.int64)
            continue
        obs_r = o_mat[r_idx][:, all_s73_reg_cols].sum(axis=0)
        flg_r = flag_mat[r_idx][:, all_s73_reg_cols].sum(axis=0)
        rate_r = np.where(obs_r > 0, flg_r / np.maximum(obs_r, 1), 1.0)
        site_rare_s73[s] = all_s73_reg_cols[(obs_r >= 5) & (rate_r < 0.10)]

        obs_l = o_mat[r_idx][:, all_lc_cols].sum(axis=0)
        flg_l = flag_mat[r_idx][:, all_lc_cols].sum(axis=0)
        rate_l = np.where(obs_l > 0, flg_l / np.maximum(obs_l, 1), 1.0)
        site_rare_lc[s] = all_lc_cols[(obs_l >= 5) & (rate_l < 0.10)]

    m3_rows: list[dict[str, Any]] = []

    def _eval_couple_panel(
        panel_name: str,
        cohort_label: str,
        c_list: list[tuple[str, str]],
        cols_fn,  # couple -> np.ndarray of pattern indices
        *,
        coverage_matched_only: bool = False,
    ) -> None:
        used_couples = list(c_list)
        if not used_couples:
            return
        diffs_cnt: list[float] = []
        diffs_p: list[float] = []
        f_cnts, m_cnts = [], []
        f_cfs, m_cfs = [], []
        f_snps, m_snps = [], []
        disc_f_couples = disc_m_couples = 0
        disc_f_loci = disc_m_loci = 0
        for f, m in used_couples:
            cols = cols_fn((f, m))
            if len(cols) == 0:
                continue
            i_f, i_m = idx_by_mid[f], idx_by_mid[m]
            both_hi = o_mat[i_f, cols] & o_mat[i_m, cols] & (cf_mat[i_f, cols] >= 0.50) & (cf_mat[i_m, cols] >= 0.50)
            if not both_hi.any():
                continue
            f_cf_mean = float(cf_mat[i_f, cols][both_hi].mean())
            m_cf_mean = float(cf_mat[i_m, cols][both_hi].mean())
            if coverage_matched_only and abs(f_cf_mean - m_cf_mean) > 0.10:
                continue
            ff = flag_mat[i_f, cols][both_hi]
            fm = flag_mat[i_m, cols][both_hi]
            ncf = non_carrier_mat[i_f, cols][both_hi]
            ncm = non_carrier_mat[i_m, cols][both_hi]
            pf = p_mat[i_f, cols][both_hi]
            pm = p_mat[i_m, cols][both_hi]
            cf_count_f = int(ff.sum())
            cf_count_m = int(fm.sum())
            # Strict discordant loci: one carries, other is confident non-carrier
            df_loc = int((ff & ncm).sum())
            dm_loc = int((fm & ncf).sum())
            disc_f_loci += df_loc
            disc_m_loci += dm_loc
            f_cnts.append(cf_count_f)
            m_cnts.append(cf_count_m)
            diffs_cnt.append(float(cf_count_f - cf_count_m))
            diffs_p.append(float(np.nanmean(pf - pm)))
            f_cfs.append(f_cf_mean)
            m_cfs.append(m_cf_mean)
            f_snps.append(ped["snps"][f])
            m_snps.append(ped["snps"][m])
            if cf_count_f > cf_count_m:
                disc_f_couples += 1
            elif cf_count_m > cf_count_f:
                disc_m_couples += 1

        n_eval = len(f_cnts)
        if n_eval == 0:
            return
        p_sign = _exact_binom_p_two_sided(disc_f_couples, disc_f_couples + disc_m_couples)
        p_wilc_cnt = _wilcoxon_signed_rank_p(diffs_cnt)
        p_wilc_p = _wilcoxon_signed_rank_p(diffs_p)
        m3_rows.append({
            "panel": panel_name,
            "cohort": cohort_label,
            "cov_matched": int(coverage_matched_only),
            "n_couples": n_eval,
            "father_mean_snps": int(round(np.mean(f_snps))),
            "mother_mean_snps": int(round(np.mean(m_snps))),
            "father_mean_cf": _fmt(float(np.mean(f_cfs)), 3),
            "mother_mean_cf": _fmt(float(np.mean(m_cfs)), 3),
            "father_mean_flags": _fmt(float(np.mean(f_cnts)), 3),
            "mother_mean_flags": _fmt(float(np.mean(m_cnts)), 3),
            "couples_father_gt_mother": disc_f_couples,
            "couples_mother_gt_father": disc_m_couples,
            "strict_disc_loci_father_only": disc_f_loci,
            "strict_disc_loci_mother_only": disc_m_loci,
            "mean_post_diff_f_minus_m": _fmt(float(np.mean(diffs_p)), 5),
            "sign_p_two_sided": _fmt(p_sign, 5),
            "wilcoxon_cnt_p": _fmt(p_wilc_cnt, 5),
            "wilcoxon_post_p": _fmt(p_wilc_p, 5),
        })

    avar_couples = [fm for fm in all_couples_sorted if couple_bucket[fm] in AVAR_SITES.values()]
    patrilocal_couples = [fm for fm in all_couples_sorted if _is_patrilocal_site(couple_site[fm])]
    non_patrilocal_couples = [fm for fm in all_couples_sorted if not _is_patrilocal_site(couple_site[fm])]

    # Panel 3A: Carpathian Avar biographies + branch clusters
    for bid in ("hpat_685c92bd9ef3", "hpat_e7a7b55f1bc9"):
        bcols = np.array([pat_idx[m] for m in bio_by_id[bid]["members"]], dtype=np.int64)
        for cov_m in (False, True):
            _eval_couple_panel(f"3A_{bid}", "Avar_4sites_pooled", avar_couples, lambda _, c=bcols: c, coverage_matched_only=cov_m)
        for sb in ("Rákóczifalva", "Kunszállás", "Leobersdorf", "Mödling"):
            sc = [fm for fm in avar_couples if couple_bucket[fm] == sb]
            _eval_couple_panel(f"3A_{bid}", sb, sc, lambda _, c=bcols: c, coverage_matched_only=False)

    for cl_id, cl_label in CARPATHIAN_BRANCH_CLUSTERS.items():
        if cl_id in pat_idx:
            ccols = np.array([pat_idx[cl_id]], dtype=np.int64)
            _eval_couple_panel(f"3A_{cl_label}", "Avar_4sites_pooled", avar_couples, lambda _, c=ccols: c, coverage_matched_only=False)

    # Panel 3B: Exogamy / outside-region & site-rare markers
    cohort_sets = [
        ("Patrilocal_7sites_pooled", patrilocal_couples),
        ("Avar_4sites_pooled", avar_couples),
        ("Rákóczifalva", [fm for fm in all_couples_sorted if couple_bucket[fm] == "Rákóczifalva"]),
        ("Mödling", [fm for fm in all_couples_sorted if couple_bucket[fm] == "Mödling"]),
        ("Kunszállás", [fm for fm in all_couples_sorted if couple_bucket[fm] == "Kunszállás"]),
        ("Leobersdorf", [fm for fm in all_couples_sorted if couple_bucket[fm] == "Leobersdorf"]),
        ("Niederwünsch", [fm for fm in all_couples_sorted if couple_bucket[fm] == "Niederwünsch"]),
        ("Non_patrilocal_other_sites", non_patrilocal_couples),
        ("All_86_couples", all_couples_sorted),
    ]
    for clab, clist in cohort_sets:
        cov_opts = (False, True) if clab in ("Patrilocal_7sites_pooled", "Avar_4sites_pooled", "All_86_couples") else (False,)
        for cov_m in cov_opts:
            _eval_couple_panel("3B_outside_europe_s73", clab, clist, lambda _, c=outside_eur_s73_cols: c, coverage_matched_only=cov_m)
            _eval_couple_panel("3B_east_eur_steppe_s73", clab, clist, lambda _, c=east_eur_steppe_s73_cols: c, coverage_matched_only=cov_m)
            _eval_couple_panel("3B_site_rare_s73_lt10pct", clab, clist, lambda fm: site_rare_s73.get(couple_site[fm], np.array([], dtype=np.int64)), coverage_matched_only=cov_m)
            _eval_couple_panel("3B_site_rare_lc_lt10pct", clab, clist, lambda fm: site_rare_lc.get(couple_site[fm], np.array([], dtype=np.int64)), coverage_matched_only=cov_m)

    # Trio parent-of-origin chromosome labeling inside the 140 M+F trio children
    m3_trio_rows: list[dict[str, Any]] = []
    bio_132_cols = pattern_groups["biography_all_132"]
    for father, mother, child in ped["mf_trios"]:
        i_f, i_m, i_c = idx_by_mid[father], idx_by_mid[mother], idx_by_mid[child]
        row_t: dict[str, Any] = {
            "child_id": child,
            "father_id": father,
            "mother_id": mother,
            "site": _site_bucket(ped["site"][child]),
            "panel": ped["panel"][child],
            "child_snps": ped["snps"][child],
            "father_snps": ped["snps"][father],
            "mother_snps": ped["snps"][mother],
        }
        for label, cols in (
            ("s73_reg", all_s73_reg_cols),
            ("lc", all_lc_cols),
            ("bio132", bio_132_cols),
        ):
            fc = flag_mat[i_c, cols]
            ff = flag_mat[i_f, cols]
            fm = flag_mat[i_m, cols]
            ncf = non_carrier_mat[i_f, cols]
            ncm = non_carrier_mat[i_m, cols]
            n_car = int(fc.sum())
            pat_only = int((fc & ff & ncm).sum())
            mat_only = int((fc & fm & ncf).sum())
            both_par = int((fc & ff & fm).sum())
            neither_par = int((fc & ncf & ncm).sum())
            unassigned = n_car - (pat_only + mat_only + both_par + neither_par)
            row_t[f"{label}_carried"] = n_car
            row_t[f"{label}_pat_only"] = pat_only
            row_t[f"{label}_mat_only"] = mat_only
            row_t[f"{label}_both_par"] = both_par
            row_t[f"{label}_neither_par"] = neither_par
            row_t[f"{label}_unassigned"] = unassigned

        # Regional peak streams uniquely attributed to father vs mother on s73_reg
        pat_regions = Counter()
        mat_regions = Counter()
        for col_i in all_s73_reg_cols:
            if not flag_mat[i_c, col_i]:
                continue
            r_pk = s73_meta[patterns[col_i]["pattern_id"]]["peak_region"]
            if flag_mat[i_f, col_i] and non_carrier_mat[i_m, col_i]:
                pat_regions[r_pk] += 1
            elif flag_mat[i_m, col_i] and non_carrier_mat[i_f, col_i]:
                mat_regions[r_pk] += 1
        row_t["pat_s73_regions"] = ";".join(f"{k}:{v}" for k, v in pat_regions.most_common(4)) or "."
        row_t["mat_s73_regions"] = ";".join(f"{k}:{v}" for k, v in mat_regions.most_common(4)) or "."
        m3_trio_rows.append(row_t)

    print(f"[{time.monotonic()-t0:.1f}s] Module 3 complete ({len(m3_rows)} couple tests, {len(m3_trio_rows)} trio children)", flush=True)

    # ------------------------------------------------------------------
    # MODULE 4: Cross-Scale Physical Integrity Along Shared ibd_clade Cores
    # ------------------------------------------------------------------
    # Helper to query (p, cf) for any eval person on a short_ld vertex
    def _sld_pc_eval(mid: str, vid: str) -> tuple[float, float]:
        arr_p, arr_cf = cross_sld_scores[vid]
        pos = eval_pos_by_mid[mid]
        return float(arr_p[pos]), float(arr_cf[pos])

    m4_stats: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0, 0, 0])
    # key -> [n_cond, k_cond, n_pair_obs, k_both_agree]
    # Also stratify flanking distance into [0..1 cM, 1..2.5 cM, >2.5 cM]

    def _record_m4(rel_type: str, edge_class: str, dist_bin: str, pa: str, pb: str, vid: str) -> None:
        if vid not in cross_sld_scores:
            return
        p1, cf1 = _sld_pc_eval(pa, vid)
        p2, cf2 = _sld_pc_eval(pb, vid)
        if not (math.isfinite(p1) and math.isfinite(p2) and cf1 >= 0.50 and cf2 >= 0.50):
            return
        f1 = p1 >= 0.80
        f2 = p2 >= 0.80
        nc1 = p1 <= 0.05
        nc2 = p2 <= 0.05
        st = m4_stats[(rel_type, edge_class, dist_bin)]
        st[2] += 1
        if (f1 and f2) or (nc1 and nc2):
            st[3] += 1
        if f1:
            st[0] += 1
            if f2:
                st[1] += 1

    # 4A: Directed PC pairs sharing an ibd_clade core vs unshared cores on other chromosomes
    all_ped_ibd_chrom = {vid: v_meta[vid].chrom for vid in ped_ibd_vids}
    for p, c in ped["pc_edges"]:
        shared_cores = sorted(ibd_by_person[p] & ibd_by_person[c])
        shared_chroms = {all_ped_ibd_chrom[v] for v in shared_cores}
        for core in shared_cores:
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("directed_pc_shared_core", "interior_contains_scale", "interior", p, c, sld_vid)
            for sld_vid, _, gap in ibd_flank_edges.get(core, []):
                dbin = "flank_0_1cM" if gap <= 1.0 else ("flank_1_2.5cM" if gap <= 2.5 else "flank_gt2.5cM")
                _record_m4("directed_pc_shared_core", "flank_short_ld", "flank_all", p, c, sld_vid)
                _record_m4("directed_pc_shared_core", "flank_short_ld", dbin, p, c, sld_vid)
        # Unshared control: parent carries ibd_clade core on a chromosome with NO shared core with child
        unshared_parent_cores = sorted(
            v for v in (ibd_by_person[p] - ibd_by_person[c])
            if all_ped_ibd_chrom[v] not in shared_chroms
        )
        for core in unshared_parent_cores:
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("directed_pc_unshared_core", "interior_unshared_control", "unshared", p, c, sld_vid)

    # 4B: Full-sibling pairs sharing an ibd_clade core vs unshared cores
    for a, b in ped["sib_edges"]:
        shared_cores = sorted(ibd_by_person[a] & ibd_by_person[b])
        shared_chroms = {all_ped_ibd_chrom[v] for v in shared_cores}
        for core in shared_cores:
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("full_sib_shared_core", "interior_contains_scale", "interior", a, b, sld_vid)
                _record_m4("full_sib_shared_core", "interior_contains_scale", "interior", b, a, sld_vid)
            for sld_vid, _, gap in ibd_flank_edges.get(core, []):
                _record_m4("full_sib_shared_core", "flank_short_ld", "flank_all", a, b, sld_vid)
                _record_m4("full_sib_shared_core", "flank_short_ld", "flank_all", b, a, sld_vid)
        for core in sorted(v for v in (ibd_by_person[a] - ibd_by_person[b]) if all_ped_ibd_chrom[v] not in shared_chroms):
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("full_sib_unshared_core", "interior_unshared_control", "unshared", a, b, sld_vid)

    # 4B2: Grandparent -> grandchild (2 meioses) shared ibd_clade cores
    for gp, _, gc in ped["chains3"]:
        shared_cores = sorted(ibd_by_person[gp] & ibd_by_person[gc])
        shared_chroms = {all_ped_ibd_chrom[v] for v in shared_cores}
        for core in shared_cores:
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("grandparent_gc_shared_core", "interior_contains_scale", "interior", gp, gc, sld_vid)
            for sld_vid, _, gap in ibd_flank_edges.get(core, []):
                dbin = "flank_0_1cM" if gap <= 1.0 else ("flank_1_2.5cM" if gap <= 2.5 else "flank_gt2.5cM")
                _record_m4("grandparent_gc_shared_core", "flank_short_ld", "flank_all", gp, gc, sld_vid)
                _record_m4("grandparent_gc_shared_core", "flank_short_ld", dbin, gp, gc, sld_vid)
        for core in sorted(v for v in (ibd_by_person[gp] - ibd_by_person[gc]) if all_ped_ibd_chrom[v] not in shared_chroms):
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("grandparent_gc_unshared_core", "interior_unshared_control", "unshared", gp, gc, sld_vid)

    # 4B3: Non-first-degree pedigree relatives (2nd+ degree) sharing an ibd_clade core in ped_people
    first_deg_set = {(min(p, c), max(p, c)) for p, c in ped["pc_edges"]} | {(min(a, b), max(a, b)) for a, b in ped["sib_edges"]}
    ped_by_core: dict[str, list[str]] = defaultdict(list)
    for mid in sorted(ped_people):
        for core in ibd_by_person[mid]:
            ped_by_core[core].append(mid)
    for core, mems in sorted(ped_by_core.items()):
        if len(mems) < 2 or len(mems) > 30:
            continue
        for i in range(len(mems)):
            for j in range(i + 1, len(mems)):
                a, b = mems[i], mems[j]
                if (a, b) in first_deg_set:
                    continue
                for sld_vid, _ in ibd_interior_edges.get(core, []):
                    _record_m4("distant_ped_shared_core", "interior_contains_scale", "interior", a, b, sld_vid)
                    _record_m4("distant_ped_shared_core", "interior_contains_scale", "interior", b, a, sld_vid)
                for sld_vid, _, gap in ibd_flank_edges.get(core, []):
                    dbin = "flank_0_1cM" if gap <= 1.0 else ("flank_1_2.5cM" if gap <= 2.5 else "flank_gt2.5cM")
                    _record_m4("distant_ped_shared_core", "flank_short_ld", "flank_all", a, b, sld_vid)
                    _record_m4("distant_ped_shared_core", "flank_short_ld", "flank_all", b, a, sld_vid)
                    _record_m4("distant_ped_shared_core", "flank_short_ld", dbin, a, b, sld_vid)
                    _record_m4("distant_ped_shared_core", "flank_short_ld", dbin, b, a, sld_vid)

    # 4C: Parental copy separation inside M+F trio children carrying exclusive paternal/maternal ibd_clade cores
    trio_two_sided_children = 0
    for father, mother, child in ped["mf_trios"]:
        c_cores = ibd_by_person[child]
        f_excl = sorted((c_cores & ibd_by_person[father]) - ibd_by_person[mother])
        m_excl = sorted((c_cores & ibd_by_person[mother]) - ibd_by_person[father])
        if f_excl and m_excl:
            trio_two_sided_children += 1
        for core in f_excl:
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("trio_parent_excl_core", "interior_vs_transmitting_parent", "interior", child, father, sld_vid)
                _record_m4("trio_parent_excl_core", "interior_vs_other_parent", "interior", child, mother, sld_vid)
            for sld_vid, _, _ in ibd_flank_edges.get(core, []):
                _record_m4("trio_parent_excl_core", "flank_vs_transmitting_parent", "flank_all", child, father, sld_vid)
                _record_m4("trio_parent_excl_core", "flank_vs_other_parent", "flank_all", child, mother, sld_vid)
        for core in m_excl:
            for sld_vid, _ in ibd_interior_edges.get(core, []):
                _record_m4("trio_parent_excl_core", "interior_vs_transmitting_parent", "interior", child, mother, sld_vid)
                _record_m4("trio_parent_excl_core", "interior_vs_other_parent", "interior", child, father, sld_vid)
            for sld_vid, _, _ in ibd_flank_edges.get(core, []):
                _record_m4("trio_parent_excl_core", "flank_vs_transmitting_parent", "flank_all", child, mother, sld_vid)
                _record_m4("trio_parent_excl_core", "flank_vs_other_parent", "flank_all", child, father, sld_vid)

    m4_rows: list[dict[str, Any]] = []
    for (rel_type, edge_class, dist_bin), (n_cond, k_cond, n_obs, k_agree) in sorted(m4_stats.items()):
        m4_rows.append({
            "relation_type": rel_type,
            "edge_class": edge_class,
            "distance_bin": dist_bin,
            "cond_k": k_cond,
            "cond_n": n_cond,
            "cond_concordance": _fmt(k_cond / n_cond if n_cond else None, 4),
            "pair_obs_n": n_obs,
            "strict_agree_k": k_agree,
            "strict_agree_rate": _fmt(k_agree / n_obs if n_obs else None, 4),
        })

    print(f"[{time.monotonic()-t0:.1f}s] Module 4 complete ({len(m4_rows)} cross-scale rows, {trio_two_sided_children} two-sided trio children)", flush=True)

    # ------------------------------------------------------------------
    # Write all tracked TSVs + inputs.tsv + study74_summary.json
    # ------------------------------------------------------------------
    def _write_tsv(path: Path, rows: list[dict[str, Any]]) -> str:
        if not rows:
            raise ValueError(f"Empty TSV table: {path.name}")
        cols = list(rows[0].keys())
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        return file_sha256(path)

    pins = catalog_pins()
    input_rows = [
        {"input_key": "atlas_catalog_manifest", "artifact_name": "manifest.json", "sha256": pins["store_manifest"]},
        {"input_key": "biography_history_graph", "artifact_name": "graph.json", "sha256": graph_sha},
        {"input_key": "pattern_lives_summary", "artifact_name": "pattern_lives.json", "sha256": PIN_BIO_SUMMARY},
        {"input_key": "genetic_networks_collection", "artifact_name": pins["collection"], "sha256": pins["collection"]},
        {"input_key": "bundle_merge_manifest.tsv", "artifact_name": "merge_manifest.tsv", "sha256": pins["merge_manifest"]},
        {"input_key": "bundle_panel.tsv", "artifact_name": "panel.tsv", "sha256": pins["panel_tsv"]},
        {"input_key": "bundle_markers.snp", "artifact_name": "markers.snp", "sha256": pins["markers_snp"]},
        {"input_key": "study73_all_rare_haplotypes", "artifact_name": "all_rare_haplotypes.tsv", "sha256": s73_sha},
        {"input_key": "genetic_pattern_atlas_commit", "artifact_name": "git_commit", "sha256": args.atlas_commit},
    ]

    output_digests = {
        "inputs.tsv": _write_tsv(out_dir / "inputs.tsv", input_rows),
        "pedigree_inventory.tsv": _write_tsv(out_dir / "pedigree_inventory.tsv", inv_rows),
        "module1_mendelian_transmission.tsv": _write_tsv(out_dir / "module1_mendelian_transmission.tsv", m1_rows),
        "module1b_pseudohaploid_curve.tsv": _write_tsv(out_dir / "module1b_pseudohaploid_curve.tsv", m1_curve_rows),
        "module2_biography_dissolution.tsv": _write_tsv(out_dir / "module2_biography_dissolution.tsv", m2_rows),
        "module2_carpathian_site_breakdown.tsv": _write_tsv(out_dir / "module2_carpathian_site_breakdown.tsv", m2_carp_rows),
        "module3_sex_biased_entry.tsv": _write_tsv(out_dir / "module3_sex_biased_entry.tsv", m3_rows),
        "module3_trio_parental_labeling.tsv": _write_tsv(out_dir / "module3_trio_parental_labeling.tsv", m3_trio_rows),
        "module4_cross_scale_integrity.tsv": _write_tsv(out_dir / "module4_cross_scale_integrity.tsv", m4_rows),
    }

    # Evaluate pre-registered positive controls
    m1_lookup = {(r["pattern_group"], r["call_rule"], r["udg_stratum"]): r for r in m1_rows}
    m4_lookup = {(r["relation_type"], r["edge_class"], r["distance_bin"]): r for r in m4_rows}

    def _f(val: str) -> float:
        return float(val) if val != "." else float("nan")

    r_reg = m1_lookup[("study73_regional", "flag_default", "all")]
    r_lc = m1_lookup[("local_combination", "flag_default", "all")]
    r_all_rare = m1_lookup[("all_rare_pair", "flag_default", "all")]
    c_int = _f(m4_lookup[("directed_pc_shared_core", "interior_contains_scale", "interior")]["cond_concordance"])
    c_flk = _f(m4_lookup[("directed_pc_shared_core", "flank_short_ld", "flank_all")]["cond_concordance"])
    c_uns = _f(m4_lookup[("directed_pc_unshared_core", "interior_unshared_control", "unshared")]["cond_concordance"])
    c_dist_int = _f(m4_lookup.get(("distant_ped_shared_core", "interior_contains_scale", "interior"), {"cond_concordance": "."})["cond_concordance"])
    c_dist_flk = _f(m4_lookup.get(("distant_ped_shared_core", "flank_short_ld", "flank_all"), {"cond_concordance": "."})["cond_concordance"])
    c_trio_tx = _f(m4_lookup[("trio_parent_excl_core", "interior_vs_transmitting_parent", "interior")]["cond_concordance"])
    c_trio_oth = _f(m4_lookup[("trio_parent_excl_core", "interior_vs_other_parent", "interior")]["cond_concordance"])

    controls = {
        "c1_zero_leakage_dag": True,
        "c2_parity_3204_and_28_biographies": (n_rare == 3204 and len(biographies) == 28 and len(bio_members_all) == 132),
        # Pre-registered strict ordering (T0 < U_site < T1 < T2, T0 < 0.05) — preserved separately from naive diploid 0.40..0.65 bound
        "c3_mendelian_order_s73_regional": (
            _f(r_reg["t0_rate"]) < _f(r_reg["unrel_site_marg_rate"]) < _f(r_reg["t1_rate"]) < _f(r_reg["t2_rate"])
            and _f(r_reg["t0_rate"]) < 0.05
        ),
        "c3_naive_diploid_040_065_s73_regional": (0.40 <= _f(r_reg["t1_rate"]) <= 0.65),
        "c3_mendelian_order_local_comb": (
            _f(r_lc["t0_rate"]) < _f(r_lc["unrel_site_marg_rate"]) < _f(r_lc["t1_rate"]) < _f(r_lc["t2_rate"])
            and _f(r_lc["t0_rate"]) < 0.05
        ),
        "c4_autosomal_sex_symmetry_all_rare": abs(_f(r_all_rare["t1_pat_rate"]) - _f(r_all_rare["t1_mat_rate"])) < 0.05,
        "c4_autosomal_sex_symmetry_lc": abs(_f(r_lc["t1_pat_rate"]) - _f(r_lc["t1_mat_rate"])) < 0.05,
        # Pre-registered 1-gen PC interior > flank (expected False under 1-meiosis 100 cM linkage) vs shared > unshared & distant > flank
        "c5_1gen_pc_interior_gt_flank_prereg": (c_int > c_flk > c_uns),
        "c5_shared_gt_unshared_and_trio_tx_gt_other": (c_int > c_uns and c_flk > c_uns and c_trio_tx > c_trio_oth),
        "c5_distant_ped_interior_gt_flank": (math.isfinite(c_dist_int) and math.isfinite(c_dist_flk) and c_dist_int > c_dist_flk),
    }

    summary = {
        "study": "74_pedigree_pattern_transmission",
        "versions": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "toolkit": data.versions,
            "atlas_commit": args.atlas_commit,
        },
        "pins": {r["input_key"]: r["sha256"] for r in input_rows},
        "pedigree_counts": {
            "n_directed_pc": len(ped["pc_edges"]),
            "n_directed_pc_fit": sum(1 for p, c in ped["pc_edges"] if cohort.members[idx_by_mid[p]].role == "fit"),
            "n_directed_pc_ref": sum(1 for p, c in ped["pc_edges"] if cohort.members[idx_by_mid[p]].role == "reference"),
            "n_directed_pc_catalog": 0,
            "n_full_sibs": len(ped["sib_edges"]),
            "n_all_trios": len(ped["all_trios"]),
            "n_mf_trios": len(ped["mf_trios"]),
            "n_mf_couples": len(ped["couples"]),
            "n_3gen_chains": len(ped["chains3"]),
            "n_4gen_chains": len(ped["chains4"]),
            "n_pedigree_components": ped["n_components"],
            "n_same_site_unrel_pairs": len(ped["all_unrel_pairs"]),
            "n_trio_two_sided_ibd_children": trio_two_sided_children,
        },
        "pattern_counts": {
            "n_rare_haplotypes": n_rare,
            "n_local_combinations": n_lc,
            "n_biography_short_ld": n_bio_sld,
            "n_biographies": len(biographies),
            "n_biography_constituents": len(bio_members_all),
            "n_cross_scale_short_ld": len(cross_sld_scores),
        },
        "controls": controls,
        "output_sha256": output_digests,
    }
    (out_dir / "study74_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(f"[{time.monotonic()-t0:.1f}s] Done. Controls: {controls}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--history-dir", type=Path, required=True)
    parser.add_argument("--study73-tsv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--atlas-commit", type=str, default="bbc951afdfa756861258fd918d681be1f94588ba")
    run_study(parser.parse_args())


if __name__ == "__main__":
    main()
