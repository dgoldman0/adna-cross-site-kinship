#!/usr/bin/env python3
"""Part B of Study 46 (46_network_sweep):
Full 19-panel cross-panel autosomal duplicate-skeleton and kinship scan across all 5,898
AADR v66.p1 2M historical profiles in genetic-networks release cd1cc150... (17,390,253 pairs):
  1. Single-pass 22-autosome exact GEMM accumulation (all SNPs + transversions + 3 disjoint
     chromosome folds c % 3 == 0,1,2) with full cross-panel 22-autosome duplicate-skeleton audit.
  2. Out-of-fold 3-chromosome-fold rank-25 symmetric SVD population-structure model capturing
     heterozygosity + 24 global/regional ancestry axes with zero fold-f leakage, empirically
     calibrated against all ~2,000+ built-in within-panel merged.jsonl positive controls.
  3. Reconciles live autosomal scores directly onto every <=180 yr exact cross-panel Y/mt match.
  4. Deep Stage-2 validation on nominated cross-panel leads (pair-specific 60-peer local reference
     pool from the endpoints' own panels: ungated 4-way pHMM, pedigree_model, Genetic Kinship
     pairwise ladder, 22-chr LOCO, 6-class substitution audit, and pedigree-amplified trios).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]
from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, parse_bp, require
from prepare import stream_aadr
from panels import digest, read, write
import pedigree_model as pm
from score import load_autosomal_map
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit

RELEASE = "cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a"
RANK_K = 25


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def km_dist(lat1, lon1, lat2, lon2):
    if None in (lat1, lon1, lat2, lon2):
        return None
    x1, y1 = math.radians(lat1), math.radians(lon1)
    x2, y2 = math.radians(lat2), math.radians(lon2)
    h = math.sin((x1 - x2) / 2) ** 2 + math.cos(x1) * math.cos(x2) * math.sin((y1 - y2) / 2) ** 2
    return round(12742.0 * math.asin(min(1.0, math.sqrt(h))), 2)


def rand_sym_lowrank(M: np.ndarray, k: int, n_iter: int = 3, seed: int = 42) -> np.ndarray:
    """Fast out-of-fold rank-k symmetric truncated eigendecomposition via randomized subspace iteration."""
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    p = min(k + 12, n - 1)
    Q = rng.standard_normal((n, p)).astype(np.float32)
    Q, _ = np.linalg.qr(Q, mode="reduced")
    for _ in range(n_iter):
        Z = M @ Q
        Q, _ = np.linalg.qr(Z, mode="reduced")
    B = Q.T @ (M @ Q)
    B = 0.5 * (B + B.T)
    vals, vecs = np.linalg.eigh(B)
    idx = np.argsort(np.abs(vals))[::-1][:k]
    U = Q @ vecs[:, idx]
    w = vals[idx]
    return (U * w[None, :]) @ U.T


def ungated_pair_phmm_4way(smap, sc_a, sc_b, ones, zeros, min_cm=8.0):
    """Lightweight standalone ungated 4-way two-state pseudo-haploid IBD1 pHMM (fwd/rev x all/tv)
    using the pair's local 60-peer ancestry-matched allele frequencies (0.75*e0 IBD1 state).
    """
    n_ref = ones + zeros
    af = ones / np.maximum(n_ref, 1)
    e0_full = 2.0 * af * (1.0 - af)
    valid_all = (sc_a != 2) & (sc_b != 2) & (n_ref >= 10) & (e0_full >= 0.05) & (e0_full <= 0.50)
    mis_full = (sc_a != sc_b)

    # Transition parameters matching standard 2-state pseudo-haploid IBD1 HMM (rate ~ 0.04/cM)
    r_enter = 0.002
    r_exit = 0.04

    def run_dir(tv_only: bool, reverse: bool):
        mask = valid_all & smap.tv if tv_only else valid_all
        segs = []
        for c in range(1, 23):
            idx = np.flatnonzero(mask & (smap.chrom == c))
            if len(idx) < 40:
                continue
            if reverse:
                idx = idx[::-1]
            # Thin to >= 0.02 cM spacing to prevent LD inflation
            cm_c = smap.cm[idx]
            keep = [0]
            last_cm = cm_c[0]
            for pos in range(1, len(idx)):
                if abs(cm_c[pos] - last_cm) >= 0.02:
                    keep.append(pos)
                    last_cm = cm_c[pos]
            idx = idx[keep]
            if len(idx) < 30:
                continue
            cm_v = smap.cm[idx]
            e0 = np.clip(e0_full[idx], 0.05, 0.499)
            e1 = 0.75 * e0
            y = mis_full[idx]
            ll0 = np.where(y, np.log(e0), np.log(1.0 - e0))
            ll1 = np.where(y, np.log(e1), np.log(1.0 - e1))
            m = len(idx)
            dp0 = np.empty(m, dtype=np.float64)
            dp1 = np.empty(m, dtype=np.float64)
            bp0 = np.zeros(m, dtype=np.int8)
            bp1 = np.zeros(m, dtype=np.int8)
            dp0[0] = ll0[0]
            dp1[0] = -4.0 + ll1[0]
            for t in range(1, m):
                d = max(1e-4, abs(float(cm_v[t] - cm_v[t - 1])))
                p01 = min(0.25, r_enter * d)
                p10 = min(0.25, r_exit * d)
                l00, l01 = math.log(1.0 - p01), math.log(p01)
                l10, l11 = math.log(p10), math.log(1.0 - p10)
                a0, a1 = dp0[t - 1] + l00, dp1[t - 1] + l10
                if a0 >= a1:
                    dp0[t], bp0[t] = a0 + ll0[t], 0
                else:
                    dp0[t], bp0[t] = a1 + ll0[t], 1
                b0, b1 = dp0[t - 1] + l01, dp1[t - 1] + l11
                if b0 >= b1:
                    dp1[t], bp1[t] = b0 + ll1[t], 0
                else:
                    dp1[t], bp1[t] = b1 + ll1[t], 1
            st = np.zeros(m, dtype=np.int8)
            st[-1] = 1 if dp1[-1] > dp0[-1] else 0
            for t in range(m - 1, 0, -1):
                st[t - 1] = bp1[t] if st[t] == 1 else bp0[t]
            # Extract runs of state 1
            t = 0
            while t < m:
                if st[t] == 1:
                    s = t
                    while t < m and st[t] == 1:
                        t += 1
                    c_lo = float(min(cm_v[s], cm_v[t - 1]))
                    c_hi = float(max(cm_v[s], cm_v[t - 1]))
                    if c_hi - c_lo >= min_cm:
                        segs.append((c, c_lo, c_hi))
                else:
                    t += 1
        return segs

    tracks = [
        run_dir(False, False),
        run_dir(True, False),
        run_dir(False, True),
        run_dir(True, True),
    ]
    # 4-way intersection
    by_chr = []
    for tr in tracks:
        d = defaultdict(list)
        for c, lo, hi in tr:
            d[c].append((lo, hi))
        by_chr.append(d)
    common = []
    for c in range(1, 23):
        cur = by_chr[0].get(c, [])
        if not cur:
            continue
        for nxt in by_chr[1:]:
            nl = nxt.get(c, [])
            merged = []
            for s1, e1 in cur:
                for s2, e2 in nl:
                    lo, hi = max(s1, s2), min(e1, e2)
                    if hi - lo >= min_cm:
                        merged.append((lo, hi))
            cur = merged
            if not cur:
                break
        for lo, hi in cur:
            common.append((c, round(lo, 2), round(hi, 2), round(hi - lo, 2)))
    common.sort(key=lambda x: (-x[3], x[0], x[1]))
    return common


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="AADR v66.p1 2M directory")
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks repo")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery repo")
    args = ap.parse_args()

    t0 = monotonic()
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from genetic_kinship import fit_trio, fit_unordered_trio
    from genetic_network.pedigrees.families import families as trio_families

    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")

    # Load births, holds, and existing measured links
    births: dict[str, tuple[int, int, str]] = {}
    holds: set[tuple[str, str]] = set()
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]), r["sex"])
        elif r["kind"] == "arm" and r["evidence"] == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))

    known_links = {tuple(sorted((lk.a, lk.b))) for lk in panel.links}
    link_adj = defaultdict(set)
    for a, b in known_links:
        link_adj[a].add(b); link_adj[b].add(a)

    # Map AADR .ind row indices + .anno metadata (lat, lon, country, pub, skel, library_type, family_labels, markers)
    ind_path = args.archive / IND
    ind_row: dict[str, int] = {}
    with ind_path.open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if parts:
                ind_row[parts[0]] = i
    n_ind = len(ind_row)

    target_ids = sorted(pid for pid in panel.people if pid in ind_row)
    target_set = set(target_ids)
    N = len(target_ids)
    pid_to_idx = {pid: i for i, pid in enumerate(target_ids)}
    log(f"Loaded 19-panel registry ({len(panel.people)} total, {N} present in AADR v66.p1 2M .ind)")

    anno_meta = {}
    with (args.archive / ANNO).open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for r in rd:
            if len(r) < 48 or r[0] not in target_set:
                continue
            lat = float(r[17]) if r[17] not in ("", "..", "NA") else None
            lon = float(r[18]) if r[18] not in ("", "..", "NA") else None
            anno_meta[r[0]] = dict(
                country=r[16], lat=lat, lon=lon, pub=r[6], skel=r[3],
                lib=r[44], fam=r[31], markers=int(r[26]) if r[26].isdigit() else 0,
                y=r[34], mt=r[38], sex=r[30],
            )

    # Record AADR provenance
    aadr_inputs = []
    for fn in (ANNO, IND, SNP, GENO):
        p = args.archive / fn
        aadr_inputs.append(dict(input_id=fn, public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW", size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "aadr_inputs.tsv", aadr_inputs)

    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)
    n_snp = sum(1 for _ in snp_path.open())

    # Stream 5,898 genomes in one pass
    log(f"Streaming {N} genomes from {GENO} ({n_snp} SNPs)...")
    targets = [dict(source_row=ind_row[pid], genetic_id=pid) for pid in target_ids]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    # Pack into compact (N, n_auto) uint8 matrix: 0=homref, 1=homalt, 2=missing (single-allele / random draw for het)
    n_auto = len(smap.idx)
    G = np.full((N, n_auto), 2, dtype=np.uint8)
    rng_het = np.random.default_rng(2026)
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    n_het_rows = 0
    for i, pid in enumerate(target_ids):
        packed = raw_dict[pid]
        arr = ((packed[:, None] >> shifts) & 3).ravel()[smap.idx]
        # AADR TGENO 2-bit codes: 0=homref, 1=het, 2=homalt, 3=missing
        row = np.full(n_auto, 2, dtype=np.uint8)
        row[arr == 0] = 0
        row[arr == 2] = 1
        het = (arr == 1)
        if het.any():
            n_het_rows += 1
            row[het] = rng_het.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
        G[i] = row
    del raw_dict
    log(f"Packed autosomal genotype matrix G={G.shape} ({G.nbytes / 1e9:.2f} GB, {n_het_rows} diploid rows pseudo-haploidized)")

    # Panel membership bitmasks for ultra-fast cross-panel boolean checks
    all_panel_names = sorted({pn for pid in target_ids for pn in panel.people[pid]["networks"]})
    pbit = {pn: (1 << b) for b, pn in enumerate(all_panel_names)}
    net_mask = np.array([sum(pbit[pn] for pn in panel.people[pid]["networks"]) for pid in target_ids], dtype=np.int32)
    # Primary (non-jewish if present, else jewish) panel name per individual
    primary_panel = [
        next((pn for pn in panel.people[pid]["networks"] if pn != "jewish"), "jewish")
        for pid in target_ids
    ]
    birth_early = np.array([births[pid][0] if pid in births else -999999 for pid in target_ids], dtype=np.int32)
    birth_late = np.array([births[pid][1] if pid in births else 999999 for pid in target_ids], dtype=np.int32)

    # 1. Single-pass 22-chromosome GEMM accumulation across 3 folds (all & tv) + cross-panel 22-autosome duplicate audit
    log("Running 22-chromosome exact GEMM pass (3 folds x all/tv + cross-panel duplicate guard)...")
    fold_ov_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_ov_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]

    # Track per-pair 22-chromosome cross-panel duplicate stats
    dup_obs = np.zeros((N, N), dtype=np.int8)
    dup_le65 = np.zeros((N, N), dtype=np.int8)
    dup_max = np.zeros((N, N), dtype=np.float32)
    dup_sum_ratio = np.zeros((N, N), dtype=np.float32)
    chr_centers = []

    CHUNK = 16384
    tv_bool = smap.tv
    for c in range(1, 23):
        f_idx = c % 3
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        ov_c = np.zeros((N, N), dtype=np.float32)
        d_c = np.zeros((N, N), dtype=np.float32)
        for s in range(lo, hi, CHUNK):
            e = min(s + CHUNK, hi)
            sub = G[:, s:e]
            m = (sub != 2).astype(np.float32)
            g = (sub == 1).astype(np.float32)
            ov_c += m @ m.T
            d_c += (g @ m.T) + (m @ g.T) - 2.0 * (g @ g.T)
        fold_ov_all[f_idx] += ov_c
        fold_d_all[f_idx] += d_c

        # Chromosome duplicate ratio normalized by unrelated sample median (random 200k pairs)
        rng_c = np.random.default_rng(100 + c)
        ri = rng_c.integers(0, N, size=100000)
        rj = rng_c.integers(0, N, size=100000)
        ok_s = (ri != rj) & (ov_c[ri, rj] >= 100)
        center = float(np.median(d_c[ri[ok_s], rj[ok_s]] / ov_c[ri[ok_s], rj[ok_s]]))
        chr_centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        has_ov = ov_c >= 50
        with np.errstate(divide="ignore", invalid="ignore"):
            rat_c = np.where(has_ov, (d_c / ov_c) / center, np.nan)
        dup_obs += has_ov.astype(np.int8)
        dup_le65 += ((has_ov) & (rat_c <= 0.65)).astype(np.int8)
        dup_max = np.where(has_ov, np.maximum(dup_max, np.nan_to_num(rat_c, nan=0.0)), dup_max)
        dup_sum_ratio += np.where(has_ov, np.nan_to_num(rat_c, nan=0.0), 0.0)

        # Transversion subset on chromosome c
        tv_idx = np.flatnonzero(tv_bool[lo:hi]) + lo
        if len(tv_idx) > 0:
            ov_t = np.zeros((N, N), dtype=np.float32)
            d_t = np.zeros((N, N), dtype=np.float32)
            for s in range(0, len(tv_idx), CHUNK):
                sub = G[:, tv_idx[s:s + CHUNK]]
                m = (sub != 2).astype(np.float32)
                g = (sub == 1).astype(np.float32)
                ov_t += m @ m.T
                d_t += (g @ m.T) + (m @ g.T) - 2.0 * (g @ g.T)
            fold_ov_tv[f_idx] += ov_t
            fold_d_tv[f_idx] += d_t
        if c % 5 == 0 or c == 22:
            log(f"  Chromosome {c}/22 complete ({monotonic()-t0:.1f}s)")

    # Cross-panel duplicate-skeleton audit (disjoint panels, any date!)
    dup_mean = np.where(dup_obs > 0, dup_sum_ratio / np.maximum(dup_obs, 1), 9.9)
    # Candidate duplicates: observed == 22 and (dup_max <= 0.65 or (dup_mean <= 0.58 and dup_le65 >= 20))
    ii_dup, jj_dup = np.where(
        np.triu(
            (dup_obs >= 20) & ((dup_max <= 0.68) | ((dup_mean <= 0.60) & (dup_le65 >= 19))),
            k=1,
        )
    )
    xpanel_dups = []
    xpanel_held = set()
    for a_i, b_i in zip(ii_dup, jj_dup):
        a_i, b_i = int(a_i), int(b_i)
        if (net_mask[a_i] & net_mask[b_i]) != 0:
            continue
        pa_id, pb_id = sorted((target_ids[a_i], target_ids[b_i]))
        is_hold = bool(dup_max[a_i, b_i] <= 0.65 or (dup_mean[a_i, b_i] <= 0.58 and dup_le65[a_i, b_i] >= 20))
        if is_hold:
            xpanel_held.add((pa_id, pb_id))
        ma, mb = anno_meta.get(pa_id, {}), anno_meta.get(pb_id, {})
        dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
        xpanel_dups.append(dict(
            a=pa_id, b=pb_id,
            master_a=panel.people[pa_id]["master_id"], master_b=panel.people[pb_id]["master_id"],
            panels_a=",".join(sorted(panel.people[pa_id]["networks"])),
            panels_b=",".join(sorted(panel.people[pb_id]["networks"])),
            site_a=panel.people[pa_id]["site"], site_b=panel.people[pb_id]["site"],
            km=dist if dist is not None else "NA",
            date_a=panel.people[pa_id]["date"], date_b=panel.people[pb_id]["date"],
            pub_a=ma.get("pub", ""), pub_b=mb.get("pub", ""),
            skel_a=ma.get("skel", ""), skel_b=mb.get("skel", ""),
            sex_a=ma.get("sex", ""), sex_b=mb.get("sex", ""),
            y_a=ma.get("y", ""), y_b=mb.get("y", ""),
            mt_a=ma.get("mt", ""), mt_b=mb.get("mt", ""),
            autosomes=int(dup_obs[a_i, b_i]),
            mean_ratio=round(float(dup_mean[a_i, b_i]), 5),
            max_ratio=round(float(dup_max[a_i, b_i]), 5),
            n_le65=int(dup_le65[a_i, b_i]),
            status="hold" if is_hold else "close_usable",
        ))
    xpanel_dups.sort(key=lambda r: (r["status"] != "hold", r["mean_ratio"], r["a"], r["b"]))
    write(
        OUT / "cross_panel_identity.tsv",
        xpanel_dups,
        ["a", "b", "master_a", "master_b", "panels_a", "panels_b", "site_a", "site_b", "km",
         "date_a", "date_b", "pub_a", "pub_b", "skel_a", "skel_b", "sex_a", "sex_b",
         "y_a", "y_b", "mt_a", "mt_b", "autosomes", "mean_ratio", "max_ratio", "n_le65", "status"],
    )
    del dup_obs, dup_le65, dup_max, dup_sum_ratio, dup_mean
    log(f"Cross-panel 22-autosome duplicate audit complete: {len(xpanel_held)} holds, {len(xpanel_dups)} total flagged rows")

    # 2. Out-of-fold 3-chromosome-fold rank-25 symmetric SVD population-structure model (all & tv)
    def fit_oof_expected(fold_ov, fold_d, label):
        tot_ov = fold_ov[0] + fold_ov[1] + fold_ov[2]
        tot_d = fold_d[0] + fold_d[1] + fold_d[2]
        tot_e = np.zeros((N, N), dtype=np.float32)
        global_means = []
        for f in range(3):
            ok_f = fold_ov[f] >= 200
            global_means.append(float(np.sum(fold_d[f][ok_f]) / np.maximum(np.sum(fold_ov[f][ok_f]), 1.0)))
        for f in range(3):
            ov_out = tot_ov - fold_ov[f]
            d_out = tot_d - fold_d[f]
            ok = ov_out >= 100
            gmean_out = float(np.sum(d_out[ok]) / np.maximum(np.sum(ov_out[ok]), 1.0))
            with np.errstate(divide="ignore", invalid="ignore"):
                P = np.where(ok, d_out / ov_out, np.nan).astype(np.float32)
            # Fill diagonal & missing with row medians (or global mean)
            row_med = np.nanmedian(P, axis=1)
            row_med = np.where(np.isfinite(row_med), row_med, gmean_out).astype(np.float32)
            np.fill_diagonal(P, row_med)
            miss = ~np.isfinite(P)
            if miss.any():
                P[miss] = (0.5 * (row_med[:, None] + row_med[None, :]))[miss]
            P_hat = rand_sym_lowrank(P, RANK_K, n_iter=3, seed=42 + f)
            scale = global_means[f] / max(gmean_out, 1e-6)
            P_hat = np.clip(P_hat * scale, 0.02, 0.499)
            tot_e += fold_ov[f] * P_hat
            del P, P_hat
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(tot_e > 0, tot_d / tot_e, np.nan).astype(np.float32)
            p_exp = np.where(tot_ov > 0, np.clip(tot_e / tot_ov, 0.01, 0.499), 0.25)
            sd_bin = np.sqrt(np.maximum(tot_e * (1.0 - p_exp), 1.0))
            z_raw = ((tot_e - tot_d) / sd_bin).astype(np.float32)
        # Empirically calibrate overdispersion from MAD of cross-panel pairs with overlap >= 20k (all) or 4k (tv)
        min_ov = 20000 if label == "all" else 4000
        rng_cal = np.random.default_rng(777)
        ci = rng_cal.integers(0, N, size=400000)
        cj = rng_cal.integers(0, N, size=400000)
        cmask = (ci < cj) & ((net_mask[ci] & net_mask[cj]) == 0) & (tot_ov[ci, cj] >= min_ov) & np.isfinite(z_raw[ci, cj])
        vals = z_raw[ci[cmask], cj[cmask]]
        med_z = float(np.median(vals))
        mad_z = float(np.median(np.abs(vals - med_z))) * 1.4826
        z_cal = ((z_raw - med_z) / max(mad_z, 1.0)).astype(np.float32)
        log(f"  OOF rank-{RANK_K} SVD ({label}): med_z={med_z:.4f}, mad_scale={mad_z:.4f}")
        return tot_ov, tot_d, tot_e, ratio, z_cal, med_z, mad_z

    log("Fitting out-of-fold rank-25 SVD population-structure models (all & tv)...")
    ov_all, d_all, e_all, r_all, z_all, med_all, mad_all = fit_oof_expected(fold_ov_all, fold_d_all, "all")
    del fold_ov_all, fold_d_all
    ov_tv, d_tv, e_tv, r_tv, z_tv, med_tv, mad_tv = fit_oof_expected(fold_ov_tv, fold_d_tv, "tv")
    del fold_ov_tv, fold_d_tv

    # Empirical positive-control calibration on all within-panel merged.jsonl measured links
    ctrl_tot, ctrl_scorable, ctrl_r96_z5, ctrl_r97_z4 = 0, 0, 0, 0
    ctrl_zs = []
    for a, b in sorted(known_links):
        if a not in pid_to_idx or b not in pid_to_idx:
            continue
        ia, ib = pid_to_idx[a], pid_to_idx[b]
        ctrl_tot += 1
        if ov_all[ia, ib] >= 20000 and ov_tv[ia, ib] >= 4000:
            ctrl_scorable += 1
            rv, zv, ztv = float(r_all[ia, ib]), float(z_all[ia, ib]), float(z_tv[ia, ib])
            ctrl_zs.append(zv)
            if rv <= 0.960 and zv >= 5.0 and ztv >= 2.5:
                ctrl_r96_z5 += 1
            if rv <= 0.970 and zv >= 4.0 and ztv >= 2.0:
                ctrl_r97_z4 += 1
    write(OUT / "control_calibration.tsv", [dict(
        aadr_people=N,
        total_pairs=N * (N - 1) // 2,
        svd_rank=RANK_K,
        all_med_z=round(med_all, 4),
        all_mad_scale=round(mad_all, 4),
        tv_med_z=round(med_tv, 4),
        tv_mad_scale=round(mad_tv, 4),
        within_panel_links_in_aadr=ctrl_tot,
        within_panel_links_scorable=ctrl_scorable,
        recovered_r96_z5_ztv25=ctrl_r96_z5,
        recovered_r97_z4_ztv20=ctrl_r97_z4,
        control_median_z=round(float(np.median(ctrl_zs)), 2) if ctrl_zs else "NA",
    )])
    log(
        f"Built-in control calibration ({ctrl_scorable}/{ctrl_tot} scorable merged.jsonl links): "
        f"r<=0.96,z>=5,ztv>=2.5 recovers {ctrl_r96_z5}/{ctrl_scorable} | "
        f"r<=0.97,z>=4,ztv>=2.0 recovers {ctrl_r97_z4}/{ctrl_scorable}"
    )

    # 3. Attach live autosomal scores onto every <=180 yr exact cross-panel Y/mt match (from Part A)
    lin_path = OUT / "lineage_exact_180yr.tsv"
    lin_exact_cands = []
    if lin_path.exists():
        lin_rows = read(lin_path)
        n_scored_lin = 0
        for r in lin_rows:
            a, b = r["a"], r["b"]
            if a in pid_to_idx and b in pid_to_idx:
                ia, ib = pid_to_idx[a], pid_to_idx[b]
                ov_v, ovt_v = int(ov_all[ia, ib]), int(ov_tv[ia, ib])
                if ov_v >= 20000 and ovt_v >= 4000:
                    n_scored_lin += 1
                    rv, rtv = float(r_all[ia, ib]), float(r_tv[ia, ib])
                    zv, ztv = float(z_all[ia, ib]), float(z_tv[ia, ib])
                    r["aadr_overlap_all"] = ov_v
                    r["aadr_overlap_tv"] = ovt_v
                    r["oof_ratio_all"] = round(rv, 5)
                    r["oof_ratio_tv"] = round(rtv, 5)
                    r["oof_z_all"] = round(zv, 3)
                    r["oof_z_tv"] = round(ztv, 3)
                    if r["dual_exact_y_mt"] == "1" or (rv <= 0.975 and zv >= 3.5 and ztv >= 2.0):
                        lin_exact_cands.append((ia, ib, "dual_exact" if r["dual_exact_y_mt"] == "1" else "lineage_exact"))
                else:
                    for k in ("aadr_overlap_all", "aadr_overlap_tv", "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv"):
                        r[k] = "low_overlap" if k.startswith("oof") else (ov_v if k.endswith("all") else ovt_v)
            else:
                for k in ("aadr_overlap_all", "aadr_overlap_tv", "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv"):
                    r[k] = "not_in_aadr2m"
        write(lin_path, lin_rows)
        log(f"Reconciled live autosomal OOF scores onto {n_scored_lin}/{len(lin_rows)} exact <=180yr cross-panel lineage matches ({len(lin_exact_cands)} nominated)")

    # 4. Extract ALL cross-panel autosomal triggers across all 17,390,253 pairs
    log("Scanning all 17,390,253 pairs for disjoint cross-panel autosomal triggers...")
    trig_mat = np.triu(
        (ov_all >= 20000) & (ov_tv >= 4000)
        & (r_all <= 0.960) & (r_tv <= 0.965)
        & (z_all >= 5.0) & (z_tv >= 2.5),
        k=1,
    )
    ii_t, jj_t = np.where(trig_mat)
    xpanel_trigs = []
    for a_i, b_i in zip(ii_t, jj_t):
        a_i, b_i = int(a_i), int(b_i)
        if (net_mask[a_i] & net_mask[b_i]) != 0:
            continue
        pa_id, pb_id = sorted((target_ids[a_i], target_ids[b_i]))
        if (pa_id, pb_id) in holds or (pa_id, pb_id) in xpanel_held:
            continue
        gap = max(0, max(int(birth_early[a_i]), int(birth_early[b_i])) - min(int(birth_late[a_i]), int(birth_late[b_i])))
        ma, mb = anno_meta.get(pa_id, {}), anno_meta.get(pb_id, {})
        dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
        xpanel_trigs.append(dict(
            ia=a_i, ib=b_i, a=pa_id, b=pb_id,
            master_a=panel.people[pa_id]["master_id"], master_b=panel.people[pb_id]["master_id"],
            panels_a=",".join(sorted(panel.people[pa_id]["networks"])),
            panels_b=",".join(sorted(panel.people[pb_id]["networks"])),
            country_a=ma.get("country", ""), country_b=mb.get("country", ""),
            site_a=panel.people[pa_id]["site"], site_b=panel.people[pb_id]["site"],
            km=dist if dist is not None else "NA",
            date_a=panel.people[pa_id]["date"], date_b=panel.people[pb_id]["date"],
            min_birth_gap_yr=gap,
            pub_a=ma.get("pub", ""), pub_b=mb.get("pub", ""),
            lib_a=ma.get("lib", ""), lib_b=mb.get("lib", ""),
            y_a=ma.get("y", ""), y_b=mb.get("y", ""),
            mt_a=ma.get("mt", ""), mt_b=mb.get("mt", ""),
            overlap_all=int(ov_all[a_i, b_i]), overlap_tv=int(ov_tv[a_i, b_i]),
            oof_ratio_all=round(float(r_all[a_i, b_i]), 5), oof_ratio_tv=round(float(r_tv[a_i, b_i]), 5),
            oof_z_all=round(float(z_all[a_i, b_i]), 3), oof_z_tv=round(float(z_tv[a_i, b_i]), 3),
            contemporary_250yr=int(gap <= 250),
            nomination="autosomal_contemp" if gap <= 250 else "autosomal_diachronic",
        ))
    xpanel_trigs.sort(key=lambda r: (-r["contemporary_250yr"], -r["oof_z_tv"], -r["oof_z_all"]))
    write(
        OUT / "cross_panel_triggers.tsv",
        [{k: v for k, v in r.items() if k not in ("ia", "ib")} for r in xpanel_trigs],
        ["a", "b", "master_a", "master_b", "panels_a", "panels_b", "country_a", "country_b",
         "site_a", "site_b", "km", "date_a", "date_b", "min_birth_gap_yr", "pub_a", "pub_b",
         "lib_a", "lib_b", "y_a", "y_b", "mt_a", "mt_b", "overlap_all", "overlap_tv",
         "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv", "contemporary_250yr", "nomination"],
    )
    n_ct = sum(r["contemporary_250yr"] for r in xpanel_trigs)
    log(f"Cross-panel autosomal triggers: {len(xpanel_trigs)} total ({n_ct} contemporary <=250yr, {len(xpanel_trigs)-n_ct} diachronic)")

    # 5. Deep Stage-2 validation on nominated cross-panel leads
    # Build prioritized unique candidate list (up to 150 pairs)
    nom_map = {}
    for r in xpanel_trigs:
        if r["contemporary_250yr"]:
            nom_map[(r["ia"], r["ib"])] = r
    # Add top 30 diachronic autosomal triggers (catches misdated cross-panel relatives!)
    diach_added = 0
    for r in xpanel_trigs:
        if not r["contemporary_250yr"] and diach_added < 30:
            nom_map.setdefault((r["ia"], r["ib"]), r)
            diach_added += 1
    # Add dual-exact and lineage-exact candidates
    for ia, ib, reason in lin_exact_cands:
        key = (min(ia, ib), max(ia, ib))
        if key not in nom_map:
            a_i, b_i = key
            pa_id, pb_id = sorted((target_ids[a_i], target_ids[b_i]))
            if (pa_id, pb_id) in holds or (pa_id, pb_id) in xpanel_held:
                continue
            gap = max(0, max(int(birth_early[a_i]), int(birth_early[b_i])) - min(int(birth_late[a_i]), int(birth_late[b_i])))
            ma, mb = anno_meta.get(pa_id, {}), anno_meta.get(pb_id, {})
            dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
            nom_map[key] = dict(
                ia=a_i, ib=b_i, a=pa_id, b=pb_id,
                master_a=panel.people[pa_id]["master_id"], master_b=panel.people[pb_id]["master_id"],
                panels_a=",".join(sorted(panel.people[pa_id]["networks"])),
                panels_b=",".join(sorted(panel.people[pb_id]["networks"])),
                country_a=ma.get("country", ""), country_b=mb.get("country", ""),
                site_a=panel.people[pa_id]["site"], site_b=panel.people[pb_id]["site"],
                km=dist if dist is not None else "NA",
                date_a=panel.people[pa_id]["date"], date_b=panel.people[pb_id]["date"],
                min_birth_gap_yr=gap,
                pub_a=ma.get("pub", ""), pub_b=mb.get("pub", ""),
                lib_a=ma.get("lib", ""), lib_b=mb.get("lib", ""),
                y_a=ma.get("y", ""), y_b=mb.get("y", ""),
                mt_a=ma.get("mt", ""), mt_b=mb.get("mt", ""),
                overlap_all=int(ov_all[a_i, b_i]), overlap_tv=int(ov_tv[a_i, b_i]),
                oof_ratio_all=round(float(r_all[a_i, b_i]), 5), oof_ratio_tv=round(float(r_tv[a_i, b_i]), 5),
                oof_z_all=round(float(z_all[a_i, b_i]), 3), oof_z_tv=round(float(z_tv[a_i, b_i]), 3),
                contemporary_250yr=int(gap <= 250),
                nomination=reason,
            )

    cands = sorted(
        nom_map.values(),
        key=lambda r: (
            -(1 if r["nomination"] == "dual_exact" else 0),
            -r["contemporary_250yr"],
            -r["oof_z_tv"],
            -r["oof_z_all"],
        ),
    )[:150]
    log(f"Running Stage-2 local-ancestry-matched validation on {len(cands)} prioritized cross-panel leads...")

    # Pre-index high-coverage unrelated reference peers per primary panel
    panel_refs: dict[str, list[int]] = defaultdict(list)
    for i, pid in enumerate(target_ids):
        m = anno_meta.get(pid, {})
        if m.get("fam", "") in ("", "..", "n/a", "None", "n/a (no relatives detected)") and "minus" not in m.get("lib", "").lower():
            panel_refs[primary_panel[i]].append(i)
    for pn in panel_refs:
        panel_refs[pn].sort(key=lambda idx: (-anno_meta.get(target_ids[idx], {}).get("markers", 0), target_ids[idx]))
        panel_refs[pn] = panel_refs[pn][:40]

    # Cache (ones, zeros) per unordered pair of primary panels
    ref_cache: dict[tuple[str, str], tuple[np.ndarray, np.ndarray, int]] = {}
    def get_local_refs(pa_name: str, pb_name: str):
        key = tuple(sorted((pa_name, pb_name)))
        if key not in ref_cache:
            r_idxs = sorted(set(panel_refs.get(key[0], [])[:30]) | set(panel_refs.get(key[1], [])[:30]))
            if len(r_idxs) < 20:
                # fallback pool from european/mediterranean panels
                for fb in ("roman_italy", "carpathian_migration", "iron_age_nw_europe"):
                    r_idxs = sorted(set(r_idxs) | set(panel_refs.get(fb, [])[:20]))
                    if len(r_idxs) >= 40:
                        break
            sub = G[r_idxs]
            ones = (sub == 1).sum(axis=0, dtype=np.int16)
            zeros = (sub == 0).sum(axis=0, dtype=np.int16)
            ref_cache[key] = (ones, zeros, len(r_idxs))
        return ref_cache[key]

    fams = trio_families()
    dummy = np.full(n_auto, 2, dtype=np.uint8)

    with TemporaryDirectory(prefix="study46_sweep_") as td:
        tmp = Path(td)
        lib = pm.engine(tmp)
        g = pm.grid(smap)

        val_rows, loco_rows, sub_rows, trio_rows, tract_rows = [], [], [], [], []
        n_validated = 0
        loco_count = 0

        for idx_c, r in enumerate(cands, 1):
            ia, ib = r["ia"], r["ib"]
            a, b = r["a"], r["b"]
            ones, zeros, n_refs = get_local_refs(primary_panel[ia], primary_panel[ib])
            sc_a, sc_b = G[ia], G[ib]

            common = ungated_pair_phmm_4way(smap, sc_a, sc_b, ones, zeros, min_cm=8.0)
            longest_4way = common[0][3] if common else 0.0
            total_4way_8 = round(sum(x[3] for x in common), 2)
            total_4way_12 = round(sum(x[3] for x in common if x[3] >= 12.0), 2)
            common_str = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=True, gap=0.02)
            path_a, sa10 = pm.infer(lib, g, obs_a.score, 10)
            path_t, st6 = pm.infer(lib, g, obs_t.score, 6)

            res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros)
            ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
            bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

            is_strong = (longest_4way >= 12.0) or (longest_4way >= 8.0 and lra >= 15.0 and lrt >= 8.0) or (lra >= 25.0 and lrt >= 12.0)
            loco_all_same, loco_tv_same, n_sub_both_4way, sub_genome_med = "NA", "NA", "NA", "NA"

            if is_strong and loco_count < 40:
                loco_count += 1
                la_cnt, lt_cnt = 0, 0
                for omit in range(1, 23):
                    r_o = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros, exclude=(omit,))
                    boa = max(r_o["all"][1], key=r_o["all"][1].get)
                    bot = max(r_o["tv"][1], key=r_o["tv"][1].get)
                    la_cnt += int(boa == ba); lt_cnt += int(bot == bt)
                    for mk, bm, scs in (("all", boa, r_o["all"][1]), ("tv", bot, r_o["tv"][1])):
                        loco_rows.append(dict(
                            a=a, b=b, omitted_chr=omit, markers=mk, best_model=bm,
                            lr_best=round(scs[bm], 4), lr_onlyAB_3=round(scs["onlyAB_3"], 4), lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                        ))
                loco_all_same, loco_tv_same = la_cnt, lt_cnt

                gs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, np.ones(n_auto, bool), "genome")
                sub_rows.extend(gs)
                g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
                sub_genome_med = round(float(np.median(g_rats)), 4) if g_rats else "NA"

                if common:
                    cmask = np.zeros(n_auto, bool)
                    for c, s_cm, e_cm, _ in common:
                        cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                    cs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, cmask, "common_4way")
                    sub_rows.extend(cs)
                    n_sub_both_4way = sum(int(x["both_alleles"]) for x in cs)
                else:
                    n_sub_both_4way = 0

                # Export multi-chromosome tracts & check pedigree-amplified trios if genuine signal (sub_both >= 4 or longest >= 12)
                if longest_4way >= 8.0 and (isinstance(n_sub_both_4way, int) and n_sub_both_4way >= 4):
                    n_validated += 1
                    e_af = ones / np.maximum(ones + zeros, 1)
                    e_het = 2.0 * e_af * (1.0 - e_af)
                    m_tv = (sc_a != 2) & (sc_b != 2) & ((ones + zeros) >= 10) & smap.tv
                    for mode, path_v, st_v in (("all_c10", path_a, sa10), ("tv_c6", path_t, st6)):
                        for seg in pm.segments(g, path_v):
                            chrom, s_cm, e_cm = int(seg[0]), float(seg[1]), float(seg[2])
                            if e_cm - s_cm < 8.0:
                                continue
                            sm = (smap.chrom == chrom) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                            if not sm.any():
                                continue
                            st_m = sm & m_tv
                            tv_n = int(st_m.sum())
                            tv_mis = int((sc_a[st_m] != sc_b[st_m]).sum())
                            tv_exp = float(e_het[st_m].sum())
                            r00 = int(((sc_a[st_m] == 0) & (sc_b[st_m] == 0)).sum()) - float(((1.0 - e_af[st_m]) ** 2).sum())
                            r11 = int(((sc_a[st_m] == 1) & (sc_b[st_m] == 1)).sum()) - float((e_af[st_m] ** 2).sum())
                            tract_rows.append(dict(
                                a=a, b=b, panels_a=r["panels_a"], panels_b=r["panels_b"], km=r["km"],
                                mode=mode, total12_cm=st_v["total12"], chrom=chrom,
                                start_cm=round(s_cm, 2), end_cm=round(e_cm, 2), length_cm=round(e_cm - s_cm, 2),
                                start_bp=int(smap.bp[sm].min()), end_bp=int(smap.bp[sm].max()),
                                tv_sites=tv_n, tv_mis=tv_mis, tv_exp=round(tv_exp, 2),
                                tv_ratio=round(tv_mis / tv_exp, 4) if tv_exp > 0 else "NA",
                                d00=round(r00, 2), d11=round(r11, 2), both_alleles=int(r00 > 0 and r11 > 0),
                            ))
                    # Pedigree-amplified trios via existing merged.jsonl neighbors
                    for host in (a, b):
                        nbs = [nb for nb in sorted(link_adj.get(host, ())) if nb in pid_to_idx and nb not in (a, b)][:2]
                        for nb in nbs:
                            inb = pid_to_idx[nb]
                            x1, x2, x3 = sorted((a, b, nb))
                            i1, i2, i3 = pid_to_idx[x1], pid_to_idx[x2], pid_to_idx[x3]
                            tdat = dict(
                                chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                                ones=ones, zeros=zeros,
                                calls=np.column_stack([G[i1], G[i2], G[i3]]),
                                tv=smap.tv,
                            )
                            fitted, _ = fit_unordered_trio(tdat, [x1, x2, x3])
                            for mode in ("all", "tv"):
                                grp = [s for s in fitted if s["markers"] == mode and s["log_ratio"] != "NA"]
                                if not grp:
                                    continue
                                peak = max(s["log_ratio"] for s in grp)
                                close = sorted([s for s in grp if peak - s["log_ratio"] <= 2.0], key=lambda s: -s["log_ratio"])
                                best = [s for s in grp if s["best"]]
                                centres_w2 = sorted({s["b"] if s["centered"] else "none" for s in close})
                                one_pair = [s for s in grp if s["template"].startswith(("only", "siblings")) and s["template"] != "siblings"]
                                best_one = max(one_pair, key=lambda s: s["log_ratio"])
                                trio_rows.append(dict(
                                    lead_pair=f"{a}x{b}", anchor_host=host, anchor_rel=nb,
                                    members=f"{x1},{x2},{x3}", markers=mode, sites_n=grp[0]["sites"],
                                    peak_ll=round(peak, 4),
                                    top_templates=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in best),
                                    n_within_2ll=len(close),
                                    centres_within_2ll=",".join(centres_w2),
                                    gain_over_single_pair=round(peak - best_one["log_ratio"], 4),
                                ))

            rec_out = {k: v for k, v in r.items() if k not in ("ia", "ib")}
            rec_out.update(
                local_refs=n_refs,
                common_4way_longest_cm=longest_4way,
                common_4way_total8_cm=total_4way_8,
                common_4way_total12_cm=total_4way_12,
                common_4way_intervals=common_str,
                pm_all_c10_total12=sa10["total12"],
                pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 3),
                gk_tv_best=bt, gk_tv_llr=round(lrt, 3),
                loco_all_same=loco_all_same, loco_tv_same=loco_tv_same,
                sub_genome_med_ratio=sub_genome_med,
                sub_4way_both_classes=n_sub_both_4way,
            )
            val_rows.append(rec_out)
            if idx_c % 25 == 0 or idx_c == len(cands):
                log(f"  Stage-2 audited {idx_c}/{len(cands)} cross-panel leads (validated={n_validated}, loco_done={loco_count})")

        val_rows.sort(key=lambda r: (-r["common_4way_total8_cm"], -r["gk_tv_llr"], -r["oof_z_tv"]))
        write(OUT / "cross_panel_validated.tsv", val_rows)
        write(OUT / "cross_panel_loco.tsv", loco_rows, ["a", "b", "omitted_chr", "markers", "best_model", "lr_best", "lr_onlyAB_3", "lr_onlyAB_4"])
        write(OUT / "cross_panel_substitutions.tsv", sub_rows, ["a", "b", "region", "sub_class", "is_tv", "sites", "mis_obs", "mis_exp", "ratio", "d00", "d11", "both_alleles"])
        write(OUT / "cross_panel_trios.tsv", trio_rows, ["lead_pair", "anchor_host", "anchor_rel", "members", "markers", "sites_n", "peak_ll", "top_templates", "n_within_2ll", "centres_within_2ll", "gain_over_single_pair"])
        write(OUT / "cross_panel_tracts.tsv", tract_rows, ["a", "b", "panels_a", "panels_b", "km", "mode", "total12_cm", "chrom", "start_cm", "end_cm", "length_cm", "start_bp", "end_bp", "tv_sites", "tv_mis", "tv_exp", "tv_ratio", "d00", "d11", "both_alleles"])
        write(OUT / "identity_centers.tsv", chr_centers)

    log(f"Study 46 Part B complete in {monotonic()-t0:.1f}s: holds={len(xpanel_held)}, triggers={len(xpanel_trigs)} (contemp={n_ct}), stage2_audited={len(val_rows)}, validated={n_validated}")


if __name__ == "__main__":
    main()
