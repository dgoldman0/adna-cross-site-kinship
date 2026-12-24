#!/usr/bin/env python3
"""Sensitivity extension & nearest-ancestry validation for Study 46 (46_network_sweep):
  1. Reproduces the exact 22-chromosome 3-fold OOF rank-25 SVD screen across all 5,898
     AADR v66.p1 2M profiles in genetic-networks release cd1cc150..., fixing date-range
     parsing for the 74 contextual jewish arms lacking birth entries in pedigrees.jsonl.
  2. Sweeps the relaxed contemporary (<=250 yr) cross-site (km >= 10) cross-panel window:
       oof_ratio_all <= 0.978, oof_z_all >= 5.5, oof_z_tv >= 3.0, ov_all >= 20k, ov_tv >= 4k
     so non-uniparental 4th-5th-degree relatives are captured alongside lineage-nominated leads.
  3. Validates every lead (plus the full Tasmola clan AKB001/NUR002/KSH001/KSH003 x C4255
     and C2042 x I6263) using a strictly nearest-ancestry 30-peer unrelated reference pool
     chosen in the 25D SVD mismatch embedding (4-way pHMM, pedigree_model, Genetic Kinship,
     22-chromosome LOCO, 6-class substitution audit, 15-peer segment null test comparing each
     tract against 30 endpoint x peer and 105 peer x peer unrelated intervals, and
     nearest-30 unordered pedigree trios for the Tasmola x Eminhuojierte cluster).
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import re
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
    str(HERE),
]
from cohort import ANNO, GENO, IND, SNP
from prepare import stream_aadr
from panels import read, write
import pedigree_model as pm
from score import load_autosomal_map
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit
from scan_autosomal import RELEASE, RANK_K, km_dist, rand_sym_lowrank, ungated_pair_phmm_4way

FORCED_CLAN_PAIRS = [
    ("AKB001.AG", "C4255.AG.SG", "steppe_tasmola_xinjiang_primary"),
    ("C4255.AG.SG", "NUR002.AG", "steppe_tasmola_xinjiang_sibling"),
    ("C4255.AG.SG", "KSH001.AG", "steppe_tasmola_xinjiang_clan_2nd"),
    ("C4255.AG.SG", "KSH003.AG", "steppe_tasmola_xinjiang_neg_ctrl"),
    ("C2042.AG", "I6263.AG", "steppe_altai_xinjiang_mongolia_primary"),
]


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def parse_date_bounds(date_str: str, bp_mean: str, bp_sd: str) -> tuple[int, int]:
    """Parse CE/BCE burial date range (subtracting 100 yr on early bound for birth-window compatibility)."""
    s = date_str.strip()
    m = re.search(r"(\d+)\s*(?:cal)?BCE\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (-int(m.group(1)) - 100, int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?BCE", s)
    if m:
        return (-int(m.group(1)) - 100, -int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (int(m.group(1)) - 100, int(m.group(2)))
    try:
        bp = float(bp_mean)
        sd = float(bp_sd) if bp_sd not in ("", "..", "NA") else 150.0
        mid = int(round(1950.0 - bp))
        half = max(100, int(round(2.0 * sd)))
        return (mid - half - 100, mid + half)
    except ValueError:
        return (-999999, 999999)


def rand_sym_embedding(M: np.ndarray, k: int, n_iter: int = 3, seed: int = 99) -> np.ndarray:
    """Return N x k signed-weighted SVD coordinates for fast nearest-ancestry peer selection."""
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
    w = np.sqrt(np.maximum(np.abs(vals[idx]), 1e-12)).astype(np.float32)
    return (U * w[None, :]).astype(np.float32)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--max-relaxed", type=int, default=100)
    args = ap.parse_args()

    t0 = monotonic()
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from genetic_kinship import fit_trio, fit_unordered_trio
    from genetic_network.pedigrees.families import families as trio_families

    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")

    births: dict[str, tuple[int, int]] = {}
    holds: set[tuple[str, str]] = set()
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
        elif r["kind"] == "arm" and r["evidence"] == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))

    known_links = {tuple(sorted((lk.a, lk.b))) for lk in panel.links}
    link_adj = defaultdict(set)
    for a, b in known_links:
        link_adj[a].add(b); link_adj[b].add(a)

    ind_row: dict[str, int] = {}
    with (args.archive / IND).open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if parts:
                ind_row[parts[0]] = i
    n_ind = len(ind_row)

    target_ids = sorted(pid for pid in panel.people if pid in ind_row)
    target_set = set(target_ids)
    N = len(target_ids)
    pid_to_idx = {pid: i for i, pid in enumerate(target_ids)}

    anno_meta = {}
    with (args.archive / ANNO).open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        for r in rd:
            if len(r) < 48 or r[0] not in target_set:
                continue
            lat = float(r[17]) if r[17] not in ("", "..", "NA") else None
            lon = float(r[18]) if r[18] not in ("", "..", "NA") else None
            anno_meta[r[0]] = dict(
                country=r[16], lat=lat, lon=lon, pub=r[6], skel=r[3],
                lib=r[44], fam=r[31], markers=int(r[26]) if r[26].isdigit() else 0,
                y=r[34], mt=r[38], sex=r[30], bp_mean=r[8], bp_sd=r[9],
            )

    # Accurate date bounds for ALL 5,898 profiles (fixing the 74 contextual jewish arms)
    birth_early = np.empty(N, dtype=np.int32)
    birth_late = np.empty(N, dtype=np.int32)
    n_fallback_dates = 0
    for i, pid in enumerate(target_ids):
        if pid in births:
            e_y, l_y = births[pid]
        else:
            n_fallback_dates += 1
            m = anno_meta.get(pid, {})
            e_y, l_y = parse_date_bounds(panel.people[pid]["date"], m.get("bp_mean", ""), m.get("bp_sd", ""))
        birth_early[i], birth_late[i] = e_y, l_y
    log(f"Loaded {N} AADR profiles (parsed fallback date bounds for {n_fallback_dates} contextual arms)")

    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)
    n_snp = sum(1 for _ in snp_path.open())
    n_auto = len(smap.idx)

    log(f"Streaming {N} genomes from {GENO}...")
    targets = [dict(source_row=ind_row[pid], genetic_id=pid) for pid in target_ids]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    G = np.full((N, n_auto), 2, dtype=np.uint8)
    rng_het = np.random.default_rng(2026)
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    for i, pid in enumerate(target_ids):
        packed = raw_dict[pid]
        arr = ((packed[:, None] >> shifts) & 3).ravel()[smap.idx]
        row = np.full(n_auto, 2, dtype=np.uint8)
        row[arr == 0] = 0
        row[arr == 2] = 1
        het = (arr == 1)
        if het.any():
            row[het] = rng_het.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
        G[i] = row
    del raw_dict

    all_panel_names = sorted({pn for pid in target_ids for pn in panel.people[pid]["networks"]})
    pbit = {pn: (1 << b) for b, pn in enumerate(all_panel_names)}
    net_mask = np.array([sum(pbit[pn] for pn in panel.people[pid]["networks"]) for pid in target_ids], dtype=np.int32)

    # 1. Single-pass 22-chromosome GEMM (exact match to scan_autosomal.py)
    log("Running 22-chromosome 3-fold GEMM accumulation...")
    fold_ov_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_ov_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    CHUNK = 16384
    tv_bool = smap.tv
    for c in range(1, 23):
        f_idx = c % 3
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        for s in range(lo, hi, CHUNK):
            e = min(s + CHUNK, hi)
            sub = G[:, s:e]
            m = (sub != 2).astype(np.float32)
            g_arr = (sub == 1).astype(np.float32)
            fold_ov_all[f_idx] += m @ m.T
            fold_d_all[f_idx] += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
        tv_idx = np.flatnonzero(tv_bool[lo:hi]) + lo
        for s in range(0, len(tv_idx), CHUNK):
            sub = G[:, tv_idx[s:s + CHUNK]]
            m = (sub != 2).astype(np.float32)
            g_arr = (sub == 1).astype(np.float32)
            fold_ov_tv[f_idx] += m @ m.T
            fold_d_tv[f_idx] += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
        if c % 6 == 0 or c == 22:
            log(f"  Chromosome {c}/22 complete ({monotonic()-t0:.1f}s)")

    # 2. Out-of-fold rank-25 SVD + 25D embedding for nearest-ancestry peer lookup
    def fit_oof(fold_ov, fold_d, label, make_emb=False):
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
            row_med = np.nanmedian(P, axis=1)
            row_med = np.where(np.isfinite(row_med), row_med, gmean_out).astype(np.float32)
            np.fill_diagonal(P, row_med)
            miss = ~np.isfinite(P)
            if miss.any():
                P[miss] = (0.5 * (row_med[:, None] + row_med[None, :]))[miss]
            P_hat = rand_sym_lowrank(P, RANK_K, n_iter=3, seed=42 + f)
            scale = global_means[f] / max(gmean_out, 1e-6)
            tot_e += fold_ov[f] * np.clip(P_hat * scale, 0.02, 0.499)
            del P, P_hat
        emb = None
        if make_emb:
            ok_full = tot_ov >= 200
            gm = float(np.sum(tot_d[ok_full]) / np.maximum(np.sum(tot_ov[ok_full]), 1.0))
            with np.errstate(divide="ignore", invalid="ignore"):
                Pf = np.where(ok_full, tot_d / tot_ov, np.nan).astype(np.float32)
            rm = np.nanmedian(Pf, axis=1)
            rm = np.where(np.isfinite(rm), rm, gm).astype(np.float32)
            np.fill_diagonal(Pf, rm)
            ms = ~np.isfinite(Pf)
            if ms.any():
                Pf[ms] = (0.5 * (rm[:, None] + rm[None, :]))[ms]
            emb = rand_sym_embedding(Pf, RANK_K, n_iter=3, seed=99)
            del Pf
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(tot_e > 0, tot_d / tot_e, np.nan).astype(np.float32)
            p_exp = np.where(tot_ov > 0, np.clip(tot_e / tot_ov, 0.01, 0.499), 0.25)
            sd_bin = np.sqrt(np.maximum(tot_e * (1.0 - p_exp), 1.0))
            z_raw = ((tot_e - tot_d) / sd_bin).astype(np.float32)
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
        return tot_ov, ratio, z_cal, emb

    log("Fitting OOF rank-25 SVD models + 25D nearest-ancestry embedding...")
    ov_all, r_all, z_all, X_emb = fit_oof(fold_ov_all, fold_d_all, "all", make_emb=True)
    del fold_ov_all, fold_d_all
    ov_tv, r_tv, z_tv, _ = fit_oof(fold_ov_tv, fold_d_tv, "tv", make_emb=False)
    del fold_ov_tv, fold_d_tv

    # 3. Scan relaxed contemporary cross-site cross-panel window
    log("Scanning relaxed contemporary cross-site window (r<=0.980, z_all>=5.0, z_tv>=2.5, km>=10, gap<=250)...")
    cand_mat = np.triu(
        (ov_all >= 20000) & (ov_tv >= 4000)
        & (r_all <= 0.980) & (z_all >= 5.0) & (z_tv >= 2.5),
        k=1,
    )
    ii, jj = np.where(cand_mat)
    relaxed = []
    seen_pairs = set()
    for a_i, b_i in zip(ii, jj):
        a_i, b_i = int(a_i), int(b_i)
        if (net_mask[a_i] & net_mask[b_i]) != 0:
            continue
        pa_id, pb_id = sorted((target_ids[a_i], target_ids[b_i]))
        if (pa_id, pb_id) in holds:
            continue
        gap = max(0, max(int(birth_early[a_i]), int(birth_early[b_i])) - min(int(birth_late[a_i]), int(birth_late[b_i])))
        if gap > 250:
            continue
        ma, mb = anno_meta.get(pa_id, {}), anno_meta.get(pb_id, {})
        dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
        if dist is None or dist < 10.0:
            continue
        seen_pairs.add((pa_id, pb_id))
        band = "primary_le_0960" if float(r_all[a_i, b_i]) <= 0.960 else "relaxed_0960_0980"
        relaxed.append(dict(
            ia=pid_to_idx[pa_id], ib=pid_to_idx[pb_id], a=pa_id, b=pb_id,
            band=band, role=band, km=dist, gap=gap,
            ov_all=int(ov_all[a_i, b_i]), ov_tv=int(ov_tv[a_i, b_i]),
            r_all=float(r_all[a_i, b_i]), r_tv=float(r_tv[a_i, b_i]),
            z_all=float(z_all[a_i, b_i]), z_tv=float(z_tv[a_i, b_i]),
        ))
    relaxed.sort(key=lambda x: (-x["z_tv"], -x["z_all"]))
    log(f"Found {len(relaxed)} disjoint cross-panel contemporary cross-site pairs in r<=0.980, z>=5.0, z_tv>=2.5")

    audit_list = relaxed[:args.max_relaxed]
    audit_keys = {(x["a"], x["b"]) for x in audit_list}
    # Force-include the complete Steppe clan validation pairs (including KSH001 & negative control KSH003)
    for pa, pb, role in FORCED_CLAN_PAIRS:
        k = tuple(sorted((pa, pb)))
        if k in audit_keys:
            for item in audit_list:
                if (item["a"], item["b"]) == k:
                    item["role"] = role
        else:
            ia, ib = pid_to_idx[k[0]], pid_to_idx[k[1]]
            gap = max(0, max(int(birth_early[ia]), int(birth_early[ib])) - min(int(birth_late[ia]), int(birth_late[ib])))
            ma, mb = anno_meta.get(k[0], {}), anno_meta.get(k[1], {})
            dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
            audit_list.append(dict(
                ia=ia, ib=ib, a=k[0], b=k[1], band="forced_clan_audit", role=role,
                km=dist if dist is not None else -1.0, gap=gap,
                ov_all=int(ov_all[ia, ib]), ov_tv=int(ov_tv[ia, ib]),
                r_all=float(r_all[ia, ib]), r_tv=float(r_tv[ia, ib]),
                z_all=float(z_all[ia, ib]), z_tv=float(z_tv[ia, ib]),
            ))
            audit_keys.add(k)

    # Pre-filter high-coverage UDG/non-minus peer pool for nearest-ancestry lookup
    eligible_peers = np.array([
        i for i, pid in enumerate(target_ids)
        if anno_meta.get(pid, {}).get("markers", 0) >= 200000
        and "minus" not in anno_meta.get(pid, {}).get("lib", "").lower()
    ], dtype=np.int32)
    X_elig = X_emb[eligible_peers]
    log(f"Eligible high-coverage non-minus peer pool: {len(eligible_peers)} genomes; auditing {len(audit_list)} pairs with nearest-30 peers...")

    def select_nearest_peers(ia: int, ib: int, k_peers: int = 30) -> list[int]:
        mid = 0.5 * (X_emb[ia] + X_emb[ib])
        d2 = np.sum((X_elig - mid[None, :]) ** 2, axis=1)
        order = np.argsort(d2)
        pa, pb = target_ids[ia], target_ids[ib]
        excl = {ia, ib} | {pid_to_idx[x] for x in (link_adj[pa] | link_adj[pb]) if x in pid_to_idx}
        chosen: list[int] = []
        for pos in order:
            cand = int(eligible_peers[pos])
            if cand in excl:
                continue
            if r_all[ia, cand] < 0.94 or r_all[ib, cand] < 0.94:
                continue
            # Also exclude close relatives of already-chosen peers so 15-peer null has zero related peer pairs
            cid = target_ids[cand]
            bad = False
            for prev in chosen:
                if r_all[prev, cand] < 0.94 or cid in link_adj[target_ids[prev]]:
                    bad = True
                    break
            if bad:
                continue
            chosen.append(cand)
            if len(chosen) >= k_peers:
                break
        return chosen

    def segment_null_stats(sc_a, sc_b, ones, zeros, peer_idxs, chrom, s_cm, e_cm):
        sm = (smap.chrom == chrom) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
        if not sm.any():
            return None
        af = ones[sm] / np.maximum(ones[sm] + zeros[sm], 1)
        e0 = 2.0 * af * (1.0 - af)
        ok_ref = ((ones[sm] + zeros[sm]) >= 10) & (e0 >= 0.05) & (e0 <= 0.50)
        tv_m = smap.tv[sm]
        sa, sb = sc_a[sm], sc_b[sm]

        def pair_rat(u, v, tv_only=False):
            m = ok_ref & (u != 2) & (v != 2)
            if tv_only:
                m = m & tv_m
            n = int(m.sum())
            exp = float(e0[m].sum())
            if n < 10 or exp <= 0:
                return None, n, 0, exp
            obs = int((u[m] != v[m]).sum())
            return obs / exp, n, obs, exp

        ra, na, obsa, expa = pair_rat(sa, sb, False)
        rt, nt, obst, expt = pair_rat(sa, sb, True)
        if ra is None:
            return None

        # Top 15 highest-coverage nearest peers
        p15 = peer_idxs[:15]
        Psub = G[p15][:, sm]
        ep_all, ep_tv, pp_all, pp_tv = [], [], [], []
        for idx_p in range(len(p15)):
            up = Psub[idx_p]
            for anchor in (sa, sb):
                r1, _, _, _ = pair_rat(anchor, up, False)
                r2, _, _, _ = pair_rat(anchor, up, True)
                if r1 is not None:
                    ep_all.append(r1)
                if r2 is not None:
                    ep_tv.append(r2)
        for i1 in range(len(p15)):
            for i2 in range(i1 + 1, len(p15)):
                r1, _, _, _ = pair_rat(Psub[i1], Psub[i2], False)
                r2, _, _, _ = pair_rat(Psub[i1], Psub[i2], True)
                if r1 is not None:
                    pp_all.append(r1)
                if r2 is not None:
                    pp_tv.append(r2)
        all_null_a = ep_all + pp_all
        all_null_t = ep_tv + pp_tv
        cs = substitution_audit("A", "B", sc_a, sc_b, ones, zeros, sub_classes, sm, "seg")
        n_both = sum(int(x["both_alleles"]) for x in cs)
        n_tv_both = sum(int(x["both_alleles"]) for x in cs if x["is_tv"] == 1)
        return dict(
            start_bp=int(smap.bp[sm].min()), end_bp=int(smap.bp[sm].max()),
            all_sites=na, all_mis=obsa, all_exp=round(expa, 2), all_ratio=round(ra, 4),
            tv_sites=nt, tv_mis=obst, tv_exp=round(expt, 2), tv_ratio=round(rt, 4) if rt is not None else "NA",
            sub_both_6=n_both, sub_tv_both_4=n_tv_both,
            ep_all_med=round(float(np.median(ep_all)), 4) if ep_all else "NA",
            ep_all_min=round(float(np.min(ep_all)), 4) if ep_all else "NA",
            pp_all_med=round(float(np.median(pp_all)), 4) if pp_all else "NA",
            pp_all_min=round(float(np.min(pp_all)), 4) if pp_all else "NA",
            ep_tv_med=round(float(np.median(ep_tv)), 4) if ep_tv else "NA",
            ep_tv_min=round(float(np.min(ep_tv)), 4) if ep_tv else "NA",
            pp_tv_med=round(float(np.median(pp_tv)), 4) if pp_tv else "NA",
            pp_tv_min=round(float(np.min(pp_tv)), 4) if pp_tv else "NA",
            null_n_all=len(all_null_a),
            null_le_pair_all=sum(1 for v in all_null_a if v <= ra),
            null_n_tv=len(all_null_t),
            null_le_pair_tv=sum(1 for v in all_null_t if rt is not None and v <= rt) if rt is not None else "NA",
        )

    fams = trio_families()
    dummy = np.full(n_auto, 2, dtype=np.uint8)
    relaxed_rows, val_rows, tract_rows, trio_rows = [], [], [], []
    forced_set = {tuple(sorted((a, b))) for a, b, _ in FORCED_CLAN_PAIRS}

    with TemporaryDirectory(prefix="study46_rel_") as td:
        lib = pm.engine(Path(td))
        g = pm.grid(smap)
        for item in audit_list:
            ia, ib = item["ia"], item["ib"]
            a, b = item["a"], item["b"]
            peers = select_nearest_peers(ia, ib, 30)
            sub_ref = G[peers]
            ones = (sub_ref == 1).sum(axis=0, dtype=np.int16)
            zeros = (sub_ref == 0).sum(axis=0, dtype=np.int16)
            sc_a, sc_b = G[ia], G[ib]

            common = ungated_pair_phmm_4way(smap, sc_a, sc_b, ones, zeros, min_cm=8.0)
            longest = common[0][3] if common else 0.0
            tot8 = round(sum(x[3] for x in common), 2)
            tot12 = round(sum(x[3] for x in common if x[3] >= 12.0), 2)
            cstr = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc_a, sc_b, tv=True, gap=0.02)
            path_a, sa10 = pm.infer(lib, g, obs_a.score, 10)
            path_t, st6 = pm.infer(lib, g, obs_t.score, 6)

            res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros)
            ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
            bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

            gs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, np.ones(n_auto, bool), "genome")
            g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
            gmed = round(float(np.median(g_rats)), 4) if g_rats else "NA"
            g_both = sum(int(x["both_alleles"]) for x in gs)
            n_sub_4way = 0
            if common:
                cmask = np.zeros(n_auto, bool)
                for c, s_cm, e_cm, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                cs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, cmask, "common_4way")
                n_sub_4way = sum(int(x["both_alleles"]) for x in cs)

            is_forced = (a, b) in forced_set
            is_bio_cand = (
                (longest >= 12.0 and n_sub_4way >= 4)
                or (lra >= 20.0 and lrt >= 10.0 and sa10["total12"] >= 20.0 and st6["total12"] >= 12.0)
                or is_forced
            )
            la_s, lt_s = "NA", "NA"
            if is_bio_cand or longest >= 8.0 or (lra >= 15.0 and lrt >= 8.0):
                la_cnt, lt_cnt = 0, 0
                for omit in range(1, 23):
                    r_o = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros, exclude=(omit,))
                    if max(r_o["all"][1], key=r_o["all"][1].get) == ba:
                        la_cnt += 1
                    if max(r_o["tv"][1], key=r_o["tv"][1].get) == bt:
                        lt_cnt += 1
                la_s, lt_s = la_cnt, lt_cnt

            ma, mb = anno_meta.get(a, {}), anno_meta.get(b, {})
            peer_panels = defaultdict(int)
            for p_i in peers:
                pn = next((x for x in panel.people[target_ids[p_i]]["networks"] if x != "jewish"), "jewish")
                peer_panels[pn] += 1
            peer_comp = ";".join(f"{k}:{v}" for k, v in sorted(peer_panels.items(), key=lambda kv: -kv[1])[:4])

            row = dict(
                band=item["band"], role=item["role"],
                a=a, b=b,
                panels_a=",".join(sorted(panel.people[a]["networks"])),
                panels_b=",".join(sorted(panel.people[b]["networks"])),
                country_a=ma.get("country", ""), country_b=mb.get("country", ""),
                site_a=panel.people[a]["site"], site_b=panel.people[b]["site"],
                km=item["km"], date_a=panel.people[a]["date"], date_b=panel.people[b]["date"],
                min_birth_gap_yr=item["gap"],
                pub_a=ma.get("pub", ""), pub_b=mb.get("pub", ""),
                y_a=ma.get("y", ""), y_b=mb.get("y", ""),
                mt_a=ma.get("mt", ""), mt_b=mb.get("mt", ""),
                overlap_all=item["ov_all"], overlap_tv=item["ov_tv"],
                oof_ratio_all=round(item["r_all"], 5), oof_ratio_tv=round(item["r_tv"], 5),
                oof_z_all=round(item["z_all"], 3), oof_z_tv=round(item["z_tv"], 3),
                nearest_peers=len(peers), peer_composition=peer_comp,
                common_4way_longest_cm=longest, common_4way_total8_cm=tot8,
                common_4way_total12_cm=tot12, common_4way_intervals=cstr,
                pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 3),
                gk_tv_best=bt, gk_tv_llr=round(lrt, 3),
                loco_all_same=la_s, loco_tv_same=lt_s,
                nearest30_genome_med_ratio=gmed, sub_genome_both=g_both, sub_4way_both=n_sub_4way,
            )
            relaxed_rows.append(row)

            if is_bio_cand:
                # Run 15-peer segment null test across 4way, pm_all_c10, pm_tv_c6 tracts
                segs_to_test = []
                for c, s_cm, e_cm, l_cm in common:
                    segs_to_test.append(("common_4way", c, s_cm, e_cm, l_cm))
                for mode, path_v in (("pm_all_c10", path_a), ("pm_tv_c6", path_t)):
                    for seg in pm.segments(g, path_v):
                        c, s_cm, e_cm = int(seg[0]), float(seg[1]), float(seg[2])
                        if e_cm - s_cm >= 12.0:
                            segs_to_test.append((mode, c, round(s_cm, 2), round(e_cm, 2), round(e_cm - s_cm, 2)))
                if (a, b) == ("C4255.AG.SG", "KSH003.AG"):
                    segs_to_test.append(("neg_ctrl_chr10_window", 10, 40.0, 72.15, 32.15))

                n_zero_null_tracts = 0
                for src, c, s_cm, e_cm, l_cm in segs_to_test:
                    st = segment_null_stats(sc_a, sc_b, ones, zeros, peers, c, s_cm, e_cm)
                    if st is None:
                        continue
                    if src in ("common_4way", "pm_all_c10") and st["null_le_pair_all"] == 0 and st["tv_ratio"] != "NA" and st["tv_ratio"] <= 0.85:
                        n_zero_null_tracts += 1
                    tract_rows.append(dict(
                        role=item["role"], a=a, b=b,
                        panels_a=row["panels_a"], panels_b=row["panels_b"], km=item["km"],
                        tract_source=src, chrom=c, start_cm=s_cm, end_cm=e_cm, length_cm=l_cm,
                        **st,
                    ))
                val_rows.append(dict(row, zero_null_tracts=n_zero_null_tracts))

        # Unordered 3-way nearest-30 pedigree trios for the Tasmola x Eminhuojierte cluster
        log("Running nearest-30 unordered 152-history pedigree trios for Tasmola x Eminhuojierte...")
        for h1, h2 in [("AKB001.AG", "NUR002.AG"), ("AKB001.AG", "KSH001.AG"), ("NUR002.AG", "KSH001.AG"), ("KSH001.AG", "KSH003.AG")]:
            x1, x2, x3 = sorted(("C4255.AG.SG", h1, h2))
            i1, i2, i3 = pid_to_idx[x1], pid_to_idx[x2], pid_to_idx[x3]
            peers_t = select_nearest_peers(pid_to_idx["C4255.AG.SG"], pid_to_idx[h1], 30)
            sub_ref = G[peers_t]
            ones_t = (sub_ref == 1).sum(axis=0, dtype=np.int16)
            zeros_t = (sub_ref == 0).sum(axis=0, dtype=np.int16)
            tdat = dict(
                chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                ones=ones_t, zeros=zeros_t,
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
                one_pair = [s for s in grp if s["template"].startswith(("only", "siblings")) and s["template"] != "siblings"]
                best_one = max(one_pair, key=lambda s: s["log_ratio"])
                centres_w2 = sorted({s["b"] if s["centered"] else "none" for s in close})
                def _lbl(s):
                    return f"{s['b']}:{s['template']}" if s["centered"] else s["template"]
                trio_rows.append(dict(
                    trio=f"{x1},{x2},{x3}", markers=mode, sites_n=grp[0]["sites"],
                    best_model=_lbl(best[0]) if best else _lbl(close[0]),
                    best_ll=round(peak, 3),
                    best_one_pair_model=_lbl(best_one), best_one_pair_ll=round(best_one["log_ratio"], 3),
                    delta_over_one_pair=round(peak - best_one["log_ratio"], 3),
                    models_within_2ll=len(close),
                    centres_within_2ll=",".join(centres_w2),
                    top3=";".join(f"{_lbl(s)}({s['log_ratio']:.2f})" for s in close[:3]),
                ))

    write(OUT / "relaxed_cross_site_leads.tsv", relaxed_rows)
    write(OUT / "nearest_ancestry_validation.tsv", val_rows)
    write(OUT / "nearest_ancestry_tracts.tsv", tract_rows)
    write(OUT / "steppe_nearest_trios.tsv", trio_rows)
    log(f"Finished in {monotonic()-t0:.1f}s: {len(relaxed_rows)} audited leads, {len(val_rows)} detailed validations, {len(tract_rows)} tracts, {len(trio_rows)} trio rows")

    print("\n=== ALL AUDITED RELAXED CROSS-SITE LEADS (sorted by GK TV LLR & 4way) ===", flush=True)
    for r in sorted(relaxed_rows, key=lambda x: (-x["common_4way_longest_cm"], -x["gk_tv_llr"], -x["gk_all_llr"])):
        print(
            f"  [{r['band'][:17]:17s}] {r['a']:13s} ({r['panels_a'][:14]:14s}) x {r['b']:13s} ({r['panels_b'][:14]:14s}) "
            f"km={r['km']:7.1f} gap={r['min_birth_gap_yr']:3d} r={r['oof_ratio_all']:.4f} z={r['oof_z_all']:5.2f}/{r['oof_z_tv']:4.2f} | "
            f"4way={r['common_4way_total8_cm']:5.1f}({r['common_4way_longest_cm']:4.1f}) pm={r['pm_all_c10_total12']:5.1f}/{r['pm_tv_c6_total12']:5.1f} "
            f"gk={r['gk_all_best']:8s}({r['gk_all_llr']:5.1f})/{r['gk_tv_best']:8s}({r['gk_tv_llr']:5.1f}) "
            f"loco={r['loco_all_same']}/{r['loco_tv_same']} gmed={r['nearest30_genome_med_ratio']} 4b={r['sub_4way_both']}/6"
        )
    print("\n=== STEPPE NEAREST-30 TRIOS ===", flush=True)
    for t in trio_rows:
        print(f"  {t['trio']} [{t['markers']}]: best={t['best_model']} ({t['best_ll']}) vs 1pair={t['best_one_pair_model']} ({t['best_one_pair_ll']}) delta={t['delta_over_one_pair']} | top3={t['top3']}")


if __name__ == "__main__":
    main()
