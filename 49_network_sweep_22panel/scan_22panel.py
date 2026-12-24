#!/usr/bin/env python3
"""Part B of Study 49 (49_network_sweep_22panel):
Unified full 22-panel cross-panel autosomal duplicate-skeleton guard, out-of-fold rank-25 SVD
screen, lineage reconciliation, and nearest-30-peer Stage-2 deep validation across all 6,273
AADR v66.p1 2M historical profiles in genetic-networks release d9ddd37c... (19,672,128 pairs).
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
    str(ROOT / "46_network_sweep"),
]
from cohort import ANNO, GENO, IND, SNP
from prepare import stream_aadr
from panels import digest, read, write
import pedigree_model as pm
from score import load_autosomal_map
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit
from scan_autosomal import RANK_K, km_dist, rand_sym_lowrank, ungated_pair_phmm_4way
from relaxed_cross_site_scan import parse_date_bounds, rand_sym_embedding

RELEASE = "d9ddd37cd2a9c5d9e5466706c9f0d8bbc1c789629c45fbaa80bf65ef146f8d9c"
NEW_PANELS = {"maghreb_canaries", "nubia_kulubnarti", "steppe_altai"}
NEW_IDS = {"SB604.SG"}

FORCED_ANCHORS = [
    ("BSB002.AG", "MJ-56.SG", "anchor_stage3_sarmatian_seam"),
    ("AKB001.AG", "C4255.AG.SG", "anchor_study46_tasmola_xinjiang"),
    ("C4255.AG.SG", "NUR002.AG", "anchor_study46_tasmola_sibling"),
    ("C4255.AG.SG", "KSH001.AG", "anchor_study46_tasmola_clan2nd"),
    ("C4255.AG.SG", "KSH003.AG", "anchor_study46_tasmola_negctrl"),
    ("C2042.AG", "I6263.AG", "anchor_study46_altai_xinjiang_mn"),
]


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="AADR v66.p1 2M directory")
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks repo")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery repo")
    ap.add_argument("--max-stage2", type=int, default=200, help="Hard cap on Stage-2 pairs after skipping carpathian x jewish km=0 seams")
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
    log(f"Loaded 22-panel registry ({len(panel.people)} total, {N} present in AADR v66.p1 2M .ind)")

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

    aadr_inputs = []
    for fn in (ANNO, IND, SNP, GENO):
        p = args.archive / fn
        aadr_inputs.append(dict(input_id=fn, public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW", size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "aadr_inputs.tsv", aadr_inputs)

    # Accurate date bounds for all N profiles (fixing contextual jewish arms lacking birth records)
    birth_early = np.empty(N, dtype=np.int32)
    birth_late = np.empty(N, dtype=np.int32)
    n_fallback = 0
    for i, pid in enumerate(target_ids):
        if pid in births:
            e_y, l_y = births[pid]
        else:
            n_fallback += 1
            m = anno_meta.get(pid, {})
            e_y, l_y = parse_date_bounds(panel.people[pid].get("date", ""), m.get("bp_mean", ""), m.get("bp_sd", ""))
        birth_early[i], birth_late[i] = e_y, l_y
    log(f"Date bounds ready ({n_fallback} contextual arms parsed via calendar fallback)")

    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)
    n_snp = sum(1 for _ in snp_path.open())
    n_auto = len(smap.idx)

    log(f"Streaming {N} genomes from {GENO} ({n_snp} SNPs)...")
    targets = [dict(source_row=ind_row[pid], genetic_id=pid) for pid in target_ids]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    G = np.full((N, n_auto), 2, dtype=np.uint8)
    rng_het = np.random.default_rng(2026)
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    n_het_rows = 0
    for i, pid in enumerate(target_ids):
        packed = raw_dict[pid]
        arr = ((packed[:, None] >> shifts) & 3).ravel()[smap.idx]
        row = np.full(n_auto, 2, dtype=np.uint8)
        row[arr == 0] = 0
        row[arr == 2] = 1
        het = (arr == 1)
        if het.any():
            n_het_rows += 1
            row[het] = rng_het.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
        G[i] = row
    del raw_dict
    log(f"Packed G={G.shape} ({G.nbytes / 1e9:.2f} GB, {n_het_rows} diploid rows pseudo-haploidized)")

    all_panel_names = sorted({pn for pid in target_ids for pn in panel.people[pid]["networks"]})
    pbit = {pn: (1 << b) for b, pn in enumerate(all_panel_names)}
    net_mask = np.array([sum(pbit[pn] for pn in panel.people[pid]["networks"]) for pid in target_ids], dtype=np.int64)
    is_new_node = np.array([
        (pid in NEW_IDS) or bool(set(panel.people[pid]["networks"]) & NEW_PANELS)
        for pid in target_ids
    ], dtype=bool)

    # 1. Single-pass 22-chromosome exact GEMM + 22-autosome duplicate-skeleton guard
    log("Running 22-chromosome exact GEMM pass (3 folds x all/tv + cross-panel duplicate guard)...")
    fold_ov_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_all = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_ov_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]
    fold_d_tv = [np.zeros((N, N), dtype=np.float32) for _ in range(3)]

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
            g_arr = (sub == 1).astype(np.float32)
            ov_c += m @ m.T
            d_c += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
        fold_ov_all[f_idx] += ov_c
        fold_d_all[f_idx] += d_c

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

        tv_idx = np.flatnonzero(tv_bool[lo:hi]) + lo
        if len(tv_idx) > 0:
            ov_t = np.zeros((N, N), dtype=np.float32)
            d_t = np.zeros((N, N), dtype=np.float32)
            for s in range(0, len(tv_idx), CHUNK):
                sub = G[:, tv_idx[s:s + CHUNK]]
                m = (sub != 2).astype(np.float32)
                g_arr = (sub == 1).astype(np.float32)
                ov_t += m @ m.T
                d_t += (g_arr @ m.T) + (m @ g_arr.T) - 2.0 * (g_arr @ g_arr.T)
            fold_ov_tv[f_idx] += ov_t
            fold_d_tv[f_idx] += d_t
        if c % 5 == 0 or c == 22:
            log(f"  Chromosome {c}/22 complete ({monotonic()-t0:.1f}s)")

    write(OUT / "identity_centers.tsv", chr_centers)

    # Complete cross-panel duplicate-skeleton audit across all 19.67M pairs (all dates)
    dup_mean = np.where(dup_obs > 0, dup_sum_ratio / np.maximum(dup_obs, 1), 9.9)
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
            master_a=panel.people[pa_id].get("master_id", ""), master_b=panel.people[pb_id].get("master_id", ""),
            panels_a=",".join(sorted(panel.people[pa_id]["networks"])),
            panels_b=",".join(sorted(panel.people[pb_id]["networks"])),
            involves_new_panel=int(is_new_node[a_i] or is_new_node[b_i]),
            site_a=panel.people[pa_id].get("site", ""), site_b=panel.people[pb_id].get("site", ""),
            km=dist if dist is not None else "NA",
            date_a=panel.people[pa_id].get("date", ""), date_b=panel.people[pb_id].get("date", ""),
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
        ["a", "b", "master_a", "master_b", "panels_a", "panels_b", "involves_new_panel",
         "site_a", "site_b", "km", "date_a", "date_b", "pub_a", "pub_b", "skel_a", "skel_b",
         "sex_a", "sex_b", "y_a", "y_b", "mt_a", "mt_b", "autosomes", "mean_ratio", "max_ratio",
         "n_le65", "status"],
    )
    del dup_obs, dup_le65, dup_max, dup_sum_ratio, dup_mean
    log(f"Cross-panel 22-autosome duplicate audit complete: {len(xpanel_held)} holds, {len(xpanel_dups)} flagged rows")

    # 2. Out-of-fold 3-chromosome-fold rank-25 symmetric SVD + 25D embedding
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
        return tot_ov, ratio, z_cal, med_z, mad_z, emb

    log("Fitting out-of-fold rank-25 SVD models + 25D embedding...")
    ov_all, r_all, z_all, med_all, mad_all, X_emb = fit_oof(fold_ov_all, fold_d_all, "all", make_emb=True)
    del fold_ov_all, fold_d_all
    ov_tv, r_tv, z_tv, med_tv, mad_tv, _ = fit_oof(fold_ov_tv, fold_d_tv, "tv", make_emb=False)
    del fold_ov_tv, fold_d_tv

    # Built-in positive control calibration across all within-panel merged.jsonl measured links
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
    log(f"Built-in control calibration ({ctrl_scorable}/{ctrl_tot} scorable): r<=0.96,z>=5,ztv>=2.5 recovers {ctrl_r96_z5}/{ctrl_scorable} | r<=0.97,z>=4,ztv>=2.0 recovers {ctrl_r97_z4}/{ctrl_scorable}")

    # Dedicated SB604.SG cross-panel audit (all 21 non-Jewish panels)
    if "SB604.SG" in pid_to_idx:
        si = pid_to_idx["SB604.SG"]
        sb_rows = []
        for j in range(N):
            if j == si or (net_mask[si] & net_mask[j]) != 0:
                continue
            if ov_all[si, j] < 20000 or ov_tv[si, j] < 4000:
                continue
            pid_j = target_ids[j]
            gap = max(0, max(int(birth_early[si]), int(birth_early[j])) - min(int(birth_late[si]), int(birth_late[j])))
            ma, mb = anno_meta.get("SB604.SG", {}), anno_meta.get(pid_j, {})
            dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
            sb_rows.append(dict(
                a="SB604.SG", b=pid_j,
                panels_b=",".join(sorted(panel.people[pid_j]["networks"])),
                country_b=mb.get("country", ""), site_b=panel.people[pid_j].get("site", ""),
                km=dist if dist is not None else "NA",
                date_b=panel.people[pid_j].get("date", ""), min_birth_gap_yr=gap,
                y_b=mb.get("y", ""), mt_b=mb.get("mt", ""),
                overlap_all=int(ov_all[si, j]), overlap_tv=int(ov_tv[si, j]),
                oof_ratio_all=round(float(r_all[si, j]), 5), oof_ratio_tv=round(float(r_tv[si, j]), 5),
                oof_z_all=round(float(z_all[si, j]), 3), oof_z_tv=round(float(z_tv[si, j]), 3),
            ))
        top_any = sorted(sb_rows, key=lambda x: (-x["oof_z_all"], x["oof_ratio_all"]))[:15]
        top_contemp = sorted([x for x in sb_rows if x["min_birth_gap_yr"] <= 250], key=lambda x: (-x["oof_z_all"], x["oof_ratio_all"]))[:15]
        seen_sb, sb_out = set(), []
        for tag, lst in (("top_contemporary_250yr", top_contemp), ("top_all_dates", top_any)):
            for x in lst:
                if x["b"] not in seen_sb:
                    seen_sb.add(x["b"])
                    sb_out.append(dict(bucket=tag, **x))
        write(OUT / "sb604_top_cross_panel.tsv", sb_out)
        log(f"SB604.SG cross-panel audit: scored {len(sb_rows)} disjoint non-Jewish profiles; max contemp z_all={top_contemp[0]['oof_z_all'] if top_contemp else 'NA'} ({top_contemp[0]['b'] if top_contemp else 'none'})")

    # 3. Reconcile live autosomal OOF scores onto all <=180 yr exact cross-panel Y/mt matches
    lin_path = OUT / "lineage_exact_180yr.tsv"
    lin_cands: dict[tuple[str, str], str] = {}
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
                    pk = tuple(sorted((a, b)))
                    if r["dual_exact_y_mt"] == "1":
                        lin_cands[pk] = "dual_exact"
                    elif rv <= 0.975 and zv >= 3.5 and ztv >= 2.0 and pk not in lin_cands:
                        lin_cands[pk] = "lineage_exact"
                else:
                    for k in ("aadr_overlap_all", "aadr_overlap_tv", "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv"):
                        r[k] = "low_overlap" if k.startswith("oof") else (ov_v if k.endswith("all") else ovt_v)
            else:
                for k in ("aadr_overlap_all", "aadr_overlap_tv", "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv"):
                    r[k] = "not_in_aadr2m"
        write(lin_path, lin_rows)
        log(f"Reconciled live autosomal OOF scores onto {n_scored_lin}/{len(lin_rows)} exact <=180yr lineage matches ({len(lin_cands)} nominated)")

    # 4. Extract multi-tier disjoint cross-panel triggers across all 19,672,128 pairs
    log(f"Scanning all {N*(N-1)//2:,} pairs for disjoint cross-panel triggers (Tier 1 primary + Tier 2 relaxed cross-site + Tier 3 lineage)...")
    cand_mat = np.triu(
        (ov_all >= 20000) & (ov_tv >= 4000)
        & (r_all <= 0.980) & (z_all >= 5.0) & (z_tv >= 2.5),
        k=1,
    )
    ii, jj = np.where(cand_mat)
    trigger_map: dict[tuple[str, str], dict] = {}
    diachronic_prim = []

    def make_trig(pa_id, pb_id, tier):
        ia, ib = pid_to_idx[pa_id], pid_to_idx[pb_id]
        gap = max(0, max(int(birth_early[ia]), int(birth_early[ib])) - min(int(birth_late[ia]), int(birth_late[ib])))
        ma, mb = anno_meta.get(pa_id, {}), anno_meta.get(pb_id, {})
        dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
        na = set(panel.people[pa_id]["networks"])
        nb = set(panel.people[pb_id]["networks"])
        is_new = int(is_new_node[ia] or is_new_node[ib])
        is_carp_jew_zero = int(
            (dist is not None and dist < 10.0)
            and (("carpathian_migration" in na and "jewish" in nb) or ("carpathian_migration" in nb and "jewish" in na))
            and not is_new
        )
        seam_cls = "within_site_seam" if (dist is not None and dist < 10.0) else ("cross_site_contemp" if gap <= 250 else "cross_site_diachronic")
        return dict(
            ia=ia, ib=ib, a=pa_id, b=pb_id, tier=tier,
            involves_new_panel=is_new, seam_class=seam_cls, skip_carp_jew_zero=is_carp_jew_zero,
            panels_a=",".join(sorted(na)), panels_b=",".join(sorted(nb)),
            country_a=ma.get("country", ""), country_b=mb.get("country", ""),
            site_a=panel.people[pa_id].get("site", ""), site_b=panel.people[pb_id].get("site", ""),
            km=dist if dist is not None else -1.0,
            date_a=panel.people[pa_id].get("date", ""), date_b=panel.people[pb_id].get("date", ""),
            min_birth_gap_yr=gap,
            pub_a=ma.get("pub", ""), pub_b=mb.get("pub", ""),
            fam_a=ma.get("fam", ""), fam_b=mb.get("fam", ""),
            y_a=ma.get("y", ""), y_b=mb.get("y", ""),
            mt_a=ma.get("mt", ""), mt_b=mb.get("mt", ""),
            overlap_all=int(ov_all[ia, ib]), overlap_tv=int(ov_tv[ia, ib]),
            oof_ratio_all=round(float(r_all[ia, ib]), 5), oof_ratio_tv=round(float(r_tv[ia, ib]), 5),
            oof_z_all=round(float(z_all[ia, ib]), 3), oof_z_tv=round(float(z_tv[ia, ib]), 3),
        )

    for a_i, b_i in zip(ii, jj):
        a_i, b_i = int(a_i), int(b_i)
        if (net_mask[a_i] & net_mask[b_i]) != 0:
            continue
        pa_id, pb_id = sorted((target_ids[a_i], target_ids[b_i]))
        if (pa_id, pb_id) in holds or (pa_id, pb_id) in xpanel_held:
            continue
        rv, rtv = float(r_all[a_i, b_i]), float(r_tv[a_i, b_i])
        gap = max(0, max(int(birth_early[a_i]), int(birth_early[b_i])) - min(int(birth_late[a_i]), int(birth_late[b_i])))
        ma, mb = anno_meta.get(pa_id, {}), anno_meta.get(pb_id, {})
        dist = km_dist(ma.get("lat"), ma.get("lon"), mb.get("lat"), mb.get("lon"))
        is_primary = (rv <= 0.960 and rtv <= 0.965)
        if is_primary and gap <= 250:
            trigger_map[(pa_id, pb_id)] = make_trig(pa_id, pb_id, "tier1_primary_contemp")
        elif is_primary and gap > 250:
            diachronic_prim.append(make_trig(pa_id, pb_id, "tier1_primary_diachronic"))
        elif gap <= 250 and (dist is None or dist >= 10.0):
            trigger_map[(pa_id, pb_id)] = make_trig(pa_id, pb_id, "tier2_relaxed_cross_site")

    diachronic_prim.sort(key=lambda x: (-x["involves_new_panel"], -x["oof_z_all"]))
    for rec in diachronic_prim[:50]:
        trigger_map[(rec["a"], rec["b"])] = rec

    for pk, ltag in lin_cands.items():
        if pk in holds or pk in xpanel_held:
            continue
        if pk not in trigger_map:
            trigger_map[pk] = make_trig(pk[0], pk[1], f"tier3_{ltag}")
        else:
            trigger_map[pk]["tier"] += f"+{ltag}"

    forced_set = set()
    for pa, pb, role in FORCED_ANCHORS:
        pk = tuple(sorted((pa, pb)))
        forced_set.add(pk)
        if pk[0] in pid_to_idx and pk[1] in pid_to_idx:
            if pk not in trigger_map:
                trigger_map[pk] = make_trig(pk[0], pk[1], role)
            else:
                trigger_map[pk]["tier"] += f"+{role}"

    all_trigs = sorted(
        trigger_map.values(),
        key=lambda x: (x["skip_carp_jew_zero"], -x["involves_new_panel"], x["seam_class"] == "within_site_seam", -x["oof_z_tv"], -x["oof_z_all"]),
    )
    trig_cols = [
        "tier", "involves_new_panel", "seam_class", "skip_carp_jew_zero", "a", "b",
        "panels_a", "panels_b", "country_a", "country_b", "site_a", "site_b", "km",
        "date_a", "date_b", "min_birth_gap_yr", "pub_a", "pub_b", "fam_a", "fam_b",
        "y_a", "y_b", "mt_a", "mt_b", "overlap_all", "overlap_tv",
        "oof_ratio_all", "oof_ratio_tv", "oof_z_all", "oof_z_tv",
    ]
    write(OUT / "cross_panel_triggers.tsv", [{k: r[k] for k in trig_cols} for r in all_trigs], trig_cols)

    stage2_queue = [r for r in all_trigs if not r["skip_carp_jew_zero"]][:args.max_stage2]
    n_new_q = sum(r["involves_new_panel"] for r in stage2_queue)
    n_skip = sum(r["skip_carp_jew_zero"] for r in all_trigs)
    log(f"Triggers: {len(all_trigs)} total (skipped {n_skip} prior carpathian x jewish km=0 seams; Stage-2 queue={len(stage2_queue)}, incl. {n_new_q} new-panel leads)")

    # 5. Stage-2 nearest-30-peer validation + 15-peer (135-interval) segment null + LOCO + trios
    eligible_peers = np.array([
        i for i, pid in enumerate(target_ids)
        if anno_meta.get(pid, {}).get("markers", 0) >= 200000
        and "minus" not in anno_meta.get(pid, {}).get("lib", "").lower()
    ], dtype=np.int32)
    X_elig = X_emb[eligible_peers]
    log(f"Eligible high-coverage non-minus peer pool: {len(eligible_peers)} genomes")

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
            null_n_all=len(all_null_a),
            null_le_pair_all=sum(1 for v in all_null_a if v <= ra),
            null_n_tv=len(all_null_t),
            null_le_pair_tv=sum(1 for v in all_null_t if rt is not None and v <= rt) if rt is not None else "NA",
        )

    fams = trio_families()
    dummy = np.full(n_auto, 2, dtype=np.uint8)
    val_rows, tract_rows, loco_rows, sub_rows, trio_rows = [], [], [], [], []
    trio_seen = set()

    with TemporaryDirectory(prefix="study49_s2_") as td:
        lib = pm.engine(Path(td))
        g = pm.grid(smap)
        for q_idx, item in enumerate(stage2_queue, 1):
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
            cs_list = []
            if common:
                cmask = np.zeros(n_auto, bool)
                for c, s_cm, e_cm, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                cs_list = substitution_audit(a, b, sc_a, sc_b, ones, zeros, sub_classes, cmask, "common_4way")
                n_sub_4way = sum(int(x["both_alleles"]) for x in cs_list)

            is_forced = (a, b) in forced_set
            is_bio_cand = (
                longest >= 8.0
                or (lra >= 15.0 and lrt >= 8.0)
                or (sa10["total12"] >= 20.0 and st6["total12"] >= 12.0)
                or is_forced
            )

            la_s, lt_s, n_zero_null = "NA", "NA", 0
            if is_bio_cand:
                la_cnt, lt_cnt = 0, 0
                for omit in range(1, 23):
                    r_o = pairwise_degree_scores(fit_trio, fams, smap, sc_a, sc_b, dummy, ones, zeros, exclude=(omit,))
                    ba_o = max(r_o["all"][1], key=r_o["all"][1].get)
                    bt_o = max(r_o["tv"][1], key=r_o["tv"][1].get)
                    if ba_o == ba:
                        la_cnt += 1
                    if bt_o == bt:
                        lt_cnt += 1
                    loco_rows.append(dict(
                        a=a, b=b, omit_chrom=omit,
                        all_best=ba_o, all_llr=round(r_o["all"][1][ba_o], 3),
                        tv_best=bt_o, tv_llr=round(r_o["tv"][1][bt_o], 3),
                    ))
                la_s, lt_s = la_cnt, lt_cnt
                for x in gs + cs_list:
                    sub_rows.append(x)

                # 15-peer segment null check across common_4way, pm_all_c10, pm_tv_c6 tracts
                segs_to_test = [("common_4way", c, s_cm, e_cm, l_cm) for c, s_cm, e_cm, l_cm in common]
                for mode, path_v in (("pm_all_c10", path_a), ("pm_tv_c6", path_t)):
                    for seg in pm.segments(g, path_v):
                        c, s_cm, e_cm = int(seg[0]), float(seg[1]), float(seg[2])
                        if e_cm - s_cm >= 12.0:
                            segs_to_test.append((mode, c, round(s_cm, 2), round(e_cm, 2), round(e_cm - s_cm, 2)))
                for src, c, s_cm, e_cm, l_cm in segs_to_test:
                    st = segment_null_stats(sc_a, sc_b, ones, zeros, peers, c, s_cm, e_cm)
                    if st is None:
                        continue
                    if src in ("common_4way", "pm_all_c10") and st["null_le_pair_all"] == 0 and st["tv_ratio"] != "NA" and st["tv_ratio"] <= 0.85:
                        n_zero_null += 1
                    tract_rows.append(dict(
                        tier=item["tier"], involves_new_panel=item["involves_new_panel"],
                        a=a, b=b, panels_a=item["panels_a"], panels_b=item["panels_b"],
                        km=item["km"], tract_source=src, chrom=c, start_cm=s_cm, end_cm=e_cm,
                        length_cm=l_cm, **st,
                    ))

                # Pedigree-amplified unordered 152-history trios if either endpoint has merged.jsonl relatives
                if (n_zero_null > 0 or longest >= 12.0 or (lra >= 25.0 and lrt >= 12.0)):
                    rel_cands = sorted(((link_adj[a] | link_adj[b]) - {a, b}) & set(pid_to_idx))
                    for h in rel_cands[:3]:
                        tk = tuple(sorted((a, b, h)))
                        if tk in trio_seen:
                            continue
                        trio_seen.add(tk)
                        i1, i2, i3 = pid_to_idx[tk[0]], pid_to_idx[tk[1]], pid_to_idx[tk[2]]
                        tdat = dict(
                            chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                            ones=ones, zeros=zeros,
                            calls=np.column_stack([G[i1], G[i2], G[i3]]),
                            tv=smap.tv,
                        )
                        fitted, _ = fit_unordered_trio(tdat, list(tk))
                        for mode in ("all", "tv"):
                            grp = [s for s in fitted if s["markers"] == mode and s["log_ratio"] != "NA"]
                            if not grp:
                                continue
                            peak = max(s["log_ratio"] for s in grp)
                            close = sorted([s for s in grp if peak - s["log_ratio"] <= 2.0], key=lambda s: -s["log_ratio"])
                            best = [s for s in grp if s["best"]]
                            one_pair = [s for s in grp if s["template"].startswith(("only", "siblings")) and s["template"] != "siblings"]
                            best_one = max(one_pair, key=lambda s: s["log_ratio"])
                            def _lbl(s):
                                return f"{s['b']}:{s['template']}" if s["centered"] else s["template"]
                            trio_rows.append(dict(
                                focal_pair=f"{a} x {b}", trio=",".join(tk),
                                involves_new_panel=item["involves_new_panel"],
                                markers=mode, sites_n=grp[0]["sites"],
                                best_model=_lbl(best[0]) if best else _lbl(close[0]),
                                best_ll=round(peak, 3),
                                best_one_pair_model=_lbl(best_one), best_one_pair_ll=round(best_one["log_ratio"], 3),
                                delta_over_one_pair=round(peak - best_one["log_ratio"], 3),
                                models_within_2ll=len(close),
                                top3=";".join(f"{_lbl(s)}({s['log_ratio']:.2f})" for s in close[:3]),
                            ))

            peer_panels = defaultdict(int)
            for p_i in peers:
                pn = next((x for x in panel.people[target_ids[p_i]]["networks"] if x != "jewish"), "jewish")
                peer_panels[pn] += 1
            peer_comp = ";".join(f"{k}:{v}" for k, v in sorted(peer_panels.items(), key=lambda kv: -kv[1])[:4])

            val_rows.append(dict(
                tier=item["tier"], involves_new_panel=item["involves_new_panel"],
                seam_class=item["seam_class"], a=a, b=b,
                panels_a=item["panels_a"], panels_b=item["panels_b"],
                country_a=item["country_a"], country_b=item["country_b"],
                site_a=item["site_a"], site_b=item["site_b"], km=item["km"],
                date_a=item["date_a"], date_b=item["date_b"], min_birth_gap_yr=item["min_birth_gap_yr"],
                pub_a=item["pub_a"], pub_b=item["pub_b"],
                fam_a=item["fam_a"], fam_b=item["fam_b"],
                y_a=item["y_a"], y_b=item["y_b"], mt_a=item["mt_a"], mt_b=item["mt_b"],
                overlap_all=item["overlap_all"], overlap_tv=item["overlap_tv"],
                oof_ratio_all=item["oof_ratio_all"], oof_ratio_tv=item["oof_ratio_tv"],
                oof_z_all=item["oof_z_all"], oof_z_tv=item["oof_z_tv"],
                nearest_peers=len(peers), peer_composition=peer_comp,
                common_4way_longest_cm=longest, common_4way_total8_cm=tot8,
                common_4way_total12_cm=tot12, common_4way_intervals=cstr,
                pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 3),
                gk_tv_best=bt, gk_tv_llr=round(lrt, 3),
                loco_all_same=la_s, loco_tv_same=lt_s,
                nearest30_genome_med_ratio=gmed, sub_genome_both=g_both,
                sub_4way_both=n_sub_4way, zero_null_tracts=n_zero_null,
            ))
            if q_idx % 20 == 0 or q_idx == len(stage2_queue):
                log(f"  Stage-2 audited {q_idx}/{len(stage2_queue)} leads (tracts={len(tract_rows)}, trios={len(trio_rows)})")

    val_rows.sort(key=lambda r: (-r["involves_new_panel"], -r["zero_null_tracts"], -r["common_4way_longest_cm"], -r["gk_tv_llr"], -r["gk_all_llr"]))
    write(OUT / "cross_panel_validated.tsv", val_rows)
    write(OUT / "cross_panel_tracts.tsv", tract_rows, [
        "tier", "involves_new_panel", "a", "b", "panels_a", "panels_b", "km",
        "tract_source", "chrom", "start_cm", "end_cm", "length_cm", "start_bp", "end_bp",
        "all_sites", "all_mis", "all_exp", "all_ratio", "tv_sites", "tv_mis", "tv_exp", "tv_ratio",
        "sub_both_6", "sub_tv_both_4", "ep_all_med", "ep_all_min", "pp_all_med", "pp_all_min",
        "null_n_all", "null_le_pair_all", "null_n_tv", "null_le_pair_tv",
    ])
    write(OUT / "cross_panel_loco.tsv", loco_rows, ["a", "b", "omit_chrom", "all_best", "all_llr", "tv_best", "tv_llr"])
    write(OUT / "cross_panel_substitutions.tsv", sub_rows, [
        "a", "b", "scope", "sub_class", "is_tv", "sites", "mismatch", "expected", "ratio", "both_alleles",
    ] if not sub_rows else None)
    write(OUT / "cross_panel_trios.tsv", trio_rows, [
        "focal_pair", "trio", "involves_new_panel", "markers", "sites_n",
        "best_model", "best_ll", "best_one_pair_model", "best_one_pair_ll",
        "delta_over_one_pair", "models_within_2ll", "top3",
    ])
    log(f"Study 49 Part B complete in {monotonic()-t0:.1f}s: dups={len(xpanel_dups)} (holds={len(xpanel_held)}), trigs={len(all_trigs)}, stage2={len(val_rows)}, tracts={len(tract_rows)}, trios={len(trio_rows)}")

    print("\n=== TOP VALIDATED CROSS-PANEL LEADS (NEW PANELS FIRST) ===", flush=True)
    for r in val_rows[:50]:
        print(
            f"  [new={r['involves_new_panel']} {r['seam_class'][:15]:15s}] {r['a']:13s} ({r['panels_a'][:15]:15s}) x {r['b']:13s} ({r['panels_b'][:15]:15s}) "
            f"km={r['km']:7.1f} gap={r['min_birth_gap_yr']:3d} r={r['oof_ratio_all']:.4f} z={r['oof_z_all']:5.2f}/{r['oof_z_tv']:4.2f} | "
            f"4way={r['common_4way_total8_cm']:5.1f}({r['common_4way_longest_cm']:4.1f}) pm={r['pm_all_c10_total12']:5.1f}/{r['pm_tv_c6_total12']:5.1f} "
            f"gk={r['gk_all_best']:8s}({r['gk_all_llr']:5.1f})/{r['gk_tv_best']:8s}({r['gk_tv_llr']:5.1f}) "
            f"loco={r['loco_all_same']}/{r['loco_tv_same']} znull={r['zero_null_tracts']} gmed={r['nearest30_genome_med_ratio']}"
        )


if __name__ == "__main__":
    main()
