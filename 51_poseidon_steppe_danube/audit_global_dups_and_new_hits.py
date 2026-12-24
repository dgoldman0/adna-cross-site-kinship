#!/usr/bin/env python3
"""Part C of Study 51 (51_poseidon_steppe_danube):
1. Exact global 22-autosome duplicate-skeleton sweep across ALL 238 Poseidon x ALL 7,419 AADR profiles
   using the uniform 1240K x 2M baseline center (catching low-overlap duplicates like BIR003 x I3867.SG
   anywhere across the 24-panel genetic-networks release).
2. Ancestry-matched regional Stage-2 validation (4-way pHMM, pedigree_model, genetic_kinship pairwise,
   15-peer 135-interval segment null tests, 6-class substitution balance, 22-chr LOCO) for newly surfaced
   51A/51B regional leads + key diagnostics (CGG_2_021922 x KDS-138, SHI008 x C4255, BIR002/012 x SHI002,
   BIR003 x I3867, BIR004 x BIR006, AKB003 x BDY003).
3. Cross-archive uniparental (Y-SNP + rare mtDNA) sweep of the 238 Poseidon profiles against all
   7,419 AADR profiles in the 24-panel release + seam anchors.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import sys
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
from panels import load_panel, read, write
from score import load_autosomal_map
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit
from scan_autosomal import km_dist, ungated_pair_phmm_4way
import pedigree_model as pm

from scan_poseidon import (
    EXTRA_AADR_IDS,
    GOLUBINSKI_PUB_CONTROLS,
    RELEASE,
    load_poseidon_cohorts,
)


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def run_global_duplicate_audit(args, pos_rows, pos_packed, panel, anno_meta, ind_row, n_ind, n_snp, smap):
    log("=== 1. Global 22-autosome duplicate-skeleton sweep (238 Poseidon x all 7,419 AADR) ===")
    aadr_ids = sorted(gid for gid in (set(panel.people) | set(EXTRA_AADR_IDS)) if gid in ind_row and gid in anno_meta)
    n_pos = len(pos_rows)
    all_ids = [r["genetic_id"] for r in pos_rows] + aadr_ids
    N = len(all_ids)
    log(f"  Streaming {len(aadr_ids)} AADR profiles (total N={N})...")
    raw_aadr = stream_aadr(args.archive / GENO, n_ind, n_snp, [dict(source_row=ind_row[g], genetic_id=g) for g in aadr_ids])

    # Restrict strictly to autosomal markers observed in >=1 Poseidon profile (~706k uniform 1240K x 2M sites!)
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    sidx = smap.idx
    M_all = len(sidx)
    pos_G = np.empty((n_pos, M_all), dtype=np.uint8)
    for i, r in enumerate(pos_rows):
        arr = lut[pos_packed[r["genetic_id"]]].ravel()[sidx]
        pos_G[i] = np.where(arr == 3, 2, arr >> 1)
    has_pos = (pos_G != 2).any(axis=0)
    keep = np.flatnonzero(has_pos)
    pos_G = np.ascontiguousarray(pos_G[:, keep])
    keep_sidx = sidx[keep]
    keep_chrom = smap.chrom[keep]
    M = len(keep)
    log(f"  Uniform 1240K x 2M autosomal markers: {M}/{M_all}; decoding AADR block...")

    aadr_G = np.empty((len(aadr_ids), M), dtype=np.uint8)
    for i, gid in enumerate(aadr_ids):
        arr = lut[raw_aadr[gid]].ravel()[keep_sidx]
        aadr_G[i] = np.where(arr == 3, 2, arr >> 1)
    del raw_aadr

    # Build full (n_pos x N) per-chromosome duplicate ratios using Poseidon x all baseline center!
    dup_obs = np.zeros((n_pos, N), dtype=np.int8)
    dup_le65 = np.zeros((n_pos, N), dtype=np.int8)
    dup_min = np.full((n_pos, N), 9.9, dtype=np.float32)
    dup_max = np.zeros((n_pos, N), dtype=np.float32)
    dup_ratios_chr = np.full((22, n_pos, N), np.nan, dtype=np.float32)
    centers = []
    CHUNK = 16384
    for c in range(1, 23):
        lo, hi = np.searchsorted(keep_chrom, (c, c + 1))
        ov_p = np.zeros((n_pos, N), dtype=np.float32)
        d_p = np.zeros((n_pos, N), dtype=np.float32)
        for s in range(lo, hi, CHUNK):
            e = min(s + CHUNK, hi)
            gp = pos_G[:, s:e]
            mp = (gp != 2).astype(np.float32)
            xp = (gp == 1).astype(np.float32)
            # Poseidon x Poseidon block
            ov_p[:, :n_pos] += mp @ mp.T
            d_p[:, :n_pos] += (xp @ mp.T) + (mp @ xp.T) - 2.0 * (xp @ xp.T)
            # Poseidon x AADR block
            ga = aadr_G[:, s:e]
            ma = (ga != 2).astype(np.float32)
            xa = (ga == 1).astype(np.float32)
            ov_p[:, n_pos:] += mp @ ma.T
            d_p[:, n_pos:] += (xp @ ma.T) + (mp @ xa.T) - 2.0 * (xp @ xa.T)
        # Center strictly on Poseidon x all (uniform 1240K x 2M overlap!)
        rng_c = np.random.default_rng(100 + c)
        ri = rng_c.integers(0, n_pos, size=100000)
        rj = rng_c.integers(0, N, size=100000)
        ok_s = (ri != rj) & (ov_p[ri, rj] >= 100)
        center = float(np.median(d_p[ri[ok_s], rj[ok_s]] / ov_p[ri[ok_s], rj[ok_s]]))
        centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        has_ov = ov_p >= 30
        with np.errstate(divide="ignore", invalid="ignore"):
            rat = np.where(has_ov, (d_p / ov_p) / center, np.nan)
        dup_ratios_chr[c - 1] = rat
        dup_obs += has_ov.astype(np.int8)
        dup_le65 += (has_ov & (rat <= 0.65)).astype(np.int8)
        dup_min = np.where(has_ov, np.minimum(dup_min, np.nan_to_num(rat, nan=9.9)), dup_min)
        dup_max = np.where(has_ov, np.maximum(dup_max, np.nan_to_num(rat, nan=0.0)), dup_max)

    write(OUT / "identity_centers.tsv", centers)

    meta_all = {r["genetic_id"]: r for r in pos_rows}
    for gid in aadr_ids:
        am = anno_meta[gid]
        meta_all[gid] = dict(
            genetic_id=gid, master_id=am["master_id"],
            panel=",".join(sorted(panel.people[gid]["networks"])) if gid in panel.people else "aadr_unowned_seam",
            country=am["country"], site=panel.people[gid].get("site", am["site"]) if gid in panel.people else am["site"],
            lat=am["lat"], lon=am["lon"], skeletal_code=am["skeletal_code"],
            sex=am["sex"], y=am["y"], mt=am["mt"], date=am["date"], pub=am["pub"],
        )

    dup_rows = []
    for a_i in range(n_pos):
        for b_i in range(N):
            if b_i == a_i or (b_i < n_pos and b_i < a_i):
                continue
            obs_c = int(dup_obs[a_i, b_i])
            if obs_c < 12:
                continue
            mx = float(dup_max[a_i, b_i])
            med = float(np.nanmedian(dup_ratios_chr[:, a_i, b_i]))
            mn = float(dup_min[a_i, b_i])
            le = int(dup_le65[a_i, b_i])
            if not (mx <= 0.68 or (med <= 0.60 and le >= max(12, obs_c - 3))):
                continue
            pa_id, pb_id = sorted((all_ids[a_i], all_ids[b_i]))
            is_hold = bool(mx <= 0.65 or (med <= 0.58 and le >= max(15, obs_c - 2)))
            ma, mb = meta_all[pa_id], meta_all[pb_id]
            dist = km_dist(ma["lat"], ma["lon"], mb["lat"], mb["lon"])
            dup_rows.append(dict(
                a=pa_id, b=pb_id, master_a=ma["master_id"], master_b=mb["master_id"],
                panel_a=ma["panel"], panel_b=mb["panel"],
                country_a=ma["country"], country_b=mb["country"],
                site_a=ma["site"], site_b=mb["site"],
                km=round(dist, 2) if dist is not None else "NA",
                skel_a=ma["skeletal_code"], skel_b=mb["skeletal_code"],
                sex_a=ma["sex"], sex_b=mb["sex"],
                y_a=ma["y"], y_b=mb["y"], mt_a=ma["mt"], mt_b=mb["mt"],
                date_a=ma["date"], date_b=mb["date"],
                autosomes=obs_c, minimum=round(mn, 5), median=round(med, 5),
                maximum=round(mx, 5), n_le65=le,
                status="hold" if is_hold else "close_usable",
            ))
    dup_rows.sort(key=lambda r: (r["status"] != "hold", r["median"], r["a"], r["b"]))
    write(OUT / "poseidon_identity.tsv", dup_rows, [
        "a", "b", "master_a", "master_b", "panel_a", "panel_b", "country_a", "country_b",
        "site_a", "site_b", "km", "skel_a", "skel_b", "sex_a", "sex_b",
        "y_a", "y_b", "mt_a", "mt_b", "date_a", "date_b",
        "autosomes", "minimum", "median", "maximum", "n_le65", "status",
    ])
    log(f"  Global 22-autosome duplicate audit complete: {len(dup_rows)} flagged ({sum(r['status']=='hold' for r in dup_rows)} holds)")
    for dr in dup_rows:
        log(f"    GLOBAL DUP [{dr['status']}]: {dr['a']} ({dr['panel_a']}) x {dr['b']} ({dr['panel_b']}) km={dr['km']} chr={dr['autosomes']} min={dr['minimum']} med={dr['median']} max={dr['maximum']} | skel: '{dr['skel_a']}' vs '{dr['skel_b']}'")


def run_regional_stage2(args, work_dir: Path, snp_path: Path):
    """Run ancestry-matched nearest-30-peer Stage-2 diagnostics inside each regional panel (51B & 51A)
    for all newly surfaced unannotated leads + key diagnostic controls."""
    log("=== 2. Ancestry-matched regional Stage-2 diagnostics (51B & 51A) ===")
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_kinship import fit_trio
    from genetic_network.pedigrees.families import families as trio_families
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace

    fams = trio_families()
    smap_full = load_autosomal_map(snp_path)
    full_cls = load_snp_classes(snp_path, smap_full.idx)
    bp_to_cls = {(int(c_v), int(bp_v)): str(cl_v) for c_v, bp_v, cl_v in zip(smap_full.chrom, smap_full.bp, full_cls)}

    out_rows = []
    tract_rows = []

    specs = [
        ("kazakh_elite_nomads", [
            ("BIR002", "SHI002", "diag_ghalichi_false_2nd"),
            ("BIR012.AG", "SHI002", "diag_ghalichi_false_2nd"),
            ("BIR002", "BIR012.AG", "diag_ghalichi_east_outlier"),
            ("BIR003", "I3867.SG", "dup_unannotated_birlik_k6"),
            ("BIR007", "DA17.SG", "dup_unannotated_birlik_k12"),
            ("ESZ001.AG", "KOT002", "cross_archive_3rd"),
            ("ESZ003.AG", "KOT002", "cross_archive_3rd"),
            ("AKB003", "NUR002.AG", "cross_archive_tasmola_elite"),
            ("AKB003", "BDY003.AG", "cross_archive_new_lead"),
            ("SHI008", "C4255.AG.SG", "cross_archive_xinjiang_lead"),
            ("BIR004", "BIR007", "within_cohort_birlik"),
            ("BIR004", "BIR006", "within_cohort_birlik_new"),
            ("BIR004", "BIR005", "within_cohort_birlik"),
            ("BKB002", "BKB003", "within_cohort_bakybulak"),
            ("BRE016", "BRE026.AG", "cross_archive_berel"),
            ("BRE024.AG", "BRE027", "cross_archive_berel"),
            ("BRE027", "I0562.AG", "cross_archive_berel"),
        ]),
        ("sarmatian_wielbark", [
            ("CGG_2_021922.SG", "KDS-138_MNT", "cross_archive_new_patrilineal"),
            ("CGG_2_021898.SG", "MDH-342_MNT", "dup_unannotated_madaras_342"),
            ("OFU-168_MNT", "TMH-509.SG", "ctrl_schuetz_ibd506"),
            ("OFU-422_MNT", "TMH-199.SG", "ctrl_schuetz_ibd342"),
            ("OFU-422_MNT", "SZOD1-829.SG", "ctrl_schuetz_ibd123"),
            ("OFU-168_MNT", "TMH-798.SG", "ctrl_schuetz_ibd259"),
            ("MDH-209_MNT", "R10658.SG", "ctrl_schuetz_ibd35"),
        ]),
    ]

    for tag, seed_pairs in specs:
        wdir = work_dir / f"regional_{tag}"
        sub_snp = wdir / "markers.snp"
        panel = load_panel(wdir / "panel.tsv", wdir / "panel.npz", sub_snp)
        ids = [r["genetic_id"] for r in panel.rows]
        id_to_idx = {g: i for i, g in enumerate(ids)}

        # Automatically include ANY unannotated reproducible or strong lead from main_leads.tsv!
        leads_path = OUT / tag / "main_leads.tsv"
        pair_map = {}
        for a, b, note in seed_pairs:
            if a in id_to_idx and b in id_to_idx:
                pair_map[tuple(sorted((a, b)))] = note
        if leads_path.is_file():
            for lr in read(leads_path):
                if lr["published_status"] == "unannotated" and (
                    lr["reproducible"] == "1"
                    or (float(lr["z"]) >= 3.5 and float(lr["z_tv"]) >= 2.2)
                ):
                    pk = tuple(sorted((lr["a"], lr["b"])))
                    if pk not in pair_map and pk[0] in id_to_idx and pk[1] in id_to_idx:
                        pair_map[pk] = f"reg_{lr['scope']}_{lr['geo']}"

        G = np.where(panel.g == 3, 2, panel.g >> 1).astype(np.uint8)
        N, M = G.shape
        ov_mat = np.zeros((N, N), dtype=np.float32)
        d_mat = np.zeros((N, N), dtype=np.float32)
        for s in range(0, M, 16384):
            e = min(s + 16384, M)
            sub = G[:, s:e]
            m = (sub != 2).astype(np.float32)
            x = (sub == 1).astype(np.float32)
            ov_mat += m @ m.T
            d_mat += (x @ m.T) + (m @ x.T) - 2.0 * (x @ x.T)
        with np.errstate(divide="ignore", invalid="ignore"):
            p0_mat = np.where(ov_mat >= 5000, d_mat / ov_mat, np.nan)

        p_cls = np.array([bp_to_cls.get((int(c_v), int(bp_v)), "NA") for c_v, bp_v in zip(panel.chrom, panel.bp)])
        psmap = SimpleNamespace(chrom=panel.chrom.astype(np.int32), bp=panel.bp.astype(np.int32), cm=panel.cm.astype(np.float64), tv=panel.tv.astype(bool))
        dummy = np.full(M, 2, dtype=np.uint8)

        # Within-region 8-D spectral embedding from regional p0 for true ancestry-matched peer selection
        p0_med = float(np.nanmedian(p0_mat))
        P_fill = np.where(np.isfinite(p0_mat), p0_mat, p0_med)
        np.fill_diagonal(P_fill, 0.0)
        row_m = P_fill.mean(axis=1, keepdims=True)
        C_mat = -(P_fill - row_m - row_m.T + P_fill.mean()) / 2.0
        vals, vecs = np.linalg.eigh(C_mat)
        top_k = np.argsort(-vals)[:8]
        emb = vecs[:, top_k] * np.sqrt(np.maximum(vals[top_k], 0.0))
        called_n = (G != 2).sum(axis=1)

        log(f"  [{tag}] Validating {len(pair_map)} pairs with regional nearest-30 peers (N={N}, M={M})...")
        with TemporaryDirectory(prefix=f"reg_s2_{tag}_") as td:
            lib = pm.engine(Path(td))
            g_grid = pm.grid(psmap)
            for (a, b), note in sorted(pair_map.items()):
                ia, ib = id_to_idx[a], id_to_idx[b]
                mid = 0.5 * (emb[ia] + emb[ib])
                dists = np.linalg.norm(emb - mid, axis=1)
                dists[ia] = np.inf
                dists[ib] = np.inf
                peers = []
                for p_i in np.argsort(dists):
                    if len(peers) >= 30:
                        break
                    if not np.isfinite(dists[p_i]) or called_n[p_i] < 100000:
                        continue
                    if np.isfinite(p0_mat[ia, p_i]) and p0_mat[ia, p_i] < 0.85 * p0_med:
                        continue
                    if np.isfinite(p0_mat[ib, p_i]) and p0_mat[ib, p_i] < 0.85 * p0_med:
                        continue
                    bad = False
                    for prev in peers:
                        if np.isfinite(p0_mat[prev, p_i]) and p0_mat[prev, p_i] < 0.85 * p0_med:
                            bad = True
                            break
                    if not bad:
                        peers.append(int(p_i))

                sc_a, sc_b = G[ia], G[ib]
                ok_ab = (sc_a != 2) & (sc_b != 2)
                ov_ab = int(ok_ab.sum())
                tv_ab = int((ok_ab & psmap.tv).sum())
                if ov_ab < 3000 or len(peers) < 12:
                    continue

                sub_ref = G[peers]
                ones = (sub_ref == 1).sum(axis=0, dtype=np.int16)
                zeros = (sub_ref == 0).sum(axis=0, dtype=np.int16)

                common = ungated_pair_phmm_4way(psmap, sc_a, sc_b, ones, zeros, min_cm=8.0)
                t4_max = common[0][3] if common else 0.0
                t4_s8 = round(sum(x[3] for x in common), 2)
                t4_s12 = round(sum(x[3] for x in common if x[3] >= 12.0), 2)
                t4_str = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

                obs_a = pm.observation(lib, psmap, g_grid, (ones, zeros), sc_a, sc_b, tv=False, gap=0.02)
                obs_t = pm.observation(lib, psmap, g_grid, (ones, zeros), sc_a, sc_b, tv=True, gap=0.02)
                _, sa10 = pm.infer(lib, g_grid, obs_a.score, 10)
                _, st6 = pm.infer(lib, g_grid, obs_t.score, 6)

                res_gk = pairwise_degree_scores(fit_trio, fams, psmap, sc_a, sc_b, dummy, ones, zeros)
                ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
                bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

                gs = substitution_audit(a, b, sc_a, sc_b, ones, zeros, p_cls, np.ones(M, bool), "genome")
                g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
                gmed = round(float(np.median(g_rats)), 4) if g_rats else "NA"
                sub_g = sum(int(x["both_alleles"]) for x in gs)
                sub_4 = 0
                if common:
                    cmask = np.zeros(M, bool)
                    for c, s_cm, e_cm, _ in common:
                        cmask |= (psmap.chrom == c) & (psmap.cm >= s_cm) & (psmap.cm <= e_cm)
                    cs_list = substitution_audit(a, b, sc_a, sc_b, ones, zeros, p_cls, cmask, "common_4way")
                    sub_4 = sum(int(x["both_alleles"]) for x in cs_list)

                # 15-peer 135-interval null test on 4-way tracts
                zero_null = 0
                p15 = peers[:15]
                for c_t, lo_t, hi_t, l_t in common:
                    sm = (psmap.chrom == c_t) & (psmap.cm >= lo_t) & (psmap.cm <= hi_t)
                    if not sm.any():
                        continue
                    af = ones[sm] / np.maximum(ones[sm] + zeros[sm], 1)
                    e0 = 2.0 * af * (1.0 - af)
                    ok_ref = ((ones[sm] + zeros[sm]) >= 10) & (e0 >= 0.05) & (e0 <= 0.50)
                    tv_m = psmap.tv[sm]
                    sa_s, sb_s = sc_a[sm], sc_b[sm]
                    m_ab = ok_ref & (sa_s != 2) & (sb_s != 2)
                    if int(m_ab.sum()) < 10 or float(e0[m_ab].sum()) <= 0:
                        continue
                    r_ab_all = int((sa_s[m_ab] != sb_s[m_ab]).sum()) / float(e0[m_ab].sum())
                    m_tv = m_ab & tv_m
                    r_ab_tv = (int((sa_s[m_tv] != sb_s[m_tv]).sum()) / float(e0[m_tv].sum())) if (int(m_tv.sum()) >= 5 and float(e0[m_tv].sum()) > 0) else np.nan
                    Psub = G[p15][:, sm]
                    na_tot, nb_all, nb_tv = 0, 0, 0
                    for i1 in range(len(p15)):
                        for anchor in (sa_s, sb_s):
                            m1 = ok_ref & (anchor != 2) & (Psub[i1] != 2)
                            if int(m1.sum()) >= 10 and float(e0[m1].sum()) > 0:
                                na_tot += 1
                                if int((anchor[m1] != Psub[i1, m1]).sum()) / float(e0[m1].sum()) <= r_ab_all:
                                    nb_all += 1
                                m1t = m1 & tv_m
                                if np.isfinite(r_ab_tv) and int(m1t.sum()) >= 5 and float(e0[m1t].sum()) > 0:
                                    if int((anchor[m1t] != Psub[i1, m1t]).sum()) / float(e0[m1t].sum()) <= r_ab_tv:
                                        nb_tv += 1
                        for i2 in range(i1 + 1, len(p15)):
                            m1 = ok_ref & (Psub[i1] != 2) & (Psub[i2] != 2)
                            if int(m1.sum()) >= 10 and float(e0[m1].sum()) > 0:
                                na_tot += 1
                                if int((Psub[i1, m1] != Psub[i2, m1]).sum()) / float(e0[m1].sum()) <= r_ab_all:
                                    nb_all += 1
                                m1t = m1 & tv_m
                                if np.isfinite(r_ab_tv) and int(m1t.sum()) >= 5 and float(e0[m1t].sum()) > 0:
                                    if int((Psub[i1, m1t] != Psub[i2, m1t]).sum()) / float(e0[m1t].sum()) <= r_ab_tv:
                                        nb_tv += 1
                    if na_tot >= 50 and nb_all == 0 and (not np.isfinite(r_ab_tv) or nb_tv <= 2):
                        zero_null += 1
                    tract_rows.append(dict(
                        screen=tag, a=a, b=b, note=note, chrom=c_t,
                        start_cm=lo_t, end_cm=hi_t, len_cm=l_t,
                        r_all=round(r_ab_all, 4), r_tv=round(r_ab_tv, 4) if np.isfinite(r_ab_tv) else "NA",
                        null_n=na_tot, null_beat_all=nb_all, null_beat_tv=nb_tv,
                    ))

                # 22-chr LOCO on top hits (t4>=8 or lra>=15)
                loco_a, loco_t = "NA", "NA"
                if t4_max >= 8.0 or (lra >= 12.0 and lrt >= 6.0):
                    la_c, lt_c = 0, 0
                    for omit in range(1, 23):
                        ro = pairwise_degree_scores(fit_trio, fams, psmap, sc_a, sc_b, dummy, ones, zeros, exclude=(omit,))
                        if max(ro["all"][1], key=ro["all"][1].get) == ba: la_c += 1
                        if max(ro["tv"][1], key=ro["tv"][1].get) == bt: lt_c += 1
                    loco_a, loco_t = la_c, lt_c

                peer_sites = defaultdict(int)
                for p_i in peers:
                    peer_sites[panel.rows[p_i]["country"]] += 1
                pcomp = ";".join(f"{k}:{v}" for k, v in sorted(peer_sites.items(), key=lambda kv: -kv[1])[:4])

                row = dict(
                    screen=tag, note=note, a=a, b=b,
                    site_a=panel.rows[ia]["site"], site_b=panel.rows[ib]["site"],
                    ov_all=ov_ab, ov_tv=tv_ab,
                    raw_p0=round(float(p0_mat[ia, ib]), 5),
                    reg_gmed_ratio=gmed,
                    peer_countries=pcomp,
                    t4_max_cm=t4_max, t4_sum8_cm=t4_s8, t4_sum12_cm=t4_s12,
                    t4_intervals=t4_str,
                    pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                    gk_all_best=ba, gk_all_llr=round(lra, 2),
                    gk_tv_best=bt, gk_tv_llr=round(lrt, 2),
                    loco_all=loco_a, loco_tv=loco_t,
                    sub_genome_both=sub_g, sub_4way_both=sub_4,
                    zero_null_4way=zero_null,
                )
                out_rows.append(row)
                log(
                    f"    [{tag[:6]}|{note:28s}] {a:15s} x {b:15s} p0={row['raw_p0']:.4f} gmed={row['reg_gmed_ratio']} "
                    f"4way={row['t4_sum8_cm']:6.1f}cM pm={sa10['total12']:5.1f}/{st6['total12']:4.1f} "
                    f"GK={ba}(+{lra:.1f})/{bt}(+{lrt:.1f}) loco={loco_a}/{loco_t} sub={sub_g}/{sub_4} znull={zero_null}"
                )

    if out_rows:
        write(OUT / "regional_stage2_audit.tsv", out_rows)
    if tract_rows:
        write(OUT / "regional_stage2_tracts.tsv", tract_rows)


def run_uniparental_sweep(pos_rows, panel, anno_meta, births):
    log("=== 3. Cross-archive uniparental (Y-SNP + rare mtDNA) sweep ===")
    def norm_y(s):
        s = (s or "").strip()
        if not s or s in ("..", "n/a", "NA", "None") or "?" in s:
            return ""
        m = re.match(r"([A-Z])[0-9a-z]*-([A-Za-z0-9_.]+)", s)
        return f"{m.group(1)}-{m.group(2)}" if m else ""

    def norm_mt(s):
        s = (s or "").strip()
        if not s or s in ("..", "n/a", "NA", "None") or "?" in s:
            return ""
        return s

    aadr_by_y = defaultdict(list)
    aadr_by_mt = defaultdict(list)
    for gid, am in anno_meta.items():
        y_n = norm_y(am["y"])
        if y_n:
            aadr_by_y[y_n].append(gid)
        mt_n = norm_mt(am["mt"])
        if mt_n and len(mt_n) >= 4:
            aadr_by_mt[mt_n].append(gid)

    hits = []
    for p in pos_rows:
        pe, pl = int(p["early"]), int(p["late"])
        ym = norm_y(p.get("y_marker", "")) or norm_y(p.get("y", ""))
        mt = norm_mt(p.get("mt", ""))
        if ym and ym in aadr_by_y and len(aadr_by_y[ym]) <= 40:
            for gid in aadr_by_y[ym]:
                am = anno_meta[gid]
                ge, gl = births.get(gid, (-9999, 9999))
                gap = max(0, max(pe, ge + 100) - min(pl, gl)) if ge > -9000 else 9999
                if gap <= 250:
                    same_mt = bool(mt and norm_mt(am["mt"]) == mt)
                    dist = km_dist(p["lat"], p["lon"], am["lat"], am["lon"])
                    hits.append(dict(
                        match_type="Y_exact+exact_mt" if same_mt else "Y_exact",
                        cohort=p["cohort"], pos_id=p["genetic_id"], pos_site=p["site"], pos_date=p["date"],
                        pos_y=ym, pos_mt=mt, aadr_id=gid,
                        aadr_panel=",".join(sorted(panel.people[gid]["networks"])) if gid in panel.people else "aadr_unowned_seam",
                        aadr_site=panel.people[gid].get("site", am["site"]) if gid in panel.people else am["site"],
                        aadr_date=am["date"], aadr_y=am["y"], aadr_mt=am["mt"],
                        km=round(dist, 1) if dist is not None else -1.0,
                        gap_yr=gap, aadr_carriers=len(aadr_by_y[ym]),
                    ))
        if mt and len(mt) >= 5 and mt in aadr_by_mt and len(aadr_by_mt[mt]) <= 8:
            for gid in aadr_by_mt[mt]:
                am = anno_meta[gid]
                ge, gl = births.get(gid, (-9999, 9999))
                gap = max(0, max(pe, ge + 100) - min(pl, gl)) if ge > -9000 else 9999
                if gap <= 120:
                    dist = km_dist(p["lat"], p["lon"], am["lat"], am["lon"])
                    if dist is not None and dist <= 2000:
                        hits.append(dict(
                            match_type="mt_rare_exact",
                            cohort=p["cohort"], pos_id=p["genetic_id"], pos_site=p["site"], pos_date=p["date"],
                            pos_y=ym or p.get("y", ""), pos_mt=mt, aadr_id=gid,
                            aadr_panel=",".join(sorted(panel.people[gid]["networks"])) if gid in panel.people else "aadr_unowned_seam",
                            aadr_site=panel.people[gid].get("site", am["site"]) if gid in panel.people else am["site"],
                            aadr_date=am["date"], aadr_y=am["y"], aadr_mt=am["mt"],
                            km=round(dist, 1) if dist is not None else -1.0,
                            gap_yr=gap, aadr_carriers=len(aadr_by_mt[mt]),
                        ))

    hits.sort(key=lambda r: (r["match_type"] != "Y_exact+exact_mt", r["match_type"], r["aadr_carriers"], r["km"] if r["km"] >= 0 else 99999, r["gap_yr"]))
    if hits:
        write(OUT / "uniparental_matches.tsv", hits)
    log(f"  Uniparental sweep complete: {len(hits)} matches ({sum(r['match_type']=='Y_exact+exact_mt' for r in hits)} dual Y+mt, {sum(r['match_type']=='Y_exact' for r in hits)} Y-exact, {sum(r['match_type']=='mt_rare_exact' for r in hits)} rare mt)")
    for h in hits[:30]:
        log(f"    [{h['match_type']:16s}] Y={h['pos_y']:12s} mt={h['pos_mt']:10s} n={h['aadr_carriers']:2d} km={h['km']:6.1f} gap={h['gap_yr']:3d} | {h['pos_id']:14s} ({h['pos_site'][:16]:16s}) x {h['aadr_id']:15s} ({h['aadr_panel'][:18]:18s}|{h['aadr_site'][:20]:20s})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--work", type=Path, default=HERE / "work")
    ap.add_argument("--skip-dups", action="store_true")
    args = ap.parse_args()

    t0 = monotonic()
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    packer = args.builder / "tools/experimental/pack_panel.py"
    snp_path = args.archive / SNP
    smap = load_autosomal_map(snp_path)
    n_snp = sum(1 for _ in snp_path.open())

    pos_rows, pos_packed, _, _, _, _, _ = load_poseidon_cohorts(args.work, snp_path, packer)
    for r in pos_rows:
        r["panel"] = r["cohort"]

    rel_dir = args.registry / "releases" / RELEASE
    panel = Panel.read(rel_dir / "merged.jsonl")
    births = {}
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))

    ind_row = {}
    with (args.archive / IND).open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if parts:
                ind_row[parts[0]] = i
    n_ind = len(ind_row)

    anno_meta = {}
    with (args.archive / ANNO).open(encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t"); next(rd)
        for r in rd:
            if len(r) < 48:
                continue
            gid = r[0].strip()
            if gid not in panel.people and gid not in EXTRA_AADR_IDS:
                continue
            lat = float(r[17]) if r[17] not in ("", "..", "NA") else None
            lon = float(r[18]) if r[18] not in ("", "..", "NA") else None
            anno_meta[gid] = dict(
                genetic_id=gid, master_id=r[2].strip(), country=r[16].strip(),
                site=r[14].strip(), lat=lat, lon=lon, date=r[10].strip(),
                skeletal_code=r[3].strip(), sex=r[30].strip(),
                y=r[34].strip(), mt=r[38].strip(), pub=r[6].strip(),
            )

    if not args.skip_dups:
        run_global_duplicate_audit(args, pos_rows, pos_packed, panel, anno_meta, ind_row, n_ind, n_snp, smap)
    run_regional_stage2(args, args.work, snp_path)
    run_uniparental_sweep(pos_rows, panel, anno_meta, births)
    log(f"Part C audit complete in {monotonic()-t0:.1f}s!")


if __name__ == "__main__":
    main()
