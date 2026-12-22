#!/usr/bin/env python3
"""Compute-host kinship scorer for Study 32 (32_roman_iberia):
Combines Carrión et al. Cell 2026 (doi:10.7910/DVN/GWLYLA) + AADR v66.p1 Roman/Visigothic Iberia
and runs the modernized 03_adaptive_kinship + Genetic Kinship 0.2.1 pipeline:
  1. Cross-release genotype concordance audit on overlapping Master IDs.
  2. 22-autosome identity / duplicate-skeleton audit across all focal and reference pairs.
  3. Primary (focal + Mediterranean refs) and focal_only sensitivity adaptive kinship fits,
     20-seed marker-priority stability (fwd + rev schedule replay), and window ref/alt audits.
  4. Scoped distant-kinship review (within-site <10 km, open triangles, and cross-site >=10 km
     z>=3.5 & z_tv>=2.0): 4-way Stage-2 pHMM, pedigree_model, genetic_kinship pairwise ladder +
     22-chr LOCO + 6-class substitution audit.
  5. Unordered 152-history joint trios (fit_unordered_trio) across connected >=3-person clusters.
  6. Standalone registry-compatible panel.jsonl (min_cm="4") and evidence.jsonl.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, load_anno_and_ind, require
from prepare import stream_aadr
from adaptive import REASONS, apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz, window_audit
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit, ungated_stage2_phmm

DISCOVERY_PIN = "9d142de045a9fb4df8bef35cddfc1eeae3bd425b"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}
SHARED_JEWISH_REVIEW = {
    "I3320": "warning",
    "R10499": "mt_unknown,damage_unknown",
    "R10501": "mt_unknown,damage_unknown",
    "ldo054": "mt_unknown,damage_unknown",
    "ldo060": "mt_unknown,X_unknown,damage_unknown",
    "ldo254": "mt_unknown,damage_unknown",
}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def km_dist(pa, pb):
    for r in (pa, pb):
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            return None
    x1, y1 = math.radians(float(pa["lat"].replace(",", "."))), math.radians(float(pa["lon"].replace(",", ".")))
    x2, y2 = math.radians(float(pb["lat"].replace(",", "."))), math.radians(float(pb["lon"].replace(",", ".")))
    h = math.sin((x1 - x2) / 2) ** 2 + math.cos(x1) * math.cos(x2) * math.sin((y1 - y2) / 2) ** 2
    return round(12742.0 * math.asin(min(1.0, math.sqrt(h))), 2)


def date_gap(pa, pb):
    return max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))


def load_carrion_mapped_to_2m(carrion_dir: Path, aadr_2m_snp: Path, row_indices: list[int]) -> dict[int, bytes]:
    """Decode SNP-major Carrión Roman_Visigoth_Iberia.geno and map strictly onto AADR 2M SNP positions
    as packed 2-bit individual-major bytes matching stream_aadr() output!"""
    t0 = monotonic()
    # Map (chr, bp, a1, a2) -> 2M SNP index
    pos_2m = {}
    n_2m = 0
    with aadr_2m_snp.open() as f:
        for i, line in enumerate(f):
            p = line.split()
            pos_2m[(p[1], p[3], p[4], p[5])] = i
            n_2m += 1

    src_idx, dst_idx = [], []
    n_c_snp = 0
    with (carrion_dir / "Roman_Visigoth_Iberia.snp").open() as f:
        for i, line in enumerate(f):
            p = line.split()
            n_c_snp += 1
            di = pos_2m.get((p[1], p[3], p[4], p[5]))
            if di is not None:
                src_idx.append(i)
                dst_idx.append(di)
    src_arr = np.array(src_idx, dtype=np.int64)
    dst_arr = np.array(dst_idx, dtype=np.int64)
    log(f"Mapped {len(src_arr):,}/{n_c_snp:,} Carrión 1240k SNPs onto AADR 2M grid ({n_2m:,} total)")

    ind_rows = [l.split() for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    n_c_ind = len(ind_rows)
    rlen_c = max(48, (n_c_ind + 3) // 4)
    raw = np.fromfile(carrion_dir / "Roman_Visigoth_Iberia.geno", dtype=np.uint8)
    require(bytes(raw[:4]) == b"GENO", "Bad Carrión GENO header")
    mat = raw[rlen_c:].reshape(n_c_snp, rlen_c)

    sel = np.array(row_indices, dtype=np.int64)
    b_idx = sel // 4
    b_shf = (6 - 2 * (sel % 4)).astype(np.uint8)

    # Extract mapped SNPs for selected individuals into (n_sel, n_2m) uint8, default 3=missing
    full = np.full((len(sel), n_2m), 3, dtype=np.uint8)
    chunk = 65536
    for k0 in range(0, len(src_arr), chunk):
        k1 = min(len(src_arr), k0 + chunk)
        sub = mat[src_arr[k0:k1]][:, b_idx]
        codes = (sub >> b_shf[None, :]) & 3  # (take, n_sel)
        full[:, dst_arr[k0:k1]] = codes.T

    # Pack each individual back to TGENO individual-major 2-bit bytes (4 SNPs per byte MSB-first)
    rlen_2m = (n_2m + 3) // 4
    pad = rlen_2m * 4 - n_2m
    out_bytes = {}
    for pos, orig_r in enumerate(row_indices):
        arr = full[pos]
        if pad:
            arr = np.concatenate([arr, np.full(pad, 3, dtype=np.uint8)])
        packed = ((arr[0::4] << 6) | (arr[1::4] << 4) | (arr[2::4] << 2) | arr[3::4]).astype(np.uint8)
        out_bytes[orig_r] = packed
    log(f"Decoded & packed {len(out_bytes)} Carrión individuals onto 2M grid in {monotonic()-t0:.1f}s")
    return out_bytes


def audit_cross_release_concordance(carrion_dir: Path, aadr_dir: Path, smap, out_dir: Path) -> None:
    """Directly compare overlapping Master IDs between Carrión 2026 and AADR v66.p1 (2M)."""
    c_ind = [l.split()[0] for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    c_by_mid = {cid.removesuffix("_enhanced"): (idx, cid) for idx, cid in enumerate(c_ind)}

    aadr_ind = {l.split()[0]: idx for idx, l in enumerate((aadr_dir / IND).open()) if l.strip()}
    aadr_rows, _ = load_anno_and_ind(aadr_dir)
    aadr_by_mid = {}
    for r in aadr_rows:
        gid, mid = r[0], r[2]
        if mid in c_by_mid and gid in aadr_ind and r[26].isdigit():
            prev = aadr_by_mid.get(mid)
            if prev is None or int(r[26]) > prev[0]:
                aadr_by_mid[mid] = (int(r[26]), gid, aadr_ind[gid])

    shared_mids = sorted(aadr_by_mid)
    if not shared_mids:
        write(out_dir / "cross_release_concordance.tsv", [], ["master_id", "carrion_id", "aadr_id", "shared_aut_snps", "exact_agree", "agree_rate", "tv_shared", "tv_agree_rate"])
        return

    c_rows = [c_by_mid[m][0] for m in shared_mids]
    c_packed = load_carrion_mapped_to_2m(carrion_dir, aadr_dir / SNP, c_rows)
    a_targets = [dict(source_row=aadr_by_mid[m][2], genetic_id=m) for m in shared_mids]
    a_packed = stream_aadr(aadr_dir / GENO, len(aadr_ind), sum(1 for _ in (aadr_dir / SNP).open()), a_targets)

    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    rows = []
    for m in shared_mids:
        c_dos = lut[c_packed[c_by_mid[m][0]]].ravel()[smap.idx]
        a_dos = lut[a_packed[m]].ravel()[smap.idx]
        ov = (c_dos != 3) & (a_dos != 3)
        n_ov = int(ov.sum())
        n_ag = int((c_dos[ov] == a_dos[ov]).sum())
        ov_tv = ov & smap.tv
        n_tv = int(ov_tv.sum())
        n_tv_ag = int((c_dos[ov_tv] == a_dos[ov_tv]).sum())
        rows.append(dict(
            master_id=m, carrion_id=c_by_mid[m][1], aadr_id=aadr_by_mid[m][1],
            shared_aut_snps=n_ov, exact_agree=n_ag,
            agree_rate=round(n_ag / max(1, n_ov), 6),
            tv_shared=n_tv, tv_agree_rate=round(n_tv_ag / max(1, n_tv), 6),
        ))
    write(out_dir / "cross_release_concordance.tsv", rows)
    log(f"Cross-release concordance checked on {len(rows)} overlapping Master IDs (min agree={min(r['agree_rate'] for r in rows):.4f})")


def identity_audit(pdict, dosage, smap, out_dir):
    keys = list(pdict)
    n = len(keys)
    fam = np.array([pdict[k]["family"] for k in keys])
    ii, jj = np.triu_indices(n, 1)
    different = fam[ii] != fam[jj]

    ratios, centers = [], []
    for c in range(1, 23):
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        d = np.zeros((n, n), dtype=np.float64)
        ov = np.zeros((n, n), dtype=np.float64)
        for start in range(lo, hi, 16384):
            stop = min(start + 16384, hi)
            x = np.stack([dosage[k][start:stop] for k in keys])
            m = (x != 3).astype(np.float32)
            g = np.where(x != 3, x * 0.5, 0.0).astype(np.float32)
            ov += m @ m.T
            d += (g @ m.T) + (m @ g.T) - 2.0 * (g @ g.T)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(ov[ii, jj] > 0, d[ii, jj] / ov[ii, jj], np.nan)
        center = float(np.nanmedian(rate[different]))
        centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        ratios.append(rate / center)

    stack = np.stack(ratios)
    observed = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan)
    high = np.full(len(ii), np.nan)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
    hold = (observed < 22) | (high <= 0.65)

    rows = []
    held_pairs = set()
    for idx_p, (a_i, b_i) in enumerate(zip(ii, jj)):
        a, b = sorted((keys[a_i], keys[b_i]))
        flag = bool(hold[idx_p])
        if flag:
            held_pairs.add((a, b))
        both_focal = pdict[a]["group"] == "focal" and pdict[b]["group"] == "focal"
        if flag or (both_focal and np.isfinite(high[idx_p]) and high[idx_p] <= 0.70):
            rows.append(dict(
                a=a, b=b, group_a=pdict[a]["group"], group_b=pdict[b]["group"],
                site_a=pdict[a]["site"], site_b=pdict[b]["site"],
                pub_a=pdict[a]["publication"], pub_b=pdict[b]["publication"],
                sex_a=pdict[a]["sex"], sex_b=pdict[b]["sex"],
                mt_a=pdict[a]["mt"], mt_b=pdict[b]["mt"],
                y_a=pdict[a]["y"], y_b=pdict[b]["y"],
                autosomes=int(observed[idx_p]),
                minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
                maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
                status="hold" if flag else "close_usable",
            ))
    write(
        out_dir / "identity.tsv",
        rows,
        ["a", "b", "group_a", "group_b", "site_a", "site_b", "pub_a", "pub_b",
         "sex_a", "sex_b", "mt_a", "mt_b", "y_a", "y_b", "autosomes", "minimum", "maximum", "status"],
    )
    write(out_dir / "identity_centers.tsv", centers)
    log(f"Identity audit complete: {len(held_pairs)} held pairs ({sum(1 for r in rows if r['status']=='hold')} logged, {sum(1 for r in rows if r['status']=='close_usable')} close_usable)")
    return held_pairs


def intersect_intervals(track_lists):
    by_chr = []
    for trs in track_lists:
        d = defaultdict(list)
        for tr in trs:
            d[tr["chrom"]].append((float(tr["start_cm"]), float(tr["end_cm"])))
        by_chr.append(d)
    common = []
    for c in range(1, 23):
        cur = by_chr[0].get(c, [])
        if not cur:
            continue
        for nxt_map in by_chr[1:]:
            nxt = nxt_map.get(c, [])
            merged = []
            for s1, e1 in cur:
                for s2, e2 in nxt:
                    lo, hi = max(s1, s2), min(e1, e2)
                    if hi - lo >= 12.0:
                        merged.append((lo, hi))
            cur = merged
            if not cur:
                break
        for lo, hi in cur:
            common.append((c, round(lo, 2), round(hi, 2), round(hi - lo, 2)))
    common.sort(key=lambda x: (-x[3], x[0], x[1]))
    return common


def run_fit(fit_name, sub_list, rel_map, held_pairs, pdict, raw_dict, snp_path, snp_sha, tmp, workers, out_dir):
    roster_tsv = tmp / f"roman_iberia_{fit_name}.tsv"
    write(roster_tsv, sub_list)
    npz_path = pack_npz(tmp / f"roman_iberia_{fit_name}.npz", sub_list, raw_dict, snp_sha)
    p = load_panel(roster_tsv, npz_path, snp_path)
    sums = moments(p)
    fit = cross_fit(sums)
    apply_quality(fit, p.rows)

    offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
    for a, b in held_pairs:
        if a in offsets and b in offsets:
            ia, ib = offsets[a], offsets[b]
            fit.reason[ia, ib] = fit.reason[ib, ia] = 6

    write(
        out_dir / f"{fit_name}_fit.tsv",
        [dict(fit=fit_name, people=len(p.rows), floor=p.floor, sites=len(p.hs), tv=int(p.tv.sum()), **q) for q in fit.quality],
    )

    data, _ = regional_fit(p, sums, fit, compiler(tmp))
    lookup = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True))}

    selected = []
    for (i, j), k in lookup.items():
        ma, mb = p.rows[i]["master_id"], p.rows[j]["master_id"]
        pk = tuple(sorted((ma, mb)))
        dist = km_dist(pdict[ma], pdict[mb])
        is_trig = (data["ratio"][0, k] <= 0.95) and (data["z"][0, k] >= 4.43) and (data["z"][1, k] >= 2.0)
        is_ctrl = pk in rel_map
        is_xsite_cand = (
            pdict[ma]["group"] == "focal" and pdict[mb]["group"] == "focal"
            and dist is not None and dist >= 10.0
            and data["z"][0, k] >= 3.5 and data["z"][1, k] >= 2.0
        )
        if is_trig or is_ctrl or is_xsite_cand:
            selected.append(k)

    log(f"  {fit_name}: running 20-seed stability (fwd & rev) on {len(selected)} selected pairs...")
    first_batch = execute(f"iberia_{fit_name}_fwd", p, fit, data, selected, PILOT_FILE, workers, reverse=False)
    replay_batch = execute(f"iberia_{fit_name}_rev", p, fit, data, selected, PILOT_FILE, workers, reverse=True)

    def as_int_or_na(v):
        return "NA" if str(v) in ("NA", "", "-") else int(v)

    pair_rows, win_rows = [], []
    for k, (rf, _, _, _), (rr, _, _, _) in zip(selected, first_batch, replay_batch, strict=True):
        check_schedule(rf, rr)
        i, j = int(data["i"][k]), int(data["j"][k])
        a, b = sorted((p.rows[i]["master_id"], p.rows[j]["master_id"]))
        pa, pb = pdict[a], pdict[b]
        dist = km_dist(pa, pb)
        dgap = date_gap(pa, pb)
        z_val, zt_val = float(data["z"][0, k]), float(data["z"][1, k])
        r_val, rt_val = float(data["ratio"][0, k]), float(data["ratio"][1, k])
        rank_z = int(1 + (data["z"][0] > z_val).sum())
        pv_f = as_int_or_na(rf["priority_votes"])
        pv_r = as_int_or_na(rr["priority_votes"])
        role = "focal" if (pa["group"] == "focal" and pb["group"] == "focal") else (
            "focal_x_ref" if ("focal" in (pa["group"], pb["group"])) else "ref"
        )
        pair_rows.append(dict(
            a=a, b=b, pair_role=role,
            group_a=pa["group"], group_b=pb["group"],
            site_a=pa["site"], site_b=pb["site"],
            km=dist if dist is not None else "NA",
            geography="cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown"),
            date_a=pa["date"], date_b=pb["date"], date_gap_yr=dgap,
            sex_a=pa["sex"], sex_b=pb["sex"],
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            recorded=rel_map.get((a, b), "-"),
            status="scored",
            overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
            ratio=round(r_val, 6), ratio_tv=round(rt_val, 6),
            z=round(z_val, 4), z_tv=round(zt_val, 4),
            rank_z=rank_z, total_scored_pairs=len(data["i"]),
            trigger=int(rf["trigger"]), original=rf["original"], joint=int(rf["joint"]),
            baseline=rf["baseline"],
            priority_votes_fwd=pv_f, priority_window_fwd=rf["priority_window"],
            density_votes_fwd=as_int_or_na(rf["density_votes"]),
            priority_votes_rev=pv_r, priority_window_rev=rr["priority_window"],
            evidence=rf["evidence"],
        ))
        pwin = rf["priority_window"]
        if pwin not in ("-", "NA", "") and isinstance(pv_f, int) and pv_f >= 11:
            wrec = window_audit(p, fit, data, k, pwin)
            wrec["pair_role"] = role
            wrec["geography"] = "cross_site" if (dist is not None and dist >= 10.0) else "within_site"
            wrec["priority_votes_fwd"] = pv_f
            wrec["priority_votes_rev"] = pv_r
            win_rows.append(wrec)

    sub_masters = {r["master_id"] for r in sub_list}
    seen_p = {(r["a"], r["b"]) for r in pair_rows}
    reasons_ext = REASONS + ("identity_hold",)
    for (a, b), deg in sorted(rel_map.items()):
        if a in sub_masters and b in sub_masters and (a, b) not in seen_p:
            i, j = offsets[a], offsets[b]
            pa, pb = pdict[a], pdict[b]
            role = "focal" if (pa["group"] == "focal" and pb["group"] == "focal") else (
                "focal_x_ref" if ("focal" in (pa["group"], pb["group"])) else "ref"
            )
            dist = km_dist(pa, pb)
            pair_rows.append(dict(
                a=a, b=b, pair_role=role, group_a=pa["group"], group_b=pb["group"],
                site_a=pa["site"], site_b=pb["site"],
                km=dist if dist is not None else "NA",
                geography="cross_site" if (dist is not None and dist >= 10.0) else "within_site",
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
                sex_a=pa["sex"], sex_b=pb["sex"], y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                recorded=deg, status=reasons_ext[int(fit.reason[i, j])],
                overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                ratio="NA", ratio_tv="NA", z="NA", z_tv="NA", rank_z="NA",
                total_scored_pairs=len(data["i"]), trigger="NA", original="NA", joint="NA", baseline="NA",
                priority_votes_fwd="NA", priority_window_fwd="NA", density_votes_fwd="NA",
                priority_votes_rev="NA", priority_window_rev="NA", evidence="NA",
            ))

    pair_rows.sort(key=lambda r: (
        -(1 if r["trigger"] == 1 else 0),
        -(1 if r["pair_role"] == "focal" else 0),
        -(float(r["z"]) if r["z"] != "NA" else -999.0),
        r["a"], r["b"],
    ))
    write(out_dir / f"{fit_name}_leads.tsv", pair_rows)
    if win_rows:
        write(out_dir / f"{fit_name}_windows.tsv", win_rows)
    else:
        write(
            out_dir / f"{fit_name}_windows.tsv", [],
            ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
             "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
             "pair_role", "geography", "priority_votes_fwd", "priority_votes_rev"],
        )
    f_trigs = [r for r in pair_rows if r["pair_role"] == "focal" and r["trigger"] == 1]
    f_repro = [r for r in f_trigs if r["joint"] == 1 and reproducible(r)]
    f_xsite = [r for r in f_trigs if r["geography"] == "cross_site"]
    f_ctrls = [r for r in pair_rows if r["pair_role"] == "focal" and r["recorded"] != "-"]
    log(f"  {fit_name}: n={len(p.rows)}, scored={len(data['i'])}, focal_trig={len(f_trigs)} (repro={len(f_repro)}, xsite={len(f_xsite)}), focal_ctrls_trig={sum(1 for r in f_ctrls if r['trigger']==1)}/{len(f_ctrls)}")
    return pair_rows, win_rows, p, fit, data


def run_distant_and_trios(pdict, dosage, is_single, smap, sub_classes, main_leads, p_main, fit_main, data_main, held_pairs, builder, tmp, out_dir):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_kinship import fit_trio, fit_unordered_trio
    from genetic_kinship.unordered import ORDERS
    from genetic_network.pedigrees.families import families as trio_families

    fams = trio_families()
    sc = {m: np.where(dosage[m] == 3, 2, dosage[m] // 2).astype(np.uint8) for m in pdict if is_single[m]}
    dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)
    offsets = {r["master_id"]: i for i, r in enumerate(p_main.rows)}

    trig_pairs = [(r["a"], r["b"]) for r in main_leads if r["pair_role"] == "focal" and r["trigger"] == 1]
    adj = defaultdict(set)
    for a, b in trig_pairs:
        adj[a].add(b); adj[b].add(a)

    visited, clusters = set(), []
    for node in sorted(adj):
        if node in visited:
            continue
        comp, stack = [], [node]
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u); comp.append(u); stack.extend(adj[u] - visited)
        clusters.append(sorted(comp))

    trig_set = {tuple(sorted(x)) for x in trig_pairs}
    lookup = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(data_main["i"], data_main["j"], strict=True))}

    triangles = set()
    for b_mid, nbrs in adj.items():
        for a, c in combinations(sorted(nbrs), 2):
            pk = tuple(sorted((a, c)))
            if pk not in trig_set and pk not in held_pairs:
                triangles.add(pk)

    nominated = {}
    for (i, j), k in lookup.items():
        a, b = sorted((p_main.rows[i]["master_id"], p_main.rows[j]["master_id"]))
        pk = (a, b)
        if pk in trig_set or pk in held_pairs:
            continue
        pa, pb = pdict[a], pdict[b]
        if pa["group"] != "focal" or pb["group"] != "focal":
            continue
        dist = km_dist(pa, pb)
        ov = int(fit_main.overlap[0, i, j])
        zv, ztv = float(data_main["z"][0, k]), float(data_main["z"][1, k])
        is_local = (dist is not None and dist < 10.0 and ov >= 100000 and zv >= 2.5 and ztv >= 2.0)
        is_tri = pk in triangles
        is_xsite = (dist is not None and dist >= 10.0 and zv >= 3.5 and ztv >= 2.0)
        if is_local or is_tri or is_xsite:
            nominated[pk] = dict(
                k=k, i=i, j=j, dist=dist, ov=ov, z=zv, z_tv=ztv,
                ratio=float(data_main["ratio"][0, k]), ratio_tv=float(data_main["ratio"][1, k]),
                local=int(is_local), triangle=int(is_tri), xsite=int(is_xsite),
            )

    in_any = {u for comp in clusters for u in comp} | {u for pk in nominated for u in pk}
    refs = sorted(
        [m for m in sc if pdict[m]["group"] == "focal" and m not in in_any],
        key=lambda m: (-int(pdict[m]["markers"]), m),
    )[:100]
    ones = sum((sc[m] == 1).astype(np.int16) for m in refs)
    zeros = sum((sc[m] == 0).astype(np.int16) for m in refs)

    # pedigree_model spans on all ordinary triggered pairs
    lib = pm.engine(tmp)
    g = pm.grid(smap)
    ts_map = SimpleNamespace(tv=~smap.tv, chrom=smap.chrom, cm=smap.cm)
    meas_rows = []
    for a, b in trig_pairs:
        if a not in sc or b not in sc:
            continue
        for mode, m_obj, tv_flag in (("all", smap, False), ("ts", ts_map, True), ("tv", smap, True)):
            obs = pm.observation(lib, m_obj, g, (ones, zeros), sc[a], sc[b], tv=tv_flag, gap=0.02)
            path, st = pm.infer(lib, g, obs.score, 10)
            parts = list(pm.segments(g, path))
            meas_rows.append(dict(
                a=a, b=b, site_a=pdict[a]["site"], site_b=pdict[b]["site"],
                mode=mode, refs=len(refs), markers=len(obs.idx), segments=len(parts), **st,
            ))
    write(out_dir / "pedigree_measures.tsv", meas_rows)

    # Cap nominations to top 40 (preserving all cross-site and top triangle/local nominations)
    nom_items = sorted(nominated.items(), key=lambda kv: (-kv[1]["xsite"], -kv[1]["z"]))[:40]
    dist_rows, dist_loco_rows, dist_sub_rows, dist_positive = [], [], [], []
    for (a, b), info in nom_items:
        if a not in sc or b not in sc:
            continue
        ia, ib = sorted((offsets[a], offsets[b]))
        fwd_tr = ungated_stage2_phmm(p_main, fit_main, ia, ib, reverse=False)
        rev_tr = ungated_stage2_phmm(p_main, fit_main, ia, ib, reverse=True)
        tracks = [
            [t for t in fwd_tr if t["mode"] == "all"],
            [t for t in fwd_tr if t["mode"] == "tv"],
            [t for t in rev_tr if t["mode"] == "all"],
            [t for t in rev_tr if t["mode"] == "tv"],
        ]
        common = intersect_intervals(tracks)
        longest_common = common[0][3] if common else 0.0
        common_str = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

        obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
        obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
        _, sa10 = pm.infer(lib, g, obs_a.score, 10)
        _, st6 = pm.infer(lib, g, obs_t.score, 6)
        _, st4 = pm.infer(lib, g, obs_t.score, 4)

        res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
        ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
        bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

        loco_all_same, loco_tv_same = "NA", "NA"
        if longest_common >= 12.0 or (lra >= 15.0 and lrt >= 8.0) or info["xsite"]:
            if longest_common >= 12.0 or (lra >= 15.0 and lrt >= 8.0):
                dist_positive.append((a, b))
            la_cnt, lt_cnt = 0, 0
            for omit in range(1, 23):
                r_o = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros, exclude=(omit,))
                boa = max(r_o["all"][1], key=r_o["all"][1].get)
                bot = max(r_o["tv"][1], key=r_o["tv"][1].get)
                la_cnt += int(boa == ba); lt_cnt += int(bot == bt)
                for mk, bm, scs in (("all", boa, r_o["all"][1]), ("tv", bot, r_o["tv"][1])):
                    dist_loco_rows.append(dict(
                        a=a, b=b, omitted_chr=omit, markers=mk, best_model=bm,
                        lr_best=round(scs[bm], 4), lr_onlyAB_3=round(scs["onlyAB_3"], 4), lr_onlyAB_4=round(scs["onlyAB_4"], 4),
                    ))
            loco_all_same, loco_tv_same = la_cnt, lt_cnt
            dist_sub_rows.extend(substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, np.ones(len(smap.chrom), bool), "genome"))
            if common:
                cmask = np.zeros(len(smap.chrom), bool)
                for c, s_cm, e_cm, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                dist_sub_rows.extend(substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, cmask, "common_4way"))

        pa, pb = pdict[a], pdict[b]
        dist_rows.append(dict(
            a=a, b=b, site_a=pa["site"], site_b=pb["site"],
            km=info["dist"] if info["dist"] is not None else "NA",
            date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
            local_nom=info["local"], triangle_nom=info["triangle"], xsite_nom=info["xsite"],
            overlap=info["ov"], ratio=round(info["ratio"], 6), ratio_tv=round(info["ratio_tv"], 6),
            z=round(info["z"], 4), z_tv=round(info["z_tv"], 4),
            common_4way_longest_cm=longest_common, common_4way_intervals=common_str,
            pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"], pm_tv_c4_total12=st4["total12"],
            gk_all_best=ba, gk_all_llr=round(lra, 4), gk_tv_best=bt, gk_tv_llr=round(lrt, 4),
            loco_all_same=loco_all_same, loco_tv_same=loco_tv_same,
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            assess_a=pa["assessment"], assess_b=pb["assessment"],
        ))
    dist_rows.sort(key=lambda r: (-r["xsite_nom"], -r["common_4way_longest_cm"], -r["gk_tv_llr"], r["a"], r["b"]))
    write(
        out_dir / "distant_leads.tsv", dist_rows,
        ["a", "b", "site_a", "site_b", "km", "date_a", "date_b", "date_gap_yr", "local_nom", "triangle_nom", "xsite_nom",
         "overlap", "ratio", "ratio_tv", "z", "z_tv", "common_4way_longest_cm", "common_4way_intervals",
         "pm_all_c10_total12", "pm_tv_c6_total12", "pm_tv_c4_total12", "gk_all_best", "gk_all_llr",
         "gk_tv_best", "gk_tv_llr", "loco_all_same", "loco_tv_same", "y_a", "y_b", "mt_a", "mt_b", "assess_a", "assess_b"],
    )
    write(
        out_dir / "distant_loco.tsv", dist_loco_rows,
        ["a", "b", "omitted_chr", "markers", "best_model", "lr_best", "lr_onlyAB_3", "lr_onlyAB_4"],
    )
    write(
        out_dir / "distant_substitutions.tsv", dist_sub_rows,
        ["a", "b", "region", "sub_class", "is_tv", "sites", "mis_obs", "mis_exp", "ratio", "d00", "d11", "both_alleles"],
    )

    # Connected clusters + unordered 152-history joint trios (capped at 6 trios per cluster to keep runtime tight)
    adj_aug = defaultdict(set)
    for a, b in trig_pairs + dist_positive:
        adj_aug[a].add(b); adj_aug[b].add(a)
    vis2, aug_clusters = set(), []
    for node in sorted(adj_aug):
        if node in vis2:
            continue
        comp, stack = [], [node]
        while stack:
            u = stack.pop()
            if u in vis2:
                continue
            vis2.add(u); comp.append(u); stack.extend(adj_aug[u] - vis2)
        aug_clusters.append(sorted(comp))

    ord_comp_sets = {tuple(c) for c in clusters}
    cluster_rows, trio_rows, centre_rows = [], [], []
    triples_done = set()
    for cid, comp in enumerate(aug_clusters, 1):
        sites = sorted({pdict[u]["site"] for u in comp})
        is_ord = int(tuple(comp) in ord_comp_sets)
        cid_str = f"IB_C{cid:02d}"
        cluster_rows.append(dict(
            cluster_id=cid_str, source="ordinary" if is_ord else "augmented_with_distant",
            size=len(comp), sites=";".join(sites), cross_site=int(len(sites) > 1), members=",".join(comp),
        ))
        sc_comp = [u for u in comp if u in sc]
        if len(sc_comp) >= 3:
            # Prefer highest-coverage members for large clusters (like 18-person Lucena family)
            sc_comp_top = sorted(sc_comp, key=lambda u: -int(pdict[u]["markers"]))[:5]
            for a, b, c in list(combinations(sorted(sc_comp_top), 3))[:6]:
                tk = (a, b, c)
                if tk in triples_done:
                    continue
                triples_done.add(tk)
                data = dict(
                    chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                    ones=ones, zeros=zeros,
                    calls=np.column_stack([sc[a], sc[b], sc[c]]),
                    tv=smap.tv,
                )
                fitted, _ = fit_unordered_trio(data, [a, b, c])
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
                        cluster_id=cid_str, members=f"{a},{b},{c}",
                        sites=";".join(sorted({pdict[u]["site"] for u in (a, b, c)})),
                        markers=mode, sites_n=grp[0]["sites"], refs=len(refs),
                        peak_ll=round(peak, 4),
                        top_templates=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in best),
                        n_within_2ll=len(close),
                        centres_within_2ll=",".join(centres_w2),
                        within_2ll_models=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in close[:8]),
                        gain_over_single_pair=round(peak - best_one["log_ratio"], 4),
                    ))
                    for ord_k in ORDERS:
                        cands = [(name.split("/")[1], s["log_ratio"]) for s in grp
                                 for name in s["aliases"].split(",") if name.startswith(ord_k + "/")]
                        ctop = max(v for _, v in cands)
                        aid, bid, cid_n = [sorted((a, b, c))[ord(ch) - 65] for ch in ord_k]
                        cnear = sorted(name for name, v in cands if ctop - v <= 2.0)
                        centre_rows.append(dict(
                            cluster_id=cid_str, members=f"{a},{b},{c}", markers=mode,
                            order=ord_k, a=aid, b=bid, c=cid_n,
                            peak_ll=round(ctop, 4), loss_from_global=round(peak - ctop, 4),
                            n_within_2ll=len(cnear), histories=",".join(cnear[:8]),
                        ))

    write(out_dir / "clusters.tsv", cluster_rows, ["cluster_id", "source", "size", "sites", "cross_site", "members"])
    write(
        out_dir / "trios.tsv", trio_rows,
        ["cluster_id", "members", "sites", "markers", "sites_n", "refs", "peak_ll", "top_templates",
         "n_within_2ll", "centres_within_2ll", "within_2ll_models", "gain_over_single_pair"],
    )
    write(
        out_dir / "trio_centres.tsv", centre_rows,
        ["cluster_id", "members", "markers", "order", "a", "b", "c", "peak_ll", "loss_from_global", "n_within_2ll", "histories"],
    )
    log(f"Distant & trios complete: nom={len(dist_rows)} (positive_4way={len(dist_positive)}), clusters={len(cluster_rows)}, trio_rows={len(trio_rows)}")


def export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, builder, out_dir):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {(r["a"], r["b"]): r for r in main_wins if r["pair_role"] == "focal"}
    held_focal = {(a, b) for (a, b) in held_pairs if a in focal_dict and b in focal_dict}
    held_people = {u for pair in held_focal for u in pair}

    rows = [dict(
        kind="panel", schema=1, name="Roman and Visigothic Iberia", min_cm="4", build="GRCh37",
        toolkit=DISCOVERY_PIN, inputs=digest(out_dir / "inputs.tsv"),
        measurements=digest(out_dir / "main_leads.tsv"), protocol="study32-roman-iberia-22-autosomes-12cm-v1",
    )]
    for m, p in sorted(focal_dict.items()):
        if m in SHARED_JEWISH_REVIEW:
            review_str = SHARED_JEWISH_REVIEW[m]
        else:
            review = [] if p["assessment"] == "Pass" else [p["assessment"]]
            if p["warnings"] not in ("", ".."):
                review.append("archive warning" if p["source_dataset"] == "AADR_v66p1" else p["warnings"])
            if m in held_people:
                review.append("identity hold on pairwise check")
            review_str = ", ".join(review) or "none"
        rows.append(dict(
            kind="person", id=p["genetic_id"], master_id=m, date=p["date"], mean_ce=p["mean_ce"],
            site=p["locality"], assay=p["assay"], archive_assessment=p["assessment"],
            review=review_str, root=True, reserved=False,
        ))

    links = []
    for r in main_leads:
        if r["pair_role"] != "focal":
            continue
        pk = (r["a"], r["b"])
        if pk in held_focal or pk not in win_by_pair:
            continue
        w = win_by_pair[pk]
        if (
            r["trigger"] == 1 and r["joint"] == 1 and reproducible(r)
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) == 0
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=focal_dict[r["a"]]["genetic_id"],
                b=focal_dict[r["b"]]["genetic_id"],
                ref=f"main_windows.tsv/{r['a']}/{r['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = out_dir / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(focal_dict), "Study 32 Panel.read check")

    ev_rows = [
        dict(
            kind="birth",
            release=panel.digest,
            person=p["genetic_id"],
            early=int(p["early"]) - 100,
            late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"),
            source=f"{p['source_dataset']} burial range with age 0 to 100",
        )
        for _m, p in sorted(focal_dict.items())
    ]
    lead_by_gids = {
        (focal_dict[r["a"]]["genetic_id"], focal_dict[r["b"]]["genetic_id"]): r
        for r in main_leads if r["pair_role"] == "focal"
    }
    seen_arms = set()
    for lk in links:
        lr = lead_by_gids.get((lk["a"], lk["b"])) or lead_by_gids.get((lk["b"], lk["a"]))
        seen_arms.add(tuple(sorted((lk["a"], lk["b"]))))
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=lk["a"],
            b=lk["b"],
            evidence="recorded" if lr["recorded"] != "-" else "screen_segment",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(lr["overlap"]),
            source=("Published " + lr["recorded"]) if lr["recorded"] != "-" else "Study 32 Roman Iberia adaptive + 20-seed stability",
        ))
    for (a, b), deg in sorted(rel_map.items()):
        if a not in focal_dict or b not in focal_dict:
            continue
        ga, gb = focal_dict[a]["genetic_id"], focal_dict[b]["genetic_id"]
        pk = tuple(sorted((ga, gb)))
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        lr = lead_by_gids.get((ga, gb)) or lead_by_gids.get((gb, ga))
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=ga,
            b=gb,
            evidence="hold" if (a, b) in held_focal else "recorded",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
            source="Identity hold on 22-autosome duplicate check" if (a, b) in held_focal else ("Published " + deg),
        ))
    for a, b in sorted(held_focal):
        ga, gb = focal_dict[a]["genetic_id"], focal_dict[b]["genetic_id"]
        pk = tuple(sorted((ga, gb)))
        if pk in seen_arms:
            continue
        seen_arms.add(pk)
        ev_rows.append(dict(
            kind="arm",
            release=panel.digest,
            a=ga,
            b=gb,
            evidence="hold",
            parent="unknown",
            copy="unknown",
            detection=None,
            markers=0,
            source="Identity hold on 22-autosome duplicate check",
        ))
    ev_path = out_dir / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")
    log(f"Exported panel.jsonl (digest={panel.digest}, people={len(reloaded.people)}, links={len(links)}, arms={len(seen_arms)})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, default=None)
    ap.add_argument("--carrion-dir", type=Path, default=None)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--export-only", action="store_true", help="Re-export panel.jsonl and evidence.jsonl from saved TSVs")
    args = ap.parse_args()

    t0 = monotonic()
    people_list = read(OUT / "people.tsv")
    pdict = {r["master_id"]: r for r in people_list}
    rel_map = {tuple(sorted((r["a"], r["b"]))): r["archive_relation"] for r in read(OUT / "relationships.tsv")}

    if args.export_only:
        focal_dict = {r["master_id"]: r for r in people_list if r["group"] == "focal"}
        held_pairs = {tuple(sorted((r["a"], r["b"]))) for r in read(OUT / "identity.tsv") if r["status"] == "hold"}
        main_leads = read(OUT / "main_leads.tsv")
        for r in main_leads:
            for k in ("trigger", "joint", "date_gap_yr", "overlap"):
                if r[k] not in ("NA", "", "-"):
                    r[k] = int(r[k])
            for k in ("priority_votes_fwd", "priority_votes_rev"):
                if r[k] not in ("NA", "", "-"):
                    r[k] = int(r[k])
        main_wins = read(OUT / "main_windows.tsv")
        export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, args.builder, OUT)
        return

    require(args.aadr_dir is not None and args.carrion_dir is not None, "Need --aadr-dir and --carrion-dir")

    snp_path = args.aadr_dir / SNP
    snp_sha = digest(snp_path)
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)

    # 1. Cross-release genotype concordance audit on overlapping Master IDs
    audit_cross_release_concordance(args.carrion_dir, args.aadr_dir, smap, OUT)

    # 2. Load unified packed genotypes onto AADR 2M grid (Carrión + AADR v66.p1)
    carrion_rows = [int(r["source_row"]) for r in people_list if r["source_dataset"] == "CarrionCell2026"]
    c_packed_by_row = load_carrion_mapped_to_2m(args.carrion_dir, snp_path, carrion_rows)

    aadr_n_ind = sum(1 for l in (args.aadr_dir / IND).open() if l.strip())
    aadr_n_snp = sum(1 for _ in snp_path.open())
    aadr_targets = [
        dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"])
        for r in people_list if r["source_dataset"] == "AADR_v66p1"
    ]
    a_packed = stream_aadr(args.aadr_dir / GENO, aadr_n_ind, aadr_n_snp, aadr_targets)

    raw_dict = {}
    for r in people_list:
        gid = r["genetic_id"]
        if r["source_dataset"] == "CarrionCell2026":
            raw_dict[gid] = c_packed_by_row[int(r["source_row"])]
        else:
            raw_dict[gid] = a_packed[gid]

    dosage, is_single = decode_calls(raw_dict, pdict, smap)
    log(f"Decoded {len(dosage)} unified individuals ({sum(is_single.values())} single-allele)")

    # 3. 22-autosome identity / duplicate-skeleton audit
    held_pairs = identity_audit(pdict, dosage, smap, OUT)

    # 4. Run primary (focal + Med refs) and focal_only sensitivity adaptive fits
    focal_list = [r for r in people_list if r["group"] == "focal"]
    focal_dict = {r["master_id"]: r for r in focal_list}
    summary_rows = []
    with TemporaryDirectory(prefix="study32_iberia_") as td:
        tmp = Path(td)
        main_leads, main_wins, p_main, fit_main, data_main = run_fit(
            "main", people_list, rel_map, held_pairs, pdict, raw_dict, snp_path, snp_sha, tmp, args.workers, OUT,
        )
        fo_leads, _fo_wins, _p_fo, _fit_fo, _data_fo = run_fit(
            "focal_only", focal_list, rel_map, held_pairs, pdict, raw_dict, snp_path, snp_sha, tmp, args.workers, OUT,
        )
        for fname, slist, leads in [("main", people_list, main_leads), ("focal_only", focal_list, fo_leads)]:
            f_trigs = [r for r in leads if r["pair_role"] == "focal" and r["trigger"] == 1]
            f_repro = [r for r in f_trigs if r["joint"] == 1 and reproducible(r)]
            f_xsite = [r for r in f_trigs if r["geography"] == "cross_site"]
            f_ctrls = [r for r in leads if r["pair_role"] == "focal" and r["recorded"] != "-"]
            summary_rows.append(dict(
                fit=fname, people=len(slist), focal_people=len(focal_list),
                focal_triggered=len(f_trigs), focal_reproducible=len(f_repro),
                focal_within_site=len(f_trigs) - len(f_xsite), focal_cross_site=len(f_xsite),
                focal_controls=len(f_ctrls),
                focal_controls_triggered=sum(1 for r in f_ctrls if r["trigger"] == 1),
                focal_controls_reproducible=sum(1 for r in f_ctrls if r["trigger"] == 1 and r["joint"] == 1 and reproducible(r)),
            ))
        write(OUT / "summary.tsv", summary_rows)
        run_distant_and_trios(
            pdict, dosage, is_single, smap, sub_classes, main_leads, p_main, fit_main, data_main, held_pairs, args.builder, tmp, OUT,
        )
        export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, args.builder, OUT)

    log(f"Study 32 score.py complete in {monotonic()-t0:.1f}s")


if __name__ == "__main__":
    main()
