#!/usr/bin/env python3
"""Compute-host kinship scorer for Study 44 (44_medieval_mediterranean):
Runs 03_adaptive_kinship + Genetic Kinship 0.2.1 on public AADR v66.p1 High and Late
Medieval Mediterranean burials (1001-1850 CE, n=170 focal), read-only seam anchors
(n=118: 750-1000 CE Mediterranean + 14 post-1000 CE already-owned burials), and balanced
Roman/Late Antique Mediterranean background references (n=56):
  1. 22-autosome identity / duplicate-skeleton audit across all 344 scored individuals.
  2. Primary (main: all groups) and focal_only (focal + seam_anchor) adaptive kinship fits,
     20-seed marker-priority stability (fwd + rev schedule replay), and window audits.
  3. Dedicated transversion-only audit across all pairs involving the 16 untreated (ds.minus)
     focal burials (Sidon, Apulia, Kalehöyük, Boğazköy) so C->T damage neither creates false
     positives nor masks real kinship.
  4. Scoped distant-kinship review (cross-site >=10 km z>=3.5 & z_tv>=2.0, within-site <10 km
     ov>=100k z>=2.5 & z_tv>=2.0, open triangles, ds.minus TV leads, and relaxed cross-site
     4-way probe z>=2.5 & z_tv>=1.8): 4-way Stage-2 pHMM, pedigree_model, Genetic Kinship
     pairwise ladder + 22-chr LOCO + 6-class substitution audit.
  5. Unordered 152-history joint trios (fit_unordered_trio) across connected >=3-person clusters.
  6. Standalone registry-compatible panel.jsonl (min_cm="4") and evidence.jsonl for focal burials.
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

from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, require
from prepare import stream_aadr
from adaptive import REASONS, apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz, window_audit
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit, ungated_stage2_phmm

DISCOVERY_PIN = "0637720e435975df403f67cc867c44dfdbbb00c0"
SEX_MAP = {"U": "?", "F": "F", "M": "M", "U (XXY)": "?", "M (XYY)": "?"}
CORE_GROUPS = {"focal", "seam_anchor"}
# Arm-free overlap with jewish.jsonl (keep identical review text)
JEWISH_REVIEW_MAP = {"I20571": "none"}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def km_dist(pa, pb):
    for r in (pa, pb):
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            return None
    x1, y1 = math.radians(float(pa["lat"])), math.radians(float(pa["lon"]))
    x2, y2 = math.radians(float(pb["lat"])), math.radians(float(pb["lon"]))
    h = math.sin((x1 - x2) / 2) ** 2 + math.cos(x1) * math.cos(x2) * math.sin((y1 - y2) / 2) ** 2
    return round(12742.0 * math.asin(min(1.0, math.sqrt(h))), 2)


def date_gap(pa, pb):
    return max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))


def pair_role_of(pa, pb):
    ga, gb = pa["group"], pb["group"]
    if ga == "focal" and gb == "focal":
        return "focal"
    if {ga, gb} == {"focal", "seam_anchor"}:
        return "focal_x_seam"
    if ga == "seam_anchor" and gb == "seam_anchor":
        return "seam_anchor"
    if ga in CORE_GROUPS or gb in CORE_GROUPS:
        return "focal_x_ref"
    return "ref"


def verify_inputs(archive: Path) -> None:
    for r in read(OUT / "inputs.tsv"):
        if r["input_id"] in (ANNO, IND, SNP, GENO):
            p = archive / r["input_id"]
            require(p.stat().st_size == int(r["size_bytes"]), "Size mismatch " + r["input_id"])
            require(digest(p) == r["sha256"], "SHA-256 mismatch " + r["input_id"])
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")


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
    med = np.full(len(ii), np.nan)
    high = np.full(len(ii), np.nan)
    n_le65 = np.zeros(len(ii), dtype=int)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        med[has_any] = np.nanmedian(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
        n_le65[has_any] = np.nansum(stack[:, has_any] <= 0.65, axis=0)
    hold = (observed < 22) | (high <= 0.65) | ((observed == 22) & (med <= 0.58) & (n_le65 >= 20))

    rows = []
    held_pairs = set()
    for idx_p, (a_i, b_i) in enumerate(zip(ii, jj)):
        a, b = sorted((keys[a_i], keys[b_i]))
        flag = bool(hold[idx_p])
        if flag:
            held_pairs.add((a, b))
        both_core = pdict[a]["group"] in CORE_GROUPS and pdict[b]["group"] in CORE_GROUPS
        if flag or (both_core and np.isfinite(high[idx_p]) and high[idx_p] <= 0.70):
            rows.append(dict(
                a=a, b=b, group_a=pdict[a]["group"], group_b=pdict[b]["group"],
                site_a=pdict[a]["site"], site_b=pdict[b]["site"],
                pub_a=pdict[a]["publication"], pub_b=pdict[b]["publication"],
                sex_a=pdict[a]["sex"], sex_b=pdict[b]["sex"],
                mt_a=pdict[a]["mt"], mt_b=pdict[b]["mt"],
                y_a=pdict[a]["y"], y_b=pdict[b]["y"],
                autosomes=int(observed[idx_p]),
                minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
                median=round(float(med[idx_p]), 6) if np.isfinite(med[idx_p]) else "NA",
                maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
                n_le65=int(n_le65[idx_p]),
                status="hold" if flag else "close_usable",
            ))
    write(
        out_dir / "identity.tsv",
        rows,
        ["a", "b", "group_a", "group_b", "site_a", "site_b", "pub_a", "pub_b",
         "sex_a", "sex_b", "mt_a", "mt_b", "y_a", "y_b", "autosomes", "minimum", "median", "maximum", "n_le65", "status"],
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
    roster_tsv = tmp / f"med_med_{fit_name}.tsv"
    write(roster_tsv, sub_list)
    npz_path = pack_npz(tmp / f"med_med_{fit_name}.npz", sub_list, raw_dict, snp_sha)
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
    ds_minus_tv_rows = []
    for (i, j), k in lookup.items():
        ma, mb = p.rows[i]["master_id"], p.rows[j]["master_id"]
        pk = tuple(sorted((ma, mb)))
        pa, pb = pdict[ma], pdict[mb]
        role = pair_role_of(pa, pb)
        dist = km_dist(pa, pb)
        is_trig = (data["ratio"][0, k] <= 0.95) and (data["z"][0, k] >= 4.43) and (data["z"][1, k] >= 2.0)
        is_ctrl = pk in rel_map
        is_xsite_cand = (
            role in ("focal", "focal_x_seam")
            and dist is not None and dist >= 10.0
            and data["z"][0, k] >= 3.5 and data["z"][1, k] >= 2.0
        )
        # Dedicated transversion-only trigger check for pairs involving untreated (ds.minus) focal burials
        has_ds_minus = (int(pa["ds_minus"]) == 1 and pa["group"] == "focal") or (int(pb["ds_minus"]) == 1 and pb["group"] == "focal")
        is_ds_tv_cand = False
        if fit_name == "main" and has_ds_minus and role in ("focal", "focal_x_seam"):
            ztv = float(data["z"][1, k])
            rtv = float(data["ratio"][1, k])
            if (dist is not None and dist < 10.0 and ztv >= 2.5) or ztv >= 3.0:
                ds_minus_tv_rows.append(dict(
                    a=pk[0], b=pk[1], pair_role=role,
                    ds_minus_a=pa["ds_minus"], ds_minus_b=pb["ds_minus"],
                    site_a=pa["site"], site_b=pb["site"],
                    country_a=pa["country"], country_b=pb["country"],
                    km=dist if dist is not None else "NA",
                    geography="cross_site" if (dist is not None and dist >= 10.0) else "within_site",
                    overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                    ratio=round(float(data["ratio"][0, k]), 6),
                    ratio_tv=round(rtv, 6),
                    z=round(float(data["z"][0, k]), 4),
                    z_tv=round(ztv, 4),
                    tv_trigger=int(rtv <= 0.95 and ztv >= 4.43),
                ))
            if rtv <= 0.95 and ztv >= 4.43:
                is_ds_tv_cand = True

        if is_trig or is_ctrl or is_xsite_cand or is_ds_tv_cand:
            selected.append(k)

    if fit_name == "main":
        ds_minus_tv_rows.sort(key=lambda r: (-r["tv_trigger"], -r["z_tv"], r["a"], r["b"]))
        write(
            out_dir / "ds_minus_tv_screen.tsv", ds_minus_tv_rows,
            ["a", "b", "pair_role", "ds_minus_a", "ds_minus_b", "site_a", "site_b", "country_a", "country_b",
             "km", "geography", "overlap", "tv", "ratio", "ratio_tv", "z", "z_tv", "tv_trigger"],
        )
        log(f"  ds_minus TV audit: {len(ds_minus_tv_rows)} pairs logged (tv_trigger={sum(r['tv_trigger'] for r in ds_minus_tv_rows)})")

    log(f"  {fit_name}: running 20-seed stability (fwd & rev) on {len(selected)} selected pairs...")
    first_batch = execute(f"mm_{fit_name}_fwd", p, fit, data, selected, PILOT_FILE, workers, reverse=False)
    replay_batch = execute(f"mm_{fit_name}_rev", p, fit, data, selected, PILOT_FILE, workers, reverse=True)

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
        role = pair_role_of(pa, pb)
        pair_rows.append(dict(
            a=a, b=b, pair_role=role,
            group_a=pa["group"], group_b=pb["group"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            pub_a=pa["publication"], pub_b=pb["publication"],
            cross_pub=int(pa["publication"] != pb["publication"]),
            km=dist if dist is not None else "NA",
            geography="cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown"),
            date_a=pa["date"], date_b=pb["date"], date_gap_yr=dgap,
            sex_a=pa["sex"], sex_b=pb["sex"],
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            ds_minus_pair=int(int(pa["ds_minus"]) == 1 or int(pb["ds_minus"]) == 1),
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
            role = pair_role_of(pa, pb)
            dist = km_dist(pa, pb)
            pair_rows.append(dict(
                a=a, b=b, pair_role=role, group_a=pa["group"], group_b=pb["group"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                km=dist if dist is not None else "NA",
                geography="cross_site" if (dist is not None and dist >= 10.0) else "within_site",
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
                sex_a=pa["sex"], sex_b=pb["sex"], y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                ds_minus_pair=int(int(pa["ds_minus"]) == 1 or int(pb["ds_minus"]) == 1),
                recorded=deg, status=reasons_ext[int(fit.reason[i, j])],
                overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                ratio="NA", ratio_tv="NA", z="NA", z_tv="NA", rank_z="NA",
                total_scored_pairs=len(data["i"]), trigger="NA", original="NA", joint="NA", baseline="NA",
                priority_votes_fwd="NA", priority_window_fwd="NA", density_votes_fwd="NA",
                priority_votes_rev="NA", priority_window_rev="NA", evidence="NA",
            ))

    pair_rows.sort(key=lambda r: (
        -(1 if r["trigger"] == 1 else 0),
        -(1 if r["pair_role"] in ("focal", "focal_x_seam") else 0),
        -(1 if r["geography"] == "cross_site" else 0),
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
    s_trigs = [r for r in pair_rows if r["pair_role"] == "focal_x_seam" and r["trigger"] == 1]
    f_ctrls = [r for r in pair_rows if r["pair_role"] == "focal" and r["recorded"] != "-"]
    s_ctrls = [r for r in pair_rows if r["pair_role"] == "focal_x_seam" and r["recorded"] != "-"]
    log(
        f"  {fit_name}: n={len(p.rows)}, scored={len(data['i'])}, focal_trig={len(f_trigs)} "
        f"(repro={len(f_repro)}, xsite={len(f_xsite)}), focal_x_seam_trig={len(s_trigs)}, "
        f"focal_ctrls_trig={sum(1 for r in f_ctrls if r['trigger']==1)}/{len(f_ctrls)}, "
        f"seam_ctrls_trig={sum(1 for r in s_ctrls if r['trigger']==1)}/{len(s_ctrls)}"
    )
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

    trig_pairs = [
        (r["a"], r["b"]) for r in main_leads
        if r["pair_role"] in ("focal", "focal_x_seam") and r["trigger"] == 1
    ]
    adj = defaultdict(set)
    for a, b in trig_pairs:
        if pdict[a]["group"] in CORE_GROUPS and pdict[b]["group"] in CORE_GROUPS:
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
    for _b_mid, nbrs in adj.items():
        for a, c in combinations(sorted(nbrs), 2):
            pk = tuple(sorted((a, c)))
            if pk not in trig_set and pk not in held_pairs:
                triangles.add(pk)

    nominated = {}
    relaxed_xsite = []
    for (i, j), k in lookup.items():
        a, b = sorted((p_main.rows[i]["master_id"], p_main.rows[j]["master_id"]))
        pk = (a, b)
        if pk in trig_set or pk in held_pairs:
            continue
        pa, pb = pdict[a], pdict[b]
        role = pair_role_of(pa, pb)
        if role not in ("focal", "focal_x_seam"):
            continue
        dist = km_dist(pa, pb)
        ov = int(fit_main.overlap[0, i, j])
        zv, ztv = float(data_main["z"][0, k]), float(data_main["z"][1, k])
        has_ds_minus = int(pa["ds_minus"]) == 1 or int(pb["ds_minus"]) == 1
        is_local = (dist is not None and dist < 10.0 and ov >= 100000 and zv >= 2.5 and ztv >= 2.0)
        is_tri = pk in triangles
        is_xsite = (dist is not None and dist >= 10.0 and zv >= 3.5 and ztv >= 2.0)
        is_ds_tv = has_ds_minus and ((dist is not None and dist < 10.0 and ztv >= 2.5) or ztv >= 3.5)
        if is_local or is_tri or is_xsite or is_ds_tv:
            nominated[pk] = dict(
                k=k, i=i, j=j, dist=dist, ov=ov, z=zv, z_tv=ztv, role=role,
                ratio=float(data_main["ratio"][0, k]), ratio_tv=float(data_main["ratio"][1, k]),
                local=int(is_local or (is_ds_tv and dist is not None and dist < 10.0)),
                triangle=int(is_tri),
                xsite=int(is_xsite or (is_ds_tv and dist is not None and dist >= 10.0)),
            )
        elif dist is not None and dist >= 10.0 and zv >= 2.5 and ztv >= 1.8:
            relaxed_xsite.append((pk, i, j, dist, ov, zv, ztv, role, float(data_main["ratio"][0, k]), float(data_main["ratio"][1, k])))

    # Auxiliary relaxed cross-site 4-way pHMM probe (z>=2.5, z_tv>=1.8)
    relaxed_hits = []
    for pk, i, j, dist, ov, zv, ztv, role, rv, rtv in sorted(relaxed_xsite, key=lambda x: -x[5])[:80]:
        a, b = pk
        if a not in sc or b not in sc:
            continue
        ia, ib = sorted((offsets[a], offsets[b]))
        fwd_tr = ungated_stage2_phmm(p_main, fit_main, ia, ib, reverse=False)
        rev_tr = ungated_stage2_phmm(p_main, fit_main, ia, ib, reverse=True)
        common = intersect_intervals([
            [t for t in fwd_tr if t["mode"] == "all"],
            [t for t in fwd_tr if t["mode"] == "tv"],
            [t for t in rev_tr if t["mode"] == "all"],
            [t for t in rev_tr if t["mode"] == "tv"],
        ])
        if common:
            relaxed_hits.append((pk, common))
            nominated[pk] = dict(
                k=lookup[(i, j)], i=i, j=j, dist=dist, ov=ov, z=zv, z_tv=ztv, role=role,
                ratio=rv, ratio_tv=rtv, local=0, triangle=0, xsite=1,
            )
    log(f"  Relaxed cross-site probe (z>=2.5, z_tv>=1.8): checked {min(len(relaxed_xsite), 80)}/{len(relaxed_xsite)}, hits>=12cM_4way={len(relaxed_hits)}")

    in_any = {u for comp in clusters for u in comp} | {u for pk in nominated for u in pk}
    refs = sorted(
        [m for m in sc if pdict[m]["group"] == "focal" and int(pdict[m]["ds_minus"]) == 0 and m not in in_any],
        key=lambda m: (-int(pdict[m]["markers"]), m),
    )[:100]
    ones = sum((sc[m] == 1).astype(np.int16) for m in refs)
    zeros = sum((sc[m] == 0).astype(np.int16) for m in refs)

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

    nom_items = sorted(nominated.items(), key=lambda kv: (-kv[1]["xsite"], -kv[1]["triangle"], -kv[1]["z"]))[:80]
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
            a=a, b=b, pair_role=info["role"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            pub_a=pa["publication"], pub_b=pb["publication"],
            cross_pub=int(pa["publication"] != pb["publication"]),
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
        ["a", "b", "pair_role", "country_a", "country_b", "site_a", "site_b", "pub_a", "pub_b", "cross_pub",
         "km", "date_a", "date_b", "date_gap_yr", "local_nom", "triangle_nom", "xsite_nom",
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

    adj_aug = defaultdict(set)
    for a, b in trig_pairs + dist_positive:
        if pdict[a]["group"] in CORE_GROUPS and pdict[b]["group"] in CORE_GROUPS:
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
        cid_str = f"MM_C{cid:02d}"
        cluster_rows.append(dict(
            cluster_id=cid_str, source="ordinary" if is_ord else "augmented_with_distant",
            size=len(comp), sites=";".join(sites), cross_site=int(len(sites) > 1), members=",".join(comp),
        ))
        sc_comp = [u for u in comp if u in sc]
        if len(sc_comp) >= 3:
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
        kind="panel", schema=1, name="High and Late Medieval Mediterranean", min_cm="4", build="GRCh37",
        toolkit=DISCOVERY_PIN, inputs=digest(out_dir / "inputs.tsv"),
        measurements=digest(out_dir / "main_leads.tsv"), protocol="study44-medieval-mediterranean-22-autosomes-12cm-v1",
    )]
    for m, p in sorted(focal_dict.items()):
        if m in JEWISH_REVIEW_MAP and m not in held_people:
            review_str = JEWISH_REVIEW_MAP[m]
        else:
            review = [] if p["assessment"] == "Pass" else [p["assessment"]]
            if p["warnings"] not in ("", ".."):
                review.append("archive warning")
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
            and int(r["date_gap_yr"]) <= 100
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
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(focal_dict), "Study 44 Panel.read check")

    ev_rows = [
        dict(
            kind="birth",
            release=panel.digest,
            person=p["genetic_id"],
            early=int(p["early"]) - 100,
            late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"),
            source="AADR v66.p1 burial range with age 0 to 100",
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
            source=("AADR v66.p1 " + lr["recorded"]) if lr["recorded"] != "-" else "Study 44 Medieval Mediterranean adaptive + 20-seed stability",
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
            source="Identity hold on 22-autosome duplicate check" if (a, b) in held_focal else ("AADR v66.p1 " + deg),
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
    ap.add_argument("--archive", type=Path, default=None)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--export-only", action="store_true")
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

    require(args.archive is not None, "Need --archive")
    verify_inputs(args.archive)

    snp_path = args.archive / SNP
    snp_sha = digest(snp_path)
    smap = load_autosomal_map(snp_path)
    sub_classes = load_snp_classes(snp_path, smap.idx)

    n_ind = sum(1 for l in (args.archive / IND).open() if l.strip())
    n_snp = sum(1 for _ in snp_path.open())
    targets = [dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"]) for r in people_list]
    raw_dict = stream_aadr(args.archive / GENO, n_ind, n_snp, targets)

    dosage, is_single = decode_calls(raw_dict, pdict, smap)
    log(f"Decoded {len(dosage)} individuals ({sum(is_single.values())} single-allele)")

    held_pairs = identity_audit(pdict, dosage, smap, OUT)

    core_list = [r for r in people_list if r["group"] in CORE_GROUPS]
    focal_list = [r for r in people_list if r["group"] == "focal"]
    focal_dict = {r["master_id"]: r for r in focal_list}

    summary_rows = []
    with TemporaryDirectory(prefix="study44_med_med_") as td:
        tmp = Path(td)
        main_leads, main_wins, p_main, fit_main, data_main = run_fit(
            "main", people_list, rel_map, held_pairs, pdict, raw_dict, snp_path, snp_sha, tmp, args.workers, OUT,
        )
        fo_leads, _fo_wins, _p_fo, _fit_fo, _data_fo = run_fit(
            "focal_only", core_list, rel_map, held_pairs, pdict, raw_dict, snp_path, snp_sha, tmp, args.workers, OUT,
        )
        for fname, slist, leads in [("main", people_list, main_leads), ("focal_only", core_list, fo_leads)]:
            f_trigs = [r for r in leads if r["pair_role"] == "focal" and r["trigger"] == 1]
            f_repro = [r for r in f_trigs if r["joint"] == 1 and reproducible(r)]
            f_xsite = [r for r in f_trigs if r["geography"] == "cross_site"]
            s_trigs = [r for r in leads if r["pair_role"] == "focal_x_seam" and r["trigger"] == 1]
            f_ctrls = [r for r in leads if r["pair_role"] == "focal" and r["recorded"] != "-"]
            s_ctrls = [r for r in leads if r["pair_role"] == "focal_x_seam" and r["recorded"] != "-"]
            summary_rows.append(dict(
                fit=fname, people=len(slist), focal_people=len(focal_list),
                focal_triggered=len(f_trigs), focal_reproducible=len(f_repro),
                focal_within_site=len(f_trigs) - len(f_xsite), focal_cross_site=len(f_xsite),
                focal_x_seam_triggered=len(s_trigs),
                focal_controls=len(f_ctrls),
                focal_controls_triggered=sum(1 for r in f_ctrls if r["trigger"] == 1),
                focal_controls_reproducible=sum(1 for r in f_ctrls if r["trigger"] == 1 and r["joint"] == 1 and reproducible(r)),
                seam_controls=len(s_ctrls),
                seam_controls_triggered=sum(1 for r in s_ctrls if r["trigger"] == 1),
            ))
        write(OUT / "summary.tsv", summary_rows)
        run_distant_and_trios(
            pdict, dosage, is_single, smap, sub_classes, main_leads, p_main, fit_main, data_main, held_pairs, args.builder, tmp, OUT,
        )
        export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, args.builder, OUT)

    log(f"Study 44 score.py complete in {monotonic()-t0:.1f}s")


if __name__ == "__main__":
    main()
