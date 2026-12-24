#!/usr/bin/env python3
"""Kinship & cross-border seam scorer for Study 48 (48_steppe_altai/):
Screens ~285 unowned Iron Age / Early Migration Eurasian Steppe, Altai & Tian Shan burials
jointly with ~315 read-only steppe_seam_anchor profiles from iron_age_kazakhstan,
xiongnu_mongolia, and xinjiang (~600 genomes, ~180k scored pairs):
  1. 22-autosome duplicate-skeleton identity audit across all pairs (focal & seam).
  2. Full all-pairs adaptive cross_fit + regional_fit + control recovery audit.
  3. 20-seed fwd/rev stability on all triggers, archive controls, relaxed cross-site/cross-pub/
     seam leads, plus forced Study 46 Steppe bridges (AKB001/NUR002/KSH001/KSH003 x C4255
     and C2042 x I6263) evaluated directly inside this unified Steppe hierarchy.
  4. Untreated-library (ds.minus / ss.minus) transversion audit.
  5. Pair-specific 30-peer nearest-ancestry Stage-2 validation (20D mismatch SVD embedding):
     4-way pHMM, pedigree_model, Genetic Kinship pairwise ladder, 22-chr LOCO, 6-class
     substitution audit, 15-peer (135-interval) segment null checks on every cross-site/seam
     discovery, and 152-history unordered trios.
  6. Exports disjoint focal panel.jsonl (min_cm="4"), evidence.jsonl, clusters.tsv, and
     seam_bridges.tsv + cross_site_tracts.tsv.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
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

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from cohort import ANNO, GENO, IND, SNP, PILOT_FILE, PILOT_HASH, require
from prepare import stream_aadr
from adaptive import apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
import pedigree_model as pm
from score import decode_calls, load_autosomal_map, pack_npz, window_audit
from followup import load_snp_classes, pairwise_degree_scores, substitution_audit, ungated_stage2_phmm

DISCOVERY_PIN = "0637720"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}
STUDY46_ANCHOR_PAIRS = {
    ("AKB001", "C4255"), ("C4255", "NUR002"), ("C4255", "KSH001"),
    ("C4255", "KSH003"), ("C2042", "I6263"),
}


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
        ratios.append((rate / center).astype(np.float32))

    stack = np.stack(ratios)
    observed = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan, dtype=np.float32)
    med = np.full(len(ii), np.nan, dtype=np.float32)
    high = np.full(len(ii), np.nan, dtype=np.float32)
    n_le65 = np.zeros(len(ii), dtype=np.int16)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        med[has_any] = np.nanmedian(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
        n_le65[has_any] = np.nansum(stack[:, has_any] <= 0.65, axis=0)
    hold = (observed < 22) | (high <= 0.65) | ((observed == 22) & (med <= 0.58) & (n_le65 >= 20))

    rows, held_pairs = [], set()
    hold_idxs = np.flatnonzero(hold | (np.isfinite(high) & (high <= 0.68)))
    for idx_p in hold_idxs:
        a_i, b_i = int(ii[idx_p]), int(jj[idx_p])
        a, b = sorted((keys[a_i], keys[b_i]))
        flag = bool(hold[idx_p])
        if flag:
            held_pairs.add((a, b))
        pa, pb = pdict[a], pdict[b]
        dist = km_dist(pa, pb)
        rows.append(dict(
            a=a, b=b, group_a=pa["group"], group_b=pb["group"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km=dist if dist is not None else "NA",
            pub_a=pa["publication"], pub_b=pb["publication"],
            cross_pub=int(pa["publication"] != pb["publication"]),
            skel_a=pa["skeletal_code"], skel_b=pb["skeletal_code"],
            sex_a=pa["sex"], sex_b=pb["sex"],
            mt_a=pa["mt"], mt_b=pb["mt"], y_a=pa["y"], y_b=pb["y"],
            autosomes=int(observed[idx_p]),
            minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
            median=round(float(med[idx_p]), 6) if np.isfinite(med[idx_p]) else "NA",
            maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
            n_le65=int(n_le65[idx_p]),
            status="hold" if flag else "close_usable",
        ))
    rows.sort(key=lambda r: (r["status"] != "hold", -r["cross_pub"], r["a"], r["b"]))
    write(
        out_dir / "identity.tsv", rows,
        ["a", "b", "group_a", "group_b", "country_a", "country_b", "site_a", "site_b", "km",
         "pub_a", "pub_b", "cross_pub", "skel_a", "skel_b", "sex_a", "sex_b", "mt_a", "mt_b",
         "y_a", "y_b", "autosomes", "minimum", "median", "maximum", "n_le65", "status"],
    )
    write(out_dir / "identity_centers.tsv", centers)
    log(f"Identity audit: {len(held_pairs)} holds ({sum(1 for r in rows if r['cross_pub'] and r['status']=='hold')} cross-pub)")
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


def build_pseudohap_calls(dosage, is_single):
    rng = np.random.default_rng(2026)
    sc = {}
    n_het = 0
    for m, d in dosage.items():
        if is_single[m]:
            sc[m] = np.where(d == 3, 2, d // 2).astype(np.uint8)
        else:
            n_het += 1
            out = np.full(len(d), 2, dtype=np.uint8)
            out[d == 0] = 0
            out[d == 2] = 1
            het = (d == 1)
            if het.any():
                out[het] = rng.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
            sc[m] = out
    log(f"Pseudo-haploid calls prepared for all {len(sc)} genomes ({n_het} diploid .SG pseudo-haploidized)")
    return sc


def build_mismatch_embedding(sums, k=20):
    """Exact rank-k symmetric eigen-embedding of the cohort mismatch rate matrix for nearest-30 peer lookup."""
    ov = sums[:, 0, 0].sum(axis=0).astype(np.float64)
    mis = sums[:, 0, 1].sum(axis=0).astype(np.float64)
    ok = ov >= 100
    gmean = float(mis[ok].sum() / max(ov[ok].sum(), 1.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        P = np.where(ok, mis / ov, np.nan)
    rm = np.nanmedian(P, axis=1)
    rm = np.where(np.isfinite(rm), rm, gmean)
    np.fill_diagonal(P, rm)
    miss = ~np.isfinite(P)
    if miss.any():
        P[miss] = (0.5 * (rm[:, None] + rm[None, :]))[miss]
    P = 0.5 * (P + P.T)
    vals, vecs = np.linalg.eigh(P)
    idx = np.argsort(np.abs(vals))[::-1][:k]
    w = np.sqrt(np.maximum(np.abs(vals[idx]), 1e-12))
    return (vecs[:, idx] * w[None, :]).astype(np.float32), P.astype(np.float32)


def build_clusters(focal_dict, links_pairs, rel_map, validated_pairs, out_dir):
    adj = defaultdict(set)
    edge_src = defaultdict(set)
    for a, b in links_pairs:
        if a in focal_dict and b in focal_dict:
            adj[a].add(b); adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("panel_12cm")
    for (a, b) in rel_map:
        if a in focal_dict and b in focal_dict:
            adj[a].add(b); adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("archive")
    for a, b in validated_pairs:
        if a in focal_dict and b in focal_dict:
            adj[a].add(b); adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("distant_4way_gk")

    visited, comps = set(), []
    for u in sorted(adj):
        if u in visited:
            continue
        stack, comp = [u], []
        visited.add(u)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in visited:
                    visited.add(nb); stack.append(nb)
        comp.sort()
        comps.append(comp)
    comps.sort(key=lambda c: (-len(c), focal_dict[c[0]]["country"], focal_dict[c[0]]["site"], c[0]))

    cl_rows = []
    for idx_c, comp in enumerate(comps, 1):
        sites = sorted({focal_dict[m]["site"] for m in comp})
        ctrys = sorted({focal_dict[m]["country"] for m in comp})
        pubs = sorted({focal_dict[m]["publication"] for m in comp})
        edges = [tuple(sorted((a, b))) for i_a, a in enumerate(comp) for b in comp[i_a + 1:] if tuple(sorted((a, b))) in edge_src]
        cl_rows.append(dict(
            cluster_id=f"SA_C{idx_c:03d}", size=len(comp),
            countries=";".join(ctrys), sites=";".join(sites),
            cross_site=int(len(sites) > 1), cross_pub=int(len(pubs) > 1),
            n_edges=len(edges),
            n_panel_links=sum(1 for e in edges if "panel_12cm" in edge_src[e]),
            n_archive=sum(1 for e in edges if "archive" in edge_src[e]),
            members=",".join(comp),
        ))
    write(
        out_dir / "clusters.tsv", cl_rows,
        ["cluster_id", "size", "countries", "sites", "cross_site", "cross_pub",
         "n_edges", "n_panel_links", "n_archive", "members"],
    )
    return cl_rows


def export_panel(focal_dict, main_leads, main_wins, held_pairs, rel_map, builder, out_dir):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in main_wins if r["a"] in focal_dict and r["b"] in focal_dict}
    held_focal = {(a, b) for (a, b) in held_pairs if a in focal_dict and b in focal_dict}
    held_people = {u for pair in held_focal for u in pair}

    rows = [dict(
        kind="panel", schema=1, name="Iron Age and Early Migration Eurasian Steppe, Altai, and Tian Shan",
        min_cm="4", build="GRCh37", toolkit=DISCOVERY_PIN,
        inputs=digest(out_dir / "inputs.tsv"), measurements=digest(out_dir / "main_leads.tsv"),
        protocol="study48-steppe-altai-22-autosomes-12cm-v1",
    )]
    for m, p in sorted(focal_dict.items()):
        if str(p.get("jewish_arm_free", "0")) == "1":
            review_str = p.get("jewish_review") or "none"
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

    links, link_master_pairs = [], []
    for r in main_leads:
        if r["a"] not in focal_dict or r["b"] not in focal_dict:
            continue
        pk = tuple(sorted((r["a"], r["b"])))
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
                a=focal_dict[w["a"]]["genetic_id"],
                b=focal_dict[w["b"]]["genetic_id"],
                ref=f"main_windows.tsv/{w['a']}/{w['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
            link_master_pairs.append(pk)
    rows.extend(links)
    panel = Panel(rows)
    panel_path = out_dir / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(focal_dict), "Study 48 Panel.read check")

    ev_rows = [
        dict(
            kind="birth", release=panel.digest, person=p["genetic_id"],
            early=int(p["early"]) - 100, late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"),
            source="AADR v66.p1 burial range with age 0 to 100",
        )
        for _m, p in sorted(focal_dict.items())
    ]
    lead_by_gids = {
        (focal_dict[r["a"]]["genetic_id"], focal_dict[r["b"]]["genetic_id"]): r
        for r in main_leads if r["a"] in focal_dict and r["b"] in focal_dict
    }
    seen_arms = set()
    for lk in links:
        lr = lead_by_gids.get((lk["a"], lk["b"])) or lead_by_gids.get((lk["b"], lk["a"]))
        seen_arms.add(tuple(sorted((lk["a"], lk["b"]))))
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=lk["a"], b=lk["b"],
            evidence="recorded" if lr["recorded"] != "-" else "screen_segment",
            parent="unknown", copy="unknown", detection=None,
            markers=int(lr["overlap"]),
            source=("AADR v66.p1 " + lr["recorded"]) if lr["recorded"] != "-" else "Study 48 Steppe Altai adaptive + 20-seed stability",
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
            kind="arm", release=panel.digest, a=ga, b=gb,
            evidence="hold" if (a, b) in held_focal else "recorded",
            parent="unknown", copy="unknown", detection=None,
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
            kind="arm", release=panel.digest, a=ga, b=gb,
            evidence="hold", parent="unknown", copy="unknown", detection=None,
            markers=0, source="Identity hold on 22-autosome duplicate check",
        ))
    (out_dir / "evidence.jsonl").write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")
    log(f"Exported panel.jsonl (digest={panel.digest}, people={len(reloaded.people)}, links={len(links)}, arms={len(seen_arms)})")
    return link_master_pairs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    t0 = monotonic()
    people_list = read(OUT / "people.tsv")
    pdict = {r["master_id"]: r for r in people_list}
    focal_dict = {r["master_id"]: r for r in people_list if r["group"] == "focal"}
    rel_map = {tuple(sorted((r["a"], r["b"]))): r["archive_relation"] for r in read(OUT / "relationships.tsv")}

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
    sc = build_pseudohap_calls(dosage, is_single)
    held_pairs = identity_audit(pdict, dosage, smap, OUT)

    with TemporaryDirectory(prefix="study48_steppe_altai_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "steppe_altai.tsv"
        write(roster_tsv, people_list)
        npz_path = pack_npz(tmp / "steppe_altai.npz", people_list, raw_dict, snp_sha)
        p = load_panel(roster_tsv, npz_path, snp_path)
        log(f"[48_steppe_altai] Computing 3-fold moments and adaptive cross_fit ({len(p.rows)} people)...")
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        offsets = {r["master_id"]: i for i, r in enumerate(p.rows)}
        for a, b in held_pairs:
            if a in offsets and b in offsets:
                ia, ib = offsets[a], offsets[b]
                fit.reason[ia, ib] = fit.reason[ib, ia] = 6

        write(
            OUT / "main_fit.tsv",
            [dict(fit="main", people=len(p.rows), floor=p.floor, sites=len(p.hs), tv=int(p.tv.sum()), **q) for q in fit.quality],
        )

        data, _ = regional_fit(p, sums, fit, compiler(tmp))
        log(f"[48_steppe_altai] regional_fit complete: {len(data['i'])} scored pairs")

        z_all, z_tv = data["z"][0], data["z"][1]
        r_all, r_tv = data["ratio"][0], data["ratio"][1]
        is_trig_arr = (r_all <= 0.95) & (z_all >= 4.43) & (z_tv >= 2.0)
        is_relax_arr = (z_all >= 3.5) & (z_tv >= 2.0)

        # Build fast lookup maps for controls and Study 46 anchor bridges
        N = len(p.rows)
        pair_code = data["i"].astype(np.int64) * N + data["j"].astype(np.int64)
        ctrl_idx_set = {tuple(sorted((offsets[a], offsets[b]))) for (a, b) in rel_map if a in offsets and b in offsets}
        s46_idx_set = {tuple(sorted((offsets[a], offsets[b]))) for (a, b) in STUDY46_ANCHOR_PAIRS if a in offsets and b in offsets}
        ctrl_k_map, s46_k_map = {}, {}
        for k in np.flatnonzero(np.isin(pair_code, np.array([ia * N + ib for (ia, ib) in ctrl_idx_set], dtype=np.int64))):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            ctrl_k_map[tuple(sorted((p.rows[ia]["master_id"], p.rows[ib]["master_id"])))] = int(k)
        for k in np.flatnonzero(np.isin(pair_code, np.array([ia * N + ib for (ia, ib) in s46_idx_set], dtype=np.int64))):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            s46_k_map[tuple(sorted((p.rows[ia]["master_id"], p.rows[ib]["master_id"])))] = int(k)

        # 1. Control recovery
        ctrl_summary = defaultdict(lambda: [0, 0, 0])
        for (a, b) in sorted(rel_map):
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            is_xs = dist is not None and dist >= 10.0
            is_xp = pa["publication"] != pb["publication"]
            cat = "focal" if (pa["group"] == "focal" and pb["group"] == "focal") else ("focal_x_seam" if "focal" in (pa["group"], pb["group"]) else "seam_internal")
            for bucket in ("all", cat):
                ctrl_summary[bucket][0] += 1
            if is_xs:
                ctrl_summary["cross_site"][0] += 1
            if is_xp:
                ctrl_summary["cross_pub"][0] += 1
            k = ctrl_k_map.get((a, b))
            if k is not None:
                tr = int(is_trig_arr[k])
                for bucket in ("all", cat):
                    ctrl_summary[bucket][1] += 1; ctrl_summary[bucket][2] += tr
                if is_xs:
                    ctrl_summary["cross_site"][1] += 1; ctrl_summary["cross_site"][2] += tr
                if is_xp:
                    ctrl_summary["cross_pub"][1] += 1; ctrl_summary["cross_pub"][2] += tr
        write(OUT / "control_recovery.tsv", [dict(category=cat, total=v[0], scored=v[1], triggered=v[2]) for cat, v in sorted(ctrl_summary.items())])
        log("[48_steppe_altai] Control recovery:", {k: tuple(v) for k, v in sorted(ctrl_summary.items())})

        # 2. Classify unannotated triggers and relaxed cross-site/cross-pub/seam leads
        unannot_trigs, relax_xsite, relax_xpub = [], [], []
        for k in np.flatnonzero(is_trig_arr | is_relax_arr):
            k = int(k)
            ia, ib = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[ia]["master_id"], p.rows[ib]["master_id"]))
            if (a, b) in rel_map or (a, b) in held_pairs:
                continue
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            is_xs = dist is not None and dist >= 10.0
            is_xp = pa["publication"] != pb["publication"]
            tr = int(is_trig_arr[k])
            zv, ztv = float(z_all[k]), float(z_tv[k])
            rv, rtv = float(r_all[k]), float(r_tv[k])
            rec = dict(
                k=k, a=a, b=b, group_a=pa["group"], group_b=pb["group"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(is_xp), km=dist if dist is not None else "NA",
                geography="cross_site" if is_xs else ("within_site" if dist is not None else "unknown"),
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
                sex_a=pa["sex"], sex_b=pb["sex"], y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                overlap=int(fit.overlap[0, ia, ib]), tv=int(fit.overlap[1, ia, ib]),
                ratio=round(rv, 6), ratio_tv=round(rtv, 6), z=round(zv, 4), z_tv=round(ztv, 4),
                trigger=tr,
            )
            if tr == 1:
                unannot_trigs.append(rec)
            elif is_xs and zv >= 3.8 and ztv >= 2.0 and rec["date_gap_yr"] <= 250:
                relax_xsite.append(rec)
            elif is_xp and not is_xs and zv >= 3.8 and ztv >= 2.0:
                relax_xpub.append(rec)

        unannot_trigs.sort(key=lambda r: (r["geography"] != "cross_site", -r["cross_pub"], -r["z"]))
        relax_xsite.sort(key=lambda r: (-r["cross_pub"], -r["z"]))
        relax_xpub.sort(key=lambda r: -r["z"])
        write(
            OUT / "all_unannotated_triggers.tsv",
            [{k_: v_ for k_, v_ in r.items() if k_ != "k"} for r in unannot_trigs],
            ["a", "b", "group_a", "group_b", "country_a", "country_b", "site_a", "site_b",
             "pub_a", "pub_b", "cross_pub", "km", "geography", "date_a", "date_b", "date_gap_yr",
             "sex_a", "sex_b", "y_a", "y_b", "mt_a", "mt_b", "overlap", "tv", "ratio", "ratio_tv", "z", "z_tv", "trigger"],
        )

        # 3. 20-seed fwd/rev stability on triggers, controls, Study 46 bridges, and top relaxed cross-site/cross-pub leads
        sel_k_set = set(int(k) for k in np.flatnonzero(is_trig_arr))
        sel_k_set.update(ctrl_k_map.values())
        sel_k_set.update(s46_k_map.values())
        for r in relax_xsite[:100]:
            sel_k_set.add(r["k"])
        for r in relax_xpub[:40]:
            sel_k_set.add(r["k"])
        selected = sorted(sel_k_set)
        log(f"[48_steppe_altai] Running 20-seed fwd/rev stability on {len(selected)} pairs (unannot_trigs={len(unannot_trigs)}, relax_xsite={len(relax_xsite)})...")
        first_batch = execute("steppe48_fwd", p, fit, data, selected, PILOT_FILE, args.workers, reverse=False)
        replay_batch = execute("steppe48_rev", p, fit, data, selected, PILOT_FILE, args.workers, reverse=True)

        def as_int_or_na(v):
            return "NA" if str(v) in ("NA", "", "-") else int(v)

        lead_rows, win_rows = [], []
        for k, (rf, _, _, _), (rr, _, _, _) in zip(selected, first_batch, replay_batch, strict=True):
            check_schedule(rf, rr)
            i, j = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[i]["master_id"], p.rows[j]["master_id"]))
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            pv_f, pv_r = as_int_or_na(rf["priority_votes"]), as_int_or_na(rr["priority_votes"])
            geo = "cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown")
            lead_rows.append(dict(
                a=a, b=b, group_a=pa["group"], group_b=pb["group"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                km=dist if dist is not None else "NA", geography=geo,
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
                sex_a=pa["sex"], sex_b=pb["sex"], y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
                recorded=rel_map.get((a, b), "-"),
                overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                ratio=round(float(r_all[k]), 6), ratio_tv=round(float(r_tv[k]), 6),
                z=round(float(z_all[k]), 4), z_tv=round(float(z_tv[k]), 4),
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
                wrec["a"], wrec["b"] = a, b
                wrec["geography"] = geo
                wrec["cross_pub"] = int(pa["publication"] != pb["publication"])
                wrec["recorded"] = rel_map.get((a, b), "-")
                wrec["priority_votes_fwd"] = pv_f
                wrec["priority_votes_rev"] = pv_r
                win_rows.append(wrec)

        lead_rows.sort(key=lambda r: (r["recorded"] != "-", r["geography"] != "cross_site", -r["cross_pub"], -int(r["trigger"]), -r["z"]))
        write(OUT / "main_leads.tsv", lead_rows)
        write(
            OUT / "main_windows.tsv", win_rows,
            ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
             "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
             "geography", "cross_pub", "recorded", "priority_votes_fwd", "priority_votes_rev"],
        )

        # Untreated minus audit
        minus_rows = []
        for r in lead_rows:
            pa, pb = pdict[r["a"]], pdict[r["b"]]
            if "minus" not in pa["library_type"].lower() and "minus" not in pb["library_type"].lower():
                continue
            minus_rows.append(dict(
                a=r["a"], b=r["b"], group_a=r["group_a"], group_b=r["group_b"],
                lib_a=pa["library_type"], lib_b=pb["library_type"],
                site_a=r["site_a"], site_b=r["site_b"], geography=r["geography"], km=r["km"],
                recorded=r["recorded"], trigger=r["trigger"], joint=r["joint"],
                ratio=r["ratio"], ratio_tv=r["ratio_tv"], z=r["z"], z_tv=r["z_tv"],
                tv_pass=int(float(r["ratio_tv"]) <= 0.95 and float(r["z_tv"]) >= 2.0),
                priority_votes_fwd=r["priority_votes_fwd"], priority_votes_rev=r["priority_votes_rev"],
            ))
        write(
            OUT / "minus_tv_screen.tsv", minus_rows,
            ["a", "b", "group_a", "group_b", "lib_a", "lib_b", "site_a", "site_b", "geography", "km",
             "recorded", "trigger", "joint", "ratio", "ratio_tv", "z", "z_tv", "tv_pass",
             "priority_votes_fwd", "priority_votes_rev"],
        )

        # 4. Pair-specific 30-peer nearest-ancestry Stage-2 validation + 15-peer segment nulls
        sys.path.insert(0, str(args.builder.resolve()))
        from genetic_kinship import fit_trio, fit_unordered_trio
        from genetic_network.pedigrees.families import families as trio_families

        fams = trio_families()
        dummy = np.full(len(smap.chrom), 2, dtype=np.uint8)
        X_emb, P_rate = build_mismatch_embedding(sums, k=20)
        adapt_rat = fit.ratio[0]
        rel_adj = defaultdict(set)
        for (a, b) in rel_map:
            rel_adj[a].add(b); rel_adj[b].add(a)
        for (a, b) in held_pairs:
            rel_adj[a].add(b); rel_adj[b].add(a)

        elig_peers = [
            i for i, row in enumerate(p.rows)
            if int(row["markers"]) >= 100000 and "minus" not in row["library_type"].lower()
        ]
        X_elig = X_emb[elig_peers]
        log(f"[48_steppe_altai] Eligible UDG >=100k nearest-ancestry Steppe peer pool: {len(elig_peers)} genomes")

        def select_nearest_30(ia: int, ib: int, k_p: int = 30):
            mid = 0.5 * (X_emb[ia] + X_emb[ib])
            d2 = np.sum((X_elig - mid[None, :]) ** 2, axis=1)
            order = np.argsort(d2)
            pa_id, pb_id = p.rows[ia]["master_id"], p.rows[ib]["master_id"]
            excl = {ia, ib} | {offsets[u] for u in (rel_adj[pa_id] | rel_adj[pb_id]) if u in offsets}
            chosen = []
            for pos in order:
                cand = elig_peers[int(pos)]
                if cand in excl:
                    continue
                if adapt_rat[ia, cand] < 0.94 or adapt_rat[ib, cand] < 0.94:
                    continue
                cid = p.rows[cand]["master_id"]
                if any(adapt_rat[prev, cand] < 0.94 or cid in rel_adj[p.rows[prev]["master_id"]] for prev in chosen):
                    continue
                chosen.append(cand)
                if len(chosen) >= k_p:
                    break
            return chosen

        def seg_null_15(sc_a, sc_b, ones, zeros, peer_mids, chrom, s_cm, e_cm):
            sm = (smap.chrom == chrom) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
            if not sm.any():
                return None
            af = ones[sm] / np.maximum(ones[sm] + zeros[sm], 1)
            e0 = 2.0 * af * (1.0 - af)
            ok = ((ones[sm] + zeros[sm]) >= 10) & (e0 >= 0.05) & (e0 <= 0.50)
            tvm = smap.tv[sm]
            sa, sb = sc_a[sm], sc_b[sm]
            def prat(u, v, tv_only=False):
                m = ok & (u != 2) & (v != 2)
                if tv_only: m = m & tvm
                n = int(m.sum()); exp = float(e0[m].sum())
                if n < 10 or exp <= 0: return None, n
                return int((u[m] != v[m]).sum()) / exp, n
            ra, na = prat(sa, sb, False); rt, nt = prat(sa, sb, True)
            if ra is None:
                return None
            p15 = peer_mids[:15]
            Psub = [sc[m][sm] for m in p15]
            ep_a, ep_t, pp_a, pp_t = [], [], [], []
            for up in Psub:
                for anc in (sa, sb):
                    r1, _ = prat(anc, up, False); r2, _ = prat(anc, up, True)
                    if r1 is not None: ep_a.append(r1)
                    if r2 is not None: ep_t.append(r2)
            for i1 in range(len(p15)):
                for i2 in range(i1 + 1, len(p15)):
                    r1, _ = prat(Psub[i1], Psub[i2], False); r2, _ = prat(Psub[i1], Psub[i2], True)
                    if r1 is not None: pp_a.append(r1)
                    if r2 is not None: pp_t.append(r2)
            cs = substitution_audit("A", "B", sc_a, sc_b, ones, zeros, sub_classes, sm, "seg")
            return dict(
                start_bp=int(smap.bp[sm].min()), end_bp=int(smap.bp[sm].max()),
                all_sites=na, all_ratio=round(ra, 4), tv_sites=nt, tv_ratio=round(rt, 4) if rt is not None else "NA",
                sub_both_6=sum(int(x["both_alleles"]) for x in cs),
                ep_all_med=round(float(np.median(ep_a)), 4) if ep_a else "NA",
                pp_all_med=round(float(np.median(pp_a)), 4) if pp_a else "NA",
                null_n_all=len(ep_a) + len(pp_a),
                null_le_pair_all=sum(1 for v in (ep_a + pp_a) if v <= ra),
                null_n_tv=len(ep_t) + len(pp_t),
                null_le_pair_tv=sum(1 for v in (ep_t + pp_t) if rt is not None and v <= rt) if rt is not None else "NA",
            )

        # Deep-audit ALL unannotated cross-site, ALL unannotated cross-pub, ALL focal x seam leads,
        # ALL moderate unannotated focal triggers, AND forced Study 46 Steppe bridges
        deep_cands = [
            r for r in lead_rows
            if (r["a"], r["b"]) in STUDY46_ANCHOR_PAIRS
            or (
                r["recorded"] == "-" and (
                    r["geography"] == "cross_site"
                    or r["cross_pub"] == 1
                    or (r["group_a"] != r["group_b"])
                    or (r["trigger"] == 1 and (r["joint"] == 0 or float(r["z"]) < 15.0))
                )
            )
        ]
        deep_cands.sort(key=lambda r: (
            -(1 if (r["a"], r["b"]) in STUDY46_ANCHOR_PAIRS else 0),
            -(1 if (r["geography"] == "cross_site" and r["trigger"] == 1) else 0),
            -(1 if (r["group_a"] != r["group_b"] and r["trigger"] == 1) else 0),
            -(1 if r["geography"] == "cross_site" else 0),
            -r["z"],
        ))
        deep_cands = deep_cands[:90]
        log(f"[48_steppe_altai] Running pair-specific nearest-30 Stage-2 audit on {len(deep_cands)} leads...")

        lib = pm.engine(tmp)
        g = pm.grid(smap)
        dist_rows, dist_loco_rows, dist_sub_rows, xs_tract_rows, seam_rows = [], [], [], [], []
        validated_discoveries = []
        loco_done = 0

        for r in deep_cands:
            a, b = r["a"], r["b"]
            ia, ib = offsets[a], offsets[b]
            peer_idxs = select_nearest_30(ia, ib, 30)
            peer_mids = [p.rows[u]["master_id"] for u in peer_idxs]
            ones = sum((sc[m] == 1).astype(np.int16) for m in peer_mids)
            zeros = sum((sc[m] == 0).astype(np.int16) for m in peer_mids)

            ia_s, ib_s = sorted((ia, ib))
            fwd_tr = ungated_stage2_phmm(p, fit, ia_s, ib_s, reverse=False)
            rev_tr = ungated_stage2_phmm(p, fit, ia_s, ib_s, reverse=True)
            tracks = [
                [t for t in fwd_tr if t["mode"] == "all"],
                [t for t in fwd_tr if t["mode"] == "tv"],
                [t for t in rev_tr if t["mode"] == "all"],
                [t for t in rev_tr if t["mode"] == "tv"],
            ]
            common = intersect_intervals(tracks)
            longest_c = common[0][3] if common else 0.0
            total_c = round(sum(x[3] for x in common), 2)
            cstr = ";".join(f"chr{c}:{s}-{e}({l}cM)" for c, s, e, l in common[:6]) or "none"

            obs_a = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=False, gap=0.02)
            obs_t = pm.observation(lib, smap, g, (ones, zeros), sc[a], sc[b], tv=True, gap=0.02)
            path_a, sa10 = pm.infer(lib, g, obs_a.score, 10)
            path_t, st6 = pm.infer(lib, g, obs_t.score, 6)

            res_gk = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros)
            ba = max(res_gk["all"][1], key=res_gk["all"][1].get); lra = res_gk["all"][1][ba]
            bt = max(res_gk["tv"][1], key=res_gk["tv"][1].get); lrt = res_gk["tv"][1][bt]

            gs = substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, np.ones(len(smap.chrom), bool), "genome")
            g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
            gmed = round(float(np.median(g_rats)), 4) if g_rats else "NA"
            n_sub4 = 0
            if common:
                cmask = np.zeros(len(smap.chrom), bool)
                for c, s_cm, e_cm, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
                cs = substitution_audit(a, b, sc[a], sc[b], ones, zeros, sub_classes, cmask, "common_4way")
                n_sub4 = sum(int(x["both_alleles"]) for x in cs)
            else:
                cs = []

            is_s46 = (a, b) in STUDY46_ANCHOR_PAIRS
            is_val = (longest_c >= 12.0) or (lra >= 22.0 and lrt >= 10.0 and st6["total12"] >= 12.0)
            if is_val and not is_s46:
                validated_discoveries.append((a, b, r, longest_c, total_c, lra, lrt, peer_mids))

            la_s, lt_s = "NA", "NA"
            n_zero_null = 0
            if is_val or is_s46 or (r["geography"] == "cross_site" and r["trigger"] == 1):
                if loco_done < 50 or is_s46:
                    loco_done += 1
                    la_cnt, lt_cnt = 0, 0
                    for omit in range(1, 23):
                        r_o = pairwise_degree_scores(fit_trio, fams, smap, sc[a], sc[b], dummy, ones, zeros, exclude=(omit,))
                        boa = max(r_o["all"][1], key=r_o["all"][1].get)
                        bot = max(r_o["tv"][1], key=r_o["tv"][1].get)
                        la_cnt += int(boa == ba); lt_cnt += int(bot == bt)
                        for mk, bm, scs in (("all", boa, r_o["all"][1]), ("tv", bot, r_o["tv"][1])):
                            dist_loco_rows.append(dict(a=a, b=b, omitted_chr=omit, markers=mk, best_model=bm, lr_best=round(scs[bm], 4)))
                    la_s, lt_s = la_cnt, lt_cnt
                    dist_sub_rows.extend(gs); dist_sub_rows.extend(cs)
                # 15-peer segment null check for cross-site, seam-bridge, or Study 46 anchor leads
                if (r["geography"] == "cross_site" or r["group_a"] != r["group_b"] or is_s46) and (is_val or is_s46):
                    segs = [("common_4way", c, s_cm, e_cm, l_cm) for c, s_cm, e_cm, l_cm in common[:6]]
                    for mode, pv in (("pm_all_c10", path_a), ("pm_tv_c6", path_t)):
                        for seg in pm.segments(g, pv):
                            c, s_cm, e_cm = int(seg[0]), float(seg[1]), float(seg[2])
                            if e_cm - s_cm >= 12.0:
                                segs.append((mode, c, round(s_cm, 2), round(e_cm, 2), round(e_cm - s_cm, 2)))
                    for src, c, s_cm, e_cm, l_cm in segs[:14]:
                        st = seg_null_15(sc[a], sc[b], ones, zeros, peer_mids, c, s_cm, e_cm)
                        if st is None:
                            continue
                        if src in ("common_4way", "pm_all_c10") and st["null_le_pair_all"] == 0 and st["tv_ratio"] != "NA" and st["tv_ratio"] <= 0.85:
                            n_zero_null += 1
                        xs_tract_rows.append(dict(
                            a=a, b=b, group_a=r["group_a"], group_b=r["group_b"],
                            country_a=r["country_a"], country_b=r["country_b"],
                            site_a=r["site_a"], site_b=r["site_b"], km=r["km"],
                            tract_source=src, chrom=c, start_cm=s_cm, end_cm=e_cm, length_cm=l_cm, **st,
                        ))

            pa, pb = pdict[a], pdict[b]
            drow = dict(
                a=a, b=b, group_a=pa["group"], group_b=pb["group"],
                geography=r["geography"], cross_pub=r["cross_pub"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                km=r["km"], date_a=pa["date"], date_b=pb["date"], date_gap_yr=r["date_gap_yr"],
                trigger=r["trigger"], joint=r["joint"],
                priority_votes_fwd=r["priority_votes_fwd"], priority_votes_rev=r["priority_votes_rev"],
                overlap=r["overlap"], ratio=r["ratio"], ratio_tv=r["ratio_tv"], z=r["z"], z_tv=r["z_tv"],
                nearest30_genome_med=gmed, common_4way_longest_cm=longest_c,
                common_4way_total_cm=total_c, common_4way_intervals=cstr,
                pm_all_c10_total12=sa10["total12"], pm_tv_c6_total12=st6["total12"],
                gk_all_best=ba, gk_all_llr=round(lra, 4), gk_tv_best=bt, gk_tv_llr=round(lrt, 4),
                loco_all_same=la_s, loco_tv_same=lt_s, sub_4way_both=n_sub4, zero_null_tracts=n_zero_null,
                y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            )
            dist_rows.append(drow)
            if pa["group"] != pb["group"] or is_s46:
                seam_rows.append(drow)

        write(OUT / "distant_leads.tsv", dist_rows)
        write(OUT / "seam_bridges.tsv", seam_rows)
        write(OUT / "cross_site_tracts.tsv", xs_tract_rows)
        write(OUT / "distant_loco.tsv", dist_loco_rows, ["a", "b", "omitted_chr", "markers", "best_model", "lr_best"])
        write(OUT / "distant_substitutions.tsv", dist_sub_rows, ["a", "b", "region", "sub_class", "is_tv", "sites", "mis_obs", "mis_exp", "ratio", "d00", "d11", "both_alleles"])

        # 5. Pedigree-amplified trios
        local_adj = defaultdict(list)
        for (x, y), deg in rel_map.items():
            if x in sc and y in sc:
                local_adj[x].append((0, y, deg)); local_adj[y].append((0, x, deg))
        for r in lead_rows:
            if r["trigger"] == 1 and r["a"] in sc and r["b"] in sc and (r["a"], r["b"]) not in rel_map:
                local_adj[r["a"]].append((1, r["b"], "screen_trig")); local_adj[r["b"]].append((1, r["a"], "screen_trig"))

        trio_rows, triples_done = [], set()
        for a, b, r_info, lc, tc, lra, lrt, peer_mids in validated_discoveries[:25]:
            ones_t = sum((sc[m] == 1).astype(np.int16) for m in peer_mids)
            zeros_t = sum((sc[m] == 0).astype(np.int16) for m in peer_mids)
            for host, other in ((a, b), (b, a)):
                for _, rel_u, deg in sorted(local_adj.get(host, ()))[:2]:
                    if rel_u == other:
                        continue
                    tk = tuple(sorted((a, b, rel_u)))
                    if tk in triples_done:
                        continue
                    triples_done.add(tk)
                    x1, x2, x3 = tk
                    tdat = dict(
                        chrom=smap.chrom, cm=smap.cm, bp=smap.bp,
                        ones=ones_t, zeros=zeros_t,
                        calls=np.column_stack([sc[x1], sc[x2], sc[x3]]),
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
                        trio_rows.append(dict(
                            lead_pair=f"{a}x{b}", lead_geo=r_info["geography"], lead_km=r_info["km"],
                            anchor_host=host, anchor_rel=rel_u, anchor_deg=deg,
                            members=f"{x1},{x2},{x3}",
                            sites=";".join(sorted({pdict[u]["site"] for u in (x1, x2, x3)})),
                            markers=mode, sites_n=grp[0]["sites"], refs=len(peer_mids),
                            peak_ll=round(peak, 4),
                            top_templates=",".join(f"{s['b']}:{s['template']}" if s["centered"] else s["template"] for s in best),
                            n_within_2ll=len(close), centres_within_2ll=",".join(centres_w2),
                            gain_over_single_pair=round(peak - best_one["log_ratio"], 4),
                        ))
        write(
            OUT / "trios.tsv", trio_rows,
            ["lead_pair", "lead_geo", "lead_km", "anchor_host", "anchor_rel", "anchor_deg",
             "members", "sites", "markers", "sites_n", "refs", "peak_ll", "top_templates",
             "n_within_2ll", "centres_within_2ll", "gain_over_single_pair"],
        )

        # 6. Export disjoint focal panel.jsonl + clusters
        link_pairs = export_panel(focal_dict, lead_rows, win_rows, held_pairs, rel_map, args.builder, OUT)
        build_clusters(focal_dict, link_pairs, rel_map, [(x[0], x[1]) for x in validated_discoveries], OUT)

        focal_trigs = [r for r in lead_rows if r["a"] in focal_dict and r["b"] in focal_dict and r["trigger"] == 1]
        focal_repro = [r for r in focal_trigs if r["joint"] == 1 and reproducible(r)]
        write(OUT / "summary.tsv", [dict(
            people=len(p.rows), focal_people=len(focal_dict),
            seam_anchors=len(p.rows) - len(focal_dict),
            scored_pairs=len(data["i"]), identity_holds=len(held_pairs),
            total_triggers=int(is_trig_arr.sum()), focal_triggers=len(focal_trigs),
            focal_reproducible=len(focal_repro), panel_links=len(link_pairs),
            controls_focal_total=ctrl_summary["focal"][0],
            controls_focal_scored=ctrl_summary["focal"][1],
            controls_focal_triggered=ctrl_summary["focal"][2],
            controls_focal_x_seam_total=ctrl_summary["focal_x_seam"][0],
            controls_focal_x_seam_triggered=ctrl_summary["focal_x_seam"][2],
            unannot_triggers=len(unannot_trigs),
            minus_audit_rows=len(minus_rows),
            deep_audited_leads=len(dist_rows),
            seam_bridge_rows=len(seam_rows),
            validated_discoveries=len(validated_discoveries),
            trio_rows=len(trio_rows),
        )])
        log(f"[48_steppe_altai] DONE in {monotonic()-t0:.1f}s: focal_repro={len(focal_repro)}, panel_links={len(link_pairs)}, val_disc={len(validated_discoveries)}, seam_rows={len(seam_rows)}")


if __name__ == "__main__":
    main()
