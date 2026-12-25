#!/usr/bin/env python3
"""Merge and audit Arm A (unpaneled Afanasievo) and Arm B (32-panel 11,503-profile) scan_consensus outputs."""
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def locus_side(locus_id: str) -> str:
    return "PAT" if "_PAT_" in locus_id else "MAT"


def canonical_panel(row: dict[str, str]) -> str:
    op = (row.get("owning_panel") or row.get("meta_owning_panel") or "").strip()
    if op:
        return op
    sp = (row.get("source_panels") or "").strip()
    return sp if sp else "unknown"


def merge_tracts(rows: list[dict[str, str]], panel_lookup: dict[str, str]) -> list[dict[str, object]]:
    by_key: dict[tuple[str, int, str], list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        by_key[(r["target_id"], int(r["chrom"]), locus_side(r["locus_id"]))].append(r)

    merged: list[dict[str, object]] = []
    for (tid, ch, side), lst in sorted(by_key.items()):
        lst.sort(key=lambda x: (float(x["start_cm"]), float(x["end_cm"]), x["locus_id"]))
        clusters: list[list[dict[str, str]]] = []
        for r in lst:
            s_cm, e_cm = float(r["start_cm"]), float(r["end_cm"])
            if not clusters:
                clusters.append([r])
            else:
                prev_e = max(float(x["end_cm"]) for x in clusters[-1])
                if s_cm <= prev_e + 1e-6:
                    clusters[-1].append(r)
                else:
                    clusters.append([r])
        for cl in clusters:
            s_cm = min(float(x["start_cm"]) for x in cl)
            e_cm = max(float(x["end_cm"]) for x in cl)
            s_bp = min(int(x["start_bp"]) for x in cl)
            e_bp = max(int(x["end_bp"]) for x in cl)
            dirs = Counter(x["direction"] for x in cl)
            direction = "backward" if dirs.get("backward", 0) > 0 else dirs.most_common(1)[0][0]
            best_z = max(float(x["full_z"]) for x in cl)
            best_ztv = max(float(x["full_ztv"]) for x in cl)
            best_oh_all = min(float(x["worst_oh_ratio_all"]) for x in cl)
            best_oh_tv = min(float(x["worst_oh_ratio_tv"]) for x in cl)
            best_tv_gain = max(float(x["min_hmm_tv_gain"]) for x in cl)
            min_rk_z = min(int(x["collection_rank_z"]) for x in cl)
            min_rk_ztv = min(int(x["collection_rank_ztv"]) for x in cl)
            r0 = cl[0]
            merged.append(
                dict(
                    target_id=tid,
                    target_master_id=r0.get("target_master_id", ""),
                    panel=panel_lookup.get(tid, canonical_panel(r0)),
                    country=r0.get("meta_country", ""),
                    site=r0.get("meta_site", ""),
                    mean_ce=r0.get("meta_mean_ce", ""),
                    date_range=r0.get("meta_date_range", ""),
                    direction=direction,
                    chrom=ch,
                    side=side,
                    start_cm=round(s_cm, 3),
                    end_cm=round(e_cm, 3),
                    length_cm=round(e_cm - s_cm, 3),
                    start_bp=s_bp,
                    end_bp=e_bp,
                    span_mb=round((e_bp - s_bp) / 1e6, 3),
                    n_windows=len(cl),
                    locus_ids=",".join(x["locus_id"] for x in cl),
                    max_full_z=round(best_z, 4),
                    max_full_ztv=round(best_ztv, 4),
                    min_worst_oh_all=round(best_oh_all, 4),
                    min_worst_oh_tv=round(best_oh_tv, 4),
                    max_min_hmm_tv_gain=round(best_tv_gain, 3),
                    min_rank_z=min_rk_z,
                    min_rank_ztv=min_rk_ztv,
                )
            )
    merged.sort(key=lambda x: (-float(x["length_cm"]), int(x["min_rank_z"]), float(x["min_worst_oh_all"]), str(x["target_id"])))
    return merged


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", type=Path, required=True, help="Pilot work dir containing Arm A and Arm B shards")
    ap.add_argument("--out-dir", type=Path, required=True, help="Tracked Study 63 outputs/ directory")
    ap.add_argument("--max-hits-per-window", type=int, default=5, help="Max continuous hits per (chrom,cm,side) window")
    ap.add_argument("--max-span-mb", type=float, default=20.0, help="Max physical span (Mb) per 8 cM window")
    args = ap.parse_args()

    work = args.work_dir
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    # 1. Loci & shard manifest summary
    loci_all = read_tsv(work / "loci_all22_8cm.tsv")
    per_chr_loci: dict[int, Counter[str]] = defaultdict(Counter)
    for r in loci_all:
        per_chr_loci[int(r["chrom"])][r["source"]] += 1

    arm_b_ok_by_chr: Counter[int] = Counter()
    arm_b_hits_all: list[dict[str, str]] = []
    shard_rows: list[dict[str, object]] = []
    for s in range(6):
        sdir = work / "shards_22chr" / f"out_s{s}"
        mvals = {r["name"]: r["value"] for r in read_tsv(sdir / "scan_manifest.tsv") if r["kind"] == "param"}
        lsum = read_tsv(sdir / "loci_summary.tsv")
        chs = sorted({int(r["chrom"]) for r in lsum})
        for r in lsum:
            if r["template_ok"] == "1":
                arm_b_ok_by_chr[int(r["chrom"])] += 1
        for r in read_tsv(sdir / "hits.tsv"):
            if r["continuity_flag"] == "continuous_all_carrier":
                arm_b_hits_all.append(r)
        shard_rows.append(
            dict(
                record_type="arm_b_shard",
                id=f"shard_{s}",
                chroms=",".join(str(c) for c in chs),
                n_loci=int(mvals["n_loci"]),
                n_loci_ok=int(mvals["n_loci_ok"]),
                n_two_half_hits=int(mvals["n_hits"]),
                n_continuous=int(mvals["n_candidate_continuous"]),
                elapsed_sec=float(mvals["elapsed_sec"]),
                pat_both="",
                pat_split="",
                mat_both="",
                mat_split="",
            )
        )

    # Chr1 parity & Arm A manifest rows
    for rec_type, rec_id, sub in [
        ("arm_a_run", "afanasievo_53", work / "out_armA_afanasievo"),
        ("chr1_pilot_baseline", "chr1_steppeAF_pre_opt", work / "out_pilot_chr1_steppeAF"),
        ("chr1_pilot_optimized", "chr1_steppeAF_post_opt", work / "out_pilot_chr1_fast"),
    ]:
        mvals = {r["name"]: r["value"] for r in read_tsv(sub / "scan_manifest.tsv") if r["kind"] == "param"}
        shard_rows.append(
            dict(
                record_type=rec_type,
                id=rec_id,
                chroms="1" if "chr1" in rec_id else "1-22",
                n_loci=int(mvals["n_loci"]),
                n_loci_ok=int(mvals["n_loci_ok"]),
                n_two_half_hits=int(mvals["n_hits"]),
                n_continuous=int(mvals["n_candidate_continuous"]),
                elapsed_sec=float(mvals["elapsed_sec"]),
                pat_both="",
                pat_split="",
                mat_both="",
                mat_split="",
            )
        )

    for ch in range(1, 23):
        c = per_chr_loci[ch]
        n_tot = sum(c.values())
        shard_rows.append(
            dict(
                record_type="chromosome_loci",
                id=f"chr{ch}",
                chroms=str(ch),
                n_loci=n_tot,
                n_loci_ok=arm_b_ok_by_chr[ch],
                n_two_half_hits="",
                n_continuous="",
                elapsed_sec="",
                pat_both=c["karasuk3_pat_both"],
                pat_split=c["karasuk3_pat_s1"],
                mat_both=c["karasuk3_mat_both"],
                mat_split=c["karasuk3_mat_s1"],
            )
        )

    write_tsv(
        out / "loci_and_run_summary.tsv",
        shard_rows,
        [
            "record_type",
            "id",
            "chroms",
            "n_loci",
            "n_loci_ok",
            "n_two_half_hits",
            "n_continuous",
            "elapsed_sec",
            "pat_both",
            "pat_split",
            "mat_both",
            "mat_split",
        ],
    )

    # 2. Arm A: Positive control I3951.SG + 52 non-control unpaneled Afanasievo targets
    afan_panel = read_tsv(work / "afanasievo_targets/panel.tsv")
    afan_meta = {r["genetic_id"]: r for r in afan_panel}
    arm_a_hits = read_tsv(work / "out_armA_afanasievo/hits.tsv")

    ctrl_rows = [r for r in arm_a_hits if r["target_id"] == "I3951.SG"]
    ctrl_summary: list[dict[str, object]] = []
    for side in ("PAT", "MAT"):
        sub = [r for r in ctrl_rows if locus_side(r["locus_id"]) == side]
        cont = [r for r in sub if r["continuity_flag"] == "continuous_all_carrier"]
        low_oh = [r for r in sub if r["oh_tier"] == "low_oh"]
        ctrl_summary.append(
            dict(
                target_id="I3951.SG",
                relation="Paternal grandmother (1st-deg to I3950.DG; 2nd-deg to sons)",
                side=side,
                n_two_half_hits=len(sub),
                n_low_oh=len(low_oh),
                n_continuous=len(cont),
                median_full_z=round(median(float(r["full_z"]) for r in sub), 3) if sub else 0.0,
                median_full_ztv=round(median(float(r["full_ztv"]) for r in sub), 3) if sub else 0.0,
                median_in_oh_pct=round(median(float(r["in_oh_pct"]) for r in sub), 3) if sub else 0.0,
                median_out_oh_pct=round(median(float(r["out_oh_pct"]) for r in sub), 3) if sub else 0.0,
                median_worst_oh_ratio_all=round(median(float(r["worst_oh_ratio_all"]) for r in sub), 4) if sub else 0.0,
                n_chroms_hit=len({int(r["chrom"]) for r in sub}),
            )
        )
    write_tsv(
        out / "arm_a_control_i3951.tsv",
        ctrl_summary,
        [
            "target_id",
            "relation",
            "side",
            "n_two_half_hits",
            "n_low_oh",
            "n_continuous",
            "median_full_z",
            "median_full_ztv",
            "median_in_oh_pct",
            "median_out_oh_pct",
            "median_worst_oh_ratio_all",
            "n_chroms_hit",
        ],
    )

    arm_a_cand_cont = [r for r in arm_a_hits if r["target_role"] == "candidate" and r["continuity_flag"] == "continuous_all_carrier"]
    for r in arm_a_cand_cont:
        m = afan_meta.get(r["target_id"], {})
        r["meta_country"] = m.get("country", "")
        r["meta_site"] = m.get("site", "")
        r["meta_mean_ce"] = m.get("mean_ce", "")
        r["meta_date_range"] = m.get("group", "")
    afan_panel_lookup = {r["genetic_id"]: "afanasievo_unpaneled" for r in afan_panel}
    arm_a_merged = merge_tracts(arm_a_cand_cont, afan_panel_lookup)
    tract_fields = [
        "target_id",
        "target_master_id",
        "panel",
        "country",
        "site",
        "mean_ce",
        "date_range",
        "direction",
        "chrom",
        "side",
        "start_cm",
        "end_cm",
        "length_cm",
        "start_bp",
        "end_bp",
        "span_mb",
        "n_windows",
        "locus_ids",
        "max_full_z",
        "max_full_ztv",
        "min_worst_oh_all",
        "min_worst_oh_tv",
        "max_min_hmm_tv_gain",
        "min_rank_z",
        "min_rank_ztv",
    ]
    write_tsv(out / "arm_a_afanasievo_tracts.tsv", arm_a_merged, tract_fields)

    # 3. Arm B: 32-panel 11,503-profile metadata, hotspot + span filter, enrichment, merged tracts, multi-chr carriers
    tp_rows = read_tsv(work / "target_32panel_dated/panel.tsv")
    gid_to_panel = {r["genetic_id"]: canonical_panel(r) for r in tp_rows}
    panel_sizes = Counter(gid_to_panel.values())

    # Sort Arm B continuous hits deterministically
    arm_b_hits_all.sort(key=lambda r: (int(r["chrom"]), float(r["start_cm"]), r["locus_id"], r["target_id"]))
    win_counts: Counter[tuple[int, float, float, str]] = Counter()
    win_meta: dict[tuple[int, float, float, str], tuple[int, int, float]] = {}
    for r in arm_b_hits_all:
        key = (int(r["chrom"]), float(r["start_cm"]), float(r["end_cm"]), locus_side(r["locus_id"]))
        win_counts[key] += 1
        s_bp, e_bp = int(r["start_bp"]), int(r["end_bp"])
        win_meta[key] = (s_bp, e_bp, (e_bp - s_bp) / 1e6)

    hotspot_rows: list[dict[str, object]] = []
    for key, cnt in sorted(win_counts.items(), key=lambda x: (-x[1], x[0])):
        ch, s_cm, e_cm, side = key
        s_bp, e_bp, span_mb = win_meta[key]
        reasons = []
        if cnt > args.max_hits_per_window:
            reasons.append(f"hotspot_gt_{args.max_hits_per_window}")
        if span_mb > args.max_span_mb:
            reasons.append(f"span_gt_{int(args.max_span_mb)}Mb")
        if reasons:
            hotspot_rows.append(
                dict(
                    chrom=ch,
                    start_cm=s_cm,
                    end_cm=e_cm,
                    side=side,
                    start_bp=s_bp,
                    end_bp=e_bp,
                    span_mb=round(span_mb, 3),
                    cm_per_mb=round((e_cm - s_cm) / max(span_mb, 1e-6), 3),
                    n_continuous_hits=cnt,
                    filter_reason=";".join(reasons),
                )
            )
    write_tsv(
        out / "arm_b_hotspot_audit.tsv",
        hotspot_rows,
        [
            "chrom",
            "start_cm",
            "end_cm",
            "side",
            "start_bp",
            "end_bp",
            "span_mb",
            "cm_per_mb",
            "n_continuous_hits",
            "filter_reason",
        ],
    )

    clean_hits: list[dict[str, str]] = []
    annotated_hits: list[dict[str, object]] = []
    for r in arm_b_hits_all:
        key = (int(r["chrom"]), float(r["start_cm"]), float(r["end_cm"]), locus_side(r["locus_id"]))
        cnt = win_counts[key]
        span_mb = (int(r["end_bp"]) - int(r["start_bp"])) / 1e6
        reasons = []
        if cnt > args.max_hits_per_window:
            reasons.append(f"hotspot_gt_{args.max_hits_per_window}")
        if span_mb > args.max_span_mb:
            reasons.append(f"span_gt_{int(args.max_span_mb)}Mb")
        is_clean = len(reasons) == 0
        row_out = dict(r)
        row_out["panel"] = gid_to_panel.get(r["target_id"], canonical_panel(r))
        row_out["side"] = locus_side(r["locus_id"])
        row_out["span_mb"] = round(span_mb, 3)
        row_out["window_hit_count"] = cnt
        row_out["is_clean_euchromatic"] = "1" if is_clean else "0"
        row_out["filter_reason"] = "clean" if is_clean else ";".join(reasons)
        annotated_hits.append(row_out)
        if is_clean:
            clean_hits.append(r)

    hit_fields = list(arm_b_hits_all[0].keys()) + [
        "panel",
        "side",
        "span_mb",
        "window_hit_count",
        "is_clean_euchromatic",
        "filter_reason",
    ]
    write_tsv(out / "arm_b_continuous_hits.tsv", annotated_hits, hit_fields)

    # Merged clean tracts in Arm B
    arm_b_merged = merge_tracts(clean_hits, gid_to_panel)
    write_tsv(out / "arm_b_merged_tracts.tsv", arm_b_merged, tract_fields)

    # Multi-chromosome carriers (>=2 distinct chromosomes among merged clean tracts with min_rank_z <= 3)
    by_ind_tracts: dict[str, list[dict[str, object]]] = defaultdict(list)
    for t in arm_b_merged:
        if int(t["min_rank_z"]) <= 3:
            by_ind_tracts[str(t["target_id"])].append(t)

    multichr_rows: list[dict[str, object]] = []
    multichr_panel_counts: Counter[str] = Counter()
    for tid, tlist in by_ind_tracts.items():
        chroms = sorted({int(t["chrom"]) for t in tlist})
        if len(chroms) < 2:
            continue
        tlist_sorted = sorted(tlist, key=lambda x: (int(x["chrom"]), float(x["start_cm"]), str(x["side"])))
        t0 = tlist_sorted[0]
        panel = str(t0["panel"])
        multichr_panel_counts[panel] += 1
        pat_chrs = sorted({int(t["chrom"]) for t in tlist_sorted if t["side"] == "PAT"})
        mat_chrs = sorted({int(t["chrom"]) for t in tlist_sorted if t["side"] == "MAT"})
        total_cm = round(sum(float(t["length_cm"]) for t in tlist_sorted), 3)
        n_rank1 = sum(1 for t in tlist_sorted if int(t["min_rank_z"]) == 1)
        dirs = Counter(str(t["direction"]) for t in tlist_sorted)
        overall_dir = "backward" if dirs.get("backward", 0) > 0 else "forward"
        summary_str = ",".join(
            f"c{t['chrom']}{str(t['side'])[0]}({int(round(float(t['length_cm'])))}cM,r{t['min_rank_z']})"
            for t in tlist_sorted
        )
        multichr_rows.append(
            dict(
                target_id=tid,
                target_master_id=t0["target_master_id"],
                panel=panel,
                country=t0["country"],
                site=t0["site"],
                mean_ce=t0["mean_ce"],
                date_range=t0["date_range"],
                direction=overall_dir,
                n_chroms=len(chroms),
                n_tracts=len(tlist_sorted),
                n_rank1_tracts=n_rank1,
                total_cm=total_cm,
                n_pat_chroms=len(pat_chrs),
                n_mat_chroms=len(mat_chrs),
                parental_bias=("PAT_only" if pat_chrs and not mat_chrs else ("MAT_only" if mat_chrs and not pat_chrs else "both")),
                tracts_summary=summary_str,
            )
        )
    multichr_rows.sort(key=lambda x: (-int(x["n_chroms"]), -float(x["total_cm"]), -int(x["n_rank1_tracts"]), str(x["target_id"])))
    write_tsv(
        out / "arm_b_multichr_carriers.tsv",
        multichr_rows,
        [
            "target_id",
            "target_master_id",
            "panel",
            "country",
            "site",
            "mean_ce",
            "date_range",
            "direction",
            "n_chroms",
            "n_tracts",
            "n_rank1_tracts",
            "total_cm",
            "n_pat_chroms",
            "n_mat_chroms",
            "parental_bias",
            "tracts_summary",
        ],
    )

    # Panel enrichment table across all panels present in target_32panel_dated
    all_cont_p = Counter(gid_to_panel.get(r["target_id"], canonical_panel(r)) for r in arm_b_hits_all)
    clean_p = Counter(gid_to_panel.get(r["target_id"], canonical_panel(r)) for r in clean_hits)
    rk3_p = Counter(gid_to_panel.get(r["target_id"], canonical_panel(r)) for r in clean_hits if int(r["collection_rank_z"]) <= 3)
    rk1_p = Counter(gid_to_panel.get(r["target_id"], canonical_panel(r)) for r in clean_hits if int(r["collection_rank_z"]) == 1)
    back_tracts_p = Counter(str(t["panel"]) for t in arm_b_merged if t["direction"] == "backward")

    enrich_rows: list[dict[str, object]] = []
    for p, n_prof in sorted(panel_sizes.items(), key=lambda x: (-clean_p[x[0]] / max(1, x[1]), -x[1], x[0])):
        c_all, c_cln, c_r3, c_r1 = all_cont_p[p], clean_p[p], rk3_p[p], rk1_p[p]
        enrich_rows.append(
            dict(
                panel=p,
                n_profiles=n_prof,
                all_continuous_hits=c_all,
                all_cont_per_1k=round(1000.0 * c_all / n_prof, 2),
                clean_hits=c_cln,
                clean_per_1k=round(1000.0 * c_cln / n_prof, 2),
                clean_rank_le3=c_r3,
                clean_rank1=c_r1,
                rank1_per_1k=round(1000.0 * c_r1 / n_prof, 2),
                backward_clean_tracts=back_tracts_p[p],
                multichr_ind_rank_le3=multichr_panel_counts[p],
            )
        )
    write_tsv(
        out / "arm_b_panel_enrichment.tsv",
        enrich_rows,
        [
            "panel",
            "n_profiles",
            "all_continuous_hits",
            "all_cont_per_1k",
            "clean_hits",
            "clean_per_1k",
            "clean_rank_le3",
            "clean_rank1",
            "rank1_per_1k",
            "backward_clean_tracts",
            "multichr_ind_rank_le3",
        ],
    )

    # 4. Three-horizon shared loci (Karasuk-3 + >=1 non-control Arm A Afanasievo + >=1 earlier Arm B Steppe rank<=3)
    afan_by_locus: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in arm_a_cand_cont:
        afan_by_locus[r["locus_id"]].append(r)

    steppe_panels = {"pontic_volga_steppe_ba", "central_europe_steppe_ba"}
    yam_by_locus: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in clean_hits:
        p = gid_to_panel.get(r["target_id"], canonical_panel(r))
        if p in steppe_panels and r["direction"] == "backward" and int(r["collection_rank_z"]) <= 3:
            yam_by_locus[r["locus_id"]].append(r)

    three_h_rows: list[dict[str, object]] = []
    for lid in sorted(set(afan_by_locus) & set(yam_by_locus)):
        af_lst = sorted(afan_by_locus[lid], key=lambda x: -float(x["full_z"]))
        ym_lst = sorted(yam_by_locus[lid], key=lambda x: (int(x["collection_rank_z"]), -float(x["full_z"])))
        r0 = ym_lst[0]
        three_h_rows.append(
            dict(
                locus_id=lid,
                chrom=int(r0["chrom"]),
                start_cm=float(r0["start_cm"]),
                end_cm=float(r0["end_cm"]),
                start_bp=int(r0["start_bp"]),
                end_bp=int(r0["end_bp"]),
                side=locus_side(lid),
                members=r0["members"],
                n_afanasievo=len(af_lst),
                n_earlier_steppe=len(ym_lst),
                best_steppe_rank_z=min(int(x["collection_rank_z"]) for x in ym_lst),
                afanasievo_carriers="; ".join(
                    f"{x['target_id']}({x['meta_site'].split('(')[0].strip()},{x['meta_mean_ce']})" for x in af_lst
                ),
                earlier_steppe_carriers="; ".join(
                    f"{x['target_id']}({x['meta_site'].split('(')[0].strip()},{x['meta_mean_ce']},r{x['collection_rank_z']})"
                    for x in ym_lst
                ),
            )
        )
    three_h_rows.sort(key=lambda x: (-(int(x["n_afanasievo"]) + int(x["n_earlier_steppe"])), int(x["best_steppe_rank_z"]), int(x["chrom"]), float(x["start_cm"])))
    write_tsv(
        out / "three_horizon_loci.tsv",
        three_h_rows,
        [
            "locus_id",
            "chrom",
            "start_cm",
            "end_cm",
            "start_bp",
            "end_bp",
            "side",
            "members",
            "n_afanasievo",
            "n_earlier_steppe",
            "best_steppe_rank_z",
            "afanasievo_carriers",
            "earlier_steppe_carriers",
        ],
    )

    uniq_3h_win = {(int(r["chrom"]), float(r["start_cm"]), float(r["end_cm"]), str(r["side"])) for r in three_h_rows}
    print(
        f"Study 63 analysis complete: Arm A {len(arm_a_merged)} merged Afanasievo tracts; "
        f"Arm B {len(clean_hits)}/{len(arm_b_hits_all)} clean euchromatic hits "
        f"({sum(int(r['collection_rank_z']) <= 3 for r in clean_hits)} rank<=3, "
        f"{sum(int(r['collection_rank_z']) == 1 for r in clean_hits)} rank#1), "
        f"{len(arm_b_merged)} merged tracts ({sum(t['direction']=='backward' for t in arm_b_merged)} backward), "
        f"{len(multichr_rows)} multi-chr carriers ({dict(multichr_panel_counts)}), "
        f"{len(three_h_rows)} three-horizon phased loci ({len(uniq_3h_win)} unique windows)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
