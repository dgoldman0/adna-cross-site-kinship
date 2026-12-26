#!/usr/bin/env python3
"""Assemble the curated ~240-pair Stage-2 target queue and 4 balanced shards for
Study 64 Wave 5 (10_unified_deep_sweep) from Step A triage tables.

Prioritizes:
  - T0_identity_audit: Unannotated cross-panel & within-panel duplicate/bleed suspects
  - T1_xpanel_seams: Cross-panel bridges touching Study 64 (excl. Pacific/Guam drift spam)
  - T2_s64_parked_xsite: Contemporary (<=300 yr) + reproducible parked Study 64 cross-site leads
  - T3_s64_new_global_xsite: Newly surfaced global cross-site Study 64 leads (stratified by panel)
  - T4_s64_wsite_merges: Fragmented cemetery component merges & high-signal rescues
  - T5_s64_parked_wsite_rescues: Parked date-gap (>100 yr), compressed-site, and AADR/TV rescues
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

STUDY64_PANELS = frozenset({
    "mainland_se_asia",
    "oceania_australia_ext",
    "sub_saharan_africa",
    "south_caucasus",
    "east_asia_tibet_sw",
    "east_asia_plains_ne_jp_kr",
    "south_asia_himalayas",
    "siberia_far_east",
    "central_asia_bmac_steppe",
})
JOMON_SITES = frozenset({
    "Rokutsu Shell Mound", "Kosaku Shell Midden", "Ikawazu", "Odake Shell Midden",
    "Funagura Shell Midden", "Kamikuroiwa Rock Shelter", "Nagabaka", "Funadomari",
    "Higashimyo", "Iwashita", "Todo",
})
SAN_HG_SITES = frozenset({
    "Oakhurst Rockshelter", "Matjes River", "Gr. Brak Riv. Cave", "Cape St Francis",
    "Ballito Bay", "St Helena Bay", "Faraoskop", "Champagne Castle", "Kasteelberg",
    "Byneskranskop", "Doonside",
})


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-triage", type=Path, required=True)
    ap.add_argument("--out-triage", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--shards", type=int, default=4)
    args = ap.parse_args()

    # Existing measured links & holds from genetic-networks release
    existing_links: set[tuple[str, str]] = set()
    valid_people: set[str] = set()
    for line in (args.registry / "merged.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "person":
            valid_people.add(r["id"])
        elif r.get("kind") == "link":
            existing_links.add(tuple(sorted((r["a"], r["b"]))))

    holds: set[tuple[str, str]] = set()
    for line in (args.registry / "context/merged/pedigrees.jsonl").open(encoding="utf-8"):
        r = json.loads(line)
        if r.get("kind") == "arm" and r.get("evidence") == "hold":
            holds.add(tuple(sorted((r["a"], r["b"]))))

    selected: dict[tuple[str, str], dict[str, str]] = {}

    def add(a: str, b: str, tier: str, note: str, *, allow_existing: bool = False) -> bool:
        a, b = sorted((a.strip(), b.strip()))
        if not a or not b or a == b:
            return False
        if a not in valid_people or b not in valid_people:
            return False
        pk = (a, b)
        if pk in selected or pk in holds:
            return False
        if (not allow_existing) and pk in existing_links:
            return False
        selected[pk] = dict(a=a, b=b, tier=tier, note=note)
        return True

    # T0: Identity / cross-library bleed suspects
    for a, b, note in [
        ("BSB004.AG", "KLK002.AG", "xpanel_review_bleed_PRJEB42930"),
        ("BQ4623.AG", "BQ4625.AG", "beiqian_24x_cov_bleed_or_dup"),
        ("M21.TW", "M24_Wd.TW", "wadian_low_cov_dup_or_bleed"),
        ("NAG012.AG.SG", "NAG038.AG.SG", "nagabaka_opp_sex_wrong_bam_warn"),
    ]:
        add(a, b, "T0_identity_audit", note)

    # T1: Cross-panel seams touching Study 64
    xp_s64 = [r for r in read_tsv(args.work_triage / "xpanel_unaudited_study64.tsv") if r["is_primary"] == "1"]
    # Always include R11653 x R11713 (Beniamin jewish x south_caucasus)
    add("R11653.SG", "R11713.SG", "T1_xpanel_seams", "beniamin_jewish_x_south_caucasus")
    # Stratify by panel pair so no single drift pair swamps T1
    xp_caps = {
        ("east_asia_tibet_sw", "south_asia_himalayas"): 10,
        ("dulan", "south_asia_himalayas"): 4,
        ("dulan", "east_asia_tibet_sw"): 4,
        ("oceania_australia_ext", "oceania_isea"): 6,
        ("oceania_australia_ext", "pacific"): 2,
        ("east_asia_tibet_sw", "oceania_isea"): 3,
        ("mainland_se_asia", "east_asia_tibet_sw"): 5,
        ("sub_saharan_africa", "swahili_coast"): 4,
        ("sub_saharan_africa", "americas"): 2,
        ("central_asia_bmac_steppe", "siberia_far_east"): 8,
        ("pontic_volga_steppe_ba", "siberia_far_east"): 6,
        ("central_asia_bmac_steppe", "steppe_altai"): 5,
        ("siberia_far_east", "steppe_altai"): 5,
        ("east_asia_plains_ne_jp_kr", "siberia_far_east"): 4,
        ("central_asia_bmac_steppe", "east_asia_plains_ne_jp_kr"): 4,
        ("americas", "siberia_far_east"): 2,
    }
    xp_taken: Counter[tuple[str, str]] = Counter()
    # Sort favoring lineage_180yr / aadr_rel / close km / strong r_all
    def xp_rank(r: dict) -> tuple:
        km = float(r["km"]) if r["km"] else 99999.0
        gap = int(r["gap_yr"]) if r["gap_yr"] else 999
        return (
            not bool(r["aadr_rel"]),
            not (bool(r["lineage_180yr"]) and km <= 1600),
            km > 500,
            gap > 300,
            float(r["r_all"]),
        )
    for r in sorted(xp_s64, key=xp_rank):
        p1, p2 = sorted((r["panels_a"].split(",")[0], r["panels_b"].split(",")[0]))
        pair_key = (p1, p2)
        if "jewish" in pair_key and not (r["km"] and float(r["km"]) < 50):
            continue
        cap = xp_caps.get(pair_key, 3)
        if xp_taken[pair_key] >= cap:
            continue
        # Skip extreme distance > 3000 km unless lineage match or cap <= 2 drift check
        km = float(r["km"]) if r["km"] else 99999.0
        if km > 3000 and not r["lineage_180yr"] and pair_key not in (("sub_saharan_africa", "americas"), ("americas", "siberia_far_east")):
            continue
        if add(r["a"], r["b"], "T1_xpanel_seams", f"{p1}_x_{p2}_km={r['km']}_r={r['r_all']}"):
            xp_taken[pair_key] += 1

    # Also include any cross-panel Study 64 component bridge not yet added (top 6 non-Pacific/non-Tibet-Nepal)
    cb = read_tsv(args.work_triage / "component_bridges.tsv")
    cb_xp_n = 0
    for r in cb:
        if r["involves_study64"] != "1" or r["best_bucket"] != "05a_xpanel_unaudited_study64":
            continue
        ps = {r["panels_a"].split(",")[0], r["panels_b"].split(",")[0]}
        if ps <= {"oceania_australia_ext", "pacific", "oceania_isea"} or ps == {"east_asia_tibet_sw", "south_asia_himalayas"}:
            continue
        if cb_xp_n >= 6:
            break
        if add(r["best_a"], r["best_b"], "T1_xpanel_seams", f"comp_bridge_{r['comp_1']}_{r['comp_2']}"):
            cb_xp_n += 1

    # T2: Parked Study 64 cross-site leads (all contemporary <=300 yr primary + all reg-reproducible)
    rec = read_tsv(args.out_triage / "s64_parked_reconciliation.tsv")
    rec_cs = [r for r in rec if r["geo"] == "cross_site"]
    jomon_cs_cnt = 0
    for r in sorted(rec_cs, key=lambda x: (int(x["date_gap_yr"] or 9999) > 300, float(x["global_r_all"] or 1.0))):
        is_jomon = (r["site_a"] in JOMON_SITES or r["site_b"] in JOMON_SITES)
        if is_jomon:
            if jomon_cs_cnt >= 3:
                continue
            jomon_cs_cnt += 1
        gap = int(r["date_gap_yr"] or 9999)
        is_repro = ("reproducible" in r["queue_reason"])
        if (gap <= 300 and r["global_primary"] == "1") or (is_repro and gap <= 500):
            add(r["a"], r["b"], "T2_s64_parked_xsite", f"{r['panel']}_gap={gap}_why={r['queue_reason'][:40]}")
    # Add 2 explicit diachronic drift controls from parked xsite (Kamchatka x Ol'skaia + Dzudzuana x Kotias Klde)
    add("KMT002.SG", "M0831.SG", "T2_s64_parked_xsite", "siberia_kamchatka_drift_ctrl")
    add("I11857.SG", "NEO283.SG", "T2_s64_parked_xsite", "south_caucasus_paleo_drift_ctrl")

    # T3: Newly surfaced global cross-site Study 64 leads (not in parked, stratified by panel)
    xs_s64 = [
        r for r in read_tsv(args.work_triage / "xsite_unaudited_study64.tsv")
        if r["is_primary"] == "1" and r["s64_parked_distant"] == "0"
    ]
    # All 6 south_caucasus xsite primary leads
    for r in xs_s64:
        if r["panels_a"] == "south_caucasus":
            add(r["a"], r["b"], "T3_s64_new_global_xsite", f"south_caucasus_km={r['km']}_r={r['r_all']}")
    # High-priority global cross-site component bridges (e.g. Tuzovskie-Bugry-1 <-> Novoaltaysk, Mustang, Qulongsazha)
    for r in cb:
        if r["involves_study64"] != "1" or r["best_bucket"] != "06a_xsite_unaudited_study64":
            continue
        if r["site_a"] in JOMON_SITES or r["site_b"] in JOMON_SITES or r["site_a"] in SAN_HG_SITES or r["site_b"] in SAN_HG_SITES:
            continue
        if int(r["n_primary"]) >= 4 and (r["gap_yr"] == "" or int(r["gap_yr"]) <= 200):
            if float(r["best_r_all"]) <= 0.968:
                add(r["best_a"], r["best_b"], "T3_s64_new_global_xsite", f"xsite_comp_bridge_{r['panels_a']}_n={r['n_primary']}")

    # Stratified top new global cross-site per panel (non-drift + 2 drift controls per drift pocket)
    xs_caps = {
        "mainland_se_asia": 6,
        "south_asia_himalayas": 6,
        "east_asia_tibet_sw": 5,
        "east_asia_plains_ne_jp_kr": 5,
        "siberia_far_east": 8,
        "central_asia_bmac_steppe": 6,
        "sub_saharan_africa": 3,
        "oceania_australia_ext": 3,
    }
    xs_taken: Counter[str] = Counter()
    xiaohe_cnt, jomon_new_cnt, san_new_cnt = 0, 0, 0
    for r in sorted(xs_s64, key=lambda x: (x["gap_yr"] == "" or int(x["gap_yr"]) > 300, not bool(x["lineage_180yr"]), float(x["r_all"]))):
        p = r["panels_a"].split(",")[0]
        if p == "south_caucasus" or xs_taken[p] >= xs_caps.get(p, 0):
            continue
        if r["gap_yr"] != "" and int(r["gap_yr"]) > 300:
            continue
        if "Xiaohe" in (r["site_a"], r["site_b"]):
            if xiaohe_cnt >= 2:
                continue
            xiaohe_cnt += 1
        if r["site_a"] in JOMON_SITES or r["site_b"] in JOMON_SITES:
            if jomon_new_cnt >= 2:
                continue
            jomon_new_cnt += 1
        if r["site_a"] in SAN_HG_SITES or r["site_b"] in SAN_HG_SITES:
            if san_new_cnt >= 2:
                continue
            san_new_cnt += 1
        if add(r["a"], r["b"], "T3_s64_new_global_xsite", f"{p}_km={r['km']}_r={r['r_all']}"):
            xs_taken[p] += 1

    # T4: Within-site fragmented cemetery component merges (best representative per unique component pair)
    seen_cmerge: set[tuple[str, str]] = set()
    t4_cnt = 0
    for r in cb:
        if r["involves_study64"] != "1" or r["best_bucket"] != "07a_withinsite_unaudited_study64":
            continue
        if r["site_a"] in JOMON_SITES or r["site_a"] in SAN_HG_SITES:
            continue
        ck = tuple(sorted((r["comp_1"], r["comp_2"])))
        if ck in seen_cmerge:
            continue
        if int(r["n_primary"]) >= 2 or float(r["best_r_all"]) <= 0.92 or r["any_aadr_rel"] == "1":
            if add(r["best_a"], r["best_b"], "T4_s64_wsite_merges", f"{r['panels_a']}_{r['site_a'][:20]}_n={r['n_primary']}"):
                seen_cmerge.add(ck)
                t4_cnt += 1
        if t4_cnt >= 45:
            break

    # T5: Parked Study 64 within-site date-gap (>100 yr), compressed-site, small-pocket & high-signal rescues
    rec_ws = [r for r in rec if r["geo"] == "within_site"]
    # (a) All parked date_gap_gt100 (reproducible on main or tv_only)
    for r in rec_ws:
        if "date_gap_gt100" in r["queue_reason"] and r["global_in_leads"] == "1":
            add(r["a"], r["b"], "T5_s64_parked_wsite_rescues", f"{r['panel']}_dategap={r['date_gap_yr']}")
    # (b) Top parked compressed-site & small-pocket leads (capped per site so one site doesn't swamp)
    comp_site_taken: Counter[str] = Counter()
    for r in sorted(rec_ws, key=lambda x: float(x["global_r_all"] or 1.0)):
        if ("compressed_site" in r["queue_reason"] or "small_pocket" in r["queue_reason"]) and r["global_primary"] == "1":
            sk = f"{r['panel']}:{r['site_a']}"
            if comp_site_taken[sk] >= 4:
                continue
            if add(r["a"], r["b"], "T5_s64_parked_wsite_rescues", f"{r['panel']}_comp_or_pocket_r={r['global_r_all']}"):
                comp_site_taken[sk] += 1
    # (c) Top parked within-site tv_lead / no_12cm_seg with strong signal (global_r <= 0.90 or aadr_relation)
    w_extra_taken: Counter[str] = Counter()
    for r in sorted(rec_ws, key=lambda x: (not bool(x["aadr_relation"]), float(x["global_r_all"] or 1.0))):
        if r["site_a"] in JOMON_SITES or r["site_a"] in SAN_HG_SITES:
            continue
        if r["global_primary"] != "1":
            continue
        gr = float(r["global_r_all"] or 1.0)
        if not (gr <= 0.89 or r["aadr_relation"] or (r["panel"] in ("south_caucasus", "mainland_se_asia", "sub_saharan_africa", "south_asia_himalayas") and gr <= 0.95)):
            continue
        if w_extra_taken[r["panel"]] >= 6:
            continue
        if add(r["a"], r["b"], "T5_s64_parked_wsite_rescues", f"{r['panel']}_parked_ws_r={r['global_r_all']}"):
            w_extra_taken[r["panel"]] += 1

    # Write targets_all.tsv, shards, and exclude_holds.tsv (including BSB004 x KLK002)
    rows = sorted(selected.values(), key=lambda x: (x["tier"], x["a"], x["b"]))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out_dir / "targets_all.tsv", rows, ["a", "b", "tier", "note"])

    # Round-robin sharding so each shard gets an even mix of tiers & runtimes
    for s in range(args.shards):
        s_rows = rows[s::args.shards]
        write_tsv(args.out_dir / f"targets_s{s}.tsv", s_rows, ["a", "b"])

    # Export exclude_holds.tsv
    hold_rows = [dict(a=a, b=b) for a, b in sorted(holds | {("BSB004.AG", "KLK002.AG")})]
    write_tsv(args.out_dir / "exclude_holds.tsv", hold_rows, ["a", "b"])

    print(f"Built {len(rows)} Stage-2 targets across {args.shards} shards ({len(hold_rows)} excluded holds):")
    for tier, cnt in sorted(Counter(r["tier"] for r in rows).items()):
        print(f"  {tier:32s}: {cnt}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
