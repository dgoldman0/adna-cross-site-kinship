#!/usr/bin/env python3
"""Assemble curated Study 55 (55_pan_mediterranean) summary tables from exported geekom TSVs
and local companion regional study outputs + synchronized Pan-Med lineage sweep.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

MED8 = [
    "aegean_anatolia_ba",
    "mediterranean",
    "punic_greek_med",
    "roman_iberia",
    "roman_italy",
    "roman_balkans",
    "roman_anatolia",
    "medieval_mediterranean",
]
MED8_SET = set(MED8)

REGIONAL_STUDIES = {
    "aegean_anatolia_ba": ROOT / "41_aegean_anatolia_ba/outputs",
    "punic_greek_med": ROOT / "36_punic_greek_med/outputs",
    "roman_iberia": ROOT / "32_roman_iberia/outputs",
    "roman_italy": ROOT / "34_roman_italy/outputs",
    "roman_balkans": ROOT / "04_eastern_mediterranean/balkans/outputs",
    "roman_anatolia": ROOT / "04_eastern_mediterranean/anatolia/outputs",
    "medieval_mediterranean": ROOT / "44_medieval_mediterranean/outputs",
}


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--graph-dir", type=Path, required=True, help="Directory with synchronized cohort panel.jsonl/pedigrees.jsonl/cohort_members.tsv")
    ap.add_argument("--lineage-dir", type=Path, required=True, help="Output directory of genetic_network.lineages --sweep")
    args = ap.parse_args()

    # Load synchronized cohort metadata
    members = {}
    panel_members: dict[str, set[str]] = defaultdict(set)
    mid_to_gid: dict[str, dict[str, str]] = defaultdict(dict)
    for r in csv.DictReader((args.graph_dir / "cohort_members.tsv").open(), delimiter="\t"):
        gid = r["id"]
        mid = r["master_id"]
        pans = [p for p in r["source_panels"].split(",") if p]
        members[gid] = dict(master_id=mid, cohort_role=r["cohort_role"], panels=set(pans))
        for p in pans:
            if p in MED8_SET:
                panel_members[p].add(gid)
                mid_to_gid[p][mid] = gid
                mid_to_gid[p][gid] = gid

    def ppan(gid: str) -> str:
        m = sorted(members[gid]["panels"] & MED8_SET)
        return m[0] if m else ",".join(sorted(members[gid]["panels"]))

    people_g = {}
    graph_links: set[tuple[str, str]] = set()
    for line in (args.graph_dir / "panel.jsonl").open():
        r = json.loads(line)
        if r.get("kind") == "person":
            people_g[r["id"]] = r
        elif r.get("kind") == "link":
            graph_links.add(tuple(sorted((r["a"], r["b"]))))

    ped_arms: dict[tuple[str, str], set[str]] = defaultdict(set)
    ped_holds: set[tuple[str, str]] = set()
    for line in (args.graph_dir / "pedigrees.jsonl").open():
        r = json.loads(line)
        if r.get("kind") == "arm":
            pair = tuple(sorted((r["a"], r["b"])))
            ped_arms[pair].add(r.get("evidence", ""))
            if r.get("evidence") == "hold":
                ped_holds.add(pair)

    sc_rows = list(csv.DictReader((OUT / "raw_screen.tsv").open(), delimiter="\t"))
    st_rows = list(csv.DictReader((OUT / "raw_stability.tsv").open(), delimiter="\t"))
    sc_map = {tuple(sorted((r["id1"], r["id2"]))): r for r in sc_rows}
    st_map = {tuple(sorted((r["id1"], r["id2"]))): r for r in st_rows}

    # Load prior regional study main_leads and distant_leads
    sp_trig_all: set[tuple[str, str]] = set()
    sp_stab_all: set[tuple[str, str]] = set()
    sp_dist_all: set[tuple[str, str]] = set()
    comp_rows = []

    for pname in MED8:
        mems = panel_members[pname]
        pm_trig = {p for p in sc_map if p[0] in mems and p[1] in mems}
        pm_stab = {p for p, r in st_map.items() if p[0] in mems and p[1] in mems and r.get("evidence") == "stable"}
        g_in_panel = {p for p in graph_links if p[0] in mems and p[1] in mems}
        g_stab = g_in_panel & pm_stab

        d = REGIONAL_STUDIES.get(pname)
        if d is None:
            comp_rows.append(dict(
                panel=pname, n_profiles=len(mems),
                graph_links=len(g_in_panel), graph_links_pm_stable=len(g_stab),
                sp_triggers="NA", pm_triggers_recovered="NA", sp_triggers_lost="NA",
                sp_stable="NA", pm_stable_recovered="NA", sp_stable_lost="NA",
                pm_total_triggers=len(pm_trig), pm_total_stable=len(pm_stab),
                pm_gained_triggers="NA", pm_gained_stable="NA",
                note="Earlier multi-stage panel without unified main_leads.tsv; benchmarked against merged.jsonl links",
            ))
            continue

        m2g = dict(mid_to_gid[pname])
        if (d / "people.tsv").exists():
            for r in csv.DictReader((d / "people.tsv").open(), delimiter="\t"):
                g = r.get("genetic_id") or r.get("id")
                m = r.get("master_id")
                if g in mems and m:
                    m2g[m] = g

        sp_trig: dict[tuple[str, str], dict] = {}
        sp_stab: dict[tuple[str, str], dict] = {}
        if (d / "distant_leads.tsv").exists():
            for r in csv.DictReader((d / "distant_leads.tsv").open(), delimiter="\t"):
                ga, gb = m2g.get(r["a"]), m2g.get(r["b"])
                if ga and gb:
                    sp_dist_all.add(tuple(sorted((ga, gb))))

        for r in csv.DictReader((d / "main_leads.tsv").open(), delimiter="\t"):
            ga, gb = m2g.get(r["a"]), m2g.get(r["b"])
            if not (ga and gb):
                continue
            pair = tuple(sorted((ga, gb)))
            if r.get("trigger") == "1":
                sp_trig[pair] = r
                sp_trig_all.add(pair)
                if r.get("evidence") == "stable":
                    sp_stab[pair] = r
                    sp_stab_all.add(pair)

        rec_t = sp_trig.keys() & pm_trig
        lost_t = sp_trig.keys() - pm_trig
        rec_s = sp_stab.keys() & pm_stab
        lost_s = sp_stab.keys() - pm_stab
        new_t = pm_trig - sp_trig.keys()
        new_s = pm_stab - sp_stab.keys()
        note = ""
        if pname == "medieval_mediterranean":
            note = "Sole lost trigger is I3810 x LP115_5 (asymmetric cross-site false trigger in Study 44)"
        elif pname == "aegean_anatolia_ba":
            note = "Sole dropped stable link is I13518 x I19364 (8/20 votes); +17 triggers mainly Lasithi cave kindred"
        elif pname == "roman_iberia":
            note = "+5 includes 3 endogamous holds (I3983xI4054, ldo048x249, ldo058x263) + Lucena I35948xI37207 + asymmetric I35898xI35943"
        elif pname == "punic_greek_med":
            note = "+2 is duplicate hold EV19xEV7A + Smiljan I23995xI23996"
        comp_rows.append(dict(
            panel=pname, n_profiles=len(mems),
            graph_links=len(g_in_panel), graph_links_pm_stable=len(g_stab),
            sp_triggers=len(sp_trig), pm_triggers_recovered=len(rec_t), sp_triggers_lost=len(lost_t),
            sp_stable=len(sp_stab), pm_stable_recovered=len(rec_s), sp_stable_lost=len(lost_s),
            pm_total_triggers=len(pm_trig), pm_total_stable=len(pm_stab),
            pm_gained_triggers=len(new_t), pm_gained_stable=len(new_s),
            note=note,
        ))

    # Add 7-study total row
    reg_only = [r for r in comp_rows if r["sp_triggers"] != "NA"]
    comp_rows.append(dict(
        panel="TOTAL_7_REGIONAL",
        n_profiles=sum(int(r["n_profiles"]) for r in reg_only),
        graph_links=sum(int(r["graph_links"]) for r in reg_only),
        graph_links_pm_stable=sum(int(r["graph_links_pm_stable"]) for r in reg_only),
        sp_triggers=sum(int(r["sp_triggers"]) for r in reg_only),
        pm_triggers_recovered=sum(int(r["pm_triggers_recovered"]) for r in reg_only),
        sp_triggers_lost=sum(int(r["sp_triggers_lost"]) for r in reg_only),
        sp_stable=sum(int(r["sp_stable"]) for r in reg_only),
        pm_stable_recovered=sum(int(r["pm_stable_recovered"]) for r in reg_only),
        sp_stable_lost=sum(int(r["sp_stable_lost"]) for r in reg_only),
        pm_total_triggers=sum(int(r["pm_total_triggers"]) for r in reg_only),
        pm_total_stable=sum(int(r["pm_total_stable"]) for r in reg_only),
        pm_gained_triggers=sum(int(r["pm_gained_triggers"]) for r in reg_only),
        pm_gained_stable=sum(int(r["pm_gained_stable"]) for r in reg_only),
        note="Excludes mediterranean (no main_leads.tsv), 3 cross-panel cemetery seams, and 1 jewish-anchor Hvar link",
    ))

    write_tsv(OUT / "single_panel_comparison.tsv", comp_rows, list(comp_rows[0].keys()))

    # 2. Build annotated triggers.tsv (all 214 triggers)
    trig_rows = []
    for pair in sorted(sc_map):
        a, b = pair
        sr = sc_map[pair]
        tr = st_map.get(pair, {})
        pa, pb = ppan(a), ppan(b)
        sa, sb = people_g[a].get("site", ""), people_g[b].get("site", "")
        trig_rows.append(dict(
            a=a, b=b, panel_a=pa, panel_b=pb, cross_panel=int(pa != pb),
            site_a=sa, site_b=sb, same_site=int(sa == sb),
            mean_ce_a=people_g[a].get("mean_ce", ""), mean_ce_b=people_g[b].get("mean_ce", ""),
            overlap=sr["overlap"], tv=sr["tv"],
            adjusted=sr["adjusted"], adjusted_tv=sr["adjusted_tv"],
            z=sr["z"], z_tv=sr["z_tv"],
            min_chr_post1=sr["min_chr_post1"], n_chr_hi_post1=sr["n_chr_hi_post1"],
            screen_call=sr["call"],
            stability_evidence=tr.get("evidence", "not_in_stability"),
            priority_votes=tr.get("priority_votes", "NA"),
            priority_window=tr.get("priority_window", "NA"),
            in_graph_links=int(pair in graph_links),
            in_pedigrees=int(pair in ped_arms),
            is_reviewed_hold=int(pair in ped_holds),
            in_sp_main_trigger=int(pair in sp_trig_all),
            in_sp_main_stable=int(pair in sp_stab_all),
            in_sp_distant_leads=int(pair in sp_dist_all),
        ))
    trig_rows.sort(key=lambda r: (-int(r["cross_panel"]), -float(r["z"]), r["a"], r["b"]))
    write_tsv(OUT / "triggers.tsv", trig_rows, list(trig_rows[0].keys()))

    # 3. Build lineage_summary.tsv & dual_exact_lineages.tsv
    l_matches = list(csv.DictReader((args.lineage_dir / "matches.tsv").open(), delimiter="\t"))
    l_sum = list(csv.DictReader((args.lineage_dir / "summary.tsv").open(), delimiter="\t"))[0]
    pair_counts = Counter()
    pair_sys: dict[tuple[str, str], dict[str, dict]] = defaultdict(dict)
    for r in l_matches:
        a, b = sorted((r["a"], r["b"]))
        pa, pb = sorted((ppan(a), ppan(b)))
        pair_counts[(pa, pb, r["system"])] += 1
        pair_sys[(a, b)][r["system"]] = r

    lin_rows = []
    seen_pp = sorted({(pa, pb) for pa, pb, _ in pair_counts})
    for pa, pb in seen_pp:
        ny = pair_counts[(pa, pb, "Y")]
        nm = pair_counts[(pa, pb, "mt")]
        lin_rows.append(dict(
            panel_a=pa, panel_b=pb, cross_panel=int(pa != pb),
            exact_y=ny, exact_mt=nm, exact_total=ny + nm,
        ))
    lin_rows.sort(key=lambda r: (-int(r["cross_panel"]), -int(r["exact_total"]), r["panel_a"], r["panel_b"]))
    write_tsv(OUT / "lineage_summary.tsv", lin_rows, ["panel_a", "panel_b", "cross_panel", "exact_y", "exact_mt", "exact_total"])

    dual_auto = {tuple(sorted((r["a"], r["b"]))): r for r in csv.DictReader((OUT / "dual_exact_autosomal.tsv").open(), delimiter="\t")}
    dual_out = []
    for pair, sysmap in sorted(pair_sys.items()):
        if "Y" in sysmap and "mt" in sysmap:
            da = dual_auto.get(pair, {})
            dual_out.append(dict(
                a=pair[0], b=pair[1],
                panel_a=da.get("panel_a", ppan(pair[0])),
                panel_b=da.get("panel_b", ppan(pair[1])),
                cross_panel=int(ppan(pair[0]) != ppan(pair[1])),
                site_a=da.get("site_a", people_g[pair[0]].get("site", "")),
                site_b=da.get("site_b", people_g[pair[1]].get("site", "")),
                mean_ce_a=da.get("mean_ce_a", ""), mean_ce_b=da.get("mean_ce_b", ""),
                y_branch=sysmap["Y"]["shared"], mt_branch=sysmap["mt"]["shared"],
                gap_years=sysmap["Y"]["gap_years"],
                in_graph_links=da.get("in_graph_links", "0"),
                ak_status=da.get("status", ""), ak_overlap=da.get("overlap", ""),
                ak_adjusted=da.get("adjusted", ""), ak_z=da.get("z", ""), ak_z_tv=da.get("z_tv", ""),
            ))
    write_tsv(OUT / "dual_exact_lineages.tsv", dual_out, list(dual_out[0].keys()))

    # 4. Build inputs.tsv provenance manifest
    cm_rows = list(csv.DictReader((OUT / "cohort_manifest.tsv").open(), delimiter="\t"))
    inp_rows = []
    for r in cm_rows:
        if r["sha256"]:
            inp_rows.append(dict(role=f"cohort_{r['kind']}", artifact=r["name"], count=r["count"], sha256=r["sha256"], note=r["note"]))
    inp_rows.append(dict(role="spec", artifact="55_pan_mediterranean/cohort_spec.json", count="1", sha256=file_sha256(HERE / "cohort_spec.json"), note="cohort_schema: 1"))
    inp_rows.append(dict(role="lineage_sweep", artifact="projection_sha256", count=l_sum["matches"], sha256=l_sum["projection_sha256"], note=f"max_gap=180 exact_only=1 dual_exact={l_sum['dual_exact_matches']}"))
    write_tsv(OUT / "inputs.tsv", inp_rows, ["role", "artifact", "count", "sha256", "note"])

    # Clean redundant raw scratch files now folded into curated tables
    for fn in ("raw_screen.tsv", "raw_stability.tsv", "dual_exact_autosomal.tsv"):
        p = OUT / fn
        if p.exists():
            p.unlink()

    print(f"Wrote single_panel_comparison.tsv ({len(comp_rows)}), triggers.tsv ({len(trig_rows)}), lineage_summary.tsv ({len(lin_rows)}), dual_exact_lineages.tsv ({len(dual_out)}), inputs.tsv ({len(inp_rows)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
