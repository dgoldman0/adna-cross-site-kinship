#!/usr/bin/env python3
"""Part A of Study 61 (61_network_sweep_32panel):
Complete 32-panel (11,510-person) cross-panel uniparental lineage and graph sweep on
canonical-registry-v1 release ca634257... using standalone context/merged/lineages.jsonl
and context/merged/projection.jsonl (Yleaf YFull 14 + PhyloTree RSRS 17.2, including
audited Y-DNA crosswalk and supplemental BAM-recovered calls).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [str(ROOT / "03_adaptive_kinship")]
from panels import digest, write

RELEASE = "ca634257abef6cd5e86aad45b3ee1530655a66a6a6e558ba88ae4988dbc09c35"
NEW_SINCE_53 = {
    "slavic_period",
    "viking_scandinavia",
    "central_europe_steppe_ba",
    "central_europe_neolithic_ca",
    "pontic_volga_steppe_ba",
}
NEW_SINCE_57 = {
    "central_europe_steppe_ba",
    "central_europe_neolithic_ca",
    "pontic_volga_steppe_ba",
}


def ancestors(node: str, par: dict[str, str | None]) -> list[str]:
    out, cur, seen = [], node, set()
    while cur is not None and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = par.get(cur)
    return out


def parse_fallback_date(date_str: str, mean_ce: str | None) -> tuple[int, int] | None:
    s = (date_str or "").strip()
    m = re.search(r"(\d+)\s*(?:cal)?BCE\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (-int(m.group(1)) - 100, int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?BCE", s)
    if m:
        return (-int(m.group(1)) - 100, -int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (int(m.group(1)) - 100, int(m.group(2)))
    if mean_ce not in (None, "", "..", "NA"):
        try:
            mid = int(round(float(mean_ce)))
            return (mid - 250, mid + 150)
        except ValueError:
            pass
    return None


def person_panels(prof: dict) -> frozenset[str]:
    nets = prof.get("source_networks") or prof.get("networks") or []
    return frozenset(nets)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks repo")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery repo")
    ap.add_argument("--release", default=RELEASE, help="Release SHA under <registry>/releases/")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    sys.path.insert(0, str(args.registry.resolve()))
    from genetic_network.model import Panel
    from schema_v1 import encode

    rel_dir = args.registry / "releases" / args.release
    panel = Panel.read(rel_dir / "merged.jsonl")
    lm_panel = Panel.read(rel_dir / "alternatives/levant_modern.jsonl")

    # Main panel & evidence layer counts from counts.tsv
    main_panels = 0
    evidence_layers = 0
    with (rel_dir / "counts.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["role"] == "main":
                main_panels += 1
            elif row["role"] == "evidence":
                evidence_layers += 1

    pacific_sites: dict[str, str] = {}
    pac_path = rel_dir / "context/pacific/people.tsv"
    if pac_path.exists():
        with pac_path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                pacific_sites[row["person"]] = row.get("locality") or row.get("site") or "Mariana Islands"

    # Load births, holds, and family arms from merged pedigrees
    births: dict[str, tuple[int, int]] = {}
    holds: set[tuple[str, str]] = set()
    fam_arms: set[tuple[str, str]] = set()
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
        elif r["kind"] == "arm":
            pk = tuple(sorted((r["a"], r["b"])))
            ev = r["evidence"]
            if ev == "hold":
                holds.add(pk)
            elif ev in ("recorded", "parent_child"):
                fam_arms.add(pk)

    n_fallback = 0
    for pid, prof in panel.people.items():
        if pid not in births:
            fb = parse_fallback_date(prof.get("date", ""), prof.get("mean_ce"))
            if fb is not None:
                births[pid] = fb
                n_fallback += 1

    # Load projected reference trees, exact observations, AND audited Y crosswalk
    trees_par: dict[str, dict[str, str | None]] = {"Y": {}, "mt": {}}
    proj_obs: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    proj_cw: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    for line in (rel_dir / "context/merged/projection.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "tree":
            trees_par[r["system"]] = r["parents"]
        elif r["kind"] == "project":
            proj_obs[r["system"]] = r["observations"]
            proj_cw[r["system"]] = r.get("crosswalk", {})

    # Map each person -> (projected_branch, method, mapped_via, raw_branch)
    # Use standalone context/merged/lineages.jsonl (canonical-registry-v1)
    person_branch: dict[str, dict[str, tuple[str, str, str, str]]] = {"Y": {}, "mt": {}}
    for line in (rel_dir / "context/merged/lineages.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r.get("kind") != "observation":
            continue
        if r.get("flags"):
            continue
        sys_k = r["system"]
        if sys_k not in ("Y", "mt"):
            continue
        k = sha256(encode([r["source_sha256"], r["id"]]).encode()).hexdigest()
        if k in proj_obs[sys_k]:
            br, via = proj_obs[sys_k][k], "exact"
        elif k in proj_cw[sys_k]:
            br, via = proj_cw[sys_k][k], "crosswalk"
        else:
            continue
        prev = person_branch[sys_k].get(r["person"])
        if prev is None or r["method"] == "markers":
            person_branch[sys_k][r["person"]] = (br, r["method"], via, r.get("branch") or br)

    def birth_gap(a: str, b: str) -> int | None:
        ba, bb = births.get(a), births.get(b)
        if not ba or not bb:
            return None
        return max(0, max(ba[0], bb[0]) - min(ba[1], bb[1]))

    def involves_set(a: str, b: str, target: set[str]) -> int:
        na = person_panels(panel.people[a])
        nb = person_panels(panel.people[b])
        return int(bool((na | nb) & target))

    # Enumerate cross-panel matches <= 180 yr (and track within-panel exact duals separately)
    exact_rows = []
    panel_pair_counts: dict[tuple[str, str], Counter] = defaultdict(Counter)
    exact_sets = {"Y": set(), "mt": set()}
    nested_sets = {"Y": set(), "mt": set()}
    all_exact_sets = {"Y": set(), "mt": set()}
    supp_exact_cnt = 0
    cw_exact_cnt = 0
    new53_exact_cnt = 0
    new57_exact_cnt = 0

    for sys_k in ("Y", "mt"):
        par = trees_par[sys_k]
        pmap = person_branch[sys_k]
        by_node: dict[str, list[str]] = defaultdict(list)
        for pid, (br, *_rest) in pmap.items():
            if pid in panel.people:
                by_node[br].append(pid)

        for br, pids in sorted(by_node.items()):
            pids.sort()
            ancs = ancestors(br, par)
            # 1. Exact matches (same projected node)
            for i in range(len(pids)):
                a = pids[i]
                na = person_panels(panel.people[a])
                for j in range(i + 1, len(pids)):
                    b = pids[j]
                    pk = (a, b) if a < b else (b, a)
                    if pk in holds:
                        continue
                    gap = birth_gap(a, b)
                    if gap is None or gap > 180:
                        continue
                    all_exact_sets[sys_k].add(pk)
                    nb = person_panels(panel.people[b])
                    if na & nb:
                        continue
                    exact_sets[sys_k].add(pk)
                    p1, p2 = sorted((",".join(sorted(na)), ",".join(sorted(nb))))
                    panel_pair_counts[(p1, p2)][f"exact_{sys_k}"] += 1
                    _, ma, via_a, raw_a = pmap[pk[0]]
                    _, mb, via_b, raw_b = pmap[pk[1]]
                    has_supp = int("markers" in (ma, mb))
                    has_cw = int("crosswalk" in (via_a, via_b))
                    supp_exact_cnt += has_supp
                    cw_exact_cnt += has_cw
                    is_n53 = involves_set(pk[0], pk[1], NEW_SINCE_53)
                    is_n57 = involves_set(pk[0], pk[1], NEW_SINCE_57)
                    new53_exact_cnt += is_n53
                    new57_exact_cnt += is_n57
                    pa, pb = panel.people[pk[0]], panel.people[pk[1]]
                    exact_rows.append(dict(
                        a=pk[0], b=pk[1],
                        master_a=pa["master_id"], master_b=pb["master_id"],
                        panels_a=",".join(sorted(person_panels(pa))),
                        panels_b=",".join(sorted(person_panels(pb))),
                        site_a=pa.get("site") or pacific_sites.get(pk[0], ".."),
                        site_b=pb.get("site") or pacific_sites.get(pk[1], ".."),
                        date_a=pa["date"], date_b=pb["date"],
                        min_birth_gap_yr=gap,
                        system=sys_k,
                        branch=br,
                        raw_a=raw_a, raw_b=raw_b,
                        method_a=ma, method_b=mb,
                        via_a=via_a, via_b=via_b,
                        has_supplemental=has_supp,
                        has_crosswalk=has_cw,
                        involves_new_since_53=is_n53,
                        involves_new_since_57=is_n57,
                    ))
            # 2. Nested cross-panel matches (descendant br vs strict ancestor anc)
            for anc in ancs[1:]:
                anc_pids = by_node.get(anc)
                if not anc_pids:
                    continue
                for a in pids:
                    na = person_panels(panel.people[a])
                    for b in anc_pids:
                        nb = person_panels(panel.people[b])
                        if na & nb:
                            continue
                        pk = (a, b) if a < b else (b, a)
                        if pk in holds:
                            continue
                        gap = birth_gap(a, b)
                        if gap is None or gap > 180:
                            continue
                        nested_sets[sys_k].add(pk)
                        p1, p2 = sorted((",".join(sorted(na)), ",".join(sorted(nb))))
                        panel_pair_counts[(p1, p2)][f"nested_{sys_k}"] += 1

    dual_exact = exact_sets["Y"] & exact_sets["mt"]
    dual_any = (exact_sets["Y"] | nested_sets["Y"]) & (exact_sets["mt"] | nested_sets["mt"])
    all_dual_exact = all_exact_sets["Y"] & all_exact_sets["mt"]

    for r in exact_rows:
        r["dual_exact_y_mt"] = int((r["a"], r["b"]) in dual_exact)

    exact_rows.sort(
        key=lambda r: (
            -r["dual_exact_y_mt"], -r["involves_new_since_57"], -r["involves_new_since_53"],
            -r["has_crosswalk"], r["min_birth_gap_yr"], r["system"] != "Y",
            r["panels_a"], r["panels_b"], r["a"], r["b"],
        )
    )
    write(
        OUT / "lineage_exact_180yr.tsv",
        exact_rows,
        ["a", "b", "master_a", "master_b", "panels_a", "panels_b", "site_a", "site_b",
         "date_a", "date_b", "min_birth_gap_yr", "system", "branch", "raw_a", "raw_b",
         "method_a", "method_b", "via_a", "via_b", "has_supplemental", "has_crosswalk",
         "involves_new_since_53", "involves_new_since_57", "dual_exact_y_mt"],
    )

    # Compact cross-panel dual-exact summary table
    dual_rows = []
    by_pair_sys = {(r["a"], r["b"], r["system"]): r for r in exact_rows if r["dual_exact_y_mt"] == 1}
    for a, b in sorted(dual_exact):
        ry = by_pair_sys[(a, b, "Y")]
        rm = by_pair_sys[(a, b, "mt")]
        dual_rows.append(dict(
            a=a, b=b,
            master_a=ry["master_a"], master_b=ry["master_b"],
            panels_a=ry["panels_a"], panels_b=ry["panels_b"],
            site_a=ry["site_a"], site_b=ry["site_b"],
            date_a=ry["date_a"], date_b=ry["date_b"],
            min_birth_gap_yr=ry["min_birth_gap_yr"],
            y_branch=ry["branch"], y_raw_a=ry["raw_a"], y_raw_b=ry["raw_b"],
            y_via_a=ry["via_a"], y_via_b=ry["via_b"],
            mt_branch=rm["branch"],
            has_supplemental=int(ry["has_supplemental"] or rm["has_supplemental"]),
            has_crosswalk=int(ry["has_crosswalk"] or rm["has_crosswalk"]),
            involves_new_since_53=ry["involves_new_since_53"],
            involves_new_since_57=ry["involves_new_since_57"],
        ))
    write(OUT / "lineage_dual_exact_180yr.tsv", dual_rows)

    pcount_rows = []
    for (p1, p2), c in sorted(
        panel_pair_counts.items(),
        key=lambda kv: (-(kv[1]["exact_Y"] + kv[1]["exact_mt"]), -(kv[1]["nested_Y"] + kv[1]["nested_mt"]), kv[0]),
    ):
        pcount_rows.append(dict(
            panels_1=p1, panels_2=p2,
            exact_Y=c["exact_Y"], exact_mt=c["exact_mt"],
            nested_Y=c["nested_Y"], nested_mt=c["nested_mt"],
            total_exact=c["exact_Y"] + c["exact_mt"],
            total_any=c["exact_Y"] + c["exact_mt"] + c["nested_Y"] + c["nested_mt"],
        ))
    write(OUT / "lineage_panel_counts.tsv", pcount_rows)

    # Link components and family components
    def _components(edges: set[tuple[str, str]]) -> list[int]:
        adj = defaultdict(set)
        for a, b in edges:
            if a in panel.people and b in panel.people:
                adj[a].add(b)
                adj[b].add(a)
        seen_v, sizes = set(), []
        for u in adj:
            if u in seen_v:
                continue
            st, sz = [u], 0
            seen_v.add(u)
            while st:
                cur = st.pop()
                sz += 1
                for nb in adj[cur]:
                    if nb not in seen_v:
                        seen_v.add(nb)
                        st.append(nb)
            sizes.append(sz)
        sizes.sort(reverse=True)
        return sizes

    link_pairs = {tuple(sorted((lk.a, lk.b))) for lk in panel.links} - holds
    link_comps = _components(link_pairs)
    fam_comps = _components((link_pairs | fam_arms) - holds)
    fam_conn = sum(fam_comps)
    fam_iso = len(panel.people) - fam_conn

    write(OUT / "graph_summary.tsv", [dict(
        release=args.release,
        main_panels=main_panels,
        evidence_layers=evidence_layers,
        historical_people=len(panel.people),
        historical_roots=len(panel.roots),
        modern_participants=len(panel.modern),
        levant_modern_participants=len(lm_panel.modern),
        levant_modern_entries=len(lm_panel.entries),
        linked_pairs=len(link_pairs),
        measured_segments=len(panel.links),
        reviewed_holds=len(holds),
        fallback_birth_dates=n_fallback,
        link_components=len(link_comps),
        largest_link_component=link_comps[0] if link_comps else 0,
        family_components=len(fam_comps),
        largest_family_component=fam_comps[0] if fam_comps else 0,
        family_connected_people=fam_conn,
        family_isolated_people=fam_iso,
        projected_Y_people=len(person_branch["Y"]),
        projected_Y_crosswalk_people=sum(1 for v in person_branch["Y"].values() if v[2] == "crosswalk"),
        projected_mt_people=len(person_branch["mt"]),
        all_180yr_exact_Y=len(all_exact_sets["Y"]),
        all_180yr_exact_mt=len(all_exact_sets["mt"]),
        all_180yr_dual_exact=len(all_dual_exact),
        xpanel_180yr_exact_Y=len(exact_sets["Y"]),
        xpanel_180yr_nested_Y=len(nested_sets["Y"] - exact_sets["Y"]),
        xpanel_180yr_exact_mt=len(exact_sets["mt"]),
        xpanel_180yr_nested_mt=len(nested_sets["mt"] - exact_sets["mt"]),
        xpanel_180yr_dual_exact=len(dual_exact),
        xpanel_180yr_dual_any=len(dual_any),
        xpanel_180yr_exact_with_supp=supp_exact_cnt,
        xpanel_180yr_exact_with_crosswalk=cw_exact_cnt,
        xpanel_180yr_exact_new_since_53=new53_exact_cnt,
        xpanel_180yr_exact_new_since_57=new57_exact_cnt,
    )])

    inputs = []
    for fn, acc in (
        ("merged.jsonl", f"genetic-networks release {args.release}"),
        ("alternatives/levant_modern.jsonl", f"genetic-networks release {args.release}"),
        ("context/merged/pedigrees.jsonl", f"genetic-networks release {args.release}"),
        ("context/merged/lineages.jsonl", f"genetic-networks release {args.release}"),
        ("context/merged/projection.jsonl", f"genetic-networks release {args.release}"),
        ("context/merged/trees.tsv", f"genetic-networks release {args.release}"),
        ("context/merged/y_crosswalk.tsv", f"genetic-networks release {args.release}"),
        ("context/supplemental/prjeb53564_mt.tsv", f"genetic-networks release {args.release}"),
        ("context/supplemental/prjeb55223_norwich_y.tsv", f"genetic-networks release {args.release}"),
    ):
        p = rel_dir / fn
        inputs.append(dict(input_id=fn, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "registry_inputs.tsv", inputs)

    print(
        f"Part A complete ({len(panel.people)} people, {main_panels} main panels + {evidence_layers} evidence, "
        f"iso={fam_iso}, conn={fam_conn} in {len(fam_comps)} comps, fallback_births={n_fallback}): "
        f"proj_Y={len(person_branch['Y'])} (cw={sum(1 for v in person_branch['Y'].values() if v[2] == 'crosswalk')}), "
        f"proj_mt={len(person_branch['mt'])}, "
        f"xpanel_exact_Y={len(exact_sets['Y'])}, nested_Y={len(nested_sets['Y']-exact_sets['Y'])}, "
        f"xpanel_exact_mt={len(exact_sets['mt'])}, nested_mt={len(nested_sets['mt']-exact_sets['mt'])}, "
        f"xpanel_dual_exact={len(dual_exact)}, all_dual_exact={len(all_dual_exact)}, "
        f"supp={supp_exact_cnt}, cw={cw_exact_cnt}, new53={new53_exact_cnt}, new57={new57_exact_cnt}"
    )


if __name__ == "__main__":
    main()
