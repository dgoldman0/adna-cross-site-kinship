#!/usr/bin/env python3
"""Compare Study 47 (47_north_africa/: maghreb_canaries and nubia_kulubnarti) focal
uniparental lineages and burial dates against the pinned 19-panel genetic-networks
release (cd1cc150...) using Discovery's official Evidence loader and pinned YFull 14 +
PhyloTree RSRS 17.2 reference trees, and extend trees.tsv monotonically.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

sys.path[:0] = [str(ROOT), str(ROOT / "03_adaptive_kinship")]
import registry_dates
from panels import digest, read, write

REGISTRY_RELEASE = "cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a"
NETWORKS = (
    "aegean_anatolia_ba", "carpathian_migration", "dulan", "iron_age_kazakhstan",
    "iron_age_nw_europe", "jewish", "lake_sevan", "medieval_mediterranean",
    "medieval_nw_europe", "mediterranean", "middle_east", "pacific", "punic_greek_med",
    "roman_anatolia", "roman_balkans", "roman_iberia", "roman_italy",
    "xinjiang", "xiongnu_mongolia",
)


def load_reference_trees(refs_dir: Path):
    y_children = json.loads((refs_dir / "y.json").read_text(encoding="utf-8"))
    mt_root = ET.parse(refs_dir / "mt.xml").getroot()
    mt_children = {
        n.get("name"): [c.get("name") for c in n.findall("haplogroup")]
        for n in mt_root.iter("haplogroup")
    }
    parents = {}
    for system, children, origin in (
        ("Y", y_children, 'ROOT (Y-Chromosome "Adam")'),
        ("mt", mt_children, "mtMRCA"),
    ):
        par = {origin: None}
        for node, kids in children.items():
            for child in kids:
                par[child] = node
        parents[system] = par
    return parents


def normalize_branch(label: str, system: str):
    if not label or label in ("..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)", "n/a (<2x coverage)", "-", "CT", "inconclusive"):
        return None
    label = label.strip()
    if label.startswith("possibly "):
        return None
    if system == "mt":
        return label.split("+")[0].split("(")[0].strip() or None
    return label


def lineage_path(node: str, par_map: dict[str, str | None]):
    if node not in par_map:
        return None
    out, cur, seen = [], node, set()
    while cur is not None and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = par_map.get(cur)
    return list(reversed(out))


def compare_branches(raw1: str, p1, raw2: str, p2):
    if raw1 == raw2:
        return "exact", raw1
    if p1 is None or p2 is None:
        return "none", ""
    if p1[-1] in p2:
        return "ancestor_of_net", p1[-1]
    if p2[-1] in p1:
        return "descendant_of_net", p2[-1]
    return "none", ""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--refs", type=Path, required=True)
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.chronology import Birth

    release_dir = args.registry / "releases" / REGISTRY_RELEASE
    panel, ev, times, _audit = registry_dates.load(args.registry, REGISTRY_RELEASE, NETWORKS)
    par_maps = load_reference_trees(args.refs)

    net_calls = {"Y": [], "mt": []}
    for obs in ev.observations.values():
        sys_k = obs["system"]
        if sys_k not in ("Y", "mt"):
            continue
        if obs["flags"] or obs["support"] not in ("reported", "supported"):
            continue
        br = normalize_branch(obs["branch"], sys_k)
        if not br:
            continue
        pid = obs["person"]
        pmeta = panel.people[pid]
        net_calls[sys_k].append(dict(
            person=pid, master_id=pmeta.get("master_id", pid),
            networks=",".join(pmeta.get("networks", [])),
            site=pmeta.get("site", ""), date=pmeta.get("date", ""),
            birth=times[pid], raw_branch=obs["branch"], norm_branch=br,
            path=lineage_path(br, par_maps[sys_k]),
        ))

    base_trees = release_dir / "context/merged/trees.tsv"
    tree_nodes = {}
    for r in read(base_trees):
        tree_nodes[(r["system"], r["branch"])] = (r["parent"], int(r["depth"]))

    for sub in ("maghreb_canaries", "nubia_kulubnarti"):
        out_dir = HERE / sub / "outputs"
        clusters = read(out_dir / "clusters.tsv") if (out_dir / "clusters.tsv").exists() else []
        member_cluster = {m: cl["cluster_id"] for cl in clusters for m in cl["members"].split(",") if m}
        focal = [r for r in read(out_dir / "people.tsv") if r["group"] == "focal"]
        matches = []
        for fp in focal:
            birth = Birth.observed(int(fp["early"]), int(fp["late"]), 0, 100)
            cid = member_cluster.get(fp["master_id"], "-")
            for sys_k, raw_q in (("Y", fp["y"]), ("mt", fp["mt"])):
                norm_q = normalize_branch(raw_q, sys_k)
                if not norm_q:
                    continue
                q_path = lineage_path(norm_q, par_maps[sys_k])
                if q_path is not None:
                    for depth, node in enumerate(q_path):
                        tree_nodes[(sys_k, node)] = ("" if depth == 0 else q_path[depth - 1], depth)
                for nc in net_calls[sys_k]:
                    if nc["person"] == fp["genetic_id"] or nc["master_id"] == fp["master_id"]:
                        continue
                    state, shared = compare_branches(norm_q, q_path, nc["norm_branch"], nc["path"])
                    if state != "none":
                        gap = registry_dates.minimum_gap(birth, nc["birth"])
                        if registry_dates.within(gap) or (cid != "-" and state == "exact"):
                            matches.append(dict(
                                cluster_id=cid, focal_site=fp["site"], focal_master=fp["master_id"],
                                focal_id=fp["genetic_id"], focal_date=fp["date"], system=sys_k,
                                focal_branch=raw_q, net_person=nc["person"], net_panels=nc["networks"],
                                net_site=nc["site"], net_date=nc["date"], net_branch=nc["raw_branch"],
                                match_type=state, shared_node=shared,
                                min_birth_gap_yr=gap if gap is not None else "NA",
                                within_180yr=int(registry_dates.within(gap)),
                            ))
        matches.sort(key=lambda r: (registry_dates.sort_gap(r), r["match_type"] != "exact", r["system"] != "Y", r["focal_master"], r["net_person"]))
        cols = [
            "cluster_id", "focal_site", "focal_master", "focal_id", "focal_date", "system",
            "focal_branch", "net_person", "net_panels", "net_site", "net_date", "net_branch",
            "match_type", "shared_node", "min_birth_gap_yr", "within_180yr",
        ]
        write(out_dir / "lineage_matches.tsv", matches, cols)
        lin_inputs = []
        for p, acc in (
            (release_dir / "merged.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
            (release_dir / "context/merged/lineages.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
            (args.refs / "y.json", "Yleaf YFull 14 reference tree"),
            (args.refs / "mt.xml", "PhyloTree RSRS 17.2 reference tree"),
        ):
            lin_inputs.append(dict(input_id=p.name, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
        write(out_dir / "lineage_inputs.tsv", lin_inputs)
        n180 = sum(r["within_180yr"] for r in matches)
        n_ex = sum(1 for r in matches if r["match_type"] == "exact" and r["within_180yr"])
        print(f"[{sub}] {len(focal)} focal vs {len(panel.people)} registry | matches={len(matches)} (<=180yr={n180}, exact<=180yr={n_ex})")

    tree_rows = [dict(system=s, branch=b, parent=par, depth=dep) for (s, b), (par, dep) in sorted(tree_nodes.items())]
    (HERE / "outputs").mkdir(parents=True, exist_ok=True)
    write(HERE / "outputs/trees.tsv", tree_rows, ["system", "branch", "parent", "depth"])
    print(f"Wrote {len(tree_rows)} extended tree nodes to {HERE / 'outputs/trees.tsv'}")


if __name__ == "__main__":
    main()
