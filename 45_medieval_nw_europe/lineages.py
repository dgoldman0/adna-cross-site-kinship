#!/usr/bin/env python3
"""Compare Study 45 Medieval and Early Modern Northwestern Europe (400-1850 CE) focal
uniparental lineages (including Study 43 BAM-recovered PRJEB53564 mtDNA calls) and burial
dates against the live 17-panel pinned genetic-networks release (073ec56a...) plus Study 44
(44_medieval_mediterranean) using Discovery's official Evidence loader and pinned YFull 14 +
PhyloTree RSRS 17.2 reference trees, and extend Study 44's trees.tsv monotonically for
registry integration.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path[:0] = [str(ROOT), str(ROOT / "03_adaptive_kinship")]
import registry_dates
from panels import digest, read, write

REGISTRY_RELEASE = "073ec56aba7e41b30f4d0c8e9205b6fba10ceae189a7aa36d4cde8ab5125864b"
NETWORKS = (
    "aegean_anatolia_ba", "carpathian_migration", "dulan", "iron_age_kazakhstan",
    "iron_age_nw_europe", "jewish", "lake_sevan", "mediterranean", "middle_east",
    "pacific", "punic_greek_med", "roman_anatolia", "roman_balkans", "roman_iberia",
    "roman_italy", "xinjiang", "xiongnu_mongolia",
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
        base = label.split("+")[0].split("(")[0].strip()
        return base or None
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
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks checkout")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    ap.add_argument(
        "--study44-dir",
        type=Path,
        default=ROOT / "44_medieval_mediterranean",
        help="Study 44 directory for base trees.tsv and cross-comparison",
    )
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.chronology import Birth

    release_dir = args.registry / "releases" / REGISTRY_RELEASE
    panel, ev, times, _audit = registry_dates.load(args.registry, REGISTRY_RELEASE, NETWORKS)
    par_maps = load_reference_trees(args.refs)

    # Load Study 43 canonical supplemental mtDNA calls for PRJEB53564 burials
    supp_mt_by_gid = {}
    supp_path = release_dir / "context/supplemental/prjeb53564_mt.tsv"
    if supp_path.exists():
        for r in read(supp_path):
            if r["system"] == "mt" and r["support"] in ("supported", "reported") and not json.loads(r["flags"]):
                supp_mt_by_gid[r["genetic_id"]] = r["branch"]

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
            person=pid,
            master_id=pmeta.get("master_id", pid),
            networks=",".join(pmeta.get("networks", [])),
            site=pmeta.get("site", ""),
            date=pmeta.get("date", ""),
            birth=times[pid],
            raw_branch=obs["branch"],
            norm_branch=br,
            path=lineage_path(br, par_maps[sys_k]),
        ))

    # Also include Study 44 focal calls for pre-release cross-comparison
    s44_people_path = args.study44_dir / "outputs" / "people.tsv"
    if s44_people_path.exists():
        for r in read(s44_people_path):
            if r["group"] != "focal" or r["genetic_id"] in panel.people:
                continue
            b44 = Birth.observed(int(r["early"]), int(r["late"]), 0, 100)
            mt_v = r["mt"] if r["mt"] not in ("", "..", "NA") else supp_mt_by_gid.get(r["genetic_id"], "")
            for sys_k, val in (("Y", r["y"]), ("mt", mt_v)):
                br = normalize_branch(val, sys_k)
                if not br:
                    continue
                net_calls[sys_k].append(dict(
                    person=r["genetic_id"],
                    master_id=r["master_id"],
                    networks="medieval_mediterranean",
                    site=r["locality"],
                    date=r["date"],
                    birth=b44,
                    raw_branch=val,
                    norm_branch=br,
                    path=lineage_path(br, par_maps[sys_k]),
                ))

    clusters = read(OUT / "clusters.tsv") if (OUT / "clusters.tsv").exists() else []
    member_cluster = {}
    for cl in clusters:
        for m in cl["members"].split(","):
            member_cluster[m] = cl["cluster_id"]

    focal = [r for r in read(OUT / "people.tsv") if r["group"] == "focal"]
    self_overlap = sorted({fp["genetic_id"] for fp in focal if fp["genetic_id"] in panel.people})
    matches = []
    supp_used = 0
    for fp in focal:
        birth = Birth.observed(int(fp["early"]), int(fp["late"]), 0, 100)
        cid = member_cluster.get(fp["master_id"], "-")
        mt_val = fp["mt"]
        if mt_val in ("", "..", "NA") and fp["genetic_id"] in supp_mt_by_gid:
            mt_val = supp_mt_by_gid[fp["genetic_id"]]
            supp_used += 1
        for sys_k, raw_q in (("Y", fp["y"]), ("mt", mt_val)):
            norm_q = normalize_branch(raw_q, sys_k)
            if not norm_q:
                continue
            q_path = lineage_path(norm_q, par_maps[sys_k])
            for nc in net_calls[sys_k]:
                if nc["person"] == fp["genetic_id"] or nc["master_id"] == fp["master_id"]:
                    continue
                state, shared = compare_branches(norm_q, q_path, nc["norm_branch"], nc["path"])
                if state != "none":
                    gap = registry_dates.minimum_gap(birth, nc["birth"])
                    if registry_dates.within(gap) or (cid != "-" and state == "exact"):
                        matches.append(dict(
                            cluster_id=cid,
                            focal_site=fp["site"],
                            focal_master=fp["master_id"],
                            focal_id=fp["genetic_id"],
                            focal_date=fp["date"],
                            system=sys_k,
                            focal_branch=raw_q,
                            net_person=nc["person"],
                            net_panels=nc["networks"],
                            net_site=nc["site"],
                            net_date=nc["date"],
                            net_branch=nc["raw_branch"],
                            match_type=state,
                            shared_node=shared,
                            min_birth_gap_yr=gap if gap is not None else "NA",
                            within_180yr=int(registry_dates.within(gap)),
                        ))
    matches.sort(key=lambda r: (
        registry_dates.sort_gap(r), r["match_type"] != "exact",
        r["system"] != "Y", r["focal_master"], r["net_person"],
    ))
    cols = [
        "cluster_id", "focal_site", "focal_master", "focal_id", "focal_date", "system",
        "focal_branch", "net_person", "net_panels", "net_site", "net_date", "net_branch",
        "match_type", "shared_node", "min_birth_gap_yr", "within_180yr",
    ]
    write(OUT / "lineage_matches.tsv", matches, cols)

    lin_inputs = []
    for p, acc in (
        (release_dir / "merged.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
        (release_dir / "context/merged/lineages.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
        (args.refs / "y.json", "Yleaf YFull 14 reference tree"),
        (args.refs / "mt.xml", "PhyloTree RSRS 17.2 reference tree"),
    ):
        lin_inputs.append(dict(input_id=p.name, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "lineage_inputs.tsv", lin_inputs)

    # Extend Study 44's trees.tsv monotonically (which itself extends 17-panel + Study 43)
    base_trees = args.study44_dir / "outputs" / "trees.tsv"
    if not base_trees.exists():
        base_trees = release_dir / "context/merged/trees.tsv"
    tree_nodes = {}
    for r in read(base_trees):
        tree_nodes[(r["system"], r["branch"])] = (r["parent"], int(r["depth"]))
    for fp in focal:
        mt_val = fp["mt"]
        if mt_val in ("", "..", "NA") and fp["genetic_id"] in supp_mt_by_gid:
            mt_val = supp_mt_by_gid[fp["genetic_id"]]
        for sys_k, val in (("Y", fp["y"]), ("mt", mt_val)):
            if val in ("", "..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)", "n/a (<2x coverage)", "inconclusive") or val.startswith("possibly "):
                continue
            path = lineage_path(val, par_maps[sys_k])
            if path is None:
                continue
            for depth, node in enumerate(path):
                parent = "" if depth == 0 else path[depth - 1]
                tree_nodes[(sys_k, node)] = (parent, depth)
    tree_rows = [
        dict(system=sys_k, branch=br, parent=par, depth=dep)
        for (sys_k, br), (par, dep) in sorted(tree_nodes.items())
    ]
    write(OUT / "trees.tsv", tree_rows, ["system", "branch", "parent", "depth"])
    print(f"Wrote {len(tree_rows)} reference tree nodes to {OUT / 'trees.tsv'}")

    n180 = sum(r["within_180yr"] for r in matches)
    n_exact180 = sum(1 for r in matches if r["match_type"] == "exact" and r["within_180yr"])
    n_y_exact180 = sum(1 for r in matches if r["system"] == "Y" and r["match_type"] == "exact" and r["within_180yr"])
    print(
        f"medieval_nw_europe: {len(focal)} focal (self_in_registry={len(self_overlap)}, supp_mt_used={supp_used}) "
        f"vs {len(panel.people)}+S44 people | "
        f"retained={len(matches)} (<=180yr={n180}, exact&<=180yr={n_exact180}, Y_exact&<=180yr={n_y_exact180})"
    )


if __name__ == "__main__":
    main()
