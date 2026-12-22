#!/usr/bin/env python3
"""
Compare Dulan and Hetian uniparental lineages and burial dates against the
837-person genetic-networks/current release using genetic-network-discovery's
official Evidence loader and pinned YFull 14 + PhyloTree RSRS 17.2 trees.
"""
import argparse
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

sys.path.insert(0, str(ROOT / "03_adaptive_kinship"))
from panels import digest, read, write
from cohort import REGISTRY_RELEASE, require

NETWORKS = ("jewish", "lake_sevan", "mediterranean", "middle_east", "pacific")


def load_reference_trees(refs_dir):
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


def normalize_branch(label, system):
    if not label or label in ("..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)", "-", "CT"):
        return None
    label = label.strip()
    if system == "mt":
        base = label.split("+")[0].split("(")[0].strip()
        return base or None
    return label


def lineage_path(node, par_map):
    if node not in par_map:
        return None
    out, cur, seen = [], node, set()
    while cur is not None and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = par_map.get(cur)
    return list(reversed(out))


def min_birth_gap(early1, late1, early2, late2):
    b1_lo, b1_hi = early1 - 100, late1
    b2_lo, b2_hi = early2 - 100, late2
    return max(0, max(b1_lo, b2_lo) - min(b1_hi, b2_hi))


def compare_branches(raw1, p1, raw2, p2):
    if raw1 == raw2:
        return "exact", raw1
    if p1 is None or p2 is None:
        return "none", ""
    if p1[-1] in p2:
        return "ancestor_of_net", p1[-1]
    if p2[-1] in p1:
        return "descendant_of_net", p2[-1]
    return "none", ""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks checkout")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from genetic_network.lineages import read as read_jsonl
    from genetic_network.lineages.evidence import Evidence

    release_dir = args.registry / "current"
    panel = Panel.read(release_dir / "merged.jsonl")
    mapping = read_jsonl(release_dir / "context/merged/lineages.jsonl")
    sources = {
        n: (Panel.read(release_dir / f"{n}.jsonl"), read_jsonl(release_dir / f"context/{n}/lineages.jsonl"))
        for n in NETWORKS
    }
    ev = Evidence(panel, mapping, sources)
    par_maps = load_reference_trees(args.refs)

    # Load birth ranges from context/merged/pedigrees.jsonl (or fallback to mean_ce +/- 100)
    net_births = {}
    ped_path = release_dir / "context/merged/pedigrees.jsonl"
    if ped_path.exists():
        for line in ped_path.open(encoding="utf-8"):
            d = json.loads(line)
            if d.get("kind") == "birth":
                net_births[d["person"]] = (int(d["early"]), int(d["late"]))

    # Index eligible registry observations per system
    net_calls = {"Y": [], "mt": []}
    for obs in ev.observations.values():
        sys_k = obs["system"]
        if sys_k not in ("Y", "mt"):
            continue
        if obs["flags"] or obs["support"] != "reported":
            continue
        br = normalize_branch(obs["branch"], sys_k)
        if not br:
            continue
        pid = obs["person"]
        pmeta = panel.people[pid]
        if pid in net_births:
            b_lo, b_hi = net_births[pid]
            early, late = b_lo + 100, b_hi
        else:
            mc = float(pmeta.get("mean_ce", 0))
            early, late = int(round(mc)) - 100, int(round(mc)) + 100
        net_calls[sys_k].append(dict(
            person=pid,
            master_id=pmeta.get("master_id", pid),
            networks=",".join(pmeta.get("networks", [])),
            site=pmeta.get("site", ""),
            date=pmeta.get("date", ""),
            early=early,
            late=late,
            raw_branch=obs["branch"],
            norm_branch=br,
            path=lineage_path(br, par_maps[sys_k]),
        ))

    for site_name in ("dulan", "hetian", "xinjiang"):
        sout = HERE / site_name / "outputs"
        if site_name == "xinjiang":
            clusters = read(sout / "clusters.tsv")
            member_cluster = {}
            for cl in clusters:
                for m in cl["members"].split(","):
                    member_cluster[m] = cl["cluster_id"]
            focal = [r for r in read(sout / "people.tsv") if r["master_id"] in member_cluster]
        else:
            member_cluster = {}
            focal = [r for r in read(sout / "people.tsv") if r["group"] == "focal"]
        matches = []
        for fp in focal:
            fe, fl = int(fp["early"]), int(fp["late"])
            for sys_k, col in (("Y", "y"), ("mt", "mt")):
                raw_q = fp[col]
                norm_q = normalize_branch(raw_q, sys_k)
                if not norm_q:
                    continue
                q_path = lineage_path(norm_q, par_maps[sys_k])
                for nc in net_calls[sys_k]:
                    state, shared = compare_branches(norm_q, q_path, nc["norm_branch"], nc["path"])
                    if state != "none":
                        gap = min_birth_gap(fe, fl, nc["early"], nc["late"])
                        row = dict(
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
                            min_birth_gap_yr=gap,
                            within_180yr=int(gap <= 180),
                        )
                        if site_name == "xinjiang":
                            row["cluster_id"] = member_cluster[fp["master_id"]]
                            row["focal_site"] = fp["site"]
                        matches.append(row)
        matches.sort(key=lambda r: (r["min_birth_gap_yr"], r["match_type"] != "exact", r["focal_master"], r["net_person"]))
        cols = [
            "focal_master", "focal_id", "focal_date", "system", "focal_branch", "net_person", "net_panels",
            "net_site", "net_date", "net_branch", "match_type", "shared_node", "min_birth_gap_yr", "within_180yr",
        ]
        if site_name == "xinjiang":
            cols = ["cluster_id", "focal_site"] + cols
        write(sout / "lineage_matches.tsv", matches, cols)
        n180 = sum(r["within_180yr"] for r in matches)
        n_exact = sum(1 for r in matches if r["match_type"] == "exact")
        n_exact180 = sum(1 for r in matches if r["match_type"] == "exact" and r["within_180yr"])
        print(
            f"{site_name}: {len(focal)} focal vs {len(panel.people)} registry people "
            f"(usable Y={len(net_calls['Y'])}, mt={len(net_calls['mt'])}) | "
            f"matches={len(matches)} (exact={n_exact}, <=180yr={n180}, exact&<=180yr={n_exact180})"
        )

    # Record registry and reference tree hashes in outputs/inputs.tsv
    inputs = [r for r in read(OUT / "inputs.tsv") if r["input_id"] not in ("merged.jsonl", "lineages.jsonl", "y.json", "mt.xml")]
    # Normalize legacy 'source' column to 'public_source_accession'
    norm_inputs = []
    for r in inputs:
        acc = r.get("public_source_accession") or r.get("source", "")
        if r["input_id"].startswith(("v66.p1_", "2M.geno")):
            acc = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
        norm_inputs.append(dict(input_id=r["input_id"], public_source_accession=acc, size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for p, acc in (
        (release_dir / "merged.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
        (release_dir / "context/merged/lineages.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
        (args.refs / "y.json", "Yleaf YFull 14 reference tree"),
        (args.refs / "mt.xml", "PhyloTree RSRS 17.2 reference tree"),
    ):
        norm_inputs.append(dict(input_id=p.name, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "inputs.tsv", norm_inputs)

    # Extend 27_registry_update/handoff/trees.tsv with exact-name YFull 14 & PhyloTree RSRS 17.2
    # paths for Dulan and Xinjiang so genetic-networks can bind branch projections across all panels.
    base_trees = ROOT / "27_registry_update/handoff/trees.tsv"
    if base_trees.exists():
        tree_nodes = {}
        for r in read(base_trees):
            tree_nodes[(r["system"], r["branch"])] = (r["parent"], int(r["depth"]))
        for site_name, focal_only in (("dulan", True), ("xinjiang", False)):
            for fp in read(HERE / site_name / "outputs/people.tsv"):
                if focal_only and fp["group"] != "focal":
                    continue
                for sys_k, col in (("Y", "y"), ("mt", "mt")):
                    val = fp[col]
                    if val in ("", "..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)"):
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


if __name__ == "__main__":
    main()
