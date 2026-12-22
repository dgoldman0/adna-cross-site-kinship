#!/usr/bin/env python3
"""Extend the pinned YFull 14 + PhyloTree RSRS 17.2 reference tree (trees.tsv) from
Study 36 (14-panel baseline) with all Study 37 Carpathian panel (1,611 people) Y and mtDNA
branches, and summarize uniparental branch overlap against the 14-panel genetic-networks release.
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

sys.path[:0] = [str(ROOT), str(ROOT / "03_adaptive_kinship"), str(HERE)]
import registry_dates
from panels import digest, read, write
from export_panel import is_panel_member

REGISTRY_RELEASE = "6236c6ae1db4b901d7b431d449b22142774d71c3da9a832d16ef00428b5da4a5"
NETWORKS = (
    "dulan", "iron_age_kazakhstan", "jewish", "lake_sevan",
    "mediterranean", "middle_east", "pacific", "punic_greek_med",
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
    if not label or label in ("..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)", "-", "CT"):
        return None
    label = label.strip()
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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--refs", type=Path, required=True)
    args = ap.parse_args()

    par_maps = load_reference_trees(args.refs)
    panel_people = [r for r in read(OUT / "people.tsv") if is_panel_member(r)]

    # Extend 36_punic_greek_med/outputs/trees.tsv
    base_trees = ROOT / "36_punic_greek_med/outputs/trees.tsv"
    tree_nodes = {}
    for r in read(base_trees):
        tree_nodes[(r["system"], r["branch"])] = (r["parent"], int(r["depth"]))
    for fp in panel_people:
        for sys_k, col in (("Y", "y"), ("mt", "mt")):
            val = fp[col]
            if (val in ("", "..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)",
                        "n/a (<2x coverage)", "inconclusive")
                    or val.startswith("possibly ")):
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

    release_dir = args.registry / "releases" / REGISTRY_RELEASE
    lin_inputs = []
    for p, acc in (
        (release_dir / "merged.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
        (release_dir / "context/merged/lineages.jsonl", f"genetic-networks release {REGISTRY_RELEASE}"),
        (args.refs / "y.json", "Yleaf YFull 14 reference tree"),
        (args.refs / "mt.xml", "PhyloTree RSRS 17.2 reference tree"),
    ):
        lin_inputs.append(dict(input_id=p.name, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    write(OUT / "lineage_inputs.tsv", lin_inputs)
    print(f"Extended trees.tsv to {len(tree_rows)} nodes for {len(panel_people)} Carpathian panel members.")


if __name__ == "__main__":
    main()
