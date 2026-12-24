#!/usr/bin/env python3
"""Monotonically extend the current 22-panel genetic-networks trees.tsv with all
YFull 14 (y.json) and PhyloTree RSRS 17.2 (mt.xml) branches observed across
Study 50's oceania_isea (182 profiles) and americas (1,223 profiles) panels.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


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


def lineage_path(node: str, par_map: dict[str, str | None]):
    if node not in par_map:
        return None
    out, cur, seen = [], node, set()
    while cur is not None and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = par_map.get(cur)
    return list(reversed(out))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base-trees", type=Path, required=True, help="Current genetic-networks trees.tsv")
    ap.add_argument("--refs", type=Path, required=True, help="Directory holding y.json and mt.xml")
    args = ap.parse_args()

    par_maps = load_reference_trees(args.refs)
    base_rows = read_tsv(args.base_trees)
    nodes = {(r["system"], r["branch"]): (r["parent"], int(r["depth"])) for r in base_rows}
    n_before = len(nodes)

    added_by_sys = {"Y": 0, "mt": 0}
    for sub in ("oceania_isea", "americas"):
        prows = [r for r in read_tsv(HERE / sub / "outputs" / "people.tsv") if r["group"] == "focal"]
        for r in prows:
            for sys_k, col in (("Y", "y"), ("mt", "mt")):
                val = (r.get(col) or "").strip()
                if not val or val in ("..", "NA", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)", "rCRS") or ";" in val:
                    continue
                # Exact match on the reference tree (matching extensions.py projection exact lookup)
                path = lineage_path(val, par_maps[sys_k])
                if path is None:
                    continue
                for depth, node in enumerate(path):
                    parent = "" if depth == 0 else path[depth - 1]
                    key = (sys_k, node)
                    if key not in nodes:
                        nodes[key] = (parent, depth)
                        added_by_sys[sys_k] += 1
                    else:
                        if nodes[key] != (parent, depth):
                            raise RuntimeError(f"Non-monotonic tree conflict at {key}: {nodes[key]} vs {(parent, depth)}")

    out_rows = [
        dict(system=s, branch=b, parent=par, depth=dep)
        for (s, b), (par, dep) in sorted(nodes.items())
    ]
    write_tsv(OUT / "trees.tsv", out_rows, ["system", "branch", "parent", "depth"])
    print(f"Extended trees.tsv monotonically: {n_before} -> {len(out_rows)} (+{len(out_rows)-n_before}: Y=+{added_by_sys['Y']}, mt=+{added_by_sys['mt']})")


if __name__ == "__main__":
    main()
