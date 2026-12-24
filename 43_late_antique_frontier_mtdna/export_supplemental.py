#!/usr/bin/env python3
"""Export Study 43 PRJEB53564 mtDNA recoveries in the portable supplemental-lineage standard
and extend the pinned YFull 14 + PhyloTree RSRS 17.2 reference tree (trees.tsv)."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

MT_CALLS = OUT / "phase1_mt_calls.tsv"
BASE_TREES = ROOT / "42_iron_age_nw_europe/outputs/trees.tsv"
MT_XML = ROOT / "21_lineage_branches/work/refs/mt.xml"
MT_XML_SHA256 = "6f517e79d3148abee3cb670017caa919f507d531d0493b6bd7f3f83140294de8"

SOURCE_ACCESSION = "PRJEB53564 doi:10.1038/s41586-022-05247-2 (Study 43 phase1_mt_calls.tsv)"
RESOLUTION = "NUMT-masked BAM consensus (HaploGrep 3 phylotree-rcrs@17.3)"

SUPP_COLS = [
    "genetic_id", "master_id", "system", "assay", "method", "branch",
    "tree", "version", "resolution", "support", "flags",
    "source_accession", "source_run", "source_sha256",
    "build", "orientation", "supporting_ref", "conflicting_ref",
    "missing_ref", "callable_ref", "qc_tier",
]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_phylotree(xml_path: Path) -> dict[str, str | None]:
    if sha256_file(xml_path) != MT_XML_SHA256:
        raise ValueError(f"Unexpected mt.xml digest: {sha256_file(xml_path)}")
    root = ET.parse(xml_path).getroot()
    parents: dict[str, str | None] = {}

    def walk(elem: ET.Element, parent: str | None) -> None:
        name = elem.attrib.get("name")
        if name:
            parents[name] = parent
        for child in elem:
            if child.tag.endswith("haplogroup"):
                walk(child, name or parent)

    walk(root, None)
    return parents


def lineage_path(branch: str, parents: dict[str, str | None]) -> list[str] | None:
    if branch not in parents:
        return None
    path: list[str] = []
    cur: str | None = branch
    while cur is not None:
        path.append(cur)
        cur = parents[cur]
    path.reverse()
    return path


def count_tokens(text: str) -> int:
    s = text.strip()
    return 0 if not s else len(s.split())


def count_remaining(text: str) -> int:
    s = text.strip()
    if not s:
        return 0
    # Entries follow "<mut> (<category>)" pairs separated by spaces.
    return s.count("(")


def main() -> None:
    mt_sha = sha256_file(MT_CALLS)
    with MT_CALLS.open(encoding="utf-8", newline="") as f:
        mt_rows = list(csv.DictReader(f, delimiter="\t"))

    supp_rows: list[dict[str, str]] = []
    for r in sorted(mt_rows, key=lambda x: x["genetic_id"]):
        gid = r["genetic_id"].strip()
        mid = r["master_id"].strip()
        run = r["run_accession"].strip()
        tier = r["mt_qc_tier"].strip()
        branch = r["mt_haplogroup_numt_aware"].strip()
        if tier == "HIGH":
            support = "supported"
            flags: list[str] = []
        elif tier == "MODERATE":
            support = "reported"
            flags = []
        elif tier == "LOW_QC":
            support = "uncertain"
            flags = ["LOW_QC"]
        else:
            raise ValueError(f"Unknown mt_qc_tier {tier!r} for {gid}")

        n_found = count_tokens(r["found_polys"])
        n_rem = count_remaining(r["remaining_polys"])
        n_miss = count_tokens(r["not_found_polys"])
        supp_rows.append({
            "genetic_id": gid,
            "master_id": mid,
            "system": "mt",
            "assay": "Shotgun",
            "method": "markers",
            "branch": branch,
            "tree": "PhyloTree",
            "version": "17.3",
            "resolution": RESOLUTION,
            "support": support,
            "flags": json.dumps(flags),
            "source_accession": SOURCE_ACCESSION,
            "source_run": run,
            "source_sha256": mt_sha,
            "build": "rCRS",
            "orientation": "forward",
            "supporting_ref": f"phase1_mt_calls.tsv:{gid}:found_polys({n_found})",
            "conflicting_ref": f"phase1_mt_calls.tsv:{gid}:remaining_polys({n_rem})",
            "missing_ref": f"phase1_mt_calls.tsv:{gid}:not_found_polys({n_miss})",
            "callable_ref": (
                f"phase1_mt_calls.tsv:{gid}:pct_ge1x={r['mt_pct_ge1x']}%;"
                f"sites_10x={r['mt_sites_10x_clean']};cov={r['mt_cov_mean']}x;"
                f"qual={r['mt_quality_numt_aware']};het={r['mt_het_non_dmg_frac']}"
            ),
            "qc_tier": tier,
        })

    supp_out = OUT / "supplemental_lineages.tsv"
    with supp_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, SUPP_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(supp_rows)

    # Extend Study 42's trees.tsv with all Study 43 exact-name PhyloTree RSRS 17.2 clades
    mt_parents = load_phylotree(MT_XML)
    tree_nodes: dict[tuple[str, str], tuple[str, int]] = {}
    with BASE_TREES.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tree_nodes[(r["system"], r["branch"])] = (r["parent"], int(r["depth"]))
    before_n = len(tree_nodes)
    projected_hits = 0
    unprojected_labels: set[str] = set()
    for r in supp_rows:
        if r["support"] == "uncertain" or json.loads(r["flags"]):
            continue
        path = lineage_path(r["branch"], mt_parents)
        if path is None:
            unprojected_labels.add(r["branch"])
            continue
        projected_hits += 1
        for depth, node in enumerate(path):
            parent = "" if depth == 0 else path[depth - 1]
            tree_nodes[("mt", node)] = (parent, depth)

    tree_rows = [
        {"system": sys_k, "branch": br, "parent": par, "depth": dep}
        for (sys_k, br), (par, dep) in sorted(tree_nodes.items())
    ]
    trees_out = OUT / "trees.tsv"
    with trees_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ["system", "branch", "parent", "depth"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(tree_rows)

    print(
        f"Wrote {supp_out.name} ({len(supp_rows)} rows, sha256={sha256_file(supp_out)}) | "
        f"extended {trees_out.name}: {before_n} -> {len(tree_rows)} (+{len(tree_rows) - before_n} nodes, "
        f"sha256={sha256_file(trees_out)}) | "
        f"projectable unflagged calls={projected_hits}, rCRS-only unprojected labels={sorted(unprojected_labels)}"
    )


if __name__ == "__main__":
    main()
