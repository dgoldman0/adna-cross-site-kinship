#!/usr/bin/env python3
"""Standalone verification suite for Study 50 (50_oceania_americas_panels/).
Checks provenance manifests, both standalone GRCh37 schema:1 panels (oceania_isea
and americas), evidence.jsonl bindings, identity holds (incl. Chincha Valley),
regional-stability admittance, monotonic trees.tsv extension (5,142 -> 5,548),
and public-data path boundaries.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
OC_OUT = HERE / "oceania_isea" / "outputs"
AM_OUT = HERE / "americas" / "outputs"
TOP_OUT = HERE / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    # 1. Summary & provenance manifests
    summ = {r["panel"]: r for r in load_tsv(TOP_OUT / "summary.tsv")}
    assert set(summ) == {"oceania_isea", "americas"}
    assert len(load_tsv(OC_OUT / "inputs.tsv")) == 5
    assert len(load_tsv(AM_OUT / "inputs.tsv")) == 5

    # 2. oceania_isea panel & evidence
    oc_panel = Panel.read(OC_OUT / "panel.jsonl")
    assert len(oc_panel.people) == 182 and len(oc_panel.links) == 55
    assert oc_panel.digest == summ["oceania_isea"]["panel_digest"]
    oc_people = [r for r in load_tsv(OC_OUT / "people.tsv") if r["group"] == "focal"]
    assert len(oc_people) == 182
    assert sum(r["source_dataset"] == "FeldmanCell2026" for r in oc_people) == 61
    assert sum(r["source_dataset"] == "AADR_v66p1" for r in oc_people) == 121
    oc_ev = [json.loads(l) for l in (OC_OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines()]
    assert {r["release"] for r in oc_ev} == {oc_panel.digest}
    assert sum(r["kind"] == "birth" for r in oc_ev) == 182
    assert sum(r["kind"] == "arm" for r in oc_ev) == 62
    assert sum(r.get("evidence") == "hold" for r in oc_ev) == 0
    # Zero cross-site links in oceania_isea
    oc_leads = {(r["a"], r["b"]): r for r in load_tsv(OC_OUT / "main_leads.tsv")}
    oc_g2m = {r["genetic_id"]: r["master_id"] for r in oc_people}
    assert all(oc_leads[tuple(sorted((oc_g2m[lk.a], oc_g2m[lk.b])))]["geography"] == "within_site" for lk in oc_panel.links)

    # 3. americas panel & evidence
    am_panel = Panel.read(AM_OUT / "panel.jsonl")
    assert len(am_panel.people) == 1223 and len(am_panel.links) == 159
    assert am_panel.digest == summ["americas"]["panel_digest"]
    am_people = load_tsv(AM_OUT / "people.tsv")
    assert len(am_people) == 1223
    assert sum(r["source_dataset"] == "SirakCell2026" for r in am_people) == 212
    assert sum(r["source_dataset"] == "AADR_v66p1" for r in am_people) == 1011
    am_id = load_tsv(AM_OUT / "identity.tsv")
    assert len(am_id) == 1 and (am_id[0]["a"], am_id[0]["b"], am_id[0]["status"]) == ("UC12_25", "UC8_8173", "hold")
    am_ev = [json.loads(l) for l in (AM_OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines()]
    assert {r["release"] for r in am_ev} == {am_panel.digest}
    assert sum(r["kind"] == "birth" for r in am_ev) == 1223
    assert sum(r["kind"] == "arm" for r in am_ev) == 257
    am_holds = {(r["a"], r["b"]) for r in am_ev if r.get("evidence") == "hold"}
    assert am_holds == {("UC12_25_alt.SG", "UC8_8173.SG")}
    # Confirm Chincha hold is not in measured links, and regional-stability filter excluded Channel Island cross-site drift
    am_link_pairs = {tuple(sorted((lk.a, lk.b))) for lk in am_panel.links}
    assert ("UC12_25_alt.SG", "UC8_8173.SG") not in am_link_pairs
    am_leads = {(r["a"], r["b"]): r for r in load_tsv(AM_OUT / "main_leads.tsv")}
    am_g2m = {r["genetic_id"]: r["master_id"] for r in am_people}
    assert all(am_leads[tuple(sorted((am_g2m[lk.a], am_g2m[lk.b])))]["regional_result"] == "stable" for lk in am_panel.links)

    # 4. Monotonic trees.tsv extension (5,142 -> 5,548)
    trees = load_tsv(TOP_OUT / "trees.tsv")
    assert len(trees) == 5548, f"Expected 5548 tree nodes, got {len(trees)}"
    assert len({(r["system"], r["branch"]) for r in trees}) == 5548

    # 5. Public-data path guard
    bad_tokens = ["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]
    bad_pat = re.compile("|".join(re.escape(t) for t in bad_tokens))
    for p in sorted(HERE.glob("*.py")) + [HERE / "README.md", HERE / "DESIGN.md"]:
        assert not bad_pat.search(p.read_text(encoding="utf-8")), f"Private path found in {p.name}"

    print("PASS: Study 50 (50_oceania_americas_panels) verification succeeded.")


if __name__ == "__main__":
    main()
