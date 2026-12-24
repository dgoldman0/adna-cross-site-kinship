#!/usr/bin/env python3
"""Standalone offline verifier for Study 45 (45_medieval_nw_europe).
Checks all committed TSV tables, 22-autosome identity holds (11 Sint-Truiden cross-pub
duplicates + 4 Norwich jewish_anchor holds), archive control recovery, untreated-library
transversion audit, standalone panel.jsonl and evidence.jsonl schema via Discovery,
cross-panel lineage outputs, monotonic trees.tsv extension over Study 44, and figure assets.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

EXPECTED_PANEL_DIGEST = "4f4808c39c46559bc81dec9390b474950f6d95e5e928e2e85f839d6d53af192a"


def req(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def rd(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=ROOT.parent / "genetic-network-discovery")
    args = ap.parse_args()

    required_files = [
        "inputs.tsv", "people.tsv", "excluded.tsv", "relationships.tsv",
        "identity.tsv", "identity_centers.tsv", "main_fit.tsv", "control_recovery.tsv",
        "all_unannotated_triggers.tsv", "main_leads.tsv", "main_windows.tsv",
        "minus_tv_screen.tsv", "distant_leads.tsv", "distant_loco.tsv",
        "distant_substitutions.tsv", "trios.tsv", "headline_tracts.tsv",
        "clusters.tsv", "summary.tsv", "panel.jsonl", "evidence.jsonl",
        "lineage_matches.tsv", "lineage_inputs.tsv", "trees.tsv",
    ]
    for fn in required_files:
        req((OUT / fn).exists(), f"Missing output {fn}")
    for fn in ("study45_medieval_nw_europe.png", "study45_medieval_nw_europe.pdf"):
        req((FIG / fn).exists() and (FIG / fn).stat().st_size > 10000, f"Missing/empty figure {fn}")

    people = rd(OUT / "people.tsv")
    g_cnt = Counter(r["group"] for r in people)
    req(len(people) == 1003, f"Expected 1003 total people, got {len(people)}")
    req(g_cnt == {"focal": 879, "jewish_anchor": 5, "ia_seam_anchor": 21, "carp_de_anchor": 98}, f"Unexpected groups: {g_cnt}")
    focal = [r for r in people if r["group"] == "focal"]
    req(all("BraceBarnes" not in r["publication"] and "Chapelfield" not in r["locality"] for r in focal), "Norwich leaked into focal")
    req(all(r["lat"] not in ("", "..", "NA") and r["lon"] not in ("", "..", "NA") for r in focal), "Missing focal coordinates")
    req(sum(int(r["jewish_arm_free"]) for r in focal) == 18, "Expected 18 arm-free jewish comparators")

    ident = rd(OUT / "identity.tsv")
    holds = [r for r in ident if r["status"] == "hold"]
    focal_holds = [r for r in holds if r["group_a"] == "focal" and r["group_b"] == "focal"]
    req(len(holds) == 15 and len(focal_holds) == 11, f"Unexpected identity holds: {len(holds)} total, {len(focal_holds)} focal")
    req(all(r["cross_pub"] == "1" for r in focal_holds), "Expected all 11 focal holds to be cross-pub Sint-Truiden duplicates")

    summary = rd(OUT / "summary.tsv")[0]
    req(int(summary["focal_people"]) == 879, "summary focal_people mismatch")
    req(int(summary["controls_focal_triggered"]) == 52 and int(summary["controls_focal_scored"]) == 53, "Focal control recovery mismatch")
    req(int(summary["panel_links"]) == 50, f"Expected 50 panel links, got {summary['panel_links']}")

    minus = rd(OUT / "minus_tv_screen.tsv")
    req(len(minus) == 18 and sum(int(r["trigger"]) for r in minus) == 15 and sum(int(r["tv_pass"]) for r in minus) == 15, "Minus TV screen mismatch")

    dist = {(r["a"], r["b"]): r for r in rd(OUT / "distant_leads.tsv")}
    oak = dist.get(("I0769", "OAI006"))
    req(oak is not None and float(oak["common_4way_longest_cm"]) >= 50.0 and oak["loco_all_same"] == "22" and oak["loco_tv_same"] == "22", "Oakington 2-pub validation missing")
    eas = dist.get(("EAS003", "EAS006"))
    req(eas is not None and float(eas["common_4way_total_cm"]) >= 120.0 and eas["loco_all_same"] == "22", "Eastry 4-kin validation missing")

    # Verify standalone panel.jsonl + evidence.jsonl via Discovery
    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer

    panel = Panel.read(OUT / "panel.jsonl")
    req(panel.digest == EXPECTED_PANEL_DIGEST, f"Panel digest changed: {panel.digest}")
    req(len(panel.people) == 879 and len(panel.links) == 50, f"Unexpected panel counts: {len(panel.people)}, {len(panel.links)}")
    ev_rows = [json.loads(line) for line in (OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    layer = Layer(panel, ev_rows)
    req(len(layer.births) == 879 and len(layer.evidence) == 72, f"Unexpected layer counts: {len(layer.births)}, {len(layer.evidence)}")
    arm_cnt = Counter(v["evidence"] for v in layer.evidence.values())
    req(arm_cnt == {"recorded": 54, "hold": 11, "screen_segment": 7}, f"Unexpected arm breakdown: {arm_cnt}")

    # Verify monotonic trees.tsv extension over Study 44
    s44_trees = ROOT / "44_medieval_mediterranean/outputs/trees.tsv"
    t45 = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in rd(OUT / "trees.tsv")}
    req(len(t45) == 4983, f"Expected 4983 tree nodes, got {len(t45)}")
    if s44_trees.exists():
        t44 = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in rd(s44_trees)}
        req(all(t45.get(k) == v for k, v in t44.items()), "trees.tsv broke monotonicity over Study 44")

    lm = rd(OUT / "lineage_matches.tsv")
    req(len(lm) >= 30000, f"Unexpected lineage_matches count: {len(lm)}")

    print("Study 45 (45_medieval_nw_europe) offline verification PASSED.")


if __name__ == "__main__":
    main()
