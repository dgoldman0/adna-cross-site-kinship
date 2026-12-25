#!/usr/bin/env python3
"""Standalone regression & hygiene verifier for any Study 64 surface-pass substudy panel."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True, help="Substudy outputs/ directory")
    ap.add_argument("--builder", type=Path, required=True, help="genetic-network-discovery checkout")
    ap.add_argument("--base-trees", type=Path, default=None, help="Optional base trees.tsv to verify monotonicity")
    ap.add_argument("--gn-current", type=Path, default=None, help="Optional genetic-networks/current to check zero ID overlap")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    out = args.out
    required_files = [
        "inputs.tsv", "people.tsv", "excluded.tsv", "identity.tsv", "duplicate_clusters.tsv",
        "within_site_baselines.tsv", "main_fit.tsv", "tv_only_fit.tsv",
        "main_leads.tsv", "main_windows.tsv", "tv_only_leads.tsv", "tv_only_windows.tsv",
        "distant_leads.tsv", "seam_leads.tsv", "clusters.tsv", "panel_summary.tsv",
        "panel.jsonl", "evidence.jsonl", "trees.tsv",
    ]
    for fn in required_files:
        require((out / fn).is_file(), f"Missing output file: {out / fn}")

    summary = read_tsv(out / "panel_summary.tsv")[0]
    people = read_tsv(out / "people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    focal_by_id = {r["genetic_id"]: r for r in focal}
    require(len(focal) == int(summary["focal_people"]), "Focal people count mismatch")
    require(len(focal_by_id) == len(focal), "Duplicate genetic_id in focal people")

    # Calendar bounds sanity
    for r in focal:
        e, l, m = int(r["early"]), int(r["late"]), int(r["mean_ce"])
        require(e <= l, f"Inverted date bounds for {r['genetic_id']}: {e} > {l}")
        require(e <= m <= l, f"Mean CE outside [early, late] for {r['genetic_id']}: {m} not in [{e}, {l}]")

    # Zero overlap with existing genetic-networks release
    if args.gn_current is not None:
        existing_ids = {r["id"] for r in read_tsv(args.gn_current / "membership.tsv")}
        overlap = set(focal_by_id) & existing_ids
        require(not overlap, f"Overlap with genetic-networks/current: {sorted(overlap)[:5]}")

    # Panel round-trip & surface-pass strict within-site check
    panel = Panel.read(out / "panel.jsonl")
    require(panel.digest == summary["panel_digest"], "Panel digest mismatch")
    require(len(panel.people) == len(focal), "Panel.people count mismatch")
    require(len(panel.links) == int(summary["panel_links_total"]), "Panel.links count mismatch")
    for lk in panel.links:
        require(lk.a in focal_by_id and lk.b in focal_by_id, f"Link endpoint not focal: {lk}")
        require(
            focal_by_id[lk.a]["site"] == focal_by_id[lk.b]["site"],
            f"Surface pass policy violation: cross-site link in panel.jsonl: {lk.a} ({focal_by_id[lk.a]['site']}) x {lk.b} ({focal_by_id[lk.b]['site']})",
        )

    # Evidence JSONL checks
    ev_lines = [json.loads(line) for line in (out / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    births = [r for r in ev_lines if r["kind"] == "birth"]
    arms = [r for r in ev_lines if r["kind"] == "arm"]
    require(len(births) == len(focal), "Birth records count mismatch")
    require(all(r["release"] == panel.digest for r in ev_lines), "Evidence release digest mismatch")
    require(len(arms) == int(summary["evidence_arms_total"]), "Arms count mismatch")
    held_pairs = {tuple(sorted((r["a"], r["b"]))) for r in arms if r["evidence"] == "hold"}
    for lk in panel.links:
        require(tuple(sorted((lk.a, lk.b))) not in held_pairs, f"Link crosses hold: {lk}")

    # Trees monotonicity
    trees = read_tsv(out / "trees.tsv")
    tmap = {(r["system"], r["branch"]): (r["parent"], int(r["depth"])) for r in trees}
    require(len(tmap) == len(trees) == int(summary["trees_after"]), "Trees count/uniqueness mismatch")
    if args.base_trees is not None:
        base = read_tsv(args.base_trees)
        for r in base:
            k = (r["system"], r["branch"])
            require(k in tmap and tmap[k] == (r["parent"], int(r["depth"])), f"Non-monotonic tree edit at {k}")

    print(
        f"PASS [{summary['panel']}]: focal={len(focal)}, links={len(panel.links)} (0 cross-site), "
        f"arms={len(arms)} (lead={summary['evidence_arms_lead']}, recorded={summary['evidence_arms_recorded']}), "
        f"parked_distant={summary['parked_distant_leads']}, parked_seam={summary['parked_seam_leads']}, "
        f"trees={summary['trees_before']}->{summary['trees_after']}, digest={panel.digest[:12]}..."
    )


if __name__ == "__main__":
    main()
