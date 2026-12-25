#!/usr/bin/env python3
"""Standalone regression and hygiene verifier for all 9 Study 64 Wave 1-4 panels."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SUBS = [
    ("01_mainland_se_asia", "mainland_se_asia"),
    ("02_oceania_australia_ext", "oceania_australia_ext"),
    ("03_sub_saharan_africa", "sub_saharan_africa"),
    ("04_south_caucasus", "south_caucasus"),
    ("05_east_asia_tibet_sw", "east_asia_tibet_sw"),
    ("06_east_asia_plains_ne_jp_kr", "east_asia_plains_ne_jp_kr"),
    ("07_south_asia_himalayas", "south_asia_himalayas"),
    ("08_siberia_far_east", "siberia_far_east"),
    ("09_central_asia_bmac_steppe", "central_asia_bmac_steppe"),
]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=HERE.parent.parent / "genetic-network-discovery")
    ap.add_argument("--gn-current", type=Path, default=None, help="Optional pre-Study-64 genetic-networks release to check disjointness")
    args = ap.parse_args()

    prev_trees: Path | None = None
    if args.gn_current is not None:
        prev_trees = args.gn_current / "context/merged/trees.tsv"

    total_focal = 0
    total_links = 0
    total_leads = 0
    seen_gids: set[str] = set()
    seen_mids: set[str] = set()

    for sub, pname in SUBS:
        out = HERE / sub / "outputs"
        cmd = [
            sys.executable, str(HERE / "common/verify_surface_panel.py"),
            "--out", str(out), "--builder", str(args.builder),
        ]
        if prev_trees is not None and prev_trees.is_file():
            cmd.extend(["--base-trees", str(prev_trees)])
        if args.gn_current is not None:
            cmd.extend(["--gn-current", str(args.gn_current)])
        subprocess.run(cmd, check=True)

        summary = next(csv.DictReader((out / "panel_summary.tsv").open("r", encoding="utf-8"), delimiter="\t"))
        assert summary["panel"] == pname, f"Panel mismatch in {sub}"
        total_focal += int(summary["focal_people"])
        total_links += int(summary["panel_links_total"])
        total_leads += int(summary["parked_distant_leads"])

        with (out / "people.tsv").open("r", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["group"] != "focal":
                    continue
                g, m = r["genetic_id"], r["master_id"]
                assert g not in seen_gids, f"Cross-substudy genetic_id collision: {g}"
                assert m not in seen_mids, f"Cross-substudy master_id collision: {m}"
                seen_gids.add(g)
                seen_mids.add(m)

        prev_trees = out / "trees.tsv"

    assert len(seen_gids) == total_focal == 2203, f"Expected 2203 focal people, got {total_focal}"
    assert total_links == 256, f"Expected 256 strict within-site links, got {total_links}"
    print(f"\nALL 9 STUDY 64 PANELS PASSED: focal={total_focal}, links={total_links} (0 cross-site), parked_distant_leads={total_leads}, 0 ID/master_id collisions.")


if __name__ == "__main__":
    main()
