#!/usr/bin/env python3
"""Standalone stdlib-only verifier for Study 75 outputs and negative controls."""
from __future__ import annotations

import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

EXPECTED_INPUTS = {
    "atlas_catalog_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "genetic_networks_collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "bundle_merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "bundle_panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
    "bundle_markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "study73_all_rare_haplotypes": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
    "genetic_pattern_atlas_commit": "bbc951afdfa756861258fd918d681be1f94588ba",
}


def _file_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> int:
    errors: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            errors.append(msg)

    required = [
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "run_sex_biased_mobility.py",
        OUT / "inputs.tsv",
        OUT / "site_sex_mobility.tsv",
        OUT / "control_cemeteries.tsv",
        OUT / "heldout_site_sex_mobility.tsv",
        OUT / "group_meta_summary.tsv",
        OUT / "benchmark_correlations.tsv",
        OUT / "study75_summary.json",
    ]
    for p in required:
        check(p.exists(), f"Missing required file: {p.name}")
    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1

    with open(OUT / "inputs.tsv", encoding="utf-8") as f:
        inp = {r["input_key"]: r["sha256"] for r in csv.DictReader(f, delimiter="\t")}
    for k, v in EXPECTED_INPUTS.items():
        check(inp.get(k) == v, f"Input digest mismatch for {k}: {inp.get(k)} != {v}")

    summary = json.loads((OUT / "study75_summary.json").read_text(encoding="utf-8"))
    for fname, expected_sha in summary["output_sha256"].items():
        actual_sha = _file_sha256(OUT / fname)
        check(actual_sha == expected_sha, f"Output SHA mismatch for {fname}: {actual_sha} != {expected_sha}")

    cnt = summary["counts"]
    with open(OUT / "site_sex_mobility.tsv", encoding="utf-8") as f:
        s_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(OUT / "control_cemeteries.tsv", encoding="utf-8") as f:
        c_rows = list(csv.DictReader(f, delimiter="\t"))

    check(len(s_rows) == cnt["n_eligible_sites_5M5F"] == 164, f"Expected 164 sites, got {len(s_rows)}")
    check(len(c_rows) == 17, f"Expected 17 control cemeteries, got {len(c_rows)}")
    check(cnt["n_patrilocal_controls"] == 10, f"Expected 10 patrilocal controls, got {cnt['n_patrilocal_controls']}")
    check(cnt["n_matrilocal_controls"] == 2, f"Expected 2 matrilocal controls, got {cnt['n_matrilocal_controls']}")
    check(cnt["n_bilateral_controls"] == 5, f"Expected 5 bilateral controls, got {cnt['n_bilateral_controls']}")
    check(cnt["n_rare_haplotypes"] == 3204, f"Expected 3,204 rare haplotypes, got {cnt['n_rare_haplotypes']}")

    ctrls = summary["controls"]
    for cname in ("c1_negative_ctrl_ooa_centered", "c2_all_17_prereg_controls_present"):
        check(bool(ctrls.get(cname)), f"Calibration control failed: {cname} = {ctrls.get(cname)}")
    check("c1_negative_ctrl_common_lc_centered" in ctrls, "Missing recorded common-LC negative control flag")

    forbidden = ("/media/" + "projectspace", "/home/" + "kir")
    for p in (
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "run_sex_biased_mobility.py",
        HERE / "verify.py",
        OUT / "inputs.tsv",
        OUT / "study75_summary.json",
    ):
        txt = p.read_text(encoding="utf-8")
        check(all(tok not in txt for tok in forbidden), f"Hardcoded local path found in {p.name}")

    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1

    print(
        f"PASS: Study 75 verified — {len(s_rows)} sites ({cnt['n_eligible_people_5M5F']} sexed individuals, "
        f"{cnt['n_highpower_sites_8M8F']} high-power 8M/8F, {cnt['n_heldout_sites_5M5F']} held-out), "
        f"17 controls, negative-control calibration and SHA-256 digests passed."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
