#!/usr/bin/env python3
"""Standalone stdlib-only verifier for Study 73 outputs and pre-registered controls."""
from __future__ import annotations

import csv
import json
from collections import Counter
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
}


def main() -> int:
    errors: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            errors.append(msg)

    # 1. Check required files exist
    required = [
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "classify_lineage_markers.py",
        OUT / "inputs.tsv",
        OUT / "all_rare_haplotypes.tsv",
        OUT / "regional_mini_y_catalog.tsv",
        OUT / "region_summary.tsv",
        OUT / "study73_summary.json",
    ]
    for p in required:
        check(p.exists(), f"Missing required file: {p.name}")
    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1

    # 2. Check inputs.tsv digests
    with open(OUT / "inputs.tsv", encoding="utf-8") as f:
        inp = {r["input_key"]: r["sha256"] for r in csv.DictReader(f, delimiter="\t")}
    for k, v in EXPECTED_INPUTS.items():
        check(inp.get(k) == v, f"Input digest mismatch for {k}: {inp.get(k)} != {v}")

    # 3. Load JSON and TSVs
    summary = json.loads((OUT / "study73_summary.json").read_text(encoding="utf-8"))
    with open(OUT / "all_rare_haplotypes.tsv", encoding="utf-8") as f:
        all_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(OUT / "regional_mini_y_catalog.tsv", encoding="utf-8") as f:
        reg_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(OUT / "region_summary.tsv", encoding="utf-8") as f:
        rsum_rows = list(csv.DictReader(f, delimiter="\t"))

    # 4. Exact accounting & biographies.json parity
    check(len(all_rows) == 3204, f"Expected 3204 rare haplotypes, got {len(all_rows)}")
    parity = summary["parity_with_biographies_json"]
    check(parity["exact_parity"] is True, f"Biographies parity failed: {parity}")
    check(sum(int(r["bio_deep_persistent_global_rep"]) for r in all_rows) == 1537, "Global deep_persistent rep != 1537")
    check(sum(int(r["bio_deep_persistent_we_rep"]) for r in all_rows) == 1092, "WestEurasia deep_persistent rep != 1092")

    # 5. Consistency between all_rare_haplotypes.tsv, regional_mini_y_catalog.tsv, region_summary.tsv, and summary JSON
    cls_counts = Counter(r["primary_class"] for r in all_rows)
    check(sum(cls_counts.values()) == 3204, "Class counts do not sum to 3204")
    check(dict(cls_counts) == summary["class_counts_all_3204"], "Class counts mismatch JSON")
    check(len(reg_rows) == cls_counts["regional_lineage_marker"], "regional_mini_y_catalog.tsv count mismatch")
    check(sum(int(r["n_total"]) for r in rsum_rows) == 13152, "Region summary total people != 13152")
    check(sum(int(r["regional_lineage_total"]) for r in rsum_rows) == len(reg_rows), "Region summary regional markers mismatch")

    # 6. Pre-registered positive controls
    by_id = {r["hap_id"]: r for r in all_rows}
    c16 = by_id["rcl_cdc6304067ed8d6f:h1"]
    check(
        c16["primary_class"] == "structural_or_pericentromeric"
        and c16["flag_pericentromeric"] == "1"
        and c16["flag_recomb_desert"] == "1",
        f"chr16 structural control failed: {c16['primary_class']}",
    )
    c10 = by_id["rcl_c0320066f77f841e:h1"]
    check(
        c10["primary_class"] == "deep_ooa_or_pre_lgm"
        and c10["flag_ooa_shared"] == "1"
        and c10["flag_pre_lgm_cat"] == "1"
        and c10["flag_pericentromeric"] == "0",
        f"chr10 OOA/pre-LGM control failed: {c10['primary_class']}",
    )
    for amer_id in ("rcl_b61c16b0f72a6a52:h1", "rcl_9e9d471ea40c50db:h1"):
        ra = by_id[amer_id]
        check(
            ra["primary_class"] == "regional_lineage_marker" and ra["peak_region"] == "Americas",
            f"Americas control {amer_id} failed: {ra['primary_class']} / {ra['peak_region']}",
        )
    afr = by_id["rcl_6ee0dcf87b91a2e7:h1"]
    check(
        afr["primary_class"] == "regional_lineage_marker" and afr["peak_region"] == "SubSaharan_Nubia_Swahili",
        f"Africa-private control failed: {afr['primary_class']} / {afr['peak_region']}",
    )

    # 7. Public-data hygiene: no hardcoded private local paths in tracked study files
    forbidden = ("/media/" + "projectspace", "/home/" + "kir")
    for p in (
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "classify_lineage_markers.py",
        HERE / "verify.py",
        OUT / "inputs.tsv",
        OUT / "study73_summary.json",
    ):
        txt = p.read_text(encoding="utf-8")
        check(all(tok not in txt for tok in forbidden), f"Hardcoded local path found in {p.name}")

    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1

    print(
        f"PASS: Study 73 verified — 3,204 rare haplotypes (parity 1,903->1,537 Global, 1,386->1,092 WE), "
        f"{len(reg_rows)} regional_lineage_marker ({sum(1 for r in reg_rows if r['regional_tier']=='tier1_mini_y')} Tier-1), "
        f"all 5 positive controls and public-data checks passed."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
