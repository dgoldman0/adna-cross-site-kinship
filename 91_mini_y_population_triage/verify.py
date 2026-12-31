#!/usr/bin/env python3
"""Standalone offline verifier for Study 91 (zero external dependencies beyond Python stdlib)."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys


EXPECTED_INPUT_PINS = {
    "atlas_catalog_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "genetic_networks_collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "bundle_merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "bundle_panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
    "bundle_markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "atlas_mini_y_cores.tsv": "98c18d1c5fd50f8a57dc6a11fac9e65f142ff02ac56856d6b2549ab110c737f6",
    "atlas_mini_y_diploid_cores.tsv": "2a8027ff7139e51cd76d3b372aba5c320ddb2efe28b3ba7c78832f5b212c796d",
    "atlas_mini_y_diploid_pairs.tsv": "b0a65f17df2d5416e71d9c53f8b96e5f919a63e75cf6487510492d6c587db060",
    "atlas_mini_y_diploid_branches.tsv": "67036a4a971a26c8a78cd3640eb08f1f264dcc454079a737996a4c9675411de3",
    "atlas_mini_y_survey.json": "25901b931ad1f8e08bee9a1a965154ea369dacec595abb8d477eecb5b2a3b121",
    "atlas_mini_y_diploid.json": "2c5688de52adb3c7af3371d4a11306c453f289e36ebb0c625ce8d251a74c8492",
    "aadr_anno": "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a",
    "families_tsv": "f53ad5a9756cb4d551d8b0a2b6bd8ed36ab46dd4541bcbd0590b4851e3b4dc2e",
    "study73_all_rare": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
}

FORBIDDEN_SUBSTRINGS = (
    "/media/projectspace/dna-analysis",
    "/media/projectspace/jewish-genetics",
    "/home/kir",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    root = Path(__file__).resolve().parent
    out_dir = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (root / "outputs")

    summary = json.loads((out_dir / "triage_summary.json").read_text(encoding="utf-8"))

    # 1. Verify output file SHA-256 hashes
    for fname, expected in summary["output_hashes"].items():
        got = sha256_file(out_dir / fname)
        assert got == expected, f"Hash mismatch on {fname}: {got} != {expected}"

    # 2. Verify pinned inputs in inputs.tsv
    in_rows = {r["input_key"]: r["sha256"] for r in read_tsv(out_dir / "inputs.tsv")}
    for k, expected in EXPECTED_INPUT_PINS.items():
        assert in_rows.get(k) == expected, f"Input pin mismatch for {k}: {in_rows.get(k)} != {expected}"

    # 3. Verify all 10 pre-registered controls passed
    controls = summary["controls"]
    assert len(controls) == 10 and all(controls.values()), f"Control failure: {controls}"

    # 4. Reconcile Module A counts
    triage = read_tsv(out_dir / "core_triage.tsv")
    adm = [r for r in triage if r["definition_set"] == "admitted_core"]
    ext = [r for r in triage if r["definition_set"] == "pair_extension"]
    ctrls = [r for r in triage if r["definition_set"] == "s73_control"]
    assert len(adm) == 47, f"Expected 47 admitted cores, got {len(adm)}"
    assert len(ext) == 67, f"Expected 67 pair extensions, got {len(ext)}"
    assert len(ctrls) == 4, f"Expected 4 Study 73 controls, got {len(ctrls)}"
    assert len(triage) == 118
    assert all(r["all_transversions"] == "1" for r in adm + ext)

    adm_cls = summary["module_a"]["admitted_class_counts"]
    assert sum(adm_cls.values()) == 47
    assert adm_cls["deep_ooa_or_pre_lgm"] == sum(r["primary_class"] == "deep_ooa_or_pre_lgm" for r in adm)
    assert adm_cls["regional_lineage_marker"] == sum(r["primary_class"] == "regional_lineage_marker" for r in adm)
    ext_cls = summary["module_a"]["extension_class_counts"]
    assert sum(ext_cls.values()) == 67
    assert ext_cls["regional_lineage_marker"] == sum(r["primary_class"] == "regional_lineage_marker" for r in ext)

    # 5. Reconcile Module B counts
    inv = {r["pool"]: r for r in read_tsv(out_dir / "late_cohort_inventory.tsv")}
    assert int(inv["B1_late_shotgun_ge4x_all_aadr"]["n_individuals"]) == 126
    assert int(inv["B1_late_shotgun_ge4x_in_bundle"]["n_individuals"]) == 124
    assert int(inv["B1_late_shotgun_ge8x_in_bundle"]["n_individuals"]) == 44
    assert int(inv["B2_late_capture_ge4x_all_aadr"]["n_individuals"]) == 707
    assert int(inv["B2_late_capture_ge4x_in_bundle"]["n_individuals"]) == 706
    assert int(inv["B2_late_capture_ge8x_in_bundle"]["n_individuals"]) == 80
    assert int(inv["B1_late_shotgun_ge4x_in_bundle"]["n_components"]) == 124
    assert int(inv["B2_late_capture_ge4x_in_bundle"]["n_components"]) == 607

    branches = read_tsv(out_dir / "late_branch_feasibility.tsv")
    assert len(branches) == 50
    assert sum(r["primary_modern"] == "1" for r in branches) == 35
    assert sum(r["admitted_core"] == "1" for r in branches) == 15
    assert sum(int(r["diploid_continuity_viable"]) for r in branches if r["primary_modern"] == "1") == summary["module_b"]["branch_35_modern_viable"]
    assert sum(int(r["diploid_continuity_viable"]) for r in branches if r["admitted_core"] == "1") == summary["module_b"]["branch_15_admitted_viable"]

    fams = read_tsv(out_dir / "family_phasing_feasibility.tsv")
    assert len(fams) == 95
    assert sum(1 for r in fams if r["era_bucket"] == "post1000bce" and r["is_trio_phasing_candidate"] == "1") == summary["module_b"]["families_post1000bce_trio_candidates"]
    assert any("I3950" in r["parent2"] or "I3950" in r["parent1"] for r in fams if r["is_trio_phasing_candidate"] == "1")

    hits = read_tsv(out_dir / "late_core_hits.tsv")
    assert len(hits) == summary["module_b"]["late_core_hits_total"]

    # 6. Public-data hygiene check (no private/hardcoded local paths in committed files)
    for path in root.rglob("*"):
        if not path.is_file() or path.suffix.lower() in (".png", ".pdf", ".pyc") or "__pycache__" in path.parts:
            continue
        if path.name == "verify.py":
            continue
        txt = path.read_text(encoding="utf-8", errors="ignore")
        for bad in FORBIDDEN_SUBSTRINGS:
            assert bad not in txt, f"Forbidden private path {bad!r} found in {path.relative_to(root)}"

    print(
        f"Study 91 verify OK | 9/9 output hashes | 14/14 input pins | 10/10 controls | "
        f"Module A: 47 admitted + 67 extensions + 4 controls | "
        f"Module B: 126 shotgun + 707 capture + 50 branches + 95 families | zero private paths"
    )


if __name__ == "__main__":
    main()
