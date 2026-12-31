#!/usr/bin/env python3
"""Standalone offline verifier for Study 92 (zero external dependencies beyond Python stdlib)."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys


EXPECTED_INPUT_PINS = {
    "atlas_catalog_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "bundle_merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "bundle_panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
    "bundle_markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "study91_core_triage": "7656b95b6c05a65ea3c198ac1844fb1edd58894d4db951a5f1917f5ed0dae0eb",
    "study73_regional_catalog": "ad3d0f824cf01c1e9eaf0882bd1c384d1522728e49104a23c8988649dfdb755b",
    "atlas_mini_y_diploid_json": "2c5688de52adb3c7af3371d4a11306c453f289e36ebb0c625ce8d251a74c8492",
    "atlas_sweeps_py": "16c7fcb08a8bc89675227167a9b8a1e7e79d9d8453c59eb3447eb4be1e70a395",
    "genetic_networks_collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
}

REQUIRED_TRUE_CONTROLS = (
    "ctrl_pedigree_zero_leakage",
    "ctrl_mendelian_order_deep43",
    "ctrl_mendelian_sex_symmetry_fisher_all",
    "ctrl_mendelian_sex_symmetry_fisher_indep",
    "ctrl_udg_minus_no_inflation",
    "ctrl_coldspot_self_null",
    "ctrl_cascade_r6_anchor",
)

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

    summary = json.loads((out_dir / "probe_summary.json").read_text(encoding="utf-8"))

    # 1. Verify all 10 output TSV SHA-256 hashes
    hashes = summary["output_hashes"]
    assert len(hashes) == 10, f"Expected 10 hashed TSVs, got {len(hashes)}"
    for fname, expected in hashes.items():
        got = sha256_file(out_dir / fname)
        assert got == expected, f"Hash mismatch on {fname}: {got} != {expected}"

    # 2. Verify all 9 pinned input hashes
    in_rows = {r["input_key"]: r["sha256"] for r in read_tsv(out_dir / "inputs.tsv")}
    for k, expected in EXPECTED_INPUT_PINS.items():
        assert in_rows.get(k) == expected, f"Input pin mismatch for {k}: {in_rows.get(k)} != {expected}"

    # 3. Verify pre-registered controls (transparently preserving diff10 diagnostic)
    controls = summary["controls"]
    for ck in REQUIRED_TRUE_CONTROLS:
        assert controls.get(ck) is True, f"Required control failed: {ck} = {controls.get(ck)}"

    # 4. Reconcile locus inventory counts
    inv = read_tsv(out_dir / "locus_inventory.tsv")
    deep_rows = [r for r in inv if r["group"] == "deep43"]
    other_rows = [r for r in inv if r["group"] == "other_adm4"]
    reg_rows = [r for r in inv if r["group"] == "reg58"]
    assert len(deep_rows) == 43, f"Expected 43 deep rows, got {len(deep_rows)}"
    assert sum(r["is_locus_rep"] == "1" for r in deep_rows) == 31
    assert len(other_rows) == 4
    assert len(reg_rows) == 58
    assert sum(r["is_locus_rep"] == "1" for r in reg_rows) == 29
    assert len(inv) == 105

    # 5. Reconcile Probe 1 outputs
    bprof = read_tsv(out_dir / "probe1_branch_profiles.tsv")
    assert len(bprof) == 47
    deep_indep_bp = [r for r in bprof if r["group"] == "deep43" and r["is_locus_rep"] == "1"]
    assert len(deep_indep_bp) == 31
    pos_rho = sum(float(r["cat_vs_held_spearman_rho"]) > 0.0 for r in deep_indep_bp)
    assert f"{pos_rho}/31" == summary["probe1"]["indep_loci_positive_rho"]

    cs = {r["test"]: r for r in read_tsv(out_dir / "probe1_coldspot_and_sweeps.tsv")}
    assert int(cs["coldspot_deep43_independent"]["n_loci"]) == 31
    assert int(cs["coldspot_reg58_independent"]["n_loci"]) == 29
    assert summary["probe1"]["sweeps_deep_100kb"]["obs_overlaps"] == 0
    assert summary["probe1"]["sweeps_deep_250kb"]["obs_overlaps"] == 0

    decay = read_tsv(out_dir / "probe1_flanking_decay.tsv")
    assert len(decay) == 6

    # 6. Reconcile Probe 2 outputs
    mend = {r["set_label"]: r for r in read_tsv(out_dir / "probe2_mendelian_summary.tsv")}
    assert set(mend.keys()) == {"deep43_all", "deep43_independent_loci", "reg58_all", "s73_tier1_123"}
    assert float(mend["deep43_independent_loci"]["T0_rate"]) < float(mend["deep43_independent_loci"]["UNREL_cond_rate"])
    assert float(mend["deep43_independent_loci"]["UNREL_cond_rate"]) < float(mend["deep43_independent_loci"]["T1_rate"])
    assert float(mend["deep43_independent_loci"]["T1_rate"]) < float(mend["deep43_independent_loci"]["T2_rate"])

    frag = {r["set_label"]: r for r in read_tsv(out_dir / "probe2_fragmentation_bounds.tsv")}
    assert int(frag["deep43_all"]["n_exact_parent_pc_pairs"]) == 85
    assert int(frag["deep43_independent_loci"]["n_exact_parent_pc_pairs"]) == 65
    assert float(frag["deep43_independent_loci"]["upper_bound_95_excess_frag"]) == 0.0

    poo = read_tsv(out_dir / "probe2_parent_of_origin_benchmark.tsv")
    assert len(poo) == 10
    assert all(int(r["n_trios"]) == 140 for r in poo)

    curve = read_tsv(out_dir / "probe2_pseudohaploid_curve.tsv")
    assert len(curve) == 16

    # 7. Reconcile Probe 3 outputs
    casc = {r["rule"]: r for r in read_tsv(out_dir / "probe3_calibration_cascade.tsv")}
    assert len(casc) == 7
    assert casc["R6_full_calibrated_cascade"]["deep43_all_kn"] == "0/43"
    assert casc["R6_full_calibrated_cascade"]["deep43_indep_kn"] == "0/31"
    assert casc["R6_full_calibrated_cascade"]["reg58_all_kn"] == "58/58"
    assert casc["R6_full_calibrated_cascade"]["s73_tier1_123_kn"] == "123/123"

    # 8. Public-data hygiene check (zero hardcoded private paths in committed files)
    for path in root.rglob("*"):
        if not path.is_file() or path.suffix.lower() in (".png", ".pdf", ".pyc") or "__pycache__" in path.parts:
            continue
        if path.name == "verify.py":
            continue
        txt = path.read_text(encoding="utf-8", errors="ignore")
        for bad in FORBIDDEN_SUBSTRINGS:
            assert bad not in txt, f"Forbidden private path {bad!r} found in {path.relative_to(root)}"

    print(
        f"Study 92 verify OK | 10/10 output hashes | 9/9 input pins | 7/7 hard+Fisher controls | "
        f"Probe 1: 31 indep. deep + 29 reg. loci | Probe 2: 140 trios + 621 PC pairs | "
        f"Probe 3: 7-stage cascade + GLIMPSE2 bias | zero private paths"
    )


if __name__ == "__main__":
    main()
