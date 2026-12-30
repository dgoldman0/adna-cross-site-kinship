#!/usr/bin/env python3
"""Standalone standard-library verifier for Study 85 (Outlier Source Attribution)."""
from __future__ import annotations

import csv
import hashlib
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent

REQUIRED_OUTPUTS = [
    "cohort_qc.tsv",
    "decision.tsv",
    "inputs.tsv",
    "m1_by_donor.tsv",
    "m1_contrasts.tsv",
    "m1_genomewide.tsv",
    "m2_contrasts.tsv",
    "m2_single_locus.tsv",
    "m2_stratified.tsv",
    "m2_tract_decomp.tsv",
    "m3_real_dossiers.tsv",
    "m3_real_outliers.tsv",
    "m3_udg_audit.tsv",
    "null_controls.tsv",
]

EXPECTED_ARCHIVE_PINS = {
    "atlas_catalog_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "genetic_networks_collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(out_dir: Path) -> None:
    out_dir = Path(out_dir)
    for fn in REQUIRED_OUTPUTS:
        p = out_dir / fn
        assert p.is_file() and p.stat().st_size > 0, f"Missing or empty output {p}"

    # 1. Verify pinned DESIGN.md and frozen archive digests
    inputs = {r["input"]: r["sha256"] for r in read_tsv(out_dir / "inputs.tsv")}
    design_key = "85_outlier_source_attribution/DESIGN.md"
    assert design_key in inputs, f"Missing input pin {design_key}"
    actual_design = sha256(BASE / design_key)
    assert actual_design == inputs[design_key], f"DESIGN.md SHA-256 mismatch: {actual_design} != {inputs[design_key]}"
    for key, expected in EXPECTED_ARCHIVE_PINS.items():
        assert inputs.get(key) == expected, f"Archive pin mismatch for {key}: {inputs.get(key)} != {expected}"

    # 2. Verify cohort and marker QC invariants + callability parity
    qc = {r["metric"]: (r["value"], r["note"]) for r in read_tsv(out_dir / "cohort_qc.tsv")}
    expected_counts = {
        "AllRare_TVs": 65451,
        "AtlasRare_TVs": 8425,
        "MatchedRare_TVs": 8425,
        "CatReg_clusters_cat_only": 829,
        "CatReg_Tier1_m>=3": 241,
        "CommonTV_short_ld": 73485,
        "fit_local_controls": 83,
        "fit_admix_hosts": 100,
        "admix_trials_per_cell": 300,
    }
    for k, exp in expected_counts.items():
        assert int(qc[k][0]) == exp, f"QC count mismatch for {k}: {qc[k][0]} != {exp}"
    for alpha_s in ("0.05", "0.10", "0.25", "1.00"):
        cf_adm = float(qc[f"call_frac_alpha_{alpha_s}"][0])
        cf_loc = float(qc[f"call_frac_alpha_{alpha_s}"][1].split("=")[1])
        assert abs(cf_adm - cf_loc) < 0.01, f"Callability imbalance at alpha={alpha_s}: {cf_adm} vs {cf_loc}"

    # 3. Verify Module 1 FPR calibration and positive control
    m1_rows = read_tsv(out_dir / "m1_genomewide.tsv")
    assert len(m1_rows) == 4 * 5 * 12, f"Unexpected m1_genomewide row count: {len(m1_rows)}"
    m1_map = {(r["alpha"], r["noise"], r["method"]): r for r in m1_rows}
    for r in m1_rows:
        assert int(r["local_fp"]) <= 4, f"Local FPR exceeded 4/83: {r}"
        assert float(r["local_fpr"]) <= 0.05 + 1e-9, f"Local FPR > 5%: {r}"
    assert float(m1_map[("1.00", "clean", "CommonTV")]["joint_top1"]) >= 0.85
    assert float(m1_map[("1.00", "clean", "Common_plus_AllRare")]["joint_top1"]) >= 0.85

    # 4. Verify label-permuted null controls
    nulls = {r["control"]: (float(r["metric1"]), float(r["metric2"])) for r in read_tsv(out_dir / "null_controls.tsv")}
    for k in ("AllRare_perm", "CommonTV_perm", "AtlasRare_perm"):
        assert nulls[k][1] <= 0.12, f"Null control inflated: {k}={nulls[k]}"
    assert nulls["AtlasRare_perm_locus_fdr05"][1] == 0.0, f"Null locus FDR nonzero: {nulls['AtlasRare_perm_locus_fdr05']}"

    # 5. Independently recompute every row of decision.tsv from m1_contrasts.tsv & m2_contrasts.tsv
    m1_con = {(r["alpha"], r["noise"], r["method"], r["baseline"]): r for r in read_tsv(out_dir / "m1_contrasts.tsv")}
    m2_con = {
        (r["alpha"], r["noise"], r["criterion"], r["method"], r["baseline"]): r
        for r in read_tsv(out_dir / "m2_contrasts.tsv")
    }
    dec_rows = read_tsv(out_dir / "decision.tsv")
    assert len(dec_rows) == 134, f"Unexpected decision.tsv row count: {len(dec_rows)}"

    m1_pass_calc = False
    m2_pass_calc = False
    for r in dec_rows:
        mod = r["module"]
        if mod == "M1_genomewide":
            a, n, m = r["alpha"], r["noise"], r["method"]
            rn = m1_con[(a, n, m, "AllRare_nom")]
            ro = m1_con[(a, n, "AtlasRare_ora" if m == "AtlasRare_nom" else m, "AllRare_ora")]
            mg = min(float(rn["gain"]), float(ro["gain"]))
            ml = min(float(rn["low"]), float(ro["low"]))
            ok = mg >= 0.05 and ml > 0.0
            assert math.isclose(float(r["gain_or_min"]), mg, abs_tol=1e-5)
            assert math.isclose(float(r["low_or_min"]), ml, abs_tol=1e-5)
            assert int(r["pass"]) == int(ok)
            m1_pass_calc = m1_pass_calc or ok
        elif mod == "M1_hybrid":
            a, n, m = r["alpha"], r["noise"], r["method"]
            rh = m1_con[(a, n, m, "Common_plus_AllRare")]
            g, lo = float(rh["gain"]), float(rh["low"])
            ok = g >= 0.05 and lo > 0.0
            assert math.isclose(float(r["gain_or_min"]), g, abs_tol=1e-5)
            assert math.isclose(float(r["low_or_min"]), lo, abs_tol=1e-5)
            assert int(r["pass"]) == int(ok)
            m1_pass_calc = m1_pass_calc or ok
        elif mod.startswith("M2_locus_"):
            crit = mod.split("M2_locus_")[1]
            a, n, m = r["alpha"], r["noise"], r["method"]
            rs = [
                m2_con[(a, n, crit, m, b)]
                for b in ("AllRare_SNP_nom", "AllRare_SNP_ora", "CommonTV_Win0.5cM", "AllRare_Win0.5cM")
            ]
            mg = min(float(x["gain"]) for x in rs)
            ml = min(float(x["low"]) for x in rs)
            ok = mg >= 0.10 and ml > 0.0
            assert math.isclose(float(r["gain_or_min"]), mg, abs_tol=1e-5)
            assert math.isclose(float(r["low_or_min"]), ml, abs_tol=1e-5)
            assert int(r["pass"]) == int(ok)
            m2_pass_calc = m2_pass_calc or ok
        elif mod == "SUMMARY":
            if r["method"] == "M1_genomewide":
                assert int(r["pass"]) == int(m1_pass_calc)
            elif r["method"] == "M2_single_locus":
                assert int(r["pass"]) == int(m2_pass_calc)
            else:
                raise AssertionError(f"Unknown summary row: {r}")
        else:
            raise AssertionError(f"Unknown module in decision.tsv: {r}")

    # 6. Verify Module 2 decomposition & Module 3 tables
    m2d = read_tsv(out_dir / "m2_tract_decomp.tsv")
    assert len(m2d) == 2 * 5 * 10
    m3o = read_tsv(out_dir / "m3_real_outliers.tsv")
    assert len(m3o) == 3 * 10
    m3u = read_tsv(out_dir / "m3_udg_audit.tsv")
    assert len(m3u) >= 60
    m3d = read_tsv(out_dir / "m3_real_dossiers.tsv")
    assert len(m3d) >= 20

    # 7. Verify figure and strict public-data hygiene
    fig = HERE / "figures" / "outlier_attribution.png"
    assert fig.is_file() and fig.stat().st_size > 100_000, f"Missing or tiny figure {fig}"
    forbidden = (
        "/media/projectspace/dna-analysis",
        "/home/kir/jewish-genetics",
        "/media/projectspace/jewish-genetics",
    )
    for path in sorted(HERE.glob("*.py")) + sorted(HERE.glob("*.md")) + sorted(HERE.glob("*.sh")) + sorted(HERE.glob("*.tsv")):
        if path.name == "verify.py":
            continue
        text = path.read_text()
        for bad in forbidden:
            assert bad not in text, f"Private/hardcoded path {bad} in {path.name}"

    print(
        f"Study 85 verification PASSED: {len(REQUIRED_OUTPUTS)} output files, "
        f"DESIGN.md & archive hashes matched, M1_pass={m1_pass_calc}, M2_pass={m2_pass_calc}."
    )


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs"
    verify(target)
