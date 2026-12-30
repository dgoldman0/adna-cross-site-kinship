#!/usr/bin/env python3
"""Standalone standard-library verifier for Study 86 (Mini-Y Head-to-Head Benchmark)."""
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
    "controls.tsv",
    "decision.tsv",
    "inputs.tsv",
    "track1_mendelian.tsv",
    "track1_outmarriage_sorting.tsv",
    "track1_parent_of_origin.tsv",
    "track2_admixed_quadrant.tsv",
    "track2_deep_lineage_dossiers.tsv",
    "track2_flanking_ibs.tsv",
    "track2_horizon_purity.tsv",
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
    design_key = "86_mini_y_lineage_benchmark/DESIGN.md"
    assert design_key in inputs, f"Missing input pin {design_key}"
    actual_design = sha256(BASE / design_key)
    assert actual_design == inputs[design_key], f"DESIGN.md SHA-256 mismatch: {actual_design} != {inputs[design_key]}"
    for key, expected in EXPECTED_ARCHIVE_PINS.items():
        assert inputs.get(key) == expected, f"Archive pin mismatch for {key}: {inputs.get(key)} != {expected}"

    # 2. Verify cohort and marker-matching QC invariants
    qc = {r["metric"]: r["value"] for r in read_tsv(out_dir / "cohort_qc.tsv")}
    expected_qc = {
        "AllRare_TVs": 65451,
        "MiniY_All_cat_only": 969,
        "MiniY_Tier1_m>=3": 274,
        "RegRareSNP_All_cat_only": 22562,
        "RegRareSNP_Matched": 969,
        "MatchedRareSNP": 969,
        "directed_pc_pairs": 621,
        "nuclear_trios_all": 146,
        "independent_couples": 86,
        "full_siblings": 445,
        "chains_3gen": 153,
        "chains_4gen": 38,
        "fit_only_reps": 1853,
    }
    for k, exp in expected_qc.items():
        assert int(qc[k]) == exp, f"QC mismatch for {k}: {qc[k]} != {exp}"
    assert int(qc["MiniY_All_cat_only"]) == int(qc["RegRareSNP_Matched"]) == int(qc["MatchedRareSNP"])

    # 3. Verify positive and null controls
    ctrls = {(r["control"], r["method"]): r for r in read_tsv(out_dir / "controls.tsv")}
    assert int(ctrls[("POS_T1_Mendelian_order", "MiniY_All")]["pass"]) == 1
    assert int(ctrls[("POS_T1_Mendelian_order", "RegRareSNP_Matched")]["pass"]) == 1
    assert int(ctrls[("POS_T2_IBD_horizon", "Standard_IBD12")]["pass"]) == 1
    assert int(ctrls[("NULL_T2_diff_chrom", "MiniY_All")]["pass"]) == 1

    # Verify within-site shuffled-parent collapse on kinship-relative metrics
    t1m = {(r["noise"], r["method"]): r for r in read_tsv(out_dir / "track1_mendelian.tsv")}
    assert len(t1m) == 5 * 6
    sh_my = t1m[("shuf_null", "MiniY_All")]
    assert float(sh_my["t1_over_unrel"]) < 1.0, f"Shuffled MiniY_All should fall below unrel_cond: {sh_my}"
    assert float(sh_my["parent_dropout"]) > 0.75, f"Shuffled MiniY_All dropout should exceed 75%: {sh_my}"
    assert float(sh_my["t2"]) < 0.30, f"Shuffled MiniY_All T2 should collapse: {sh_my}"

    # 4. Independently recompute decision.tsv from underlying output TSVs
    t1p = {(r["noise"], r["method"]): r for r in read_tsv(out_dir / "track1_parent_of_origin.tsv")}
    t2h = {
        (r["noise"], r["method"], r["dt_bin"], r["ibd_scope"]): r
        for r in read_tsv(out_dir / "track2_horizon_purity.tsv")
    }
    t2f = {(r["noise"], r["method"], r["ring"]): r for r in read_tsv(out_dir / "track2_flanking_ibs.tsv")}
    dec_rows = read_tsv(out_dir / "decision.tsv")
    assert len(dec_rows) == 26, f"Unexpected decision.tsv row count: {len(dec_rows)}"

    t1_pass_calc = False
    t2_pass_calc = False
    for r in dec_rows:
        mod = r["module"]
        if mod == "T1a_mendelian":
            n, m, b = r["noise"], r["method"], r["baseline"]
            c_m, c_b = t1m[(n, m)], t1m[(n, b)]
            snr_ratio = float(c_m["t1_over_t0"]) / max(float(c_b["t1_over_t0"]), 1e-9)
            drop_ratio = float(c_m["parent_dropout"]) / max(float(c_b["parent_dropout"]), 1e-9)
            ok = (snr_ratio >= 2.0) and (drop_ratio <= 0.50)
            assert math.isclose(float(r["metric1"]), snr_ratio, abs_tol=2e-2), f"SNR ratio mismatch: {r} vs {snr_ratio}"
            assert math.isclose(float(r["metric2"]), drop_ratio, abs_tol=2e-3), f"Drop ratio mismatch: {r} vs {drop_ratio}"
            assert int(r["pass"]) == int(ok), f"T1a pass mismatch: {r}"
            t1_pass_calc = t1_pass_calc or ok
        elif mod == "T1b_parent_of_origin":
            n, m, b = r["noise"], r["method"], r["baseline"]
            pm, pb = t1p[(n, m)], t1p[(n, b)]
            diff = float(pm["disc_call_prec"]) - float(pb["disc_call_prec"])
            rec = float(pm["disc_child_recall"])
            lo = float(r["metric2"])
            ok = (diff >= 0.10) and (lo > 0.0) and (rec >= 0.20)
            assert math.isclose(float(r["metric1"]), diff, abs_tol=1e-4), f"PoO diff mismatch: {r} vs {diff}"
            assert int(r["pass"]) == int(ok), f"T1b pass mismatch: {r}"
            t1_pass_calc = t1_pass_calc or ok
        elif mod == "T2_deep_lineage":
            n, m, b = r["noise"], r["method"], r["baseline"]
            hm = t2h[(n, m, ">=500_all", "no_ibd12")]
            hb = t2h[(n, b, ">=500_all", "no_ibd12")]
            gain = max(
                float(hm["peak_reg_ppv"]) - float(hb["peak_reg_ppv"]),
                float(hm["same_reg12_ppv"]) - float(hb["same_reg12_ppv"]),
            )
            fm = t2f[(n, m, "near_0.05-0.5cM")]
            fn = t2f[(n, m, "diff_chrom_null")]
            fb = t2f[(n, b, "near_0.05-0.5cM")]
            z = float(fm["com_z"])
            ok = (
                gain >= 0.10
                and z >= 3.0
                and float(fm["com_ibs_excess"]) > float(fn["com_ibs_excess"])
                and float(fm["com_ibs_excess"]) > float(fb["com_ibs_excess"])
            )
            assert math.isclose(float(r["metric1"]), gain, abs_tol=1e-4), f"T2 gain mismatch: {r} vs {gain}"
            assert math.isclose(float(r["metric2"]), z, abs_tol=2e-3), f"T2 z mismatch: {r} vs {z}"
            assert int(r["pass"]) == int(ok), f"T2 pass mismatch: {r}"
            t2_pass_calc = t2_pass_calc or ok
        elif mod == "SUMMARY":
            if r["method"] == "Track1_Pedigree":
                assert int(r["pass"]) == int(t1_pass_calc)
            elif r["method"] == "Track2_DeepLineage":
                assert int(r["pass"]) == int(t2_pass_calc)
            else:
                raise AssertionError(f"Unknown summary row: {r}")
        else:
            raise AssertionError(f"Unknown module in decision.tsv: {r}")

    # 5. Verify Track 1C, Track 2C, and dossiers row counts
    assert len(read_tsv(out_dir / "track1_outmarriage_sorting.tsv")) == 14
    assert len(read_tsv(out_dir / "track2_admixed_quadrant.tsv")) == 6
    assert len(read_tsv(out_dir / "track2_deep_lineage_dossiers.tsv")) == 60

    # 6. Verify figure and strict public-data hygiene
    fig = HERE / "figures" / "mini_y_benchmark.png"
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
        f"Study 86 verification PASSED: {len(REQUIRED_OUTPUTS)} output files, "
        f"DESIGN.md & archive hashes matched, T1_pass={t1_pass_calc}, T2_pass={t2_pass_calc}."
    )


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs"
    verify(target)
