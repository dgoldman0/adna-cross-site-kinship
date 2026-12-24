#!/usr/bin/env python3
"""Standalone offline verifier for Study 43 Phase 1 (43_late_antique_frontier_mtdna)."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def req(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def rd(name: str) -> list[dict]:
    p = OUT / name
    req(p.exists(), f"Missing {p}")
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    g1 = rd("phase1_gate1_polarity.tsv")
    req(len(g1) == 3 and all(r["passed"] == "1" for r in g1), "Gate 1 polarity failed")

    prov = rd("phase1_mt_provenance.tsv")
    req(len(prov) == 184 and sum(int(r["in_study16"]) == 0 for r in prov) == 55, "PRJEB53564 provenance count mismatch")
    req(sum(int(r["is_mt_target"]) == 1 for r in prov) == 119, "MT target count mismatch")

    mt = {r["master_id"]: r for r in rd("phase1_mt_calls.tsv")}
    req(len(mt) == 119, f"Expected 119 MT calls, got {len(mt)}")
    req(sum(r["mt_qc_tier"] in ("HIGH", "MODERATE") for r in mt.values()) == 117, "Expected 117 HIGH+MODERATE MT calls")
    req(mt["R9919"]["mt_haplogroup_numt_aware"] == "U4a2" and mt["R9919"]["mt_qc_tier"] == "HIGH", "R9919 U4a2 check failed")
    req(mt["R1557"]["mt_haplogroup_numt_aware"] == "K1a1" and mt["R1557"]["mt_qc_tier"] == "HIGH", "R1557 K1a1 check failed")
    req(mt["R1291"]["mt_haplogroup_numt_aware"] == "K1a" and mt["R1291"]["mt_qc_tier"] == "HIGH", "R1291 K1a check failed")
    req(mt["R11832"]["mt_haplogroup_numt_aware"] == "K2a2a" and mt["R11832"]["mt_qc_tier"] == "HIGH", "R11832 K2a2a check failed")
    req(mt["R11109"]["mt_haplogroup_numt_aware"] == "X2m'n" and mt["R11109"]["mt_qc_tier"] == "HIGH", "R11109 X2m'n check failed")

    lin = rd("phase1_lineage_matches.tsv")
    req(len(lin) == 71, f"Expected 71 projected lineage matches, got {len(lin)}")
    exact_mt = [r for r in lin if r["system"] == "mt" and r["state"] in ("same_branch", "same_label")]
    req(len(exact_mt) == 1 and exact_mt[0]["target_master_id"] == "R9919" and exact_mt[0]["root_id"] == "ROQ2",
        "Expected exact R9919 -> ROQ2 U4a2 match")

    ctrls = rd("phase1_ak_controls.tsv")
    req(len(ctrls) == 7 and sum(int(r["triggered"]) for r in ctrls) == 4, "AK control counts mismatch")
    ak_best = rd("phase1_ak_best_per_target.tsv")
    req(len(ak_best) == 184 and all(int(r["triggered"]) == 0 for r in ak_best), "Unexpected AK cross-panel trigger")

    f4 = rd("phase1_f4_drift_ranking.tsv")
    req(len(f4) == 122 and sum(r["row_type"] == "LOO_POSITIVE_CONTROL" for r in f4) == 3, "f4 row counts mismatch")

    short = {r["master_id"]: r for r in rd("phase1_diploid_shortlist.tsv")}
    req(len(short) == 119, "Shortlist count mismatch")
    req(float(short["R10668"]["resid_ImpRome_SG"]) > 4.0 and float(short["R3481"]["resid_ImpRome_SG"]) > 4.0,
        "Top cline-adjusted drift residual check failed")
    req(float(short["R10667"]["Z_vs_ImpRome_SG"]) < -10.0, "R10667 negative control check failed")

    # Phase 2 offline checks
    p2_prov = rd("phase2_ena_provenance.tsv")
    req(len(p2_prov) == 8, f"Expected 8 Phase 2 provenance rows, got {len(p2_prov)}")

    p2_qc = {r["sample_id"]: r for r in rd("phase2_bam_imputation_qc.tsv")}
    req(len(p2_qc) == 8, f"Expected 8 Phase 2 QC rows, got {len(p2_qc)}")
    for sid, r in p2_qc.items():
        req(float(r["aut_gp99_frac"]) >= 0.90, f"{sid} aut_gp99 below 0.90")
        req(float(r["chr3_gp99_frac"]) >= 0.90, f"{sid} chr3_gp99 below 0.90")
        req(float(r["aadr_imp_gp99_tv_conc"]) >= 0.999, f"{sid} AADR GP99 TV concordance below 0.999")
        if r["inferred_sex"] == "M":
            req(float(r["male_chrX_contam_est_pct"]) < 1.0, f"{sid} male chrX contam >= 1%")

    p2_pairs = rd("phase2_ancibd_pair_summary.tsv")
    req(len(p2_pairs) == 303, f"Expected 303 Phase 2 pairs, got {len(p2_pairs)}")
    ctrls_p2 = {r["pair_class"]: r for r in p2_pairs if r["pair_class"].startswith("positive_control:")}
    req(len(ctrls_p2) == 3, "Missing Phase 2 positive controls")
    req(float(ctrls_p2["positive_control:Erfurt_1st_deg"]["sum_ge12_cm"]) > 2500.0, "Erfurt 1st-deg control failed")
    req(float(ctrls_p2["positive_control:Erfurt_Tarrega_2nd_deg"]["sum_ge12_cm"]) > 650.0, "Erfurt-Tarrega control failed")
    req(float(ctrls_p2["positive_control:Norwich_distant_74cM"]["sum_ge12_cm"]) >= 70.0, "Norwich 74cM control failed")

    tj_pairs = [r for r in p2_pairs if r["pair_class"] == "target_x_jewish"]
    req(len(tj_pairs) == 272, f"Expected 272 target_x_jewish pairs, got {len(tj_pairs)}")
    req(all(int(r["n_ge8"]) == 0 and int(r["n_ge12"]) == 0 for r in tj_pairs),
        "Unexpected >=8 cM target_x_jewish tract after >=220 SNPs/cM density filter")

    p2_targ = {r["master_id"]: r for r in rd("phase2_target_summary.tsv")}
    req(len(p2_targ) == 8, "Expected 8 Phase 2 target summary rows")
    req(sum(int(r["tracts_jewish_ge6"]) for r in p2_targ.values()) == 9, "Expected 9 clean >=6 cM target_x_jewish tracts")

    p2_nc = rd("phase2_negative_control_calibration.tsv")
    req(len(p2_nc) == 4, f"Expected 4 Scandinavian negative-control rows, got {len(p2_nc)}")
    req(sum(int(r["tracts_jewish_ge6"]) for r in p2_nc) == 7, "Unexpected Scandinavian negative-control >=6 cM count")

    p2_aud = rd("phase2_tract_raw_bam_audit.tsv")
    req(len(p2_aud) >= 10, "Expected audited >=5.5 cM tracts")
    top_bg = [r for r in p2_aud if r["pair_class"] == "target_x_target_bg"]
    req(len(top_bg) == 1, f"Expected 1 clean target_x_target_bg >=5.5 cM tract, got {len(top_bg)}")
    hit = top_bg[0]
    req({hit["target_id"], hit["partner_id"]} == {"R11109.SG", "R10668.SG"} and int(hit["chrom"]) == 7,
        "R11109 x R10668 chr7 hit mismatch")
    req(float(hit["len_cm"]) > 10.0 and float(hit["snp_per_cm"]) > 500.0 and int(hit["gp99_oh_count"]) == 0,
        "R11109 x R10668 chr7 metrics mismatch")
    req(float(hit["phase_free_gp_llr"]) > 12.0 and float(hit["raw_in_R_tv"]) < 0.75 and float(hit["raw_out_R_tv"]) > 0.90,
        "R11109 x R10668 raw-BAM audit check failed")

    w7 = rd("phase2_r11109_r10668_chr7_windows.tsv")
    req(len(w7) >= 30 and any(int(r["in_ancibd_tract"]) == 1 and int(r["gp99_oh_n"]) == 0 for r in w7),
        "chr7 sliding-window table check failed")

    # Supplemental-lineage network handoff & extended reference tree
    supp = rd("supplemental_lineages.tsv")
    req(len(supp) == 119, f"Expected 119 supplemental lineage rows, got {len(supp)}")
    mt_sha = hashlib.sha256((OUT / "phase1_mt_calls.tsv").read_bytes()).hexdigest()
    req(all(r["system"] == "mt" and r["method"] == "markers" and r["source_sha256"] == mt_sha for r in supp),
        "Supplemental lineage provenance mismatch")
    req(sum(r["support"] == "supported" and not json.loads(r["flags"]) for r in supp) == 105,
        "Expected 105 HIGH supported supplemental mt calls")
    req(sum(r["support"] == "reported" and not json.loads(r["flags"]) for r in supp) == 12,
        "Expected 12 MODERATE reported supplemental mt calls")
    req(sum(r["support"] == "uncertain" and json.loads(r["flags"]) == ["LOW_QC"] for r in supp) == 2,
        "Expected 2 LOW_QC uncertain flagged supplemental mt calls")
    trees = rd("trees.tsv")
    req(len(trees) == 4522, f"Expected 4522 extended reference tree nodes, got {len(trees)}")

    print("Study 43 Phase 1 + Phase 2 + supplemental handoff (43_late_antique_frontier_mtdna) offline verification PASSED.")


if __name__ == "__main__":
    main()
