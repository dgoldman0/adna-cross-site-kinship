#!/usr/bin/env python3
"""Standalone offline verifier for Study 43 Phase 1 (43_late_antique_frontier_mtdna)."""
from __future__ import annotations

import csv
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

    print("Study 43 Phase 1 (43_late_antique_frontier_mtdna) offline verification PASSED.")


if __name__ == "__main__":
    main()
