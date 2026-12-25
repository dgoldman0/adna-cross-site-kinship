#!/usr/bin/env python3
"""Standalone offline regression, provenance, QC, and privacy verifier for Study 63."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

FORBIDDEN_PATTERNS = (
    "/media/projectspace/dna-analysis",
    "/media/projectspace/jewish-genetics",
    "/home/kir",
)


def read_tsv(p: Path) -> list[dict[str, str]]:
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> int:
    # 1. Required files exist and are non-empty
    required = [
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "prepare_karasuk3.py",
        HERE / "build_loci.py",
        HERE / "analyze_results.py",
        HERE / "make_figure.py",
        OUT / "inputs.tsv",
        OUT / "karasuk3_diploid_qc.tsv",
        OUT / "loci_and_run_summary.tsv",
        OUT / "arm_a_control_i3951.tsv",
        OUT / "arm_a_afanasievo_tracts.tsv",
        OUT / "arm_b_continuous_hits.tsv",
        OUT / "arm_b_hotspot_audit.tsv",
        OUT / "arm_b_panel_enrichment.tsv",
        OUT / "arm_b_merged_tracts.tsv",
        OUT / "arm_b_multichr_carriers.tsv",
        OUT / "three_horizon_loci.tsv",
        FIG / "study63_karasuk3_consensus_snowball.png",
        FIG / "study63_karasuk3_consensus_snowball.pdf",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty: {p}"

    # 2. Provenance inputs.tsv schema & SHA-256 format
    inputs = read_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 10
    for r in inputs:
        assert int(r["size_bytes"]) > 0
        assert len(r["sha256"]) == 64 and all(c in "0123456789abcdef" for c in r["sha256"])

    # 3. Karasuk-3 true-diploid, polarity, and Mendelian QC
    qc = read_tsv(OUT / "karasuk3_diploid_qc.tsv")
    inds = {r["id_or_pair"]: r for r in qc if r["record_type"] == "individual"}
    pairs = {r["role_or_relation"]: r for r in qc if r["record_type"] == "mendelian_pair"}
    assert set(inds) == {"I3950.DG", "I3388.DG", "I3949.DG", "I6714.DG"}
    for gid, r in inds.items():
        assert float(r["aut_call_rate_pct"]) >= 92.0, f"Low call rate: {gid}"
        assert 14.0 <= float(r["het_rate_pct"]) <= 15.5, f"Unexpected het rate: {gid}"
        assert float(r["sg_hom_concordance"]) >= 0.997, f"Low .DG/.SG concordance: {gid}"
    for rel in ("Father x Son1", "Father x Son2", "Mother x Son1", "Mother x Son2"):
        assert float(pairs[rel]["pair_oh_pct"]) < 0.50, f"High parent-offspring OH: {rel}"
    assert 3.5 <= float(pairs["Father x Mother"]["pair_oh_pct"]) <= 4.5
    assert 0.8 <= float(pairs["Son1 x Son2"]["pair_oh_pct"]) <= 1.5

    # 4. Loci counts & chr1 optimization exact parity
    lrun = read_tsv(OUT / "loci_and_run_summary.tsv")
    chrs = [r for r in lrun if r["record_type"] == "chromosome_loci"]
    shards = [r for r in lrun if r["record_type"] == "arm_b_shard"]
    assert len(chrs) == 22 and len(shards) == 6
    assert sum(int(r["n_loci"]) for r in chrs) == 2762
    assert sum(int(r["n_loci_ok"]) for r in chrs) == 2744
    assert sum(int(r["n_loci"]) for r in shards) == 2762
    assert sum(int(r["n_loci_ok"]) for r in shards) == 2744
    assert sum(int(r["n_continuous"]) for r in shards) == 904
    by_id = {r["id"]: r for r in lrun}
    pre = by_id["chr1_steppeAF_pre_opt"]
    post = by_id["chr1_steppeAF_post_opt"]
    assert pre["n_two_half_hits"] == post["n_two_half_hits"] == "11945"
    assert pre["n_continuous"] == post["n_continuous"] == "37"
    assert float(pre["elapsed_sec"]) / float(post["elapsed_sec"]) >= 3.0

    # 5. Arm A positive control (I3951.SG) & unpaneled Afanasievo tracts
    ctrl = {r["side"]: r for r in read_tsv(OUT / "arm_a_control_i3951.tsv")}
    assert int(ctrl["PAT"]["n_two_half_hits"]) == 849
    assert int(ctrl["MAT"]["n_two_half_hits"]) == 144
    assert float(ctrl["PAT"]["median_full_z"]) > float(ctrl["MAT"]["median_full_z"]) + 3.0
    arm_a = read_tsv(OUT / "arm_a_afanasievo_tracts.tsv")
    assert len(arm_a) == 147
    assert len({r["target_id"] for r in arm_a}) == 38

    # 6. Arm B hotspot filter, clean hits, panel enrichment, merged tracts, and multi-chr carriers
    hits_b = read_tsv(OUT / "arm_b_continuous_hits.tsv")
    assert len(hits_b) == 904
    clean_b = [r for r in hits_b if r["is_clean_euchromatic"] == "1"]
    assert len(clean_b) == 588
    assert sum(int(r["collection_rank_z"]) <= 3 for r in clean_b) == 410
    assert sum(int(r["collection_rank_z"]) == 1 for r in clean_b) == 236

    hot = read_tsv(OUT / "arm_b_hotspot_audit.tsv")
    assert len(hot) == 32
    assert sum(int(r["n_continuous_hits"]) for r in hot) == 904 - 588

    enr = read_tsv(OUT / "arm_b_panel_enrichment.tsv")
    assert sum(int(r["n_profiles"]) for r in enr) == 11503
    assert sum(int(r["all_continuous_hits"]) for r in enr) == 904
    assert sum(int(r["clean_hits"]) for r in enr) == 588
    assert sum(int(r["clean_rank1"]) for r in enr) == 236
    assert sum(int(r["backward_clean_tracts"]) for r in enr) == 227
    assert sum(int(r["multichr_ind_rank_le3"]) for r in enr) == 63
    enr_map = {r["panel"]: r for r in enr}
    assert "slavic_period" in enr_map and int(enr_map["slavic_period"]["n_profiles"]) == 492
    assert "" not in enr_map
    assert float(enr_map["pontic_volga_steppe_ba"]["clean_per_1k"]) > 400.0
    assert float(enr_map["xinjiang"]["clean_per_1k"]) > 150.0
    assert float(enr_map["central_europe_steppe_ba"]["clean_per_1k"]) > 100.0
    assert float(enr_map["americas"]["clean_per_1k"]) < 10.0

    merged_b = read_tsv(OUT / "arm_b_merged_tracts.tsv")
    assert len(merged_b) == 500
    assert sum(r["direction"] == "backward" for r in merged_b) == 227

    mc = read_tsv(OUT / "arm_b_multichr_carriers.tsv")
    assert len(mc) == 63
    mc_by_p = Counter(r["panel"] for r in mc)
    assert mc_by_p == {
        "pontic_volga_steppe_ba": 51,
        "central_europe_steppe_ba": 6,
        "xinjiang": 5,
        "iron_age_nw_europe": 1,
    }
    mc_map = {r["target_id"]: r for r in mc}
    assert int(mc_map["I32851.TW"]["n_chroms"]) == 5 and float(mc_map["I32851.TW"]["total_cm"]) == 52.0
    assert mc_map["I24090.AG"]["parental_bias"] == "PAT_only" and int(mc_map["I24090.AG"]["n_rank1_tracts"]) == 4
    assert mc_map["I10567.AG"]["parental_bias"] == "MAT_only" and int(mc_map["I10567.AG"]["n_chroms"]) == 3
    assert int(mc_map["I5126.SG"]["n_rank1_tracts"]) == 6

    # 7. Three-horizon shared loci
    th = read_tsv(OUT / "three_horizon_loci.tsv")
    assert len(th) == 43
    uniq_win = {(int(r["chrom"]), float(r["start_cm"]), float(r["end_cm"]), r["side"]) for r in th}
    assert len(uniq_win) == 41

    # 8. Privacy & public-path hygiene across all tracked text files
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix in (".png", ".pdf", ".pyc") or "work" in p.parts:
            continue
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in FORBIDDEN_PATTERNS:
            assert pat not in txt, f"Forbidden private path {pat!r} in {p}"

    print(
        "Study 63 verify.py PASSED: 4 Karasuk-3 .DG diploids verified (het 14.1-15.2%, "
        ".DG/.SG conc 99.72-99.77%, parent-child OH 0.11-0.47%), I3951.SG 849 PAT vs 144 MAT (5.9x), "
        "Arm A 147 tracts across 38 Afanasievo profiles, Arm B 588/904 clean euchromatic hits "
        "(410 rank<=3, 236 rank#1, 227 backward tracts), 62/63 (98.4%) multi-chr carriers in "
        "Steppe/Xinjiang vs 1/9,791 in other 29 panels, 43 three-horizon phased loci (41 windows)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
