#!/usr/bin/env python3
"""Standalone verification suite for Study 65 (`65_seima_turbino_kotias_klde_stage3`).

Verifies:
  1. All expected tracked TSVs, evidence JSONL, supplemental mtDNA TSV, and PNG figures exist.
  2. Zero hardcoded private local paths appear in committed study files.
  3. All 13 genomes pass provenance SHA-256/MD5 format, GRCh37 build, and AADR TV concordance gates.
  4. Lead 1 Chuiya negative-control ceiling (I20528 x I32545 = 85.95 cM >= 12 cM) exceeds all
     focal Rostovka x Tatarka-Hill pairs and is backed by raw-BAM & GP99 verification.
  5. Lead 1 high-coverage Tatarka-Hill triad exceeds the Chuiya ceiling 3.4-4.2x, and I10998.AG
     mtDNA recovery matches I20305.AG C4b1 with 0 clean differences across >=16,000 shared bp.
  6. Lead 2 unbiased symmetric-DP direct diploid WGS audits confirm near-zero genome-wide phi_KING,
     >10x IBS0 collapse inside ancIBD >=8/12 cM tracts, collapse of Wave 5 chr4/chr18 spans,
     1 coding MT diff, and observed IBD <= Ne=407 small-deme expectation at >=4/8/12/16 cM.
  7. Exported evidence_layer.jsonl and supplemental_lineages.tsv match canonical-registry-v1
     invariants and link counts (3 person_check, 52 links >=12 cM across 3 Tatarka-Hill pairs,
     3 screen_segment arms, 1 HIGH-tier C4b1 supplemental mtDNA row).
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
LEAD1 = OUT / "lead1"
LEAD2 = OUT / "lead2"
FIG = HERE / "figures"

SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
MD5_RE = re.compile(r"^[0-9a-f]{32}$")
FORBIDDEN_PATHS = ("/media/projectspace/dna-analysis", "/media/projectspace/jewish-genetics")

SUPP_COLS = [
    "genetic_id", "master_id", "system", "assay", "method", "branch",
    "tree", "version", "resolution", "support", "flags",
    "source_accession", "source_run", "source_sha256",
    "build", "orientation", "supporting_ref", "conflicting_ref",
    "missing_ref", "callable_ref", "qc_tier",
]


def read_tsv(path: Path) -> list[dict]:
    assert path.is_file(), f"Missing required file: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows, f"Empty TSV: {path}"
    return rows


def check_no_private_paths() -> None:
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.rglob("*.tsv")) + list(OUT.rglob("*.jsonl")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for bad in FORBIDDEN_PATHS:
            assert bad not in txt, f"Forbidden private path {bad!r} found in {p}"


def main() -> int:
    # 1. Presence & hygiene checks
    check_no_private_paths()
    for fig_name in ("study65_lead1_seima_turbino_diploid.png", "study65_lead2_kotias_klde_diploid.png"):
        fp = FIG / fig_name
        assert fp.is_file() and fp.stat().st_size > 50_000, f"Missing or tiny figure: {fp}"

    # 2. Provenance & inputs ledger
    inputs = read_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 16, f"Expected 16 inputs (3 AADR + 13 runs), got {len(inputs)}"
    for r in inputs:
        assert SHA256_RE.match(r["sha256"]), f"Invalid SHA-256 in inputs.tsv: {r['input_id']}"
        assert int(r["size_bytes"]) > 0

    for lead_dir, expected_n in ((LEAD1, 9), (LEAD2, 4)):
        prov = read_tsv(lead_dir / "stage3_provenance.tsv")
        assert len(prov) == expected_n
        for r in prov:
            assert MD5_RE.match(r["md5"]) and SHA256_RE.match(r["sha256"])
        qc = read_tsv(lead_dir / "stage3_bam_imputation_qc.tsv")
        assert len(qc) == expected_n
        for r in qc:
            assert r["build"] == "GRCh37"
            assert float(r["raw_bam_tv_conc"]) >= 0.985, f"Low raw TV conc: {r}"
            assert float(r["gp99_aadr_tv_conc"]) >= 0.999, f"Low GP99 TV conc: {r}"

    # 3. Lead 1 invariants
    p1 = {r["pair"]: r for r in read_tsv(LEAD1 / "stage3_pair_summary.tsv")}
    assert len(p1) == 36
    chuiya_ceil = float(p1["I20528 x I32545"]["ancibd_sum12_cm"])
    assert 85.0 <= chuiya_ceil <= 87.0, f"Unexpected Chuiya ceiling: {chuiya_ceil}"
    for focal_cross in ("I20305 x I32545", "I20549 x I32545", "I10998 x I32545", "I20547 x I32545"):
        assert float(p1[focal_cross]["ancibd_sum12_cm"]) < chuiya_ceil, f"{focal_cross} exceeded ceiling"
    for tat_pair in ("I20305 x I20549", "I10998 x I20305", "I10998 x I20549"):
        assert float(p1[tat_pair]["ancibd_sum12_cm"]) > 3.0 * chuiya_ceil, f"{tat_pair} not >3x ceiling"

    neg_ver = read_tsv(LEAD1 / "stage3_negctrl_raw_verification.tsv")
    chuiya_ge12 = [r for r in neg_ver if r["pair"] == "I20528 x I32545" and float(r["len_cm"]) >= 12.0]
    assert len(chuiya_ge12) == 5
    for r in chuiya_ge12:
        assert float(r["gp99_oh_pct"]) < 0.5
        assert float(r["raw_R_tv"]) < float(r["gw_R_tv"]) - 0.15

    mt1 = {r["sample_id"]: r for r in read_tsv(LEAD1 / "stage3_mt_haplogrep3.tsv")}
    assert mt1["I10998"]["hg3_haplogroup"] == "C4b1" and float(mt1["I10998"]["mt_mean_depth"]) > 500.0
    mt1_diff = {tuple(sorted(r["pair"].split(" x "))): r for r in read_tsv(LEAD1 / "stage3_mt_pairwise_diffs.tsv")}
    assert int(mt1_diff[("I10998", "I20305")]["mt_clean_diffs"]) == 0
    assert int(mt1_diff[("I10998", "I20305")]["mt_shared_ge3x_bp"]) >= 16000

    # 4. Lead 2 invariants (unbiased symmetric-DP + small-deme Ne calibration)
    p2 = {r["pair"]: r for r in read_tsv(LEAD2 / "stage3_pair_summary.tsv")}
    kn = p2["KK1 x NEO281"]
    assert 39.0 <= float(kn["ancibd_sum12_cm"]) <= 40.0
    assert float(kn["ancibd_sum16_cm"]) == 0.0
    assert float(kn["ancibd_chrX_ge8_cm"]) == 0.0

    k2 = {(r["pair"], r["region"], int(r["min_dp"]), r["markers"]): r for r in read_tsv(LEAD2 / "stage3_direct_diploid_king_ibs0.tsv")}
    assert int(k2[("KK1 x NEO281", "GENOME_WIDE", 6, "ALL")]["min_gq"]) == 0
    assert abs(float(k2[("KK1 x NEO281", "GENOME_WIDE", 6, "ALL")]["phi_king_robust"])) < 0.02
    assert float(k2[("KK1 x NEO281", "GENOME_WIDE", 6, "TV")]["phi_king_robust"]) < 0.0
    assert float(k2[("KK1 x NEO281", "POOLED_ancIBD_GE8", 6, "ALL")]["ibs0_pct"]) < 0.4
    assert float(k2[("KK1 x NEO281", "OUTSIDE_ancIBD_GE8", 6, "ALL")]["ibs0_pct"]) > 4.0
    assert int(k2[("KK1 x NEO281", "POOLED_ancIBD_GE12", 8, "ALL")]["n_IBS0"]) == 0
    assert float(k2[("KK1 x NEO281", "POOLED_ancIBD_GE12", 8, "ALL")]["phi_king_robust"]) > 0.24

    w2 = {r["label"]: r for r in read_tsv(LEAD2 / "stage3_direct_diploid_windows.tsv")}
    assert float(w2["S64_chr4_full"]["ibs0_all_pct"]) > 3.0
    assert float(w2["S64_chr18_full"]["ibs0_all_pct"]) > 3.0

    mt2_diff = {r["pair"]: r for r in read_tsv(LEAD2 / "stage3_mt_pairwise_diffs.tsv")}
    assert int(mt2_diff["KK1 x NEO281"]["mt_clean_diffs"]) == 1
    assert "10289:G->A" in mt2_diff["KK1 x NEO281"]["mt_clean_diff_list"]

    ne_rows = {r["group"]: r for r in read_tsv(OUT / "stage3_small_deme_ne_calibration.tsv")}
    joint_chg = ne_rows["KK1_plus_NEO281_KotiasMeso"]
    assert 350.0 <= float(joint_chg["mle_ne"]) <= 460.0
    assert float(kn["ancibd_sum4_cm"]) < float(joint_chg["exp_4pair_sum4_cm"])
    assert float(kn["ancibd_sum8_cm"]) < float(joint_chg["exp_4pair_sum8_cm"])
    assert float(kn["ancibd_sum12_cm"]) < float(joint_chg["exp_4pair_sum12_cm"])
    assert float(kn["ancibd_sum16_cm"]) < float(joint_chg["exp_4pair_sum16_cm"])

    # 5. Exported evidence_layer.jsonl & supplemental_lineages.tsv
    ev_lines = (OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines()
    recs = [json.loads(ln) for ln in ev_lines]
    hdr = recs[0]
    assert hdr["kind"] == "evidence_layer" and hdr["schema"] == 1
    assert hdr["build"] == "GRCh37" and hdr["min_cm"] == "4" and hdr["map_id"] == "grch37_1240k_std"
    checks = [r for r in recs if r["kind"] == "person_check"]
    links = [r for r in recs if r["kind"] == "link"]
    arms = [r for r in recs if r["kind"] == "arm"]
    assert {r["id"] for r in checks} == {"I10998.AG", "I20305.AG", "I20549.AG"}
    assert len(links) == 52
    assert len(arms) == 3 and all(r["evidence"] == "screen_segment" for r in arms)
    pair_counts = {}
    for l in links:
        pk = (l["a"], l["b"])
        assert l["a"] < l["b"]
        ch, sbp, ebp, scm, ecm = l["span"]
        assert 1 <= ch <= 22 and 0 < sbp < ebp and float(ecm) - float(scm) >= 11.99
        pair_counts[pk] = pair_counts.get(pk, 0) + 1
    assert pair_counts == {
        ("I10998.AG", "I20305.AG"): 16,
        ("I10998.AG", "I20549.AG"): 16,
        ("I20305.AG", "I20549.AG"): 20,
    }, f"Unexpected link counts: {pair_counts}"

    supp = read_tsv(OUT / "supplemental_lineages.tsv")
    assert list(supp[0].keys()) == SUPP_COLS
    assert len(supp) == 1
    sr = supp[0]
    mt1_sha = hashlib.sha256((LEAD1 / "stage3_mt_haplogrep3.tsv").read_bytes()).hexdigest()
    assert sr["genetic_id"] == "I10998.AG" and sr["master_id"] == "I10998"
    assert sr["system"] == "mt" and sr["branch"] == "C4b1" and sr["support"] == "supported" and sr["qc_tier"] == "HIGH"
    assert sr["source_run"] == "ERR14936915" and sr["source_sha256"] == mt1_sha

    print("Study 65 verification PASSED (13 genomes, 52 diploid links across 3 Tatarka-Hill pairs, 1 supplemental mtDNA C4b1, both leads resolved cleanly).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
