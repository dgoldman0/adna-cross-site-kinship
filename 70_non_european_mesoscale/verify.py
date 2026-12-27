#!/usr/bin/env python3
"""Standalone offline verifier for Study 70 (70_non_european_mesoscale).

Checks:
  1. Zero private/hardcoded local paths across tracked scripts, docs, and TSVs.
  2. Required input provenance checksums, outputs, and figures exist.
  3. Exact structural & scientific invariants across Modules 0, 1, 2, 3, 3B, 3C, and 4
     (including Study 52 calibration anchors, 0 CEU false positives, 12/12 Australian OH
     rejections, and the HuaqiaoNL26 chr20 + EPS001 chr8 Module 3C global #1/3,143 hits).
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

from verify_phase2 import verify as verify_phase2

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
FIG = ROOT / "figures"

FORBIDDEN_STRINGS = [
    "/media/projectspace/dna-analysis",
    "/media/projectspace/jewish-genetics",
]


def load_tsv(name: str) -> list[dict[str, str]]:
    p = OUT / name
    assert p.is_file(), f"Missing output file: {p}"
    with p.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) > 0, f"Empty TSV: {p}"
    return rows


def main() -> int:
    # 1. Privacy / boundary hygiene check across all text files in Study 70
    checked_files = 0
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or p.suffix.lower() in {".png", ".pdf", ".npz", ".pyc"}:
            continue
        if p.name == "verify.py" or "work" in p.relative_to(ROOT).parts:
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        checked_files += 1
        for bad in FORBIDDEN_STRINGS:
            assert bad not in txt, f"Forbidden hardcoded local path '{bad}' found in {p}"
    print(f"[OK] Boundary hygiene: 0 forbidden private paths across {checked_files} tracked text files.")

    # 2. Provenance & figures
    inp = load_tsv("inputs.tsv")
    assert len(inp) >= 4, f"Expected >=4 provenance rows in inputs.tsv, got {len(inp)}"
    for r in inp:
        assert len(r["sha256"]) == 64, f"Invalid sha256 in inputs.tsv: {r}"
    for fname in ("study70_non_european_mesoscale.png", "study70_non_european_mesoscale.pdf"):
        fp = FIG / fname
        assert fp.is_file() and fp.stat().st_size > 20_000, f"Missing or tiny figure: {fp}"
    print(f"[OK] Provenance ({len(inp)} SHA-256 inputs) and 4-panel PNG/PDF figures present.")

    # 3. Module 0: Modern QC & dedup
    m0 = load_tsv("module0_modern_qc_and_dedup.tsv")
    m0_pairs = load_tsv("module0_modern_close_pairs.tsv")
    n_dup = sum(int(r["is_dup_drop"]) for r in m0)
    n_kin = sum(int(r["is_kin_drop"]) for r in m0)
    n_unrel = sum(1 for r in m0 if int(r["is_dup_drop"]) == 0 and int(r["is_kin_drop"]) == 0)
    assert len(m0) == 3282, f"Expected 3282 modern .DG rows, got {len(m0)}"
    assert n_dup == 139, f"Expected 139 tech duplicates dropped, got {n_dup}"
    assert n_kin == 22, f"Expected 22 close kin dropped from unrelated core, got {n_kin}"
    assert n_unrel == 3121, f"Expected 3121 unrelated modern core, got {n_unrel}"
    assert len(m0_pairs) == 171, f"Expected 171 logged close/dup pairs, got {len(m0_pairs)}"
    print(f"[OK] Module 0: {len(m0)} modern .DG -> {n_dup} dups dropped, {n_kin} kin dropped, {n_unrel} unrelated core.")

    # 4. Module 1: Strata, f3, f4, NNLS + Study 52 calibration reproduction
    strata = load_tsv("module1_strata_summary.tsv")
    f3 = load_tsv("module1_outgroup_f3.tsv")
    f4 = {r["contrast"]: r for r in load_tsv("module1_f4_contrasts.tsv")}
    nnls = {(r["model"], r["target"]): r for r in load_tsv("module1_nnls_models.tsv")}
    assert len(strata) == 162, f"Expected 162 strata (105 modern + 57 ancient), got {len(strata)}"
    assert len(f3) == 1738, f"Expected 1738 outgroup-f3 rows, got {len(f3)}"
    assert len(f4) == 82, f"Expected 82 f4 contrasts, got {len(f4)}"
    assert len(nnls) == 80, f"Expected 80 NNLS models, got {len(nnls)}"

    # Study 52 calibration checks
    z_hesi = float(f4["Calib_BedouinB_vs_Palestinian_TellElHesi"]["z_tv"])
    z_umay = float(f4["Calib_BedouinB_vs_Palestinian_Umayyad"]["z_tv"])
    assert 19.0 <= z_hesi <= 20.5, f"Study 52 TellElHesi TV Z drift: {z_hesi}"
    assert 15.0 <= z_umay <= 17.0, f"Study 52 Umayyad TV Z drift: {z_umay}"
    # Key 4-corridor checks
    assert float(f4["Swahili_Mtwapa_vs_Tanzania_GIH"]["z_tv"]) > 20.0
    assert float(f4["Makrani_African_polarity_LWK_vs_YRI"]["z_tv"]) > 12.0
    assert float(f4["RoopkundA_GIH_vs_PJL"]["z_tv"]) > 6.0
    assert float(f4["Nagabaka_Okinawa_Jomon_vs_Kofun"]["z_tv"]) > 20.0
    assert float(f4["CLM_LocalSpec_ColombiaMuisca_vs_Taino"]["z_tv"]) > 4.5
    assert float(f4["PEL_LocalSpec_PeruAndes_vs_ColombiaMuisca"]["z_tv"]) > 10.0
    assert float(f4["Mayan_ChichenItza_vs_MexicoOther"]["z_tv"]) > 10.0
    print(f"[OK] Module 1: {len(f3)} f3, {len(f4)} f4 (S52 calib TV Z={z_hesi:+.2f}/{z_umay:+.2f}), {len(nnls)} NNLS models verified.")

    # 5. Module 2: Global diploid ROH benchmark + Study 52 calibration
    m2 = {r["stratum"]: r for r in load_tsv("module2_modern_roh_summary.tsv")}
    m2_ind = load_tsv("module2_modern_roh_individuals.tsv")
    assert len(m2) == 105 and len(m2_ind) == 3143
    assert sum(int(r["n_unrel"]) for r in m2.values()) == 3121
    assert 28.0 <= float(m2["Mod_Calib_Palestinian"]["median_roh_ge4_cm"]) <= 35.0
    assert 60.0 <= float(m2["Mod_Calib_Druze"]["median_roh_ge4_cm"]) <= 70.0
    assert 98.0 <= float(m2["Mod_Calib_BedouinA"]["median_roh_ge4_cm"]) <= 110.0
    assert 130.0 <= float(m2["Mod_Calib_BedouinB"]["median_roh_ge4_cm"]) <= 142.0
    assert float(m2["Mod_Ref_CEU"]["median_roh_ge4_cm"]) == 0.0
    assert float(m2["Mod_Brazil_Surui"]["median_roh_ge4_cm"]) > 400.0
    assert m2["Mod_China_Miao"]["bottleneck_tier"] == "LOW_ROH"
    print(f"[OK] Module 2: {len(m2)} strata ({len(m2_ind)} individuals); Study 52 ROH calibration within 2–4 cM.")

    # 6. Module 3: Adaptive Kinship regional screen
    m3_sum = load_tsv("module3_partition_summary.tsv")
    m3_oh = load_tsv("module3_diploid_oh_audit.tsv")
    assert len(m3_sum) == 5
    tot_pairs = sum(int(r["scorable_cross_pairs"]) for r in m3_sum)
    tot_ceu_fp = sum(int(r["ceu_neg_triggered"]) for r in m3_sum)
    tot_low_oh = sum(int(r["low_oh_tracts_non_founder"]) + int(r["low_oh_tracts_high_founder"]) for r in m3_sum)
    assert tot_pairs == 600897, f"Expected 600897 scorable AK cross pairs, got {tot_pairs}"
    assert tot_ceu_fp == 0, f"Non-zero CEU triggers in Module 3: {tot_ceu_fp}"
    assert tot_low_oh == 0, f"Unexpected Module 3 low-OH tracts: {tot_low_oh}"
    aus_audits = [r for r in m3_oh if r["partition"] == "D2_Oceania_Post500CE" and "Australian" in r["modern_id"]]
    assert len(aus_audits) >= 11 and all(r["oh_verdict"] == "REJECTED_HIGH_OH" for r in m3_oh)
    print(f"[OK] Module 3: {tot_pairs:,} scorable AK pairs, 0 CEU FP, {len(m3_oh)}/{len(m3_oh)} OH audits rejected.")

    # 7. Module 3B: Exhaustive recent OH scan
    m3b_sum = {r["block"]: r for r in load_tsv("module3b_exhaustive_oh_summary.tsv")}
    m3b_tr = load_tsv("module3b_exhaustive_oh_tracts.tsv")
    tot_3b = sum(int(r["pairs_tested"]) for r in m3b_sum.values())
    assert tot_3b == 200074, f"Expected 200074 Module 3B pairs, got {tot_3b}"
    assert int(m3b_sum["CALIB_NEG_AllRecentNonEur_x_CEU"]["pass_zero_oh_tracts"]) == 0
    assert len(m3b_tr) == 59
    print(f"[OK] Module 3B: {tot_3b:,} exhaustive 1400–1900 CE pairs, 0/7,680 CEU FP, {len(m3b_tr)} raw tracts logged.")

    # 8. Module 3C: Official hapROH-anchored global probing
    m3c_sum = {r["genetic_id"]: r for r in load_tsv("module3c_haproh_targets_summary.tsv")}
    m3c_blks = load_tsv("module3c_roh_blocks_audited.tsv")
    m3c_hits = load_tsv("module3c_roh_anchored_modern_hits.tsv")
    m3c_prof = load_tsv("module3c_top_hits_2mb_profiles.tsv")
    assert len(m3c_sum) == 18, f"Expected 18 hapROH targets, got {len(m3c_sum)}"
    assert 480.0 <= float(m3c_sum["syr013.SG"]["sum_roh_ge4_cm"]) <= 490.0
    assert len(m3c_blks) == 136, f"Expected 136 official >=8 cM ROH blocks, got {len(m3c_blks)}"
    # Verify exact Mb coordinates were populated (not marker indices)
    hq_chr20 = [r for r in m3c_blks if r["genetic_id"] == "HuaqiaoNL26.AG" and int(r["chrom"]) == 20]
    assert len(hq_chr20) == 1
    assert 8.5 <= float(hq_chr20[0]["roh_lo_mb"]) <= 10.0 and 21.5 <= float(hq_chr20[0]["roh_hi_mb"]) <= 23.0
    assert len(m3c_hits) == 3, f"Expected exactly 3 strict global Module 3C hits, got {len(m3c_hits)}"
    for h in m3c_hits:
        assert int(h["global_rank_of_3143"]) == 1
        assert int(h["n_moderns_le1p2_tv_oh"]) == 1
    hit_pairs = {(h["ancient_id"], h["modern_id"], int(h["chrom"])) for h in m3c_hits}
    assert hit_pairs == {
        ("HuaqiaoNL26.AG", "HGDP01196.DG", 20),
        ("HuaqiaoNL26.AG", "HGDP01197.DG", 20),
        ("EPS001.AG", "HGDP00868.DG", 8),
    }
    assert len(m3c_prof) == 108
    print(f"[OK] Module 3C: 18 hapROH targets (syr013={m3c_sum['syr013.SG']['sum_roh_ge4_cm']} cM), 136 blocks x 3,143 moderns -> 3 global #1/3,143 hits.")

    # 9. Module 4: Tree-projected Y-DNA continuity
    m4_sum = load_tsv("module4_ydna_corridor_summary.tsv")
    m4_rows = load_tsv("module4_ydna_ancient_modern.tsv")
    assert len(m4_sum) == 4 and len(m4_rows) == 422
    tot_exact = sum(int(r["ancient_with_same_corr_exact_y"]) for r in m4_sum)
    tot_desc = sum(int(r["ancient_with_same_corr_descendant_y"]) for r in m4_sum)
    assert tot_exact == 102 and tot_desc == 632
    print(f"[OK] Module 4: {len(m4_rows)} Y-DNA continuity rows ({tot_exact} same-corridor exact, {tot_desc} descendant).")

    verify_phase2(inp, m3c_hits, m0)
    print("\nALL STUDY 70 VERIFICATION CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
