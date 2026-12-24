#!/usr/bin/env python3
"""Standalone offline verification suite for Study 52 (52_levant_palestinian_mesoscale/).
Verifies provenance manifest, Gate-1 HGDP/SGDP QC, within-HGDP Palestinian kinship
clustering (38/46 unrelated core), 7-panel + Soqotra Adaptive Kinship 0.2.0 completion
(including exhaustive >= 8-12 cM HMM on Maghreb/Canaries, Kulubnarti Nubia, and Soqotra),
1.24M/TV-only f4 & NNLS population/individual models, zero-bias genome-wide archaic-excluded
African tract scans & out-of-sample polarity controls, chr3p21.31 check, and public-data
path boundaries.
"""
from __future__ import annotations

import csv
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Provenance manifest
    inputs = load_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 7, f"Expected 7 provenance rows, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0

    # 2. Gate-1 QC & SGDP technical replicates
    g1 = load_tsv(OUT / "gate1_qc.tsv")
    assert len(g1) == 4 and all(r["status"] == "PASS" for r in g1), f"Gate 1 failure: {g1}"

    # 3. Within-HGDP Palestinian kin clustering (8 close pairs -> 38/46 unrelated core)
    clusters = load_tsv(OUT / "within_palestinian_clusters.tsv")
    assert len(clusters) == 46
    unrel_n = sum(int(r["in_unrelated_core"]) for r in clusters)
    assert unrel_n == 38, f"Expected 38/46 unrelated Palestinians, got {unrel_n}"
    pairs = load_tsv(OUT / "within_palestinian_pairs.tsv")
    close_n = sum(int(r["is_close_rel"]) for r in pairs)
    assert close_n == 8, f"Expected 8 close kin pairs at ratio<=0.945, got {close_n}"

    # 4. Module 1A: 7 new panels + 7 unowned Soqotra burials (10 partitions)
    parts = {r["partition"]: r for r in load_tsv(OUT / "ak_7panel_partition_summary.tsv")}
    assert len(parts) == 10
    tot_targets = sum(int(r["targets"]) for r in parts.values())
    tot_scorable = sum(int(r["cross_scorable"]) for r in parts.values())
    tot_reg_t = sum(int(r["reg_ctrl_tested"]) for r in parts.values())
    tot_reg_hit = sum(int(r["reg_ctrl_trigs"]) for r in parts.values())
    assert tot_targets == 1766, f"Expected 1766 targets, got {tot_targets}"
    assert tot_scorable == 80727, f"Expected 80727 scorable pairs, got {tot_scorable}"
    assert tot_reg_t == 72 and tot_reg_hit == 72, f"Regional ctrl mismatch: {tot_reg_hit}/{tot_reg_t}"
    for pname, r in parts.items():
        assert int(r["tier_a"]) == 0 and int(r["tier_b"]) == 0 and int(r["tier_btv"]) == 0
        assert int(r["stable_cross"]) == 0 and int(r["low_oh_hits"]) == 0
        assert int(r["rev_mismatches"]) == 0, f"Forward/reverse mismatch in {pname}"

    exh = {r["partition"]: r for r in load_tsv(OUT / "ak_7panel_exhaustive_hmm_summary.tsv")}
    assert set(exh) == {"maghreb_canaries", "nubia_kulubnarti", "unowned_soqotra_yemen"}
    assert sum(int(r["pairs_scored"]) for r in exh.values()) == 5474
    assert all(int(r["low_oh_ge12"]) == 0 and int(r["low_oh_8_12"]) == 0 for r in exh.values())

    # 5. Module 1B: Population-level & individual-level NNLS + f4 transect
    nnls_pop = {r["stratum"]: r for r in load_tsv(OUT / "nnls_population_models.tsv")}
    for req in ("Mod_Palestinian_46", "Mod_Palestinian_Unrel", "Mod_Druze", "Mod_BedouinA",
                "Mod_BedouinB", "Anc_Levant_Roman_Byz_Lebanon", "Anc_Levant_Ottoman_TellElHesi", "Mod_Mozabite"):
        assert req in nnls_pop
    p46 = nnls_pop["Mod_Palestinian_46"]
    p38 = nnls_pop["Mod_Palestinian_Unrel"]
    assert abs(float(p46["m5_levant_ba"]) - float(p38["m5_levant_ba"])) <= 0.02
    assert abs(float(p46["m5_natufian"]) - float(p38["m5_natufian"])) <= 0.02
    assert 0.80 <= float(p38["m5_levant_ba"]) + float(p38["m5_anatolia_rb"]) <= 0.90
    assert 0.05 <= float(p38["m5_natufian"]) <= 0.10
    assert 0.05 <= float(p38["m5_nilotic_eafr"]) + float(p38["m5_yri_wafr"]) <= 0.10
    assert float(nnls_pop["Mod_Druze"]["m5_natufian"]) <= 0.01
    assert float(nnls_pop["Mod_Mozabite"]["m6_maghreb_pre"]) >= 0.30

    indiv = load_tsv(OUT / "individual_46_palestinians.tsv")
    pal_indiv = [r for r in indiv if r["stratum"] == "Mod_Palestinian_46"]
    assert len(pal_indiv) == 46
    assert sum(int(r["in_unrelated_core"]) for r in pal_indiv) == 38

    f4s = load_tsv(OUT / "f4_transect_summary.tsv")
    f4_idx = {(r["battery"], r["W"], r["X"], r["Y"], r["Z"]): r for r in f4s}
    pal_drz_ssa = f4_idx[("3a_ssa_basal_vs_Druze", "Ref_Han", "Ref_Mbuti", "Mod_Druze", "Mod_Palestinian_Unrel")]
    assert float(pal_drz_ssa["z_all"]) >= 20.0 and float(pal_drz_ssa["z_tv"]) >= 18.0
    lba_drz_ssa = f4_idx[("3a_ssa_basal_vs_Druze", "Ref_Han", "Ref_Mbuti", "Mod_Druze", "Anc_Levant_BA")]
    assert abs(float(lba_drz_ssa["z_tv"])) <= 2.0
    bedb_hesi = f4_idx[("1_pal_vs_comp", "Ref_Mbuti", "Anc_Levant_Ottoman_TellElHesi", "Mod_Palestinian_Unrel", "Mod_BedouinB")]
    assert float(bedb_hesi["z_tv"]) >= 15.0

    # 6. Module 1C: Out-of-sample polarity calibration, temporal SSA rise, and chr3p21.31 check
    tsum = {r["stratum"]: r for r in load_tsv(OUT / "african_tract_summary.tsv")}
    def east_pct(name: str) -> float:
        e = int(tsum[name]["total_east_nub_tracts"])
        w = int(tsum[name]["total_west_tracts"])
        return 100.0 * e / (e + w)

    # Monotonic out-of-sample polarity calibration: West (YRI) < Bantu (LWK) < Horn (Masai+Somali) <= Nubia (Kulubnarti)
    assert east_pct("Ctrl_West_YRI5") < east_pct("Ctrl_Bantu_LWK5") < east_pct("Ctrl_Horn_MS3") <= east_pct("Anc_Nubia_Kulubnarti_Med")
    # Temporal SSA rise on archaic-excluded derived TV dosage
    assert float(tsum["Anc_Levant_BA"]["mean_ssa_tv_frac"]) < float(tsum["Anc_Levant_Ottoman_TellElHesi"]["mean_ssa_tv_frac"]) < float(tsum["Mod_Palestinian_Unrel"]["mean_ssa_tv_frac"])
    assert float(tsum["Mod_Druze"]["mean_ssa_tv_frac"]) < 0.5 * float(tsum["Mod_Palestinian_Unrel"]["mean_ssa_tv_frac"])

    tracts = load_tsv(OUT / "african_tracts_palestinians.tsv")
    pal_ge8 = [r for r in tracts if r["stratum"] == "Mod_Palestinian_46" and float(r["len_mb"]) >= 8.0]
    assert len(pal_ge8) == 74
    assert sum(r["corridor_call"] == "East_Nilotic_Mota" for r in pal_ge8) >= 25
    assert sum(r["corridor_call"] == "West_African" for r in pal_ge8) >= 25

    chr3 = {r["genetic_id"]: r for r in load_tsv(OUT / "chr3p21_corridor_check.tsv")}
    assert {"HGDP00672.DG", "R70.SG", "I22852.AG", "HGDP00683.DG"}.issubset(chr3)

    lba_rare = load_tsv(OUT / "levant_ba_rare_allele_affinity.tsv")
    assert len(lba_rare) >= 25

    # 7. Public-data boundary guard (zero hardcoded private/local paths or sibling-repo refs)
    forbidden = re.compile(r"/media/|/home/|jewish-genetics|dna-analysis")
    for p in sorted(HERE.iterdir()):
        if p.suffix in (".py", ".md") and p.name != "verify.py":
            txt = p.read_text(encoding="utf-8")
            m = forbidden.search(txt)
            assert m is None, f"Forbidden path token {m.group(0)!r} found in {p.name}"

    print(
        "Study 52 verify.py PASS: "
        f"inputs={len(inputs)}, gate1=4/4, unrel_core={unrel_n}/46 (8 close pairs), "
        f"ak_7panel={tot_targets} targets/{tot_scorable} pairs (0 stable, 0 low-OH, {tot_reg_hit}/{tot_reg_t} regCtrls), "
        f"exh_hmm=5474 pairs (0 low-OH), OOS_polarity={east_pct('Ctrl_West_YRI5'):.1f}%<{east_pct('Ctrl_Bantu_LWK5'):.1f}%<{east_pct('Ctrl_Horn_MS3'):.1f}%<={east_pct('Anc_Nubia_Kulubnarti_Med'):.1f}%, "
        f"pal_ge8_tracts={len(pal_ge8)}, public_boundary=OK."
    )


if __name__ == "__main__":
    main()
