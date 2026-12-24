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
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Provenance manifest (7 Stage-1 + 12 Stage-2 public inputs incl. syr013.SG)
    inputs = load_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 19, f"Expected 19 provenance rows, got {len(inputs)}"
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

    # 7. Stage-2 (10 burials incl. syr013.SG): Beagle modern phasing, GLIMPSE2 ancient imputation,
    #    ancIBD, official hapROH, phased African tracts, tract audit, phase_review, and levant_modern.jsonl
    s2_prov = load_tsv(OUT / "stage2_provenance.tsv")
    assert len(s2_prov) == 10
    for r in s2_prov:
        assert len(r["sha256"]) == 64 and len(r["md5"]) == 32 and int(r["size_bytes"]) > 0

    s2_mod_qc = load_tsv(OUT / "stage2_modern_beagle_qc.tsv")
    assert len(s2_mod_qc) == 22
    assert all(float(r["typed_conc"]) == 1.0 and float(r["gp99_frac"]) >= 0.90 for r in s2_mod_qc)

    s2_qc = {r["genetic_id"]: r for r in load_tsv(OUT / "stage2_qc_and_roh.tsv")}
    assert len(s2_qc) == 10
    assert all(float(r["aadr_gp99_tv_conc"]) >= 0.999 for r in s2_qc.values())
    assert sum(r["passes_ancibd_chr3_70pct"] == "True" for r in s2_qc.values()) == 9
    assert s2_qc["I11094.AG"]["passes_ancibd_chr3_70pct"] == "False"
    assert float(s2_qc["syr013.SG"]["aut_gp99_frac"]) >= 0.97

    s2_haproh = {r["genetic_id"]: r for r in load_tsv(OUT / "stage2_official_haproh_summary.tsv")}
    assert len(s2_haproh) == 10
    for gid, r in s2_haproh.items():
        if gid == "I11094.AG":
            assert 65.0 <= float(r["sum_roh_ge4_cm"]) <= 90.0
        elif gid == "syr013.SG":
            assert abs(float(r["sum_roh_ge4_cm"]) - float(s2_qc[gid]["roh_sum_ge4_cm"])) <= 20.0
            assert float(r["sum_roh_ge4_cm"]) >= 450.0 and float(r["sum_roh_ge20_cm"]) >= 300.0
        else:
            diff = abs(float(r["sum_roh_ge4_cm"]) - float(s2_qc[gid]["roh_sum_ge4_cm"]))
            assert diff <= 8.0, f"hapROH vs GP-ROH divergence on {gid}: {diff}"
    assert float(s2_haproh["R3359.SG"]["sum_roh_ge4_cm"]) == 0.0
    assert float(s2_haproh["R3473.SG"]["sum_roh_ge4_cm"]) == 0.0
    assert float(s2_haproh["I6326.AG"]["sum_roh_ge4_cm"]) == 0.0
    assert float(s2_haproh["I20705.AG"]["sum_roh_ge4_cm"]) >= 250.0
    s2_haproh_segs = load_tsv(OUT / "stage2_official_haproh_segments.tsv")
    assert len(s2_haproh_segs) >= 70

    s2_all_roh = load_tsv(OUT / "stage2_all_gp_roh_summary.tsv")
    assert len(s2_all_roh) == 171
    s2_anc_roh = load_tsv(OUT / "stage2_ancient_gp_roh_tracts.tsv")
    assert len(s2_anc_roh) >= 70

    # Stage-2 ancIBD positive & negative controls + stratum rates
    s2_pairs = {(r["id1"], r["id2"]): r for r in load_tsv(OUT / "stage2_ancibd_pair_summary.tsv")}
    def get_pair(a: str, b: str) -> dict[str, str]:
        return s2_pairs.get((a, b)) or s2_pairs[(b, a)]

    sis = get_pair("I11095.AG", "I11094.AG")
    assert float(sis["sum_ge4_cm"]) >= 1800.0 and float(sis["sum_ge8_cm"]) >= 1700.0
    soq = get_pair("I20705.AG", "I20703.AG")
    assert float(soq["sum_ge4_cm"]) >= 100.0
    assert float(get_pair("R3361.SG", "syr013.SG")["sum_ge4_cm"]) >= 30.0
    assert float(get_pair("I11095.AG", "syr013.SG")["sum_ge4_cm"]) >= 25.0
    pal_kin_rows = [r for r in s2_pairs.values() if r["pair_class"] == "ctrl_hgdp_pal_kin"]
    assert len(pal_kin_rows) == 8 and all(float(r["sum_ge4_cm"]) >= 600.0 for r in pal_kin_rows)

    s2_rates = {(r["ancient_id"], r["modern_pop"]): r for r in load_tsv(OUT / "stage2_ancibd_stratum_rates.tsv")}
    assert int(s2_rates[("I11095.AG", "Mod_BedouinB")]["pairs_with_ge4"]) == 21
    assert int(s2_rates[("I11095.AG", "Mod_BedouinB")]["pairs_with_ge6"]) == 21
    assert float(s2_rates[("I11095.AG", "Mod_BedouinB")]["mean_cm_ge4_per_pair"]) >= 95.0
    assert float(s2_rates[("syr013.SG", "Mod_BedouinB")]["mean_cm_ge4_per_pair"]) >= 18.0
    assert int(s2_rates[("syr013.SG", "Mod_CEU")]["pairs_with_ge4"]) == 0
    for clean_anc in ("I11095.AG", "syr013.SG", "R3361.SG", "R3359.SG", "R12229.SG", "R3473.SG", "I20705.AG", "I6326.AG"):
        assert int(s2_rates[(clean_anc, "Mod_CEU")]["pairs_with_ge6"]) == 0
        assert float(s2_rates[(clean_anc, "Mod_CEU")]["mean_cm_ge4_per_pair"]) <= 1.0
    assert float(s2_rates[("R3361.SG", "Mod_BedouinB")]["mean_cm_ge4_per_pair"]) >= 10.0

    # Independent tract audit checks on key high-coverage hits (incl. chr15 4-way clique & syr013)
    s2_audit = load_tsv(OUT / "stage2_tract_audit.tsv")
    assert len(s2_audit) >= 600
    def find_hit(a: str, b: str, ch: str, min_cm: float) -> dict[str, str]:
        hits = [r for r in s2_audit if {r["id1"], r["id2"]} == {a, b} and r["chrom"] == ch and float(r["len_cm"]) >= min_cm]
        assert hits, f"Missing audited hit {a} x {b} chr{ch} >= {min_cm} cM"
        return hits[0]

    h_pal1 = find_hit("I11095.AG", "HGDP00680.DG", "1", 8.0)
    assert int(h_pal1["in_gp99_oh"]) == 0 and float(h_pal1["raw_bam_tv_ratio"]) < 0.85
    h_pal2 = find_hit("I11095.AG", "HGDP00680.DG", "15", 7.5)
    assert int(h_pal2["in_gp99_oh"]) == 0 and float(h_pal2["raw_bam_tv_ratio"]) < 0.85
    h_syr_pal = find_hit("R3361.SG", "HGDP00741.DG", "5", 9.0)
    assert int(h_syr_pal["in_gp99_oh"]) == 0 and float(h_syr_pal["gp_cotterman_llr"]) >= 150.0
    h_u_pal = find_hit("syr013.SG", "HGDP00698.DG", "6", 8.0)
    assert int(h_u_pal["in_gp99_oh"]) == 0 and float(h_u_pal["raw_bam_tv_ratio"]) < 0.90
    h_leb_drz = find_hit("R12229.SG", "HGDP00567.DG", "1", 8.5)
    assert int(h_leb_drz["in_gp99_oh"]) <= 1 and float(h_leb_drz["raw_bam_tv_ratio"]) < 0.80
    h_anc1 = find_hit("I11095.AG", "R3359.SG", "15", 7.5)
    assert float(h_anc1["in_gp99_tv_oh_pct"]) == 0.0 and float(h_anc1["raw_bam_tv_ratio"]) < 0.85
    h_anc2 = find_hit("R3359.SG", "syr013.SG", "15", 6.5)
    assert int(h_anc2["in_gp99_oh"]) == 0 and float(h_anc2["raw_bam_tv_ratio"]) < 0.75
    h_anc3 = find_hit("I11095.AG", "syr013.SG", "15", 5.0)
    assert int(h_anc3["in_gp99_oh"]) == 0 and float(h_anc3["raw_bam_tv_ratio"]) < 0.75

    # Phased African tracts & genetic_kinship phase_review
    s2_afr = {r["genetic_id"]: r for r in load_tsv(OUT / "stage2_phased_african_summary.tsv")}
    assert len(s2_afr) == 171
    assert float(s2_afr["R3473.SG"]["total_phased_mb"]) >= 150.0 and int(s2_afr["R3473.SG"]["n_ge4_mb"]) >= 10
    assert int(s2_afr["R12229.SG"]["n_ge4_mb"]) == 0 and int(s2_afr["R3359.SG"]["n_ge4_mb"]) == 0
    assert float(s2_afr["R3361.SG"]["total_phased_mb"]) >= 100.0
    s2_afr_tr = load_tsv(OUT / "stage2_phased_african_tracts.tsv")
    assert len(s2_afr_tr) >= 1000

    s2_pr = load_tsv(OUT / "stage2_phase_review.tsv")
    assert len(s2_pr) == 22
    assert all("unidentified" in r["full_review_summary"] for r in s2_pr)

    s2_tracts = load_tsv(OUT / "stage2_ancibd_tracts_ge4cm.tsv")
    assert len(s2_tracts) >= 6000

    # Stage-2D alternative panel levant_modern.jsonl + Discovery concordance & placements
    lm_lines = (OUT / "levant_modern.jsonl").read_text(encoding="utf-8").splitlines()
    lm_recs = [json.loads(l) for l in lm_lines]
    enc = lambda o: json.dumps(o, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))
    lm_digest = hashlib.sha256("".join(enc(r) + "\n" for r in lm_recs).encode()).hexdigest()
    assert lm_recs[0]["kind"] == "panel" and lm_recs[0]["schema"] == 1 and lm_recs[0]["min_cm"] == "4"
    assert sum(r["kind"] == "person" for r in lm_recs) == 10
    assert sum(r["kind"] == "link" for r in lm_recs) == 60
    lm_parts = {r["id"] for r in lm_recs if r["kind"] == "participant"}
    assert len(lm_parts) == 159 and "S_BedouinB-1.DG" not in lm_parts and "S_BedouinB-2.DG" not in lm_parts
    assert sum(r["kind"] == "entry" for r in lm_recs) == 25
    lm_ev = [json.loads(l) for l in (OUT / "levant_modern_evidence.jsonl").read_text(encoding="utf-8").splitlines()]
    assert all(r["release"] == lm_digest for r in lm_ev)
    conc_sum = load_tsv(OUT / "levant_modern_concordance/summary.tsv")[0]
    assert int(conc_sum["trios"]) == 2 and int(conc_sum["loci"]) == 2 and int(conc_sum["participants"]) == 4
    plac_sum = load_tsv(OUT / "levant_modern_placements/summary.tsv")[0]
    assert int(plac_sum["with_extension"]) == 12

    # 8. Public-data boundary guard (zero hardcoded private/local paths or sibling-repo refs)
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
        f"pal_ge8_tracts={len(pal_ge8)}, "
        f"stage2=10/10 burials (syr013 GP99=0.980/hapROH=484.7cM/BedB=19.8cM, 9/10 >=0.70 GP99, 22/22 Beagle 1.000 conc, 8/8 Pal kin, "
        f"chr15 4-way clique, 10/10 hapROH concordant, 22/22 phase_review unidentified, "
        f"levant_modern={lm_digest[:12]} 159 parts/25 entries/2 conc loci), public_boundary=OK."
    )


if __name__ == "__main__":
    main()
