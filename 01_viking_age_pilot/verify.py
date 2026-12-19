#!/usr/bin/env python3
"""
Standalone validation suite for Pilot 1 (Viking-Age Cross-Site Kinship Screen).
Checks Stage 1-3 outputs, exact Stage 2 pair funnel, calibrated diploid gene-dropping
pedigree posteriors, Mendelian trio phasing, Rumin 4-way AADR kinship, Polish male
chrX read-mixture audits, publication figures, compiled LaTeX manuscript, SHA-256
manifests, and public-repository hygiene (< 2 s).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
PAPER = HERE / "paper"
PFIG = PAPER / "figures"

fails = 0


def check(cond: bool, msg: str) -> None:
    global fails
    if cond:
        print(f"  [PASS] {msg}")
    else:
        print(f"  [FAIL] {msg}")
        fails += 1


def main() -> None:
    print("=== Pilot 1 (Viking-Age Cross-Site Kinship) Validation Suite ===")

    # Suite 1: Expected Stage 1-2 outputs & figures exist and non-empty
    req_tsv = [
        "inputs.tsv",
        "viking_roster.tsv",
        "qc_gates.tsv",
        "self_and_known_controls.tsv",
        "negative_control_null.tsv",
        "bonferroni_cross_site_discoveries.tsv",
        "chromosome_profiles_top_hits.tsv",
        "cross_site_candidates.tsv",
        "cross_site_candidate_tracts.tsv",
        "stage2_pair_funnel_and_rumin_aadr.tsv",
    ]
    for fn in req_tsv:
        p = OUT / fn
        check(p.exists() and p.stat().st_size > 0, f"Output exists & non-empty: outputs/{fn}")
    for fn in ["fig1_viking_cross_site_pilot.pdf", "fig1_viking_cross_site_pilot.png"]:
        p = FIG / fn
        check(p.exists() and p.stat().st_size > 0, f"Figure exists & non-empty: figures/{fn}")

    # Suite 2: Provenance manifest SHA-256 validation
    inp = pd.read_csv(OUT / "inputs.tsv", sep="\t")
    check(len(inp) >= 5, f"inputs.tsv records {len(inp)} public inputs (>=5)")
    hex_ok = all(bool(re.fullmatch(r"[0-9a-f]{64}", str(x))) for x in inp["sha256"])
    check(hex_ok, "All SHA-256 digests are valid 64-hex strings")

    # Suite 3: Roster integrity
    ros = pd.read_csv(OUT / "viking_roster.tsv", sep="\t")
    n_prim = int((ros["role"] == "PRIMARY").sum())
    n_self = int((ros["role"] == "SELF_CTRL").sum())
    check(n_prim == 1090 and n_self == 12, f"Roster counts match: {n_prim} PRIMARY + {n_self} SELF_CTRL")
    check(int((ros[ros["role"] == "PRIMARY"]["snps_1240k"] < 600_000).sum()) == 624,
          "Sub-600k targeted SNP count = 624 / 1,090")

    # Suite 4: QC Gates 1, 2, 3a, 3b, 3c (calibrated 0.75*e0 HMM)
    gates = pd.read_csv(OUT / "qc_gates.tsv", sep="\t").set_index("gate")
    for g in [
        "Gate1_self_duplicates",
        "Gate2_aadr_known_kin_recall",
        "Gate3a_neg_ctrl_hi_fpr",
        "Gate3b_neg_ctrl_lowcov_fpr",
        "Gate3c_neg_ctrl_same_country_fpr",
    ]:
        check(gates.loc[g, "status"] == "PASS", f"{g} PASSED ({gates.loc[g, 'metric']} | {gates.loc[g, 'detail']})")

    neg = pd.read_csv(OUT / "negative_control_null.tsv", sep="\t")
    check(len(neg) == 600 and int(neg["pass_discovery"].sum()) == 0,
          f"Triple negative-control suite flagged 0 / 600 controls (n={len(neg)})")

    # Suite 5: Stage 2 pair funnel, exact Bonferroni check, & Tier 1/2 partitioning
    fun = pd.read_csv(OUT / "stage2_pair_funnel_and_rumin_aadr.tsv", sep="\t").set_index("item")
    check(int(fun.loc["retained_polymorphic_snps", "value"]) == 756691,
          "Stage 2 retained polymorphic autosomal SNPs = 756,691")
    check(int(fun.loc["cross_site_pairs_tested", "value"]) == 535547,
          "Stage 2 tested cross-site pairs = 535,547")
    check(int(fun.loc["right_tail_Z_ge_4.43", "value"]) == 52,
          "Stage 2 right-tail pairs at Z_all >= 4.43 = 52")
    check(int(fun.loc["Z_ge_4.43_and_Ztv_ge_2.0", "value"]) == 43,
          "Stage 2 pairs at Z_all >= 4.43 & Z_tv >= 2.0 = 43 (9 dual-_d, 21 filtered, 13 tiered)")
    check(int(fun.loc["exact_bonf_Z_ge_5.21_and_Ztv_ge_2.0", "value"]) == 19,
          "Stage 2 pairs at one-sided Bonferroni Z_all >= 5.21 & Z_tv >= 2.0 = 19")

    bonf = pd.read_csv(OUT / "bonferroni_cross_site_discoveries.tsv", sep="\t")
    t1 = bonf[bonf["call_tier"] == "TIER1_BONF_HMM"]
    t2 = bonf[bonf["call_tier"] == "TIER2_BONF_KIN"]
    check(len(bonf) == 13 and len(t1) == 5 and len(t2) == 8,
          f"Tiered cross-site partitioning: 13 total = {len(t1)} Tier 1 + {len(t2)} Tier 2")
    t1_set = {tuple(sorted((r["id1"], r["id2"]))) for _, r in t1.iterrows()}
    expected_t1 = [
        ("VK144.SG", "VK279.SG"),
        ("VK183.SG", "VK187.SG"),
        ("VK342.SG", "VK527.SG"),
        ("VK342.SG", "VK517.SG"),
        ("VK20.SG", "wes056.SG"),
    ]
    check(t1_set == {tuple(sorted(p)) for p in expected_t1},
          "Tier 1 in-sample set matches 5/5 expected kinships (4 published Viking controls + VK20 x wes056)")
    check(bool((bonf["Z_all"] >= 4.43).all() and (bonf["Z_tv"] >= 2.0).all()),
          "All 13 tiered hits clear Z_all>=4.43 and Z_tv>=2.0")
    check(int((t1["Z_all"] >= 5.21).sum()) == 5 and int((bonf["Z_all"] >= 5.21).sum()) == 8,
          "All 5/5 Tier 1 pairs and 8/13 tiered pairs clear one-sided Bonferroni Z=5.21")

    # Suite 6: Stage 3 Cluster 1 (VK20 x wes056) raw-BAM, AADR segment test, & pedigree calibration
    c1_files = [
        "c1_ena_provenance.tsv",
        "c1_bam_qc.tsv",
        "c1_wes056_liftover_gl_qc.tsv",
        "c1_imputation_qc.tsv",
        "c1_validation_summary.tsv",
        "c1_ibd_tracts.tsv",
        "c1_raw_bam_tract_verification.tsv",
        "c1_chrx_pl_verification.tsv",
        "c1_roh_qc.tsv",
        "c1_eur_calibrated_gp_summary.tsv",
        "c1_upgraded_pedigree_posterior.tsv",
    ]
    for fn in c1_files:
        p = OUT / fn
        check(p.exists() and p.stat().st_size > 0, f"Cluster 1 output exists & non-empty: outputs/{fn}")

    c1_prov = pd.read_csv(OUT / "c1_ena_provenance.tsv", sep="\t").set_index("file_name")
    check(int(c1_prov.loc["VK20.final.bam", "size_bytes"]) == 1716481840
          and int(c1_prov.loc["wes056_mapped_dedup_filtered_rsc.bam", "size_bytes"]) == 7576989143,
          "Cluster 1 ENA byte sizes match deposited BAMs (VK20=1,716,481,840; wes056=7,576,989,143)")

    c1_imp = pd.read_csv(OUT / "c1_imputation_qc.tsv", sep="\t")
    check(bool(c1_imp["passes_ancibd_chr3_70pct"].all()),
          f"Cluster 1 both genomes pass ancIBD chr3 GP>=0.99 >= 70% ({c1_imp['chr3_gp99_frac'].tolist()})")

    c1_lift = pd.read_csv(OUT / "c1_wes056_liftover_gl_qc.tsv", sep="\t")
    check(len(c1_lift) == 23 and float(c1_lift["ref_alt_match_rate"].min()) >= 0.995,
          f"wes056 hg19->hg38 liftover gate passed across 23 chrs (min REF/ALT={float(c1_lift['ref_alt_match_rate'].min()):.5f})")

    c1_sum = pd.read_csv(OUT / "c1_validation_summary.tsv", sep="\t").iloc[0]
    c1_eur = pd.read_csv(OUT / "c1_eur_calibrated_gp_summary.tsv", sep="\t").set_index("pair")
    check(
        float(c1_sum["ancibd_sum_ge8_cm"]) >= 200.0
        and float(c1_sum["ancibd_max_cm"]) >= 50.0
        and float(c1_sum["ancibd_chrX_ge8_cm"]) >= 40.0
        and float(c1_eur.loc["VK20 x wes056", "eur_uhmm_sum_ge8"]) >= 200.0
        and float(c1_eur.loc["VK20 x wes056", "eur_uhmm_ibd2_ge8"]) == 0.0,
        f"Cluster 1 multi-engine IBD passed (ancIBD={c1_sum['ancibd_sum_ge8_cm']} cM, EUR-GP={c1_eur.loc['VK20 x wes056','eur_uhmm_sum_ge8']} cM, chrX={c1_sum['ancibd_chrX_ge8_cm']} cM)",
    )

    c1_raw = pd.read_csv(OUT / "c1_raw_bam_tract_verification.tsv", sep="\t").set_index("region")
    r_in_all = float(c1_raw.loc["POOLED_INSIDE_CALLED_TRACTS", "raw_R_all"])
    r_out_all = float(c1_raw.loc["POOLED_OUTSIDE_CALLED_TRACTS", "raw_R_all"])
    r_in_tv = float(c1_raw.loc["POOLED_INSIDE_CALLED_TRACTS", "raw_R_tv"])
    r_out_tv = float(c1_raw.loc["POOLED_OUTSIDE_CALLED_TRACTS", "raw_R_tv"])
    ibs0_in = float(c1_raw.loc["POOLED_INSIDE_CALLED_TRACTS", "raw_ibs0_2x"])
    ibs0_out = float(c1_raw.loc["POOLED_OUTSIDE_CALLED_TRACTS", "raw_ibs0_2x"])
    check(
        0.70 <= (r_in_all / r_out_all) <= 0.80
        and 0.70 <= (r_in_tv / r_out_tv) <= 0.80
        and (ibs0_out / ibs0_in) >= 2.0,
        f"Cluster 1 raw-BAM replication passed (ratio all={r_in_all/r_out_all:.3f}, tv={r_in_tv/r_out_tv:.3f}, IBS0 drop={ibs0_out/ibs0_in:.2f}x)",
    )

    aadr_all = float(str(fun.loc["segment_ratio_all", "value"]).split()[0])
    aadr_tv = float(str(fun.loc["segment_ratio_tv", "value"]).split()[0])
    check(0.72 <= aadr_all <= 0.79 and 0.72 <= aadr_tv <= 0.79,
          f"Independent AADR segment ratio matches IBD1 expectation (all={aadr_all:.4f}, tv={aadr_tv:.4f})")

    c1_xpl = pd.read_csv(OUT / "c1_chrx_pl_verification.tsv", sep="\t").set_index("region")
    x_in_raw = float(c1_xpl.loc["chrX_INSIDE_71.5-123.5Mb", "unimputed_wes_hom_mism_rate"])
    x_out_raw = float(c1_xpl.loc["chrX_OUTSIDE_tract", "unimputed_wes_hom_mism_rate"])
    check(x_out_raw / max(1e-6, x_in_raw) >= 20.0,
          f"Cluster 1 target-unimputed chrX PL check passed ({x_in_raw:.4f} inside vs {x_out_raw:.4f} outside)")

    # Hard mathematical calibration guard on diploid gene-dropping pedigree posterior
    ped = pd.read_csv(OUT / "c1_upgraded_pedigree_posterior.tsv", sep="\t")
    ped_mbv = ped[ped["target"].str.contains("mbv111")].set_index("model")
    ped_wes = ped[ped["target"].str.contains("wes056")].set_index("model")
    check(
        780.0 <= float(ped_mbv.loc["Degree_3_Full", "sim_med_sum8_cm"]) <= 890.0
        and 370.0 <= float(ped_mbv.loc["Degree_4_Full", "sim_med_sum8_cm"]) <= 440.0
        and 170.0 <= float(ped_mbv.loc["Degree_5_Full", "sim_med_sum8_cm"]) <= 220.0
        and 75.0 <= float(ped_mbv.loc["Degree_6_Full", "sim_med_sum8_cm"]) <= 110.0,
        f"Diploid gene-dropping medians match theory (Deg3={ped_mbv.loc['Degree_3_Full','sim_med_sum8_cm']}, Deg4={ped_mbv.loc['Degree_4_Full','sim_med_sum8_cm']}, Deg5={ped_mbv.loc['Degree_5_Full','sim_med_sum8_cm']} cM)",
    )
    p4_mbv = float(ped_mbv.loc["Degree_4_Full", "posterior_prob"]) + float(ped_mbv.loc["Degree_4_Half", "posterior_prob"])
    p5_mbv = float(ped_mbv.loc["Degree_5_Full", "posterior_prob"]) + float(ped_mbv.loc["Degree_5_Half", "posterior_prob"])
    p5_wes = float(ped_wes.loc["Degree_5_Full", "posterior_prob"]) + float(ped_wes.loc["Degree_5_Half", "posterior_prob"])
    check(p4_mbv >= 0.45 and p5_mbv >= 0.30 and (p4_mbv + p5_mbv) >= 0.90,
          f"VK20 x mbv111 posterior favors 4th-5th degree (Deg4={p4_mbv:.3f}, Deg5={p5_mbv:.3f}, combined={p4_mbv+p5_mbv:.3f})")
    check(p5_wes >= 0.55,
          f"VK20 x wes056 maternal posterior favors 5th degree (Deg5={p5_wes:.3f})")

    # Suite 7: Track A — Lady 56 kindred-1 (PRJEB87513) Mendelian nesting & trio phasing
    k1_files = [
        "k1_ena_provenance.tsv",
        "k1_bam_qc.tsv",
        "k1_raw_bam_anchor_verification.tsv",
        "k1_mbv111_full22chr_summary.tsv",
        "k1_anchor_comparison_summary.tsv",
        "k1_ancibd_tracts.tsv",
        "k1_mbv190_chr1_and_clean_qc.tsv",
        "k1_trio_phasing_by_segment.tsv",
    ]
    for fn in k1_files:
        p = OUT / fn
        check(p.exists() and p.stat().st_size > 0, f"kindred-1 output exists & non-empty: outputs/{fn}")

    k1_qc = pd.read_csv(OUT / "k1_bam_qc.tsv", sep="\t").set_index("sample_id")
    check(
        k1_qc.loc["mbv111", "inferred_sex"] == "F"
        and k1_qc.loc["mbv190", "inferred_sex"] == "M"
        and k1_qc.loc["mbv250", "inferred_sex"] == "M"
        and float(k1_qc.loc["mbv190", "male_chrX_contam_est_pct"]) < 1.5
        and float(k1_qc.loc["mbv250", "male_chrX_contam_est_pct"]) < 1.5,
        f"kindred-1 callable sex & chrX contam passed (mbv190={k1_qc.loc['mbv190','male_chrX_contam_est_pct']}%, mbv250={k1_qc.loc['mbv250','male_chrX_contam_est_pct']}%)",
    )

    k1_full = pd.read_csv(OUT / "k1_mbv111_full22chr_summary.tsv", sep="\t").set_index("pair")
    check(
        float(k1_full.loc["VK20 x mbv111", "sum_ge8_cm"]) >= 300.0
        and float(k1_full.loc["wes056 x mbv111", "sum_ge8_cm"]) >= 3300.0,
        f"Mother mbv111 sharing passed (VK20={k1_full.loc['VK20 x mbv111', 'sum_ge8_cm']} cM, mother-daughter={k1_full.loc['wes056 x mbv111', 'sum_ge8_cm']} cM)",
    )
    k1_anc = pd.read_csv(OUT / "k1_anchor_comparison_summary.tsv", sep="\t").set_index("kindred1_member")
    check(
        float(k1_anc.loc["mbv111", "chr14_ibd_cm"]) >= 60.0
        and float(k1_anc.loc["mbv111", "chrX_ibd_cm"]) >= 50.0
        and float(k1_anc.loc["mbv190", "chr14_ibd_cm"]) == 0.0
        and float(k1_anc.loc["mbv190", "chrX_ibd_cm"]) == 0.0
        and float(k1_anc.loc["mbv250", "chrX_ibd_cm"]) >= 45.0
        and float(k1_anc.loc["mbv250", "chr14_ibd_cm"]) >= 25.0,
        "Mendelian anchor nesting passed (mother mbv111=3/3 anchors, father mbv190=0/3, brother mbv250=chr14+chrX)",
    )
    k1_tr = pd.read_csv(OUT / "k1_ancibd_tracts.tsv", sep="\t")
    check(int((k1_tr["state"] == "IBD2").sum()) >= 5,
          f"k1_ancibd_tracts.tsv records IBD2 segments (n_IBD2={int((k1_tr['state'] == 'IBD2').sum())})")

    trio = pd.read_csv(OUT / "k1_trio_phasing_by_segment.tsv", sep="\t").set_index("region")
    c1q = trio.loc["chr1:175389466-193411741"]
    c3s = trio.loc["chr3:142980807-148782943"]
    other_ge8 = trio[(trio["len_cm"] >= 8.0) & (trio.index != "chr1:175389466-193411741")]
    check(
        int(c1q["n_paternal_sites"]) >= 180
        and float(c1q["paternal_frac"]) >= 0.95
        and float(c3s["paternal_frac"]) < 0.25
        and len(other_ge8) == 12
        and bool((other_ge8["paternal_frac"] < 0.25).all()),
        f"Mendelian trio phasing passed (chr1q={c1q['paternal_frac']:.4f} paternal; chr3_6.4cM={c3s['paternal_frac']:.4f}; 12/12 other >=8 cM maternal)",
    )

    k1_raw = pd.read_csv(OUT / "k1_raw_bam_anchor_verification.tsv", sep="\t")
    b250_xin = float(k1_raw[(k1_raw["sample_id"] == "mbv250") & (k1_raw["region"] == "chrX_46cM_INSIDE")]["raw_ibs0_vs_VK20"].iloc[0])
    b250_xout = float(k1_raw[(k1_raw["sample_id"] == "mbv250") & (k1_raw["region"] == "chrX_46cM_OUTSIDE")]["raw_ibs0_vs_VK20"].iloc[0])
    check(b250_xout / max(1e-6, b250_xin) >= 50.0,
          f"Brother mbv250 raw haploid chrX match passed ({b250_xin:.5f} inside vs {b250_xout:.5f} outside)")

    m190 = pd.read_csv(OUT / "k1_mbv190_chr1_and_clean_qc.tsv", sep="\t").set_index("check")
    c1_in = float(m190.loc["mbv190_chr1_175.4-193.4Mb_INSIDE", "raw_ibs0_vs_VK20"])
    c1_out = float(m190.loc["mbv190_chr1_flank_OUTSIDE", "raw_ibs0_vs_VK20"])
    check(c1_out / max(1e-6, c1_in) >= 50.0,
          f"Father mbv190 direct chr1q 15.1 cM segment passed ({c1_in:.5f} inside vs {c1_out:.5f} outside = {c1_out/c1_in:.0f}x collapse)")

    # Suite 8: Track B — Polish Clusters 2 & 3 (PRJEB48333), Rumin 4-way AADR, & male chrX mixture audit
    c23_files = [
        "c23_ena_provenance.tsv",
        "c23_bam_qc.tsv",
        "c23_damage_stratified_kinship.tsv",
        "c23_imputation_qc.tsv",
        "c23_validation_summary.tsv",
        "c23_ibd_tracts.tsv",
        "c23_eur_calibrated_gp_summary.tsv",
        "c23_eur_calibrated_gp_tracts.tsv",
        "c23_chr_dosage_profiles.tsv",
        "c23_chrx_read_mixture.tsv",
        "c23_chrx_run_stratified.tsv",
    ]
    for fn in c23_files:
        p = OUT / fn
        check(p.exists() and p.stat().st_size > 0, f"Clusters 2-3 output exists & non-empty: outputs/{fn}")

    c23_qc = pd.read_csv(OUT / "c23_bam_qc.tsv", sep="\t").set_index("sample_id")
    check(
        bool((c23_qc["inferred_sex"] == "M").all())
        and float(c23_qc.loc["PCA0333", "pub_schmutzi_mt_contam_pct"]) >= 20.0
        and float(c23_qc.loc["PCA0386", "pub_angsd_x_contam_pct"]) >= 3.0,
        "Polish callable male sex (5/5 M) and published Stolarek Table S1 contamination flags recorded",
    )
    c23_eur = pd.read_csv(OUT / "c23_eur_calibrated_gp_summary.tsv", sep="\t").set_index("pair")
    check(
        float(c23_eur.loc["PCA0244 x PCA0246", "eur_uhmm_ibd2_ge8"]) >= 500.0
        and float(c23_eur.loc["PCA0244 x PCA0333", "eur_uhmm_sum_ge8"]) == 0.0
        and float(c23_eur.loc["PCA0246 x PCA0333", "eur_uhmm_sum_ge8"]) == 0.0,
        f"Rumin full brothers EUR-GP passed (IBD2={c23_eur.loc['PCA0244 x PCA0246','eur_uhmm_ibd2_ge8']} cM) & clean controls (0/0 cM)",
    )

    r244_246 = float(str(fun.loc["PCA0244 x PCA0246", "value"]).split()[0])
    r244_247 = float(str(fun.loc["PCA0244 x PCA0247", "value"]).split()[0])
    r246_247 = float(str(fun.loc["PCA0246 x PCA0247", "value"]).split()[0])
    r244_245 = float(str(fun.loc["PCA0244 x PCA0245", "value"]).split()[0])
    check(
        r244_246 < 0.78 and r246_247 < 0.82 and r244_247 < 0.88 and r244_245 > 0.94,
        f"Rumin 4-way AADR kinship passed (244x246={r244_246:.3f}, 246x247={r246_247:.3f}, 244x247={r244_247:.3f}, 244x245={r244_245:.3f})",
    )

    xmix = pd.read_csv(OUT / "c23_chrx_read_mixture.tsv", sep="\t")
    pw = xmix[xmix["check_type"] == "pairwise_chrX_mismatch"].set_index("target")
    wl = xmix[xmix["check_type"] == "within_library_chrX_discordance"].set_index("target")
    unrel_pw = pw.drop(index=["PCA0244 x PCA0246", "PCA0333 x PCA0386"])
    check(
        0.40 <= float(pw.loc["PCA0333 x PCA0386", "stat_all"]) <= 0.52
        and 0.42 <= float(pw.loc["PCA0333 x PCA0386", "stat_tv"]) <= 0.56
        and float(pw.loc["PCA0244 x PCA0246", "stat_all"]) < 0.15
        and float(pw.loc["PCA0244 x PCA0246", "stat_tv"]) < 0.12
        and 0.72 <= float(unrel_pw["stat_all"].mean()) <= 0.85,
        f"Polish male chrX read sharing passed (333x386={pw.loc['PCA0333 x PCA0386','stat_all']:.3f}, 244x246={pw.loc['PCA0244 x PCA0246','stat_all']:.3f}, unrel_mean={unrel_pw['stat_all'].mean():.3f})",
    )
    d386 = float(wl.loc["PCA0386", "stat_all"])
    d_oth = float(wl.drop(index=["PCA0386"])["stat_all"].max())
    check(d386 >= 0.06 and d386 >= 2.5 * d_oth,
          f"PCA0386 within-library chrX discordance elevated ({d386:.4f} vs max other {d_oth:.4f})")

    xrun = pd.read_csv(OUT / "c23_chrx_run_stratified.tsv", sep="\t")
    rs = xrun[xrun["section"] == "PCA0386_run_stratum"].set_index("run_group")
    check(
        0.44 <= float(rs.loc["M_ST-E00181:681:HWLGHCCXY:8", "mismatch_vs_PCA0333"]) <= 0.55
        and float(rs.loc["MT_ST-E00181:681:HWLGHCCXY:8", "mismatch_vs_PCA0333"]) <= 0.25
        and float(rs.loc["SND00105:1154:CBYGWANXX:3", "mismatch_vs_PCA0333"]) <= 0.25,
        "PCA0386 run-stratified chrX heterogeneity against PCA0333 passed (0.493 vs 0.196 / 0.148)",
    )

    # Suite 9: Publication manuscript, repo URL, & vector PDF figures
    for p in [
        PAPER / "paper.tex",
        PAPER / "paper.pdf",
        PFIG / "fig1_cross_site_screen.pdf",
        PFIG / "fig2_ladoga_vasterhus_mendelian_ibd.pdf",
        PFIG / "fig3_polish_benchmark_forensics.pdf",
    ]:
        check(p.exists() and p.stat().st_size > 1000, f"Manuscript artifact exists & non-empty: {p.relative_to(HERE)}")
    tex_txt = (PAPER / "paper.tex").read_text(encoding="utf-8")
    check("https://github.com/dgoldman0/adna-cross-site-kinship" in tex_txt,
          "Manuscript Data Availability links public GitHub repository")

    # Suite 10: Public-repository hygiene (no hardcoded local filesystem paths)
    local_path_re = re.compile(r"(?:/home/|/media/|/Users/)[^\s\"']+")
    bad = []
    files_checked = 0
    scan_files = (
        list(HERE.glob("*.md"))
        + list(HERE.glob("*.py"))
        + list(OUT.glob("*.tsv"))
        + list(PAPER.glob("*.tex"))
        + list(PAPER.glob("*.py"))
        + [HERE.parent / "README.md"]
    )
    for p in scan_files:
        if p.name == "verify.py" or not p.exists():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        files_checked += 1
        hits = local_path_re.findall(txt)
        if hits:
            bad.append((p.name, hits[:3]))
    check(len(bad) == 0, f"Public-repository hygiene clean across {files_checked} tracked files ({bad})")

    if fails == 0:
        print("\nALL 10 PILOT 1 VALIDATION SUITES PASSED.")
        sys.exit(0)
    else:
        print(f"\n{fails} VALIDATION CHECKS FAILED.")
        sys.exit(1)


if __name__ == "__main__":
    main()
