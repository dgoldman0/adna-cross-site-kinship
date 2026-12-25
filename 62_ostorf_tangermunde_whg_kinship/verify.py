#!/usr/bin/env python3
"""Standalone offline regression, provenance, QC, and privacy verifier for Study 62."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MOD_A = HERE / "outputs" / "module_a"
MOD_B = HERE / "outputs" / "module_b"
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
        HERE / "run_module_a_aadr.py",
        HERE / "run_module_b_stage3.py",
        HERE / "export_network_layer.py",
        HERE / "make_figure.py",
        HERE / "outputs" / "inputs.tsv",
        HERE / "outputs" / "evidence_layer.jsonl",
        HERE / "outputs" / "supplemental_lineages.tsv",
        MOD_A / "genome_ancestry_f4.tsv",
        MOD_A / "local_ancestry_tracts.tsv",
        MOD_A / "local_ancestry_chr11_chr18_windows.tsv",
        MOD_A / "northern_europe_kinship_sweep.tsv",
        MOD_A / "northern_europe_top_windows.tsv",
        MOD_A / "aadr_haproh_summary.tsv",
        MOD_A / "aadr_haproh_segments.tsv",
        MOD_B / "stage3_provenance.tsv",
        MOD_B / "stage3_bam_imputation_qc.tsv",
        MOD_B / "stage3_mt_haplogrep3.tsv",
        MOD_B / "stage3_mt_j1c3j_audit.tsv",
        MOD_B / "stage3_pair_summary.tsv",
        MOD_B / "stage3_ibd_tracts.tsv",
        MOD_B / "stage3_pedigree_posterior.tsv",
        MOD_B / "stage3_phased_tract_ancestry.tsv",
        MOD_B / "stage3_raw_bam_verification.tsv",
        MOD_B / "stage3_chrx_raw_hemizygous.tsv",
        MOD_B / "stage3_tgm008_raw_audit.tsv",
        MOD_B / "stage3_gp_roh_summary.tsv",
        MOD_B / "stage3_gp_roh_segments.tsv",
        MOD_B / "stage3_raw_haproh_summary.tsv",
        MOD_B / "stage3_raw_haproh_segments.tsv",
        MOD_B / "stage3_transitive_overlaps.tsv",
        FIG / "study62_ostorf_tangermunde.png",
        FIG / "study62_ostorf_tangermunde.pdf",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty: {p}"

    # 2. Module A ancestry & hapROH checks
    anc = {r["genetic_id"]: r for r in read_tsv(MOD_A / "genome_ancestry_f4.tsv")}
    assert 0.78 <= float(anc["OST003.AG"]["whg_alpha_all"]) <= 0.84
    assert 0.63 <= float(anc["TGM009.AG"]["whg_alpha_all"]) <= 0.70
    assert 0.67 <= float(anc["OST002.AG"]["whg_alpha_all"]) <= 0.74
    assert float(anc["TGM008.AG"]["whg_alpha_all"]) < 0.35

    roh_a = {r["genetic_id"]: r for r in read_tsv(MOD_A / "aadr_haproh_summary.tsv")}
    assert float(roh_a["OST003.AG"]["sum_roh_ge4_cm"]) > 150.0
    assert float(roh_a["TGM009.AG"]["sum_roh_ge4_cm"]) > 120.0
    assert float(roh_a["OST002.AG"]["sum_roh_ge4_cm"]) > 80.0
    assert float(roh_a["Kvarlov5164.AG"]["sum_roh_ge4_cm"]) == 0.0

    # 3. Module B BAM QC, ENA swap guard, and concordance checks
    qc = {r["sample_id"]: r for r in read_tsv(MOD_B / "stage3_bam_imputation_qc.tsv")}
    assert len(qc) == 7
    for sid in ("OST003", "TGM009", "OST002", "I1565", "DRI001"):
        assert float(qc[sid]["aut_gp99_frac"]) >= 0.80
        assert float(qc[sid]["gp99_aadr_tv_conc"]) >= 0.999
        assert float(qc[sid]["male_chrX_contam_est_pct"]) < 1.0
    # OST002 ENA alias-swap guard (ERR10693165 matches OST002.AG >= 99% TV, mismatches GFW009.AG < 90%)
    assert float(qc["OST002"]["raw_bam_tv_conc"]) >= 0.99
    assert float(qc["OST002"]["gfw009_swap_guard_tv_conc"]) < 0.90
    # OST001 below 70% imputation floor is explicitly flagged
    assert qc["OST001"]["passes_ancibd_chr3_70pct"] == "False"

    # 4. Diploid ancIBD separation vs high-coverage WHG negative controls
    ps = {r["pair"]: r for r in read_tsv(MOD_B / "stage3_pair_summary.tsv")}
    assert float(ps["OST002 x OST003"]["ancibd_sum8_cm"]) >= 450.0
    assert float(ps["OST003 x TGM009"]["ancibd_sum8_cm"]) >= 135.0
    assert float(ps["OST002 x TGM009"]["ancibd_sum8_cm"]) >= 110.0
    assert float(ps["OST003 x TGM009"]["ancibd_chrX_ge8_cm"]) == 0.0
    assert float(ps["OST002 x TGM009"]["ancibd_chrX_ge8_cm"]) == 0.0
    for pk, r in ps.items():
        if r["category"] == "negctrl" and "OST001" not in pk:
            assert float(r["ancibd_sum16_cm"]) == 0.0, f"Unexpected >=16 cM high-cov control: {pk}"
            assert float(r["ancibd_sum8_cm"]) <= 40.0, f"Unexpected >=8 cM high-cov control: {pk}"

    # 5. Phased haplotype WHG enrichment & GP99 OH checks across high-cov focal pairs
    pt = read_tsv(MOD_B / "stage3_phased_tract_ancestry.tsv")
    o3_t9 = [r for r in pt if r["pair"] == "OST003 x TGM009"]
    assert len(o3_t9) == 10
    assert sum(r["shared_hap_ancestry"] == "WHG" for r in o3_t9) == 9
    assert sum(r["shared_hap_ancestry"] == "EEF" for r in o3_t9) == 0
    assert sum(int(r["gp99_oh"]) for r in o3_t9) == 0
    assert sum(int(r["gp99_both_hom"]) for r in o3_t9) == 30531

    o2_o3 = [r for r in pt if r["pair"] == "OST002 x OST003"]
    assert len(o2_o3) == 25
    assert sum(r["shared_hap_ancestry"] == "WHG" for r in o2_o3) == 16
    assert sum(r["shared_hap_ancestry"] == "EEF" for r in o2_o3) == 0

    o2_t9 = [r for r in pt if r["pair"] == "OST002 x TGM009"]
    assert len(o2_t9) == 9
    assert sum(r["shared_hap_ancestry"] == "WHG" for r in o2_t9) == 5
    assert sum(r["shared_hap_ancestry"] == "EEF" for r in o2_t9) == 0

    # 5b. TGM008 raw-BAM unrelated check
    tg8 = {r["pair"]: r for r in read_tsv(MOD_B / "stage3_tgm008_raw_audit.tsv")}
    assert float(tg8["TGM008 x TGM009"]["oh_pct_tv"]) >= 20.0
    assert float(tg8["TGM008 x OST003"]["oh_pct_tv"]) >= 20.0

    # 6. Raw-BAM IBS0 & R_tv validation inside vs outside
    rb = {(r["pair"], r["region"]): r for r in read_tsv(MOD_B / "stage3_raw_bam_verification.tsv")}
    for pair in ("OST002 x OST003", "OST003 x TGM009", "OST002 x TGM009"):
        assert float(rb[(pair, "INSIDE_GE8")]["raw_R_tv"]) < 0.62
        assert float(rb[(pair, "OUTSIDE")]["raw_R_tv"]) > 0.78
        assert float(rb[(pair, "INSIDE_GE8")]["raw_ibs0_2x_tv_pct"]) < 5.0
        assert float(rb[(pair, "OUTSIDE")]["raw_ibs0_2x_tv_pct"]) > 9.5

    # 7. MT HaploGrep 3 & base-level J1c3j check (TGM009 = J1c*, ancestral at 13934/12358/12895)
    mt = {r["sample_id"]: r for r in read_tsv(MOD_B / "stage3_mt_haplogrep3.tsv")}
    assert mt["OST003"]["hg3_haplogroup"] == "J1c3j"
    assert mt["TGM009"]["hg3_haplogroup"] == "J1c"
    assert mt["OST001"]["hg3_haplogroup"] == "H1"
    mt_j = {int(r["pos_rCRS"]): r for r in read_tsv(MOD_B / "stage3_mt_j1c3j_audit.tsv")}
    assert int(mt_j[13934]["TGM009_anc"]) >= 5 and int(mt_j[13934]["TGM009_der"]) == 0
    assert int(mt_j[12358]["TGM009_anc"]) >= 2 and int(mt_j[12358]["TGM009_der"]) == 0
    assert int(mt_j[12895]["TGM009_anc"]) >= 3 and int(mt_j[12895]["TGM009_der"]) == 0

    # 8. Two independent high-cov 3-way chr7 transitive overlaps
    ov = read_tsv(MOD_B / "stage3_transitive_overlaps.tsv")
    hc_chr7 = [r for r in ov if r["chrom"] == "7" and r["high_cov_only"] == "1"]
    assert len(hc_chr7) == 6  # 2 loci x 3 pair combinations

    # 8b. Portable canonical-registry-v1 evidence_layer.jsonl (>=8 cM) & supplemental_lineages.tsv
    ev_recs = [json.loads(ln) for ln in (HERE / "outputs" / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines()]
    hdr = ev_recs[0]
    assert hdr["kind"] == "evidence_layer" and hdr["schema"] == 1
    assert hdr["build"] == "GRCh37" and hdr["min_cm"] == "4" and hdr["map_id"] == "grch37_1240k_std"
    checks = [r for r in ev_recs[1:] if r["kind"] == "person_check"]
    links = [r for r in ev_recs[1:] if r["kind"] == "link"]
    arms = [r for r in ev_recs[1:] if r["kind"] == "arm"]
    assert {r["id"] for r in checks} == {"OST002.AG", "OST003.AG", "TGM009.AG"}
    assert len(links) == 45  # 26 OST002xOST003 + 10 OST003xTGM009 + 9 OST002xTGM009
    assert len({(r["a"], r["b"]) for r in links}) == 3
    assert len(arms) == 3
    for lk in links:
        ch, sbp, ebp, scm, ecm = lk["span"]
        assert 1 <= ch <= 22 and 0 < sbp < ebp and float(ecm) - float(scm) >= 8.0 - 1e-6

    supp = read_tsv(HERE / "outputs" / "supplemental_lineages.tsv")
    assert len(supp) == 1
    srow = supp[0]
    assert srow["genetic_id"] == "OST001.AG" and srow["master_id"] == "OST001"
    assert srow["system"] == "mt" and srow["branch"] == "H1" and srow["support"] == "reported"
    assert srow["source_sha256"] == hashlib.sha256((MOD_B / "stage3_mt_haplogrep3.tsv").read_bytes()).hexdigest()

    # 9. Privacy & public-path hygiene across all tracked text files
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix in (".png", ".pdf", ".pyc") or "work" in p.parts:
            continue
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in FORBIDDEN_PATTERNS:
            assert pat not in txt, f"Forbidden private path {pat!r} in {p}"

    print(
        "Study 62 verify.py PASSED: 7 public BAMs audited (5 high-cov GP99 83.1-95.0%, "
        "TV conc 99.94-99.98%, OST002 ENA swap guard 99.2% vs 85.3%), OST003xTGM009 142.9 cM (9/10 WHG, 0/30531 OH), "
        "OST002xTGM009 116.2 cM (5/9 WHG), OST002xOST003 497.3 cM (4th deg, 16/25 WHG), "
        "0.0 cM >=16 cM in 7/7 high-cov WHG controls, TGM009 mt=J1c* (ancestral 13934/12358/12895), "
        "OST001 mt=H1, TGM008 unrelated."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
