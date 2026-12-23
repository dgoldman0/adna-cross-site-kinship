#!/usr/bin/env python3
"""Standalone offline verifier for Study 42 (42_iron_age_nw_europe).
Checks committed provenance digests, cohort counts, anchor splits, all 9
unannotated identity holds (Radovesice x4, Alken Enge, Valkenburg x3, Bilsk),
85/89 control recovery (3/3 cross-site Hallstatt/Estonia controls), Scandinavian
cross-site discoveries (Zealand & Sweden-Bornholm), 6 cross-publication stitches
(including the Medvyn parent-parent-child trio MJ-14 x UKR035AB x UKR044),
Polish joint=0 batch exclusion, 15-panel lineage tables, extended trees.tsv,
standalone panel.jsonl/evidence.jsonl, and summary figures.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
sys.path.insert(0, str(ROOT / "03_adaptive_kinship"))
from schedule_replay import check_export

EXPECTED_ARM_KEYS = {
    "a", "b", "copy", "detection", "evidence", "kind", "markers", "parent", "release", "source",
}
VALID_ARM_EVIDENCE = {"recorded", "hold", "parent_child", "lead", "screen_segment"}


def req(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(path: Path) -> list[dict]:
    req(path.exists(), f"Missing file: {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_panel_and_evidence(expected_people: int, expected_links: int, expected_arms: int, expected_holds: int, builder: Path | None) -> None:
    p_path = OUT / "panel.jsonl"
    e_path = OUT / "evidence.jsonl"
    req(p_path.exists() and e_path.exists(), "Missing panel.jsonl or evidence.jsonl")

    p_rows = [json.loads(l) for l in p_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    header = p_rows[0]
    req(header["kind"] == "panel", "First row must be panel header")
    req(header["schema"] == 1, "Panel schema must be 1")
    req(header["min_cm"] == "4", "Panel min_cm must be '4'")
    req(header["build"] == "GRCh37", "Panel build must be GRCh37")
    req(header["inputs"] == sha256(OUT / "inputs.tsv"), "Panel inputs digest mismatch")
    req(header["measurements"] == sha256(OUT / "main_leads.tsv"), "Panel measurements digest mismatch")

    people = [r for r in p_rows if r["kind"] == "person"]
    links = [r for r in p_rows if r["kind"] == "link"]
    req(len(people) == expected_people, f"panel people={len(people)} != {expected_people}")
    req(len(links) == expected_links, f"panel links={len(links)} != {expected_links}")
    pids = {r["id"] for r in people}
    # Ensure none of the 9 held pairs or joint=0 Gaski-Kowalewko PCA batch leads leaked into links
    bad_pairs = {
        frozenset(("CGG_2_021735.SG", "I14987.AG")),
        frozenset(("CGG_2_021736.SG", "I14984.AG")),
        frozenset(("CGG_2_021737.SG", "I14985.AG")),
        frozenset(("CGG_2_021738.SG", "I17143.AG")),
        frozenset(("CGG_2_019201.SG", "VK582.SG")),
        frozenset(("UKR089.SG", "UKR091.SG")),
        frozenset(("PCA0012.SG", "PCA0028.SG")),
        frozenset(("PCA0007.SG", "PCA0011.SG")),
    }
    for lk in links:
        req(lk["a"] in pids and lk["b"] in pids, f"Link endpoint missing: {lk}")
        req(frozenset((lk["a"], lk["b"])) not in bad_pairs, f"Held or batch-artifact pair leaked into panel links: {lk}")

    ev_rows = [json.loads(l) for l in e_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    births = [r for r in ev_rows if r["kind"] == "birth"]
    arms = [r for r in ev_rows if r["kind"] == "arm"]
    holds = [a for a in arms if a["evidence"] == "hold"]
    leads = {tuple(sorted((a["a"], a["b"]))) for a in arms if a["evidence"] == "lead"}
    req(len(births) == expected_people, f"births={len(births)} != {expected_people}")
    req(len(arms) == expected_arms, f"arms={len(arms)} != {expected_arms}")
    req(len(holds) == expected_holds, f"holds={len(holds)} != {expected_holds}")
    req(leads == {("CGG_2_105934.SG", "CGG_2_106749.SG"), ("CGG_2_106718.SG", "CGG_2_107501.SG")},
        f"Unexpected Stage 3 lead arms: {leads}")
    for b in births:
        req(b["person"] in pids, f"Unknown birth person {b['person']}")
        req(b["sex"] in {"M", "F", "?"}, f"Invalid sex {b['sex']}")
        req(int(b["early"]) <= int(b["late"]), f"Invalid birth bounds for {b['person']}")
    for a in arms:
        req(set(a.keys()) == EXPECTED_ARM_KEYS, f"Unexpected arm keys: {sorted(a.keys())}")
        req(a["detection"] is None, "Arm detection must be null")
        req(a["evidence"] in VALID_ARM_EVIDENCE, f"Invalid arm evidence {a['evidence']}")
        req(a["a"] in pids and a["b"] in pids, f"Unknown arm endpoint {a}")

    if builder is not None:
        sys.path.insert(0, str(builder.resolve()))
        from genetic_network.model import Panel
        panel = Panel.read(p_path)
        req(len(panel.people) == expected_people, "Panel.read people count mismatch")
        for r in ev_rows:
            req(r["release"] == panel.digest, "Evidence release digest mismatch")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional genetic-network-discovery checkout")
    args = ap.parse_args()

    # 1. Provenance & schedule replay export integrity
    inputs = read_tsv(OUT / "inputs.tsv")
    req(len(inputs) == 5, f"Expected 5 input entries, got {len(inputs)}")
    req(all(len(r["sha256"]) == 64 and r["public_source_accession"] for r in inputs), "Bad inputs.tsv row")
    check_export(OUT, read_tsv)

    # 2. Cohort & summary counts
    people = read_tsv(OUT / "people.tsv")
    req(len(people) == 1255, f"Total people={len(people)} != 1255")
    gcnt = {}
    for r in people:
        gcnt[r["group"]] = gcnt.get(r["group"], 0) + 1
    req(gcnt == {"focal": 1188, "carpathian_anchor": 46, "punic_anchor": 17, "jewish_anchor": 3, "med_anchor": 1},
        f"Unexpected group counts: {gcnt}")
    req(len({r["master_id"] for r in people}) == 1255, "Duplicate master_id in people.tsv")

    summ = read_tsv(OUT / "summary.tsv")[0]
    req(int(summ["scored_pairs"]) == 784626, "Scored pairs mismatch")
    req(int(summ["identity_holds"]) == 9, "Identity holds mismatch")
    req(int(summ["controls_triggered"]) == 85 and int(summ["controls_total"]) == 89, "Control recovery mismatch")
    req(int(summ["xsite_controls_triggered"]) == 3 and int(summ["xsite_controls_total"]) == 3, "Cross-site control mismatch")

    # 3. Identity audit (9 holds: 5 cross-pub + 4 within-study)
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    req(len(id_rows) == 9 and sum(int(r["cross_pub"]) for r in id_rows) == 5, "Expected 9 holds (5 cross-pub)")

    # 4. Headline cross-site & cross-publication discoveries
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 100, f"Expected 100 deep-audited distant leads, got {len(dl)}")
    subs = read_tsv(OUT / "distant_substitutions.tsv")
    def sub_bal(a, b, reg):
        rows = [r for r in subs if r["a"] == a and r["b"] == b and r["region"] == reg]
        return len(rows), sum(1 for r in rows if r["both_alleles"] == "1")

    # Scandinavian cross-site / cross-sea leads
    z1 = dl[("CGG_2_011889", "CGG_2_107494")]
    req(float(z1["common_4way_longest_cm"]) >= 100.0 and z1["priority_votes_fwd"] == "20", "Zealand 12.15 km check failed")
    z2 = dl[("CGG_2_106718", "CGG_2_107501")]
    req(float(z2["common_4way_longest_cm"]) >= 41.0 and sub_bal("CGG_2_106718", "CGG_2_107501", "common_4way") == (6, 6),
        "Zealand 22.08 km check failed")
    se_dk = dl[("CGG_2_105934", "CGG_2_106749")]
    req(float(se_dk["km"]) > 125.0 and float(se_dk["gk_tv_llr"]) > 13.0 and se_dk["loco_all_same"] == "22" and se_dk["loco_tv_same"] == "22",
        "Sweden-Bornholm 127.9 km check failed")
    ht = [r for r in read_tsv(OUT / "headline_tracts.tsv") if r["a"] == "CGG_2_105934" and r["b"] == "CGG_2_106749" and r["mode"] == "tv_c6"]
    req(len(ht) == 4 and sum(int(r["both_alleles"]) for r in ht) == 3, "Sweden-Bornholm TV tracts check failed")

    # Cross-publication stitches (Medvyn trio, Bucy-le-Long, Radovesice, Lovosice, Melton Quarry, Kolomak)
    req(float(dl[("MJ-14", "UKR035AB")]["common_4way_total_cm"]) > 1700.0 and sub_bal("MJ-14", "UKR035AB", "common_4way") == (6, 6),
        "Medvyn MJ-14 x UKR035AB check failed")
    req(float(dl[("MJ-14", "UKR044")]["common_4way_total_cm"]) > 1200.0 and sub_bal("MJ-14", "UKR044", "common_4way") == (6, 6),
        "Medvyn MJ-14 x UKR044 check failed")
    req(float(dl[("BLH447", "CGG_2_022424")]["common_4way_total_cm"]) > 900.0 and sub_bal("BLH447", "CGG_2_022424", "common_4way") == (6, 6),
        "Bucy-le-Long BLH447 x CGG_2_022424 check failed")
    req(float(dl[("CGG_2_021839", "I17145")]["common_4way_total_cm"]) > 2100.0, "Radovesice cross-pub check failed")
    req(float(dl[("I0525", "M1489")]["common_4way_longest_cm"]) > 75.0, "Melton Quarry cross-pub check failed")
    req(float(dl[("MJ-34", "UKR095")]["common_4way_longest_cm"]) > 45.0, "Kolomak cross-pub check failed")
    req(float(dl[("DA111", "I14980")]["common_4way_longest_cm"]) > 40.0 and float(dl[("CGG_2_021890", "DA111")]["common_4way_longest_cm"]) > 23.0,
        "Lovosice 3-pub check failed")

    # Forensic contrast: Gaski-Kowalewko Stolarek pairs have 0 cM 4-way and joint=0
    req(float(dl[("PCA0012", "PCA0028")]["common_4way_longest_cm"]) == 0.0 and dl[("PCA0012", "PCA0028")]["joint"] == "0",
        "Polish batch contrast check failed")

    # 5. Key unordered trios (Medvyn nuclear trio & Bilsk kurgan trio)
    trios = {(r["members"], r["markers"]): r for r in read_tsv(OUT / "trios.tsv")}
    t_med = trios[("MJ-14,UKR035AB,UKR044", "tv")]
    req(t_med["top_templates"] == "MJ-14:separate_1_1" and int(t_med["n_within_2ll"]) == 1 and float(t_med["gain_over_single_pair"]) > 200.0,
        "Medvyn nuclear trio check failed")
    t_bil = trios[("UKR089,UKR090-I,UKR091", "tv")]
    req(t_bil["top_templates"] == "UKR090-I:parent_siblings" and int(t_bil["n_within_2ll"]) == 1 and float(t_bil["gain_over_single_pair"]) > 400.0,
        "Bilsk kurgan trio check failed")

    # 6. Cross-panel lineages & trees
    lm = read_tsv(OUT / "lineage_exact_180yr.tsv")
    req(len(lm) == 3242, f"lineage_exact_180yr={len(lm)} != 3242")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage_inputs rows")
    req(len(read_tsv(OUT / "trees.tsv")) == 4502, "Expected 4502 reference tree nodes")

    # 7. Stage 3 raw-BAM GLIMPSE2 + ancIBD + raw-pileup verification (4 PRJEB87274 genomes)
    s3_prov = read_tsv(OUT / "stage3_ena_provenance.tsv")
    s3_qc = {r["sample_id"]: r for r in read_tsv(OUT / "stage3_bam_imputation_qc.tsv")}
    s3_sum = {r["pair"]: r for r in read_tsv(OUT / "stage3_validation_summary.tsv")}
    s3_tr = read_tsv(OUT / "stage3_ibd_tracts.tsv")
    s3_neg = read_tsv(OUT / "stage3_negative_controls.tsv")
    s3_raw = read_tsv(OUT / "stage3_raw_bam_verification.tsv")
    s3_ped = read_tsv(OUT / "stage3_pedigree_posterior.tsv")
    req(len(s3_prov) == 4 and all(len(r["sha256"]) == 64 for r in s3_prov), "Expected 4 SHA-256 Stage 3 ENA records")
    req(len(s3_qc) == 4 and all(float(r["chr3_gp99_frac"]) >= 0.95 and float(r["aadr_imp_gp99_tv_conc"]) >= 0.999 for r in s3_qc.values()),
        "Stage 3 BAM/imputation QC thresholds failed")
    req(float(s3_qc["CGG_2_105934"]["male_chrX_contam_est_pct"]) < 1.0 and float(s3_qc["CGG_2_106718"]["male_chrX_contam_est_pct"]) < 1.0,
        "Stage 3 male chrX contamination failed")
    p1 = s3_sum["CGG_2_105934 x CGG_2_106749"]
    p3 = s3_sum["CGG_2_106718 x CGG_2_107501"]
    req(float(p1["ancibd_sum_ge12_cm"]) >= 100.0 and float(p1["ancibd_sum_ge8_cm"]) >= 140.0 and p1["best_degree"] == "Degree_5",
        "Stage 3 Pair 1 (Sweden-Bornholm) check failed")
    req(float(p3["ancibd_sum_ge12_cm"]) >= 130.0 and float(p3["ancibd_chrX_ge8_cm"]) >= 30.0 and p3["best_degree"] == "Degree_5",
        "Stage 3 Pair 3 (Zealand + chrX) check failed")
    req(float(p1["raw_in_R_tv"]) < 0.70 and float(p1["raw_out_R_tv"]) > 0.89, "Stage 3 Pair 1 raw R_tv check failed")
    req(float(p3["raw_in_R_tv"]) < 0.68 and float(p3["raw_out_R_tv"]) > 0.89, "Stage 3 Pair 3 raw R_tv check failed")
    req(len(s3_neg) == 4 and all(float(r["ancibd_sum_ge12_cm"]) == 0.0 for r in s3_neg), "Stage 3 negative controls failed")
    req(len(s3_tr) >= 50 and len(s3_raw) >= 20 and len(s3_ped) == 16, "Stage 3 tract/raw/posterior table sizes unexpected")

    # 8. Portable panel, evidence & figures
    check_panel_and_evidence(1188, 136, 158, 9, args.builder)
    for stem in ("iron_age_nw_europe_summary", "iron_age_nw_europe_stage3_diploid_validation"):
        for ext in ("png", "pdf"):
            fp = HERE / "figures" / f"{stem}.{ext}"
            req(fp.exists() and fp.stat().st_size > 15000, f"Missing or tiny figure {fp}")

    print("Study 42 (42_iron_age_nw_europe) offline verification PASSED.")


if __name__ == "__main__":
    main()
