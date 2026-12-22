#!/usr/bin/env python3
"""Standalone offline verifier for Study 37 (37_carpathian_migration).
Checks committed provenance digests, cohort counts (1,718 single-allele genomes,
zero negative-longitude Bering Strait records), Kunpeszér cross-lab identity hold
(KFP-7 x KUP004), full-trigger schedule-replay reproducibility (2,080 pairs),
cross-country Slovakia-Austria discovery (CGG_2_018927 x MGS231), Hungarian Great
Plain long-range links (SZOD1-829 x TMH-199; HMSZ-231 x SP-2), Stage 3 raw-BAM
GLIMPSE2/ancIBD/unphased GP-Cotterman/raw-BAM IBS0 validation and 12 negative
controls, standalone 1,611-person panel.jsonl & evidence.jsonl, extended 3,924-node
trees.tsv, and both summary figures.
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


def check_panel_and_evidence(expected_people: int, expected_links: int, expected_arms: int, builder: Path | None) -> None:
    p_path = OUT / "panel.jsonl"
    e_path = OUT / "evidence.jsonl"
    req(p_path.exists() and e_path.exists(), "Missing panel.jsonl or evidence.jsonl")

    p_rows = [json.loads(l) for l in p_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    header = p_rows[0]
    req(header["kind"] == "panel" and header["schema"] == 1 and header["min_cm"] == "4" and header["build"] == "GRCh37",
        "Bad panel header")
    req(header["inputs"] == sha256(OUT / "inputs.tsv"), "Panel inputs digest mismatch")
    req(header["measurements"] == sha256(OUT / "main_leads.tsv"), "Panel measurements digest mismatch")

    people = [r for r in p_rows if r["kind"] == "person"]
    links = [r for r in p_rows if r["kind"] == "link"]
    req(len(people) == expected_people, f"panel people={len(people)} != {expected_people}")
    req(len(links) == expected_links, f"panel links={len(links)} != {expected_links}")
    pids = {r["id"] for r in people}
    lset = {tuple(sorted((lk["a"], lk["b"]))) for lk in links}
    req(("SZOD1-829.SG", "TMH-199.SG") in lset, "Expected SZOD1-829.SG x TMH-199.SG in panel links")
    req(("A1821.AG", "KFP-6.SG") in lset and ("A1822.AG", "KFP-6.SG") in lset, "Expected Kunpeszér KFP-6 links")
    req(("KFP-7.SG", "KUP004.AG") not in lset, "Held duplicate KFP-7 x KUP004 leaked into panel links")

    ev_rows = [json.loads(l) for l in e_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    births = [r for r in ev_rows if r["kind"] == "birth"]
    arms = [r for r in ev_rows if r["kind"] == "arm"]
    req(len(births) == expected_people, f"births={len(births)} != {expected_people}")
    req(len(arms) == expected_arms, f"arms={len(arms)} != {expected_arms}")
    holds = [a for a in arms if a["evidence"] == "hold"]
    req(len(holds) == 1 and {holds[0]["a"], holds[0]["b"]} == {"KFP-7.SG", "KUP004.AG"}, "Expected KFP-7 x KUP004 hold arm")
    leads = {tuple(sorted((a["a"], a["b"]))) for a in arms if a["evidence"] == "lead"}
    req(leads == {("CGG_2_018927.SG", "MGS231.AG"), ("HMSZ-231.SG", "SP-2.SG")}, f"Unexpected Stage 3 lead arms: {leads}")
    for b in births:
        req(b["person"] in pids and b["sex"] in {"M", "F", "?"} and int(b["early"]) <= int(b["late"]), f"Bad birth row {b}")
    for a in arms:
        req(set(a.keys()) == EXPECTED_ARM_KEYS and a["detection"] is None and a["evidence"] in VALID_ARM_EVIDENCE, f"Bad arm {a}")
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

    # 1. Provenance & full-trigger schedule-replay integrity
    inputs = read_tsv(OUT / "inputs.tsv")
    req(len(inputs) == 5, f"Expected 5 input entries, got {len(inputs)}")
    req(all(len(r["sha256"]) == 64 and r["public_source_accession"] for r in inputs), "Bad inputs.tsv row")
    check_export(OUT, read_tsv)

    # 2. Cohort & longitude hygiene
    people = read_tsv(OUT / "people.tsv")
    req(len(people) == 1718 and len({r["master_id"] for r in people}) == 1718, "Total people mismatch")
    for r in people:
        if r["lon"] not in ("", "..", "NA"):
            lon = float(r["lon"])
            req(0.0 <= lon <= 65.0, f"Unexpected longitude {lon} for {r['master_id']}")
    groups = {}
    for r in people:
        groups[r["group"]] = groups.get(r["group"], 0) + 1
    req(groups == {"focal": 1526, "steppe_bridge": 114, "balkan_anchor": 75, "med_anchor": 1, "jewish_anchor": 2},
        f"Unexpected group counts: {groups}")

    # 3. Summary, controls & identity audit
    s = read_tsv(OUT / "summary.tsv")[0]
    req(int(s["people"]) == 1718 and int(s["scored_pairs"]) == 1474752 and int(s["identity_holds"]) == 1, f"Summary mismatch: {s}")
    ctrls = {r["category"]: r for r in read_tsv(OUT / "control_recovery.tsv")}
    req(int(ctrls["all"]["total"]) == 4470 and int(ctrls["all"]["triggered"]) == 1849, "Control recovery mismatch")
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    req(len(id_rows) == 1 and id_rows[0]["a"] == "KFP-7" and id_rows[0]["b"] == "KUP004" and id_rows[0]["status"] == "hold",
        "Expected single KFP-7 x KUP004 hold")

    # 4. Stage 2 headline discoveries, tracts & trios
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 44, f"Expected 44 deep-audited leads, got {len(dl)}")
    subs = read_tsv(OUT / "distant_substitutions.tsv")

    def sub_bal(a: str, b: str, reg: str) -> tuple[int, int]:
        rows = [r for r in subs if r["a"] == a and r["b"] == b and r["region"] == reg]
        return len(rows), sum(1 for r in rows if r["both_alleles"] == "1")

    sk_at = dl[("CGG_2_018927", "MGS231")]
    req(sk_at["cross_pub"] == "1" and float(sk_at["common_4way_longest_cm"]) >= 42.0
        and sk_at["loco_all_same"] == "22" and sk_at["loco_tv_same"] == "22"
        and sub_bal("CGG_2_018927", "MGS231", "common_4way") == (6, 6), "SK-AT Stage 2 check failed")
    req(float(dl[("SZOD1-829", "TMH-199")]["common_4way_total_cm"]) >= 190.0
        and sub_bal("SZOD1-829", "TMH-199", "common_4way") == (6, 6), "Tisza Stage 2 check failed")
    req(float(dl[("HMSZ-231", "SP-2")]["common_4way_total_cm"]) >= 115.0
        and sub_bal("HMSZ-231", "SP-2", "common_4way") == (6, 5), "Plain Stage 2 check failed")
    req(float(dl[("BIM37b", "MGS155")]["common_4way_longest_cm"]) == 0.0, "BIM37b x MGS155 should be 0 cM 4-way")

    tracts = read_tsv(OUT / "headline_tracts.tsv")
    sk_tv = [r for r in tracts if r["a"] == "CGG_2_018927" and r["b"] == "MGS231" and r["mode"] == "tv_c6"]
    req(len(sk_tv) == 5 and all(r["both_alleles"] == "1" for r in sk_tv), "SK-AT EUR-ref tv_c6 tracts mismatch")

    trios = read_tsv(OUT / "trios.tsv")
    req(len(trios) == 122, f"Expected 122 trio rows, got {len(trios)}")
    tmap = {(r["members"], r["markers"]): r for r in trios}
    req(tmap[("A1822,KFP-6,KUP027", "tv")]["top_templates"] == "siblings", "Kunpeszér sibling trio mismatch")
    req(tmap[("LEO105,LEO108,MGS457", "tv")]["top_templates"] == "LEO105:separate_2_3", "Leobersdorf-Mödling trio mismatch")

    # 5. Stage 3 raw-BAM diploid imputation, ancIBD, raw-BAM IBS0 & 12 negative controls
    prov = read_tsv(OUT / "stage3_ena_provenance.tsv")
    req(len(prov) == 6 and all(len(r["md5"]) == 32 and len(r["sha256"]) == 64 for r in prov), "Stage 3 ENA provenance mismatch")
    qc = read_tsv(OUT / "stage3_bam_imputation_qc.tsv")
    req(len(qc) == 6 and all(float(r["aut_gp99_frac"]) >= 0.90 and float(r["aadr_imp_gp99_tv_conc"]) >= 0.999 for r in qc),
        "Stage 3 QC/concordance floor failed")
    s3 = {r["pair"]: r for r in read_tsv(OUT / "stage3_validation_summary.tsv")}
    req(len(s3) == 3, "Expected 3 Stage 3 pairs")
    p1 = s3["CGG_2_018927 x MGS231"]
    req(float(p1["ancibd_sum_ge8_cm"]) >= 375.0 and int(p1["ancibd_n_chrs_ge8"]) == 13
        and float(p1["uhmm_total_ibd_ge8_cm"]) >= 375.0 and float(p1["raw_in_ibs0_2x"]) < 0.04
        and p1["best_degree"] == "Degree_4", f"Pair 1 Stage 3 check failed: {p1}")
    p2 = s3["SZOD1-829 x TMH-199"]
    req(float(p2["ancibd_sum_ge8_cm"]) >= 900.0 and int(p2["ancibd_n_chrs_ge8"]) == 18
        and float(p2["raw_in_ibs0_2x"]) < 0.07 and p2["best_degree"] == "Degree_3", f"Pair 2 Stage 3 check failed: {p2}")
    p3 = s3["HMSZ-231 x SP-2"]
    req(float(p3["ancibd_sum_ge8_cm"]) >= 490.0 and float(p3["ancibd_chrX_ge8_cm"]) >= 25.0
        and float(p3["raw_in_ibs0_2x"]) < 0.07 and p3["best_degree"] == "Degree_4", f"Pair 3 Stage 3 check failed: {p3}")
    neg = read_tsv(OUT / "stage3_negative_controls.tsv")
    req(len(neg) == 12 and all(float(r["ancibd_sum_ge8_cm"]) == 0.0 for r in neg), "Stage 3 negative controls failed")

    # 6. Portable panel, evidence, extended reference tree & figures
    check_panel_and_evidence(1611, 1532, 4010, args.builder)
    req(len(read_tsv(OUT / "trees.tsv")) == 3924, "Expected 3924 extended reference tree nodes")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")
    for fig in (
        "carpathian_migration_summary.png", "carpathian_migration_summary.pdf",
        "carpathian_stage3_diploid_validation.png", "carpathian_stage3_diploid_validation.pdf",
    ):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Study 37 (37_carpathian_migration) Stage 2 + Stage 3 + panel verification PASSED.")


if __name__ == "__main__":
    main()
