#!/usr/bin/env python3
"""Standalone offline verifier for Study 32 (32_roman_iberia).
Checks committed provenance digests, cohort counts, cross-release concordance,
22-autosome identity holds, adaptive screen & schedule replay exports, 568.5 km
cross-site positive control recovery, unannotated leads, 4-way distant extensions,
unordered 152-history trios, Lucena f4 contrasts & omissions, I36197 ENA BAM
forensic audit, 9-panel lineage matches, standalone panel.jsonl/evidence.jsonl
conformance, and figures without requiring genotype archives on disk.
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
    for lk in links:
        req(lk["a"] in pids and lk["b"] in pids, f"Link endpoint missing: {lk}")

    ev_rows = [json.loads(l) for l in e_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    births = [r for r in ev_rows if r["kind"] == "birth"]
    arms = [r for r in ev_rows if r["kind"] == "arm"]
    req(len(births) == expected_people, f"births={len(births)} != {expected_people}")
    req(len(arms) == expected_arms, f"arms={len(arms)} != {expected_arms}")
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
    req(len(inputs) == 11, f"Expected 11 input entries, got {len(inputs)}")
    req(all(len(r["sha256"]) == 64 and r["public_source_accession"] for r in inputs), "Bad inputs.tsv row")
    check_export(OUT, read_tsv)

    # 2. Cohort & summary counts
    people = read_tsv(OUT / "people.tsv")
    req(len(people) == 360, f"Total people={len(people)} != 360")
    focal = [r for r in people if r["group"] == "focal"]
    req(len(focal) == 296, f"Focal people={len(focal)} != 296")
    req(len({r["master_id"] for r in people}) == 360, "Duplicate master_id in people.tsv")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Expected main and focal_only in summary.tsv")
    req(int(summary["main"]["focal_triggered"]) == 45, "main focal_triggered != 45")
    req(int(summary["main"]["focal_reproducible"]) == 36, "main focal_reproducible != 36")
    req(int(summary["main"]["focal_cross_site"]) == 1, "main focal_cross_site != 1")
    req(int(summary["focal_only"]["focal_triggered"]) == 46, "focal_only focal_triggered != 46")
    req(int(summary["focal_only"]["focal_reproducible"]) == 37, "focal_only focal_reproducible != 37")

    # 3. Cross-release concordance & identity holds
    conc = read_tsv(OUT / "cross_release_concordance.tsv")
    req(len(conc) == 12, f"Expected 12 cross-release overlaps, got {len(conc)}")
    req(min(float(r["agree_rate"]) for r in conc) > 0.96, "Unexpectedly low cross-release concordance")

    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    holds = {(r["a"], r["b"]) for r in id_rows if r["status"] == "hold"}
    req(holds == {("I3983", "I4054"), ("ldo048", "ldo249"), ("ldo058", "ldo263")}, f"Unexpected holds: {holds}")

    # 4. Key verified kinship findings
    ml = {(r["a"], r["b"]): r for r in read_tsv(OUT / "main_leads.tsv") if r["pair_role"] == "focal"}
    # 568.5 km cross-site positive control
    xctrl = ml[("I22103", "I23273")]
    req(xctrl["trigger"] == "1" and xctrl["joint"] == "1" and float(xctrl["km"]) > 560.0, "568.5 km control check failed")
    req(int(xctrl["priority_votes_fwd"]) == 20 and int(xctrl["priority_votes_rev"]) == 20, "568.5 km control votes != 20/20")
    # Unannotated triggers
    for pk in (("I3576", "I3583"), ("ldo040", "ldo257"), ("I12163", "I20397")):
        req(ml[pk]["trigger"] == "1" and ml[pk]["recorded"] == "-", f"Unannotated trigger check failed for {pk}")

    # 5. Scoped distant kinship & trios
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 40, f"Expected 40 distant nominations, got {len(dl)}")
    # Rejected 240 km Almería x Lucena background leads
    for pk in (("I18198", "I36197"), ("I18399", "I36197")):
        req(float(dl[pk]["common_4way_longest_cm"]) == 0.0 and dl[pk]["gk_all_best"] == "unrelated", f"240 km rejection check failed: {pk}")
    # Positive distant extensions: I37212 -> Coracho Family A, R10506/07 -> Miroiço, Carrión 2 distant families
    for pk in (("I37212", "I37257"), ("I37206", "I37212"), ("I35946", "I37212"), ("R10499", "R10506"), ("R10501", "R10506"), ("I19667", "I19676"), ("I30587", "I30599")):
        req(float(dl[pk]["common_4way_longest_cm"]) >= 12.0, f"Expected >=12 cM 4-way span for {pk}")
    req(len(read_tsv(OUT / "clusters.tsv")) == 21, "Expected 21 clusters")
    req(len(read_tsv(OUT / "trios.tsv")) == 56, "Expected 56 trio mode rows")
    req(len(read_tsv(OUT / "trio_centres.tsv")) == 168, "Expected 168 trio centre rows")

    # 6. Lucena f4 contrasts, version sensitivity, omissions
    f4c = {(r["comparison"], r["markers"]): r for r in read_tsv(OUT / "lucena_f4_contrasts.tsv")}
    req(abs(float(f4c[("Imperial_Italy_oLevant_vs_oAnatCauc", "all")]["z"])) < 1.0, "Narrow Lucena f4 all Z drifted")
    req(abs(float(f4c[("Imperial_Italy_oLevant_vs_oAnatCauc", "tv")]["z"])) < 1.5, "Narrow Lucena f4 tv Z drifted")
    req(float(f4c[("WestAnatolia_vs_Iberia_IA", "all")]["z"]) > 8.5, "Broad Lucena f4 all Z too low")
    req(float(f4c[("WestAnatolia_vs_Iberia_IA", "tv")]["z"]) > 3.5, "Broad Lucena f4 tv Z too low")
    f4v = read_tsv(OUT / "lucena_f4_version_sensitivity.tsv")
    req(len(f4v) == 4, "Expected 4 Lucena version sensitivity subsets")
    req(all(abs(float(r["narrow_z_all"])) < 1.0 and float(r["broad_z_all"]) > 8.0 for r in f4v), "Version sensitivity check failed")
    f4o = read_tsv(OUT / "lucena_f4_omissions.tsv")
    req(len(f4o) == 20, f"Expected 20 LOO omissions, got {len(f4o)}")

    # 7. Forensic coverage & I36197 ENA BAM audit
    cov = read_tsv(OUT / "carrion_coverage_audit.tsv")
    req(len(cov) == 243, f"Expected 243 Carrión coverage audit rows, got {len(cov)}")
    req(sum(int(r["expanded_ge_1p5x"]) for r in cov) == 18, "Expected 18 libraries expanded >=1.5x")
    bam = {r["metric"]: int(r["value"]) for r in read_tsv(OUT / "i36197_bam_audit.tsv")}
    req(bam["autosomal_1240k_sites"] == 1150639, "1240k autosomal site count mismatch")
    req(bam["released_called_autosomal"] == 423029, "I36197 released call count mismatch")
    req(bam["bam_any_aligned_base"] == 119214, "I36197 BAM covered site count mismatch")
    req(bam["released_with_zero_bam_depth"] == 306569, "I36197 zero-depth count mismatch")
    req(bam["hq_tv_agree_with_release"] == 20918 and bam["hq_tv_single_allele_obs"] == 21617, "I36197 HQ TV count mismatch")

    # 8. Cross-panel lineages & extended reference trees
    lin = read_tsv(OUT / "lineage_matches.tsv")
    req(len(lin) == 2632, f"Expected 2632 lineage matches, got {len(lin)}")
    req(all(r["focal_id"] != r["net_person"] for r in lin), "Self match leaked into lineage_matches.tsv")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")
    req(len(read_tsv(OUT / "trees.tsv")) == 2328, "Expected 2328 extended reference tree nodes")

    # 9. Standalone panel & evidence + figures
    check_panel_and_evidence(296, 36, 172, args.builder)
    for fig in ("roman_iberia_summary.png", "roman_iberia_summary.pdf"):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Study 32 (32_roman_iberia) verification PASSED.")


if __name__ == "__main__":
    main()
