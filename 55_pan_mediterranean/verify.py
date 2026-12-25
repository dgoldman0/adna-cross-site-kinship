#!/usr/bin/env python3
"""Standalone offline verifier for Study 55 (55_pan_mediterranean)."""
from __future__ import annotations

import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

REQUIRED_OUTPUTS = [
    "inputs.tsv",
    "cohort_manifest.tsv",
    "screen_summary.tsv",
    "stability_summary.tsv",
    "validation.tsv",
    "agreement.tsv",
    "consensus.tsv",
    "nodes.tsv",
    "iterations.tsv",
    "leaf_summary.tsv",
    "within_site_baselines.tsv",
    "single_panel_comparison.tsv",
    "triggers.tsv",
    "stage2_audit.tsv",
    "pedigree_arms_audit.tsv",
    "lineage_summary.tsv",
    "dual_exact_lineages.tsv",
    "evidence_layer.jsonl",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def main() -> int:
    errors: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            errors.append(msg)

    # 1. Required files and figures
    for fn in REQUIRED_OUTPUTS:
        check((OUT / fn).is_file(), f"Missing output: {fn}")
    for fn in ("study55_pan_mediterranean.png", "study55_pan_mediterranean.pdf"):
        check((FIG / fn).is_file() and (FIG / fn).stat().st_size > 10_000, f"Missing or tiny figure: {fn}")
    check((HERE / "DESIGN.md").is_file(), "Missing DESIGN.md")
    check((HERE / "cohort_spec.json").is_file(), "Missing cohort_spec.json")
    check((HERE / "README.md").is_file(), "Missing README.md")

    if errors:
        for e in errors:
            print("FAIL:", e, file=sys.stderr)
        return 1

    # 2. Cohort spec and manifest digest consistency
    spec = json.loads((HERE / "cohort_spec.json").read_text(encoding="utf-8"))
    check(spec.get("cohort_schema") == 1, "cohort_spec.json must have cohort_schema == 1")
    check(spec.get("name") == "pan_mediterranean_historical", "Unexpected cohort name")
    check(len(spec.get("roles", [])) == 2, "Expected 2 roles (focal + anchor)")
    inputs = read_tsv(OUT / "inputs.tsv")
    spec_row = [r for r in inputs if r["artifact"] == "55_pan_mediterranean/cohort_spec.json"]
    check(len(spec_row) == 1 and spec_row[0]["sha256"] == file_sha256(HERE / "cohort_spec.json"), "cohort_spec.json SHA-256 mismatch in inputs.tsv")

    # 3. Screen and stability summary counts
    sc_sum = read_tsv(OUT / "screen_summary.tsv")[0]
    check(int(sc_sum["people"]) == 1606, f"Expected 1606 people, got {sc_sum['people']}")
    check(int(sc_sum["pairs"]) == 1288815, f"Expected 1288815 pairs, got {sc_sum['pairs']}")
    check(int(sc_sum["scored"]) == 1278623, f"Expected 1278623 scored, got {sc_sum['scored']}")
    check(int(sc_sum["few_peers"]) == 0, "Expected 0 few_peers")
    check(int(sc_sum["unstable_prediction"]) == 0, "Expected 0 unstable_prediction")
    check(int(sc_sum["triggers"]) == 214, f"Expected 214 triggers, got {sc_sum['triggers']}")
    check(int(sc_sum["check_identity"]) == 0, "Expected 0 built-in check_identity")

    st_sum = read_tsv(OUT / "stability_summary.tsv")[0]
    check(int(st_sum["flags"]) == 208, f"Expected 208 stability flags, got {st_sum['flags']}")
    check(int(st_sum["screen_priority_votes_11"]) == 177, f"Expected 177 stable pairs, got {st_sum['screen_priority_votes_11']}")

    # 4. Triggers table consistency
    trigs = read_tsv(OUT / "triggers.tsv")
    check(len(trigs) == 214, f"triggers.tsv row count {len(trigs)} != 214")
    xpan_trigs = [r for r in trigs if r["cross_panel"] == "1"]
    check(len(xpan_trigs) == 3, f"Expected 3 cross-panel triggers, got {len(xpan_trigs)}")
    check(all(r["same_site"] == "1" and r["priority_votes"] == "20" for r in xpan_trigs), "All 3 cross-panel triggers must be 20/20 same-site seams")
    holds = [r for r in trigs if r["is_reviewed_hold"] == "1"]
    check(len(holds) == 4, f"Expected 4 reviewed holds in triggers.tsv, got {len(holds)}")
    check(all(r["stability_evidence"] == "stable" for r in holds), "All 4 holds expected stable under Pan-Med")
    glinks_in_trigs = [r for r in trigs if r["in_graph_links"] == "1"]
    check(len(glinks_in_trigs) == 146, f"Expected 146 graph links in triggers, got {len(glinks_in_trigs)}")
    check(sum(1 for r in glinks_in_trigs if r["stability_evidence"] == "stable") == 145, "Expected 145/146 graph links stable")

    # 5. Single-panel comparison
    comp = {r["panel"]: r for r in read_tsv(OUT / "single_panel_comparison.tsv")}
    tot = comp["TOTAL_7_REGIONAL"]
    check(int(tot["sp_triggers"]) == 172 and int(tot["pm_triggers_recovered"]) == 171 and int(tot["sp_triggers_lost"]) == 1, "Unexpected 7-regional trigger recovery")
    check(int(tot["sp_stable"]) == 145 and int(tot["pm_stable_recovered"]) == 144 and int(tot["sp_stable_lost"]) == 1, "Unexpected 7-regional stable recovery")
    check(int(tot["pm_gained_triggers"]) == 25 and int(tot["pm_gained_stable"]) == 18, "Unexpected 7-regional gains")

    # 6. Within-site baselines
    bases = {r["site"]: r for r in read_tsv(OUT / "within_site_baselines.tsv")}
    check(len(bases) == 8, f"Expected 8 benchmark sites, got {len(bases)}")
    check(float(bases["Lasithi"]["median"]) < 0.99 and float(bases["Baq'ah"]["median"]) > 0.99, "Unexpected Lasithi vs Baq'ah baseline medians")

    # 7. Stage-2 audit & Aegean sensitivity
    s2 = read_tsv(OUT / "stage2_audit.tsv")
    check(len(s2) == 42, f"Expected 42 Stage-2 audited pairs, got {len(s2)}")
    xnull = [r for r in s2 if r["category"] in ("cross_panel_relaxed", "within_relaxed_diff_site")]
    check(len(xnull) == 11 and all(float(r["total_4way_cm"]) == 0.0 for r in xnull), "All 11 relaxed cross-panel/cross-site pairs must have 0.0 cM 4-way IBD")
    aeg = [r for r in s2 if r["aegean_4way_cm"] != ""]
    check(len(aeg) == 5, f"Expected 5 Aegean-peer sensitivity rows, got {len(aeg)}")
    aeg_pos = [r for r in aeg if float(r["aegean_4way_cm"]) >= 12.0]
    aeg_zero = [r for r in aeg if float(r["aegean_4way_cm"]) == 0.0]
    check(len(aeg_pos) == 3 and len(aeg_zero) == 2, f"Expected 3 holding / 2 collapsing Lasithi pairs, got {len(aeg_pos)}/{len(aeg_zero)}")

    # 8. Lineage summary & dual-exact pairs
    lsum = read_tsv(OUT / "lineage_summary.tsv")
    tot_lin = sum(int(r["exact_total"]) for r in lsum)
    xpan_lin = sum(int(r["exact_total"]) for r in lsum if r["cross_panel"] == "1")
    check(tot_lin == 1404 and xpan_lin == 607, f"Unexpected lineage totals: {tot_lin} / {xpan_lin}")
    duals = read_tsv(OUT / "dual_exact_lineages.tsv")
    check(len(duals) == 4, f"Expected 4 dual-exact lineage pairs, got {len(duals)}")
    unlinked_duals = [r for r in duals if r["in_graph_links"] == "0"]
    check(len(unlinked_duals) == 3 and all(float(r["ak_z"]) < 1.5 for r in unlinked_duals), "All 3 unlinked dual-exact pairs must be unrelated autosomally")

    # 8b. Portable canonical-registry-v1 evidence_layer.jsonl contract
    ev_lines = [json.loads(line) for line in (OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    check(len(ev_lines) > 1, "evidence_layer.jsonl is empty")
    hdr = ev_lines[0]
    check(
        hdr.get("kind") == "evidence_layer"
        and hdr.get("schema") == 1
        and hdr.get("build") == "GRCh37"
        and hdr.get("map_id") == "grch37_1240k_std"
        and hdr.get("min_cm") == "4",
        f"Invalid evidence_layer.jsonl header: {hdr}",
    )
    pchecks = [r for r in ev_lines[1:] if r.get("kind") == "person_check"]
    elinks = [r for r in ev_lines[1:] if r.get("kind") == "link"]
    earms = [r for r in ev_lines[1:] if r.get("kind") == "arm"]
    check(len(pchecks) == 37 and len(elinks) == 20 and len(earms) == 16,
          f"Unexpected evidence_layer counts: person_check={len(pchecks)}, link={len(elinks)}, arm={len(earms)}")
    check(len(ev_lines) == 1 + len(pchecks) + len(elinks) + len(earms), "Unknown record kinds in evidence_layer.jsonl")
    checked_ids = {r["id"] for r in pchecks}
    # Legacy-map endpoints I3703.AG / I3707.AG must never carry grch37_1240k_std links
    for lk in elinks:
        check({lk["a"], lk["b"]} <= checked_ids, f"Link endpoints missing person_check: {lk}")
        check("I3703.AG" not in (lk["a"], lk["b"]) and "I3707.AG" not in (lk["a"], lk["b"]),
              f"Legacy-map conflict in link: {lk}")
        c, sbp, ebp, scm, ecm = lk["span"]
        check(1 <= int(c) <= 22 and int(sbp) < int(ebp) and Decimal(str(ecm)) - Decimal(str(scm)) >= Decimal("12"), f"Invalid span: {lk}")
    # Arm-only legacy-map pair I3703.AG x I6567.AG and conservative leads present
    arm_pairs = {tuple(sorted((r["a"], r["b"]))) for r in earms}
    check(("I3703.AG", "I6567.AG") in arm_pairs, "Missing arm-only Baq'ah pair I3703.AG x I6567.AG")
    check(("HGC005.AG", "HGC011.AG") in arm_pairs and ("syr005.SG", "syr013.SG") in arm_pairs, "Missing conservative lead arms")
    # Zero reviewed holds emitted as links
    hold_pairs = {tuple(sorted((r["a"], r["b"]))) for r in holds}
    link_pairs = {tuple(sorted((r["a"], r["b"]))) for r in elinks}
    check(not (hold_pairs & link_pairs), f"evidence_layer.jsonl link crosses held pair: {hold_pairs & link_pairs}")

    # 9. Public-data boundary: no private paths leaked in tracked text/TSVs
    banned = (
        "/media/" + "projectspace/" + "dna-analysis",
        "/media/" + "projectspace/" + "jewish-genetics",
        "/home/" + "kir/",
    )
    for p in list(HERE.glob("*.md")) + list(HERE.glob("*.py")) + list(HERE.glob("*.json")) + list(OUT.glob("*.tsv")) + list(OUT.glob("*.jsonl")):
        txt = p.read_text(encoding="utf-8")
        for b in banned:
            check(b not in txt, f"Private path {b!r} found in {p.name}")

    if errors:
        for e in errors:
            print("FAIL:", e, file=sys.stderr)
        return 1
    print("OK: Study 55 (55_pan_mediterranean) passed all offline verification checks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
