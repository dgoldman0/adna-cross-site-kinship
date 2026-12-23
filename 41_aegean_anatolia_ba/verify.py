#!/usr/bin/env python3
"""Standalone offline verifier for Study 41 (41_aegean_anatolia_ba).
Checks committed provenance digests, cohort counts, med_anchor and punic_anchor
splits, zero identity holds, adaptive screen and schedule-replay exports,
five unannotated reproducible focal triggers (Mygdalia, Koukounaries, Harmanören,
Lasithi), three-publication Lasithi kindred, Mygdalia two-sided bridge trio,
Oylum Höyük parent-siblings trio, 15-panel lineage outputs, extended reference
trees, standalone panel.jsonl/evidence.jsonl, and summary figures.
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
    req(len(inputs) == 5, f"Expected 5 input entries, got {len(inputs)}")
    req(all(len(r["sha256"]) == 64 and r["public_source_accession"] for r in inputs), "Bad inputs.tsv row")
    check_export(OUT, read_tsv)

    # 2. Cohort & summary counts
    people = read_tsv(OUT / "people.tsv")
    req(len(people) == 316, f"Total people={len(people)} != 316")
    focal = [r for r in people if r["group"] == "focal"]
    med_anchor = [r for r in people if r["group"] == "med_anchor"]
    punic_anchor = [r for r in people if r["group"] == "punic_anchor"]
    req(len(focal) == 203, f"Focal people={len(focal)} != 203")
    req(len(med_anchor) == 72, f"med_anchor={len(med_anchor)} != 72")
    req({r["master_id"] for r in punic_anchor} == {"TIR008"}, "Unexpected punic_anchor IDs")
    req(len({r["master_id"] for r in people}) == 316, "Duplicate master_id in people.tsv")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Expected main and focal_only in summary.tsv")
    req(int(summary["main"]["focal_triggered"]) == 35 and int(summary["main"]["focal_reproducible"]) == 31, "main summary mismatch")
    req(int(summary["focal_only"]["focal_triggered"]) == 37 and int(summary["focal_only"]["focal_reproducible"]) == 31, "focal_only summary mismatch")
    req(int(summary["main"]["focal_cross_site"]) == 0 and int(summary["focal_only"]["focal_cross_site"]) == 0, "Unexpected cross-site trigger")

    # 3. Identity audit (zero holds)
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    req(len(id_rows) == 0, f"Expected 0 identity holds, got {len(id_rows)}")

    # 4. Five unannotated reproducible focal triggers
    leads = {(r["a"], r["b"]): r for r in read_tsv(OUT / "main_leads.tsv")}
    for pair in [
        ("MYG004", "MYG005"),
        ("KUK001", "KUK005"),
        ("MYG003", "MYG005"),
        ("I2495", "I2683"),
        ("HGC017-023-029", "HGC033"),
    ]:
        r = leads[pair]
        req(r["recorded"] == "-" and r["trigger"] == "1" and r["joint"] == "1" and int(r["priority_votes_fwd"]) >= 19,
            f"Unannotated trigger check failed for {pair}")

    # 5. Distant kinship discoveries (Lasithi 3-pub, Baq'ah seam, Tatika controls)
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 31, f"Expected 31 distant nominations, got {len(dl)}")
    subs = read_tsv(OUT / "distant_substitutions.tsv")
    def sub_bal(a, b, reg):
        rows = [r for r in subs if r["a"] == a and r["b"] == b and r["region"] == reg]
        return len(rows), sum(1 for r in rows if r["both_alleles"] == "1")

    req(float(dl[("HGC011", "I0073")]["common_4way_longest_cm"]) >= 50.0 and dl[("HGC011", "I0073")]["cross_pub"] == "1"
        and sub_bal("HGC011", "I0073", "common_4way") == (6, 6), "Lasithi HGC011 x I0073 check failed")
    req(float(dl[("HGC017-023-029", "I0070")]["common_4way_longest_cm"]) >= 68.0 and dl[("HGC017-023-029", "I0070")]["cross_pub"] == "1",
        "Lasithi HGC017 x I0070 check failed")
    req(float(dl[("HGC033", "I0071")]["common_4way_longest_cm"]) >= 35.0 and sub_bal("HGC033", "I0071", "common_4way") == (6, 6),
        "Lasithi HGC033 x I0071 check failed")
    req(float(dl[("I3987", "I6460")]["common_4way_longest_cm"]) >= 100.0 and dl[("I3987", "I6460")]["cross_pub"] == "1",
        "Baq'ah I3987 x I6460 check failed")
    req(float(dl[("I4481", "I4619")]["common_4way_longest_cm"]) >= 40.0 and float(dl[("I4478", "I4619")]["common_4way_longest_cm"]) >= 20.0,
        "Tatika distant control recovery failed")

    # 6. Key unordered trios
    trios = {(r["members"], r["markers"]): r for r in read_tsv(OUT / "trios.tsv")}
    t_myg = trios[("MYG003,MYG004,MYG005", "tv")]
    req(t_myg["top_templates"] == "MYG005:separate_3_3" and int(t_myg["n_within_2ll"]) == 1 and float(t_myg["gain_over_single_pair"]) > 50.0,
        "Mygdalia two-sided trio check failed")
    t_oyl = trios[("I14782,I14784,I14789", "tv")]
    req(t_oyl["top_templates"] == "I14782:parent_siblings" and int(t_oyl["n_within_2ll"]) == 1 and float(t_oyl["gain_over_single_pair"]) > 700.0,
        "Oylum Höyük trio check failed")

    # 7. Cross-panel lineages & trees
    lm = read_tsv(OUT / "lineage_matches.tsv")
    req(len(lm) == 2147, f"lineage_matches={len(lm)} != 2147")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage_inputs rows")
    req(len(read_tsv(OUT / "trees.tsv")) == 3989, "Expected 3989 reference tree nodes")

    # 8. Portable panel, evidence & figures
    check_panel_and_evidence(203, 30, 42, args.builder)
    for ext in ("png", "pdf"):
        fp = HERE / "figures" / f"aegean_anatolia_ba_summary.{ext}"
        req(fp.exists() and fp.stat().st_size > 15000, f"Missing or tiny figure {fp}")

    print("Study 41 (41_aegean_anatolia_ba) offline verification PASSED.")


if __name__ == "__main__":
    main()
