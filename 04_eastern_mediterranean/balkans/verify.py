#!/usr/bin/env python3
"""Standalone offline verifier for Phase 2 (04_eastern_mediterranean/balkans).
Checks committed provenance digests, cohort counts, anchor splits, zero identity
holds, adaptive screen & schedule replay exports, 10/10 pre-registered Croatian
cross-settlement nulls, Sviloš-Kruševlje R6693xR6701 3-chromosome 4th-degree
discovery, Hvar-Radošević I33810xI33888 closure & two-sided hub trio, ASZK-1
Steppe background separation, 11-panel lineage matches, extended reference trees,
standalone panel.jsonl/evidence.jsonl conformance, and summary figures.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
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
    req(len(people) == 231, f"Total people={len(people)} != 231")
    focal = [r for r in people if r["group"] == "focal"]
    med_anchor = [r for r in people if r["group"] == "med_anchor"]
    jw_anchor = [r for r in people if r["group"] == "jewish_anchor"]
    req(len(focal) == 186, f"Focal people={len(focal)} != 186")
    req({r["master_id"] for r in med_anchor} == {"I26709", "I26753"}, "Unexpected med_anchor IDs")
    req({r["master_id"] for r in jw_anchor} == {"I33809", "I33893", "ASZK-1"}, "Unexpected jewish_anchor IDs")
    req(len({r["master_id"] for r in people}) == 231, "Duplicate master_id in people.tsv")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Expected main and focal_only in summary.tsv")
    for fn in ("main", "focal_only"):
        req(int(summary[fn]["focal_triggered"]) == 13, f"{fn} focal_triggered != 13")
        req(int(summary[fn]["focal_reproducible"]) == 12, f"{fn} focal_reproducible != 12")
        req(int(summary[fn]["focal_cross_site"]) == 0, f"{fn} focal_cross_site != 0")
        req(int(summary[fn]["focal_controls_triggered"]) == 13, f"{fn} focal_controls_triggered != 13")

    # 3. Identity audit
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    req(len(read_tsv(OUT / "identity.tsv")) == 0, "Expected 0 identity holds")

    # 4. Pre-registered Croatian cross-site benchmarks (all 10 null)
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 19, f"Expected 19 distant nominations, got {len(dl)}")
    prereg = [r for r in dl.values() if r["prereg_nom"] == "1"]
    req(len(prereg) == 10, f"Expected 10 pre-registered Croatian targets, got {len(prereg)}")
    for r in prereg:
        req(float(r["common_4way_longest_cm"]) == 0.0 and r["gk_all_best"] == "unrelated" and r["gk_tv_best"] == "unrelated",
            f"Pre-registered Croatian target check failed: {r['a']}x{r['b']}")

    # 5. Positive distant discoveries & controls
    sv = dl[("R6693", "R6701")]
    req(float(sv["common_4way_longest_cm"]) >= 35.0 and sv["loco_all_same"] == "22" and sv["loco_tv_same"] == "22",
        "Sviloš-Kruševlje R6693xR6701 check failed")
    subs = [r for r in read_tsv(OUT / "distant_substitutions.tsv")
            if r["a"] == "R6693" and r["b"] == "R6701" and r["region"] == "common_4way"]
    req(len(subs) == 6 and all(r["both_alleles"] == "1" for r in subs), "Sviloš 6/6 substitution balance check failed")

    hv = dl[("I33810", "I33888")]
    req(float(hv["gk_all_llr"]) > 60.0 and float(hv["gk_tv_llr"]) > 55.0 and hv["loco_all_same"] == "22",
        "Hvar I33810xI33888 closure check failed")
    req(float(dl[("I15743", "I15744")]["common_4way_longest_cm"]) >= 70.0, "Trogir I15743xI15744 4-way check failed")
    req(float(dl[("I33885", "I33888")]["common_4way_longest_cm"]) >= 19.0, "Hvar I33885xI33888 4-way check failed")
    req(float(dl[("ASZK-1", "Vim2b")]["common_4way_longest_cm"]) == 0.0, "ASZK-1xVim2b stratification check failed")

    # 6. Clusters & unordered trios
    req(len(read_tsv(OUT / "clusters.tsv")) == 9, "Expected 9 clusters")
    trios = read_tsv(OUT / "trios.tsv")
    req(len(trios) == 20, f"Expected 20 trio mode rows, got {len(trios)}")
    tmap = {(r["members"], r["markers"]): r for r in trios}
    req(tmap[("I33808,I33886,I33888", "tv")]["top_templates"] == "I33888:separate_3_2", "Hvar hub separate_3_2 check failed")
    req(tmap[("I33808,I33810,I33888", "tv")]["top_templates"] == "I33888:separate_3_3", "Hvar hub separate_3_3 check failed")

    # 7. Cross-panel lineages & extended reference trees
    lin = read_tsv(OUT / "lineage_matches.tsv")
    req(len(lin) == 5201, f"Expected 5201 lineage matches, got {len(lin)}")
    req(all(r["focal_id"] != r["net_person"] for r in lin), "Self match leaked into lineage_matches.tsv")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")
    req(len(read_tsv(OUT / "trees.tsv")) == 2749, "Expected 2749 extended reference tree nodes")

    # 8. Standalone panel & evidence + figures
    check_panel_and_evidence(186, 12, 16, args.builder)
    for fig in ("roman_balkans_summary.png", "roman_balkans_summary.pdf"):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Phase 2 (04_eastern_mediterranean/balkans) verification PASSED.")


if __name__ == "__main__":
    main()
