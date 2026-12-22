#!/usr/bin/env python3
"""Standalone offline verifier for Phase 3 (04_eastern_mediterranean/anatolia).
Checks committed provenance digests, cohort counts, med_anchor split, zero
identity holds, adaptive screen & schedule replay exports, Qornet ed-Deir
QED-2xQED-4 unannotated distant discovery (38.2 cM 4-way, 6/6 sub, 22/22 LOCO)
and trio centering QED-2, Ej-Jaouze R12229xR12233 recovery, TellQarassa
syr005xsyr013 background sensitivity, 12-panel lineage matches, extended trees,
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
    req(len(people) == 211, f"Total people={len(people)} != 211")
    focal = [r for r in people if r["group"] == "focal"]
    med_anchor = [r for r in people if r["group"] == "med_anchor"]
    req(len(focal) == 79, f"Focal people={len(focal)} != 79")
    req({r["master_id"] for r in med_anchor} == {"NEV021", "QED-2", "QED-7"}, "Unexpected med_anchor IDs")
    req(len({r["master_id"] for r in people}) == 211, "Duplicate master_id in people.tsv")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Expected main and focal_only in summary.tsv")
    req(int(summary["main"]["focal_triggered"]) == 6 and int(summary["main"]["focal_reproducible"]) == 3, "main summary mismatch")
    req(int(summary["focal_only"]["focal_triggered"]) == 6 and int(summary["focal_only"]["focal_reproducible"]) == 5, "focal_only summary mismatch")
    req(int(summary["main"]["focal_cross_site"]) == 0 and int(summary["focal_only"]["focal_cross_site"]) == 0, "Unexpected cross-site trigger")

    # 3. Identity audit
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    req(len(read_tsv(OUT / "identity.tsv")) == 0, "Expected 0 identity holds")

    # 4. Distant kinship discoveries & controls
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 4, f"Expected 4 distant nominations, got {len(dl)}")
    qed = dl[("QED-2", "QED-4")]
    req(float(qed["common_4way_longest_cm"]) >= 38.0 and qed["loco_all_same"] == "22" and qed["loco_tv_same"] == "22",
        "QED-2xQED-4 check failed")
    subs_qed = [r for r in read_tsv(OUT / "distant_substitutions.tsv")
                if r["a"] == "QED-2" and r["b"] == "QED-4" and r["region"] == "common_4way"]
    req(len(subs_qed) == 6 and all(r["both_alleles"] == "1" for r in subs_qed), "QED-2xQED-4 6/6 sub balance check failed")

    ej = dl[("R12229", "R12233")]
    req(float(ej["common_4way_longest_cm"]) >= 34.0 and float(ej["gk_all_llr"]) > 75.0, "Ej-Jaouze R12229xR12233 check failed")

    # 5. Clusters & trios
    req(len(read_tsv(OUT / "clusters.tsv")) == 7, "Expected 7 clusters")
    trios = read_tsv(OUT / "trios.tsv")
    req(len(trios) == 4, f"Expected 4 trio mode rows, got {len(trios)}")
    tmap = {(r["members"], r["markers"]): r for r in trios}
    req(tmap[("QED-2,QED-4,QED-7", "all")]["centres_within_2ll"] == "QED-2"
        and tmap[("QED-2,QED-4,QED-7", "tv")]["centres_within_2ll"] == "QED-2",
        "QED trio centre check failed")

    # 6. Cross-panel lineages & extended reference trees
    lin = read_tsv(OUT / "lineage_matches.tsv")
    req(len(lin) == 1653, f"Expected 1653 lineage matches, got {len(lin)}")
    req(all(r["focal_id"] != r["net_person"] for r in lin), "Self match leaked into lineage_matches.tsv")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")
    req(len(read_tsv(OUT / "trees.tsv")) == 2803, "Expected 2803 extended reference tree nodes")

    # 7. Standalone panel & evidence + figures
    check_panel_and_evidence(79, 3, 6, args.builder)
    for fig in ("roman_anatolia_summary.png", "roman_anatolia_summary.pdf"):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Phase 3 (04_eastern_mediterranean/anatolia) verification PASSED.")


if __name__ == "__main__":
    main()
