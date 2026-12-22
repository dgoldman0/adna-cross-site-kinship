#!/usr/bin/env python3
"""Standalone offline verifier for Study 34 (34_roman_italy).
Checks committed provenance digests, cohort counts, zero identity holds,
adaptive screen & schedule replay exports, 24/25 archive control recovery,
Sant'Imbenia and Collegno 4-way distant extensions, unordered 152-history
trios, 10-panel lineage matches, extended reference trees, standalone
panel.jsonl/evidence.jsonl conformance, and figures without requiring
genotype archives on disk.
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
    req(len(people) == 265, f"Total people={len(people)} != 265")
    focal = [r for r in people if r["group"] == "focal"]
    med_anchor = [r for r in people if r["group"] == "med_anchor"]
    gaul = [r for r in people if r["group"] == "ref_gaul"]
    req(len(focal) == 187, f"Focal people={len(focal)} != 187")
    req({r["master_id"] for r in med_anchor} == {"R68", "VEN015"}, "Unexpected med_anchor IDs")
    req(len(gaul) == 36, f"Gaul bridge={len(gaul)} != 36")
    req(len({r["master_id"] for r in people}) == 265, "Duplicate master_id in people.tsv")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Expected main and focal_only in summary.tsv")
    req(int(summary["main"]["focal_triggered"]) == 25, "main focal_triggered != 25")
    req(int(summary["main"]["focal_reproducible"]) == 23, "main focal_reproducible != 23")
    req(int(summary["main"]["focal_cross_site"]) == 0, "main focal_cross_site != 0")
    req(int(summary["main"]["focal_controls_triggered"]) == 24, "main focal_controls_triggered != 24")
    req(int(summary["focal_only"]["focal_triggered"]) == 26, "focal_only focal_triggered != 26")
    req(int(summary["focal_only"]["focal_reproducible"]) == 22, "focal_only focal_reproducible != 22")

    # 3. Identity audit
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    req(len(id_rows) == 0, f"Expected 0 identity holds/close_usable, got {len(id_rows)}")

    # 4. Key adaptive leads & ref/alt gate check
    ml = {(r["a"], r["b"]): r for r in read_tsv(OUT / "main_leads.tsv") if r["pair_role"] == "focal"}
    req(ml[("CL93", "CL97")]["trigger"] == "1" and ml[("CL93", "CL97")]["recorded"] == "-", "CL93xCL97 trigger check failed")
    mw = {(r["a"], r["b"]): r for r in read_tsv(OUT / "main_windows.tsv") if r["pair_role"] == "focal"}
    req(mw[("CL93", "CL97")]["both_alleles_excess"] == "0", "CL93xCL97 ref/alt gate check failed")
    req(ml[("CL145", "CL92")]["trigger"] == "0" and ml[("CL145", "CL92")]["recorded"] == "2.5d", "CL145xCL92 sub-threshold ctrl check failed")

    # 5. Scoped distant kinship & unordered trios
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 15, f"Expected 15 distant nominations, got {len(dl)}")
    for pk, min_cm in (
        (("R11833", "R11834"), 40.0),
        (("CL145", "CL92"), 25.0),
        (("CL145", "CL84"), 20.0),
        (("CL145", "CL83"), 12.0),
        (("CL83", "CL93"), 12.0),
    ):
        req(float(dl[pk]["common_4way_longest_cm"]) >= min_cm, f"4-way span check failed for {pk}")
    req(dl[("R11833", "R11834")]["loco_all_same"] == "22" and dl[("R11833", "R11834")]["loco_tv_same"] == "22", "Sant'Imbenia LOCO check failed")
    req(dl[("CL145", "CL84")]["loco_all_same"] == "22" and dl[("CL145", "CL84")]["loco_tv_same"] == "22", "CL145xCL84 LOCO check failed")

    req(len(read_tsv(OUT / "clusters.tsv")) == 7, "Expected 7 clusters")
    trios = read_tsv(OUT / "trios.tsv")
    req(len(trios) == 16, f"Expected 16 trio mode rows, got {len(trios)}")
    req(len(read_tsv(OUT / "trio_centres.tsv")) == 48, "Expected 48 trio centre rows")
    tmap = {(r["members"], r["markers"]): r for r in trios}
    req(tmap[("R11833,R11834,R11836", "tv")]["centres_within_2ll"] == "R11836", "Sant'Imbenia trio centre check failed")
    req(tmap[("CL47,CL53,CL57", "tv")]["centres_within_2ll"] == "CL53", "Collegno C02 trio centre check failed")
    req(tmap[("CL145,CL84,CL87", "tv")]["top_templates"] == "CL84:separate_3_1", "CL84 separate parental-copy check failed")

    # 6. Cross-panel lineages & extended reference trees
    lin = read_tsv(OUT / "lineage_matches.tsv")
    req(len(lin) == 4370, f"Expected 4370 lineage matches, got {len(lin)}")
    req(all(r["focal_id"] != r["net_person"] for r in lin), "Self match leaked into lineage_matches.tsv")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")
    req(len(read_tsv(OUT / "trees.tsv")) == 2601, "Expected 2601 extended reference tree nodes")

    # 7. Standalone panel & evidence + figures
    check_panel_and_evidence(187, 22, 25, args.builder)
    for fig in ("roman_italy_summary.png", "roman_italy_summary.pdf"):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Study 34 (34_roman_italy) verification PASSED.")


if __name__ == "__main__":
    main()
