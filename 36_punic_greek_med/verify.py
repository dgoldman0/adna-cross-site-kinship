#!/usr/bin/env python3
"""Standalone offline verifier for Study 36 (36_punic_greek_med).
Checks committed provenance digests, cohort counts, med_anchor and roman_anchor
splits, the Etruscan Monteriggioni identity hold (EV19 x EV7A), adaptive screen
and schedule-replay exports, three-publication Kerkouane family (I24215 x I24494/
I24193/R11780), five-person Smiljan kindred, Değirmendere and Akhziv distant
discoveries, Algeria-Villaricos cross-site null, unordered trios, 13-panel
lineage matches, extended reference trees, panel.jsonl/evidence.jsonl, and figures.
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
        req({lk["a"], lk["b"]} != {"EV19.SG", "EV7A.SG"}, "Held duplicate leaked into panel links")

    ev_rows = [json.loads(l) for l in e_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    births = [r for r in ev_rows if r["kind"] == "birth"]
    arms = [r for r in ev_rows if r["kind"] == "arm"]
    req(len(births) == expected_people, f"births={len(births)} != {expected_people}")
    req(len(arms) == expected_arms, f"arms={len(arms)} != {expected_arms}")
    holds = [a for a in arms if a["evidence"] == "hold"]
    req(len(holds) == 1 and {holds[0]["a"], holds[0]["b"]} == {"EV19.SG", "EV7A.SG"}, "Expected EV19.SG x EV7A.SG hold arm")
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
    req(len(people) == 462, f"Total people={len(people)} != 462")
    focal = [r for r in people if r["group"] == "focal"]
    med_anchor = [r for r in people if r["group"] == "med_anchor"]
    roman_anchor = [r for r in people if r["group"] == "roman_anchor"]
    req(len(focal) == 396, f"Focal people={len(focal)} != 396")
    req({r["master_id"] for r in med_anchor} == {"I2201", "I35325", "I7221"}, "Unexpected med_anchor IDs")
    req(len(roman_anchor) == 23, f"roman_anchor={len(roman_anchor)} != 23")
    req(len({r["master_id"] for r in people}) == 462, "Duplicate master_id in people.tsv")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Expected main and focal_only in summary.tsv")
    req(int(summary["main"]["focal_triggered"]) == 34 and int(summary["main"]["focal_reproducible"]) == 29, "main summary mismatch")
    req(int(summary["focal_only"]["focal_triggered"]) == 35 and int(summary["focal_only"]["focal_reproducible"]) == 30, "focal_only summary mismatch")
    req(int(summary["main"]["focal_cross_site"]) == 0 and int(summary["focal_only"]["focal_cross_site"]) == 0, "Unexpected cross-site trigger")

    # 3. Identity audit (EV19 x EV7A Monteriggioni duplicate hold)
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    req(len(id_rows) == 1 and id_rows[0]["a"] == "EV19" and id_rows[0]["b"] == "EV7A" and id_rows[0]["status"] == "hold",
        "Expected single EV19 x EV7A identity hold")

    # 4. Distant kinship discoveries & cross-site null
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 31, f"Expected 31 distant nominations, got {len(dl)}")
    subs = read_tsv(OUT / "distant_substitutions.tsv")
    def sub_bal(a, b, reg):
        rows = [r for r in subs if r["a"] == a and r["b"] == b and r["region"] == reg]
        return len(rows), sum(1 for r in rows if r["both_alleles"] == "1")

    # Three-publication Kerkouane family (Akbari 2026 x Ringbauer 2025 x Moots 2023)
    k1 = dl[("I24215", "I24494")]
    req(float(k1["common_4way_longest_cm"]) >= 88.0 and k1["cross_pub"] == "1" and sub_bal("I24215", "I24494", "common_4way") == (6, 6),
        "Kerkouane I24215 x I24494 check failed")
    k2 = dl[("I24193", "I24215")]
    req(float(k2["common_4way_longest_cm"]) >= 42.0 and k2["loco_all_same"] == "22" and sub_bal("I24193", "I24215", "common_4way") == (6, 6),
        "Kerkouane I24193 x I24215 check failed")
    k3 = dl[("I24215", "R11780")]
    req(float(k3["common_4way_longest_cm"]) >= 35.0 and k3["loco_all_same"] == "22" and k3["cross_pub"] == "1",
        "Kerkouane I24215 x R11780 check failed")

    # Five-person Smiljan kindred (Croatia)
    sm1 = dl[("I23904", "I23995")]
    req(float(sm1["common_4way_longest_cm"]) >= 36.0 and sm1["loco_all_same"] == "22" and sub_bal("I23904", "I23995", "common_4way") == (6, 6),
        "Smiljan I23904 x I23995 check failed")
    sm2 = dl[("I23995", "I23996")]
    req(float(sm2["common_4way_longest_cm"]) >= 39.0 and sm2["loco_all_same"] == "22", "Smiljan I23995 x I23996 check failed")
    sm3 = dl[("I23911", "I24639")]
    req(float(sm3["common_4way_longest_cm"]) >= 23.0 and sm3["loco_all_same"] == "22" and sub_bal("I23911", "I24639", "common_4way") == (6, 6),
        "Smiljan I23911 x I24639 check failed")

    # Değirmendere 5th member & Akhziv pair
    dg = dl[("I20224", "I20232")]
    req(float(dg["common_4way_longest_cm"]) >= 46.0 and dg["loco_all_same"] == "22" and sub_bal("I20224", "I20232", "common_4way") == (6, 6),
        "Değirmendere I20224 x I20232 check failed")
    ak = dl[("I11788", "I11794")]
    req(float(ak["common_4way_longest_cm"]) >= 57.0 and ak["loco_all_same"] == "22", "Akhziv I11788 x I11794 check failed")

    # Cross-site Algeria x Villaricos null
    xs = dl[("I12433", "I18193")]
    req(xs["xsite_nom"] == "1" and float(xs["common_4way_longest_cm"]) == 0.0 and sub_bal("I12433", "I18193", "genome") == (6, 0),
        "Algeria x Villaricos cross-site null check failed")

    # 5. Clusters & trios
    req(len(read_tsv(OUT / "clusters.tsv")) == 22, "Expected 22 clusters")
    trios = read_tsv(OUT / "trios.tsv")
    req(len(trios) == 66, f"Expected 66 trio mode rows, got {len(trios)}")
    tmap = {(r["members"], r["markers"]): r for r in trios}
    req(tmap[("I24193,I24215,I24494", "tv")]["centres_within_2ll"] == "I24494", "Kerkouane trio centre mismatch")
    req(tmap[("TAQ005,TAQ015,TAQ018", "tv")]["centres_within_2ll"] == "TAQ005", "Tarquinia roman_anchor trio centre mismatch")

    # 6. Cross-panel lineages & extended reference trees
    lin = read_tsv(OUT / "lineage_matches.tsv")
    req(len(lin) == 6588, f"Expected 6588 lineage matches, got {len(lin)}")
    req(all(r["focal_id"] != r["net_person"] for r in lin), "Self match leaked into lineage_matches.tsv")
    req(len(read_tsv(OUT / "lineage_inputs.tsv")) == 4, "Expected 4 lineage input hashes")
    req(len(read_tsv(OUT / "trees.tsv")) == 3071, "Expected 3071 extended reference tree nodes")

    # 7. Standalone panel & evidence + figures
    check_panel_and_evidence(396, 26, 44, args.builder)
    for fig in ("punic_greek_med_summary.png", "punic_greek_med_summary.pdf"):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Study 36 (36_punic_greek_med) verification PASSED.")


if __name__ == "__main__":
    main()
