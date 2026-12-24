#!/usr/bin/env python3
"""Standalone offline verifier for Study 44 (44_medieval_mediterranean).
Checks provenance digests, cohort counts (170 focal, 118 seam_anchor, 56 ref_bg),
zero duplicate identity holds, 8/8 focal + 1/1 1000 CE seam control recovery,
three unannotated-in-AADR reproducible Portuguese 12 cM kinships (Odrinhas, Torre Velha),
São Miguel de Odrinhas unique separate_1_3 trio resolution, Barç four-person two-publication
kindred, Stratonikeia distant pair, asymmetric ancestry rejections, ds.minus transversion
safeguard, 17-panel lineage outputs, extended 4,653-node trees.tsv, standalone
panel.jsonl/evidence.jsonl, and summary figures.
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
    req(header["kind"] == "panel" and header["schema"] == 1 and header["min_cm"] == "4", "Bad panel header")
    req(header["build"] == "GRCh37", "Panel build must be GRCh37")
    req(header["inputs"] == sha256(OUT / "inputs.tsv"), "Panel inputs digest mismatch")
    req(header["measurements"] == sha256(OUT / "main_leads.tsv"), "Panel measurements digest mismatch")

    people = [r for r in p_rows if r["kind"] == "person"]
    links = [r for r in p_rows if r["kind"] == "link"]
    req(len(people) == expected_people, f"panel people={len(people)} != {expected_people}")
    req(len(links) == expected_links, f"panel links={len(links)} != {expected_links}")
    pids = {r["id"] for r in people}
    req("I20571.AG" in pids and next(r for r in people if r["id"] == "I20571.AG")["review"] == "none",
        "I20571.AG jewish alignment check failed")
    for lk in links:
        req(lk["a"] in pids and lk["b"] in pids, f"Link endpoint missing: {lk}")

    ev_rows = [json.loads(l) for l in e_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    births = [r for r in ev_rows if r["kind"] == "birth"]
    arms = [r for r in ev_rows if r["kind"] == "arm"]
    req(len(births) == expected_people, f"births={len(births)} != {expected_people}")
    req(len(arms) == expected_arms, f"arms={len(arms)} != {expected_arms}")
    for b in births:
        req(b["person"] in pids and b["sex"] in {"M", "F", "?"} and int(b["early"]) <= int(b["late"]),
            f"Bad birth row {b}")
    for a in arms:
        req(set(a.keys()) == EXPECTED_ARM_KEYS and a["detection"] is None
            and a["evidence"] in VALID_ARM_EVIDENCE and a["a"] in pids and a["b"] in pids,
            f"Bad arm row {a}")

    if builder is not None:
        sys.path.insert(0, str(builder.resolve()))
        from genetic_network.model import Panel
        from genetic_network.pedigrees.search import Layer
        panel = Panel.read(p_path)
        req(len(panel.people) == expected_people and len(panel.links) == expected_links, "Panel.read mismatch")
        layer = Layer(panel, ev_rows)
        req(len(layer.births) == expected_people and len(layer.evidence) == expected_arms, "Layer check failed")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional genetic-network-discovery checkout")
    args = ap.parse_args()

    inputs = read_tsv(OUT / "inputs.tsv")
    req(len(inputs) == 5 and all(len(r["sha256"]) == 64 for r in inputs), "Bad inputs.tsv")
    check_export(OUT, read_tsv)

    people = read_tsv(OUT / "people.tsv")
    req(len(people) == 344 and len({r["master_id"] for r in people}) == 344, "Unexpected total people")
    focal = [r for r in people if r["group"] == "focal"]
    seam = [r for r in people if r["group"] == "seam_anchor"]
    ref = [r for r in people if r["group"] == "ref_bg"]
    req((len(focal), len(seam), len(ref)) == (170, 118, 56), "Group count mismatch")
    req(sum(int(r["ds_minus"]) for r in focal) == 16, "Expected 16 ds_minus focal burials")
    req(all("Canary Islands" not in r["locality"] for r in focal), "Canary Islands leak")

    ident = read_tsv(OUT / "identity.tsv")
    req(all(r["status"] != "hold" for r in ident), "Unexpected identity hold")

    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    req(set(summary) == {"main", "focal_only"}, "Missing fits in summary.tsv")
    req(int(summary["main"]["focal_triggered"]) == 14 and int(summary["main"]["focal_reproducible"]) == 11,
        "main focal counts mismatch")
    req(int(summary["main"]["focal_controls_triggered"]) == 8 and int(summary["main"]["seam_controls_triggered"]) == 1,
        "main control recovery mismatch")

    leads = {(r["a"], r["b"]): r for r in read_tsv(OUT / "main_leads.tsv")}
    for pair in (("LP114_3", "LP114_4"), ("LP114_3", "LP114_5"), ("LP111_5", "LP111_6"),
                 ("I13835", "I13837"), ("I14790", "I14791")):
        req(pair in leads and int(leads[pair]["trigger"]) == 1 and int(leads[pair]["joint"]) == 1,
            f"Missing reproducible lead {pair}")
    req(leads[("I3810", "LP115_5")]["original"] == "asymmetric" and int(leads[("I3810", "LP115_5")]["joint"]) == 0,
        "I3810 x LP115_5 asymmetric exclusion check failed")

    ds_tv = read_tsv(OUT / "ds_minus_tv_screen.tsv")
    req(all(int(r["tv_trigger"]) == 0 for r in ds_tv), "Unexpected ds_minus TV trigger")

    dist = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(float(dist[("I13835", "I13836")]["common_4way_longest_cm"]) > 25.0
        and float(dist[("I13835", "I13836")]["gk_tv_llr"]) > 40.0, "Barç I13835 x I13836 check failed")
    req(float(dist[("I13833", "I13836")]["common_4way_longest_cm"]) > 12.0, "Barç I13833 x I13836 check failed")
    req(float(dist[("I20145", "I20147")]["gk_tv_llr"]) > 20.0, "Stratonikeia I20145 x I20147 check failed")
    req(float(dist[("I20328", "MA2195")]["common_4way_longest_cm"]) == 0.0, "Kalehöyük rejection check failed")

    trios = read_tsv(OUT / "trios.tsv")
    odr = [r for r in trios if r["members"] == "LP114_3,LP114_4,LP114_5"]
    req(len(odr) == 2 and all(r["top_templates"] == "LP114_3:separate_1_3" and int(r["n_within_2ll"]) == 1 for r in odr),
        "Odrinhas separate_1_3 trio check failed")

    trees = read_tsv(OUT / "trees.tsv")
    req(len(trees) == 4653, f"Expected 4653 extended tree nodes, got {len(trees)}")
    lin = read_tsv(OUT / "lineage_matches.tsv")
    req(any(r["focal_id"] == "I12644.AG" and r["net_person"] == "ROQ2" and r["match_type"] == "exact" for r in lin),
        "Expected Valencia I12644.AG -> ROQ2 U4a2 lineage match")

    check_panel_and_evidence(170, 11, 11, args.builder)

    for ext in ("png", "pdf"):
        fp = HERE / "figures" / f"study44_medieval_mediterranean.{ext}"
        req(fp.exists() and fp.stat().st_size > 20000, f"Missing or tiny figure {fp}")

    print("Study 44 (44_medieval_mediterranean) offline verification PASSED.")


if __name__ == "__main__":
    main()
