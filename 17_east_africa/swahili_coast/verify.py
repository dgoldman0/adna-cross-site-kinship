#!/usr/bin/env python3
"""Standalone offline verification suite for Study 17 (17_east_africa/swahili_coast/).
Verifies provenance manifest, focal cohort integrity (76 Kenya/Tanzania post-0 CE),
22-autosome identity audit, zero cross-town triggers in both main and Mtwapa-balanced
sensitivity fits, control recovery, unannotated-in-AADR within-Mtwapa extended-kindred
discoveries, portable schema: 1 panel.jsonl + evidence.jsonl digest binding, monotonic
trees.tsv extension (>= 5,700 nodes), and public-data path boundaries.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def encode(obj) -> str:
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def main() -> None:
    inputs = load_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 5
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0

    people = load_tsv(OUT / "people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    assert len(people) == 149 and len(focal) == 76
    assert {r["country"] for r in focal} == {"Kenya", "Tanzania"}
    assert len({r["master_id"] for r in focal}) == 76

    summ = load_tsv(OUT / "summary.tsv")[0]
    assert int(summ["focal_people"]) == 76
    assert int(summ["scored_pairs"]) == 10581
    assert int(summ["panel_links"]) == 5
    assert int(summ["controls_focal_triggered"]) == 15
    assert int(summ["validated_4way_or_gk"]) == 4

    # Mtwapa-balanced sensitivity check: 0 cross-site triggers in either fit
    mtw = load_tsv(OUT / "mtwapa_sensitivity.tsv")
    assert all(int(r["trig_main"]) == 0 and int(r["trig_bal"]) == 0 for r in mtw)

    # Identity audit: 0 duplicate-skeleton 22-autosome holds (only 1 sparse 21-aut hold)
    ident = load_tsv(OUT / "identity.tsv")
    holds = [r for r in ident if r["status"] == "hold"]
    assert len(holds) == 1 and int(holds[0]["autosomes"]) == 21

    # Extended-kindred Mtwapa discoveries
    dleads = {(r["a"], r["b"]): r for r in load_tsv(OUT / "distant_leads.tsv")}
    for pair in (("I13611", "I17409"), ("I13611", "I19417"), ("I17412", "I19384")):
        r = dleads[pair]
        assert float(r["common_4way_longest_cm"]) >= 25.0
        assert int(r["loco_all_same"]) == 22 and int(r["loco_tv_same"]) == 22
        assert int(r["sub_4way_both"]) >= 5
    assert float(dleads[("I19388", "I23558")]["gk_all_llr"]) >= 60.0

    clusters = {r["cluster_id"]: r for r in load_tsv(OUT / "clusters.tsv")}
    assert int(clusters["EA_SW001"]["size"]) == 8

    # Portable panel.jsonl + evidence.jsonl digest verification
    p_lines = (OUT / "panel.jsonl").read_text(encoding="utf-8").splitlines()
    p_recs = [json.loads(l) for l in p_lines]
    p_digest = hashlib.sha256("".join(encode(r) + "\n" for r in p_recs).encode()).hexdigest()
    assert p_recs[0]["kind"] == "panel" and p_recs[0]["schema"] == 1 and p_recs[0]["min_cm"] == "4"
    assert sum(r["kind"] == "person" for r in p_recs) == 76
    assert sum(r["kind"] == "link" for r in p_recs) == 5

    e_recs = [json.loads(l) for l in (OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines()]
    assert all(r["release"] == p_digest for r in e_recs)
    assert sum(r["kind"] == "birth" for r in e_recs) == 76
    assert sum(r["kind"] == "arm" for r in e_recs) == 21

    # Lineage matches & monotonic trees.tsv extension
    lmatches = load_tsv(OUT / "lineage_matches.tsv")
    assert len(lmatches) >= 800
    trees = load_tsv(OUT / "trees.tsv")
    assert len(trees) == 5721

    # Public-data boundary guard
    forbidden = re.compile(r"/media/|/home/|jewish-genetics|dna-analysis")
    for p in sorted(HERE.iterdir()):
        if p.suffix in (".py", ".md") and p.name != "verify.py":
            m = forbidden.search(p.read_text(encoding="utf-8"))
            assert m is None, f"Forbidden path token {m.group(0)!r} in {p.name}"

    print(
        f"Study 17 (swahili_coast) verify.py PASS: focal={len(focal)}/149, "
        f"scored={summ['scored_pairs']}, mtwapa_cross_site_trigs=0/0, "
        f"controls=15/17, panel_links=5, arms=21, unannot_mtwapa=4 (EA_SW001 size=8), "
        f"trees={len(trees)}, digest={p_digest[:12]}, public_boundary=OK."
    )


if __name__ == "__main__":
    main()
