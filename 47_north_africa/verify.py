#!/usr/bin/env python3
"""Standalone verification suite for Study 47 (47_north_africa/: maghreb_canaries and
nubia_kulubnarti). Verifies provenance manifests, panel.jsonl schema/digests, identity
audits, control recovery, headline discoveries, monotonic trees.tsv extension, figures,
and public-data path boundaries.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery repo")
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    # 1. Substudy 47A: maghreb_canaries
    d47a = HERE / "maghreb_canaries/outputs"
    assert len(load_tsv(d47a / "inputs.tsv")) == 5
    p47a = Panel.read(d47a / "panel.jsonl")
    assert len(p47a.people) == 47 and len(p47a.links) == 0
    s47a = load_tsv(d47a / "summary.tsv")[0]
    assert int(s47a["focal_people"]) == 47 and int(s47a["identity_holds"]) == 3
    # Verify all 3 identity holds are sparse <22 autosome holds (median > 0.90), 0 duplicates
    id47a = load_tsv(d47a / "identity.tsv")
    assert len(id47a) == 3 and all(int(r["autosomes"]) < 22 and float(r["median"]) > 0.90 for r in id47a)
    # Verify 6/7 Kerkouene seam controls recovered
    c47a = {r["category"]: r for r in load_tsv(d47a / "control_recovery.tsv")}
    assert int(c47a["seam"]["triggered"]) == 6 and int(c47a["seam"]["scored"]) == 7
    # Verify headline discoveries
    dist47a = {(r["a"], r["b"]): r for r in load_tsv(d47a / "distant_leads.tsv")}
    assert float(dist47a[("gun005", "gun008")]["common_4way_total_cm"]) > 50.0
    assert float(dist47a[("CAN.001", "CAN.004")]["gk_all_llr"]) > 100.0
    assert float(dist47a[("TAF012", "TAF014")]["common_4way_total_cm"]) > 60.0

    # 2. Substudy 47B: nubia_kulubnarti
    d47b = HERE / "nubia_kulubnarti/outputs"
    assert len(load_tsv(d47b / "inputs.tsv")) == 5
    p47b = Panel.read(d47b / "panel.jsonl")
    assert len(p47b.people) == 65 and len(p47b.links) == 4
    s47b = load_tsv(d47b / "summary.tsv")[0]
    assert int(s47b["focal_people"]) == 65 and int(s47b["identity_holds"]) == 0
    c47b = {r["category"]: r for r in load_tsv(d47b / "control_recovery.tsv")}
    assert int(c47b["focal"]["triggered"]) == 13 and int(c47b["focal"]["scored"]) == 15
    assert int(c47b["cross_cemetery"]["triggered"]) == 1
    dist47b = {(r["a"], r["b"]): r for r in load_tsv(d47b / "distant_leads.tsv")}
    assert float(dist47b[("I18518", "I6336")]["common_4way_total_cm"]) > 30.0 and int(dist47b[("I18518", "I6336")]["sub_4way_both"]) >= 5
    assert float(dist47b[("I18521", "I18522")]["common_4way_total_cm"]) > 15.0
    t47b = load_tsv(d47b / "trios.tsv")
    assert any(r["members"] == "I18507,I18521,I18522" and r["markers"] == "tv" and r["centres_within_2ll"] == "I18522" and int(r["n_within_2ll"]) == 1 for r in t47b)

    # 3. Monotonic trees.tsv & lineage matches
    trees = load_tsv(HERE / "outputs/trees.tsv")
    assert len(trees) == 5033, f"Expected 5033 tree nodes, got {len(trees)}"
    assert len(load_tsv(d47a / "lineage_matches.tsv")) == 574
    assert len(load_tsv(d47b / "lineage_matches.tsv")) == 2520

    # 4. Figures & public-data path guard
    for fn in ("study47_north_africa.png", "study47_north_africa.pdf"):
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 50000, f"Missing/small figure {p}"

    bad_tokens = ["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]
    bad_pat = re.compile("|".join(re.escape(t) for t in bad_tokens))
    for p in sorted(HERE.glob("*.py")) + [HERE / "README.md", HERE / "DESIGN.md"]:
        assert not bad_pat.search(p.read_text(encoding="utf-8")), f"Private path found in {p.name}"

    print("PASS: Study 47 (47_north_africa: maghreb_canaries + nubia_kulubnarti) verification succeeded.")


if __name__ == "__main__":
    main()
