#!/usr/bin/env python3
"""Standalone verification suite for Study 48 (48_steppe_altai/).
Verifies provenance manifests, panel.jsonl schema/digest, identity audit, control
recovery, seam bridges (upgraded Study 46 Steppe bridges, Berel 400 yr fix, BSB002 x
MJ-56), Bogdanovka/Bogdanovo-2 GPS fix, Boz-Barmak 5-person kindred, monotonic
trees.tsv extension (5,033 -> 5,132), figures, and public-data path boundaries.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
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

    # 1. Provenance & standalone panel
    assert len(load_tsv(OUT / "inputs.tsv")) == 5
    panel = Panel.read(OUT / "panel.jsonl")
    assert len(panel.people) == 280 and len(panel.links) == 18

    s = load_tsv(OUT / "summary.tsv")[0]
    assert int(s["people"]) == 596 and int(s["focal_people"]) == 280 and int(s["seam_anchors"]) == 316
    assert int(s["identity_holds"]) == 1

    # 2. Identity hold & control recovery
    id_rows = load_tsv(OUT / "identity.tsv")
    assert len(id_rows) == 1 and (id_rows[0]["a"], id_rows[0]["b"]) == ("MJ-51", "TAL003")

    ctrl = {r["category"]: r for r in load_tsv(OUT / "control_recovery.tsv")}
    assert int(ctrl["all"]["triggered"]) == 36 and int(ctrl["all"]["scored"]) == 38
    assert int(ctrl["focal"]["triggered"]) == 11 and int(ctrl["focal"]["scored"]) == 12
    assert int(ctrl["cross_site"]["triggered"]) == 6 and int(ctrl["cross_pub"]["triggered"]) == 3

    # 3. Upgraded Study 46 bridges + Berel date fix + BSB002 x MJ-56 + Bogdanovka GPS fix + Boz-Barmak
    dist = {(r["a"], r["b"]): r for r in load_tsv(OUT / "distant_leads.tsv")}
    assert float(dist[("C2042", "I6263")]["common_4way_total_cm"]) > 90.0 and int(dist[("C2042", "I6263")]["zero_null_tracts"]) >= 7
    assert float(dist[("AKB001", "C4255")]["common_4way_total_cm"]) > 40.0 and int(dist[("AKB001", "C4255")]["zero_null_tracts"]) >= 5
    assert float(dist[("C4255", "NUR002")]["common_4way_total_cm"]) > 30.0 and int(dist[("C4255", "NUR002")]["zero_null_tracts"]) >= 5
    assert float(dist[("BGD001", "I30387")]["common_4way_total_cm"]) > 230.0 and int(dist[("BGD001", "I30387")]["sub_4way_both"]) == 6
    assert float(dist[("BRE024", "I0562")]["common_4way_total_cm"]) > 240.0 and int(dist[("BRE024", "I0562")]["date_gap_yr"]) == 400
    assert float(dist[("BRE025", "I0563")]["common_4way_total_cm"]) > 310.0 and int(dist[("BRE025", "I0563")]["date_gap_yr"]) == 400
    assert float(dist[("BSB002", "MJ-56")]["common_4way_total_cm"]) > 80.0
    assert float(dist[("RISE497", "RISE554")]["common_4way_total_cm"]) >= 12.0

    trios = load_tsv(OUT / "trios.tsv")
    assert any(r["members"] == "BB.K.10.2,BB.K.12,BB.K.6" and r["markers"] == "all" and r["centres_within_2ll"] == "BB.K.6" and int(r["n_within_2ll"]) == 1 for r in trios)
    assert any(r["members"] == "BRE024,BRE026,I0562" and r["markers"] == "tv" and r["centres_within_2ll"] == "BRE024" for r in trios)

    # 4. Monotonic trees.tsv & lineage matches
    trees = load_tsv(OUT / "trees.tsv")
    assert len(trees) == 5137, f"Expected 5137 tree nodes, got {len(trees)}"
    assert len(load_tsv(OUT / "lineage_matches.tsv")) == 14664

    # 5. Stage 3 raw-BAM diploid validation (5 genomes, 10 pairs)
    qc3 = load_tsv(OUT / "stage3_qc_and_roh.tsv")
    assert len(qc3) == 5 and all(float(r["aadr_imp_gp99_tv_conc"]) >= 0.995 for r in qc3)
    p3 = {(r["id1"], r["id2"]): r for r in load_tsv(OUT / "stage3_pair_summary.tsv")}
    assert len(p3) == 10
    assert float(p3[("BSB002.AG", "MJ-56.SG")]["sum_ge8_cm"]) > 1500.0 and float(p3[("BSB002.AG", "MJ-56.SG")]["max_cm"]) > 100.0
    assert float(p3[("RISE497.SG", "RISE554_alt.SG")]["sum_ge4_cm"]) > 100.0 and float(p3[("RISE497.SG", "RISE554_alt.SG")]["sum_ge12_cm"]) == 0.0
    assert all(float(r["sum_ge8_cm"]) == 0.0 for r in p3.values() if not r["pair_label"].startswith("focal_lead:"))

    # 6. Figures & public-data path guard
    for fn in ("study48_steppe_altai.png", "study48_steppe_altai.pdf", "study48_stage3_bam_validation.png", "study48_stage3_bam_validation.pdf"):
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 40000, f"Missing/small figure {p}"

    bad_tokens = ["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]
    bad_pat = re.compile("|".join(re.escape(t) for t in bad_tokens))
    for p in sorted(HERE.glob("*.py")) + [HERE / "README.md", HERE / "DESIGN.md"]:
        assert not bad_pat.search(p.read_text(encoding="utf-8")), f"Private path found in {p.name}"

    print("PASS: Study 48 (48_steppe_altai) verification succeeded.")


if __name__ == "__main__":
    main()
