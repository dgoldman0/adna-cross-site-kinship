#!/usr/bin/env python3
"""Standalone verification suite for Study 53 (53_network_sweep_27panel)."""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
RELEASE = "7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e"


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, default=None, help="Optional path to genetic-networks repo for release SHA check")
    args = ap.parse_args()

    # 1. Check required tracked outputs & figures exist
    required = [
        OUT / "graph_summary.tsv",
        OUT / "lineage_panel_counts.tsv",
        OUT / "lineage_exact_180yr.tsv",
        OUT / "lineage_dual_exact_180yr.tsv",
        OUT / "registry_inputs.tsv",
        OUT / "control_calibration.tsv",
        OUT / "cross_panel_identity.tsv",
        OUT / "cross_panel_triggers.tsv",
        OUT / "cross_panel_validated.tsv",
        OUT / "cross_panel_tracts.tsv",
        OUT / "bundle_inputs.tsv",
        OUT / "evidence_layer.jsonl",
        HERE / "figures/study53_network_sweep_27panel.png",
        HERE / "figures/study53_network_sweep_27panel.pdf",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty: {p}"

    # 2. Part A graph & lineage invariants
    gs = load_tsv(OUT / "graph_summary.tsv")
    assert len(gs) == 1
    g = gs[0]
    assert g["release"] == RELEASE
    assert int(g["panels"]) == 27
    assert int(g["historical_people"]) == 8180
    assert int(g["historical_roots"]) == 7880
    assert int(g["linked_pairs"]) == 2379
    assert int(g["measured_segments"]) == 4982
    assert int(g["reviewed_holds"]) == 34
    assert int(g["projected_Y_people"]) == 3031
    assert int(g["projected_Y_crosswalk_people"]) == 80
    assert int(g["projected_mt_people"]) == 4834
    assert int(g["xpanel_180yr_exact_Y"]) == 2478
    assert int(g["xpanel_180yr_exact_mt"]) == 4869
    assert int(g["xpanel_180yr_dual_exact"]) == 13
    assert int(g["xpanel_180yr_exact_with_crosswalk"]) == 122
    assert int(g["xpanel_180yr_exact_new_panel"]) == 1312

    lin_exact = load_tsv(OUT / "lineage_exact_180yr.tsv")
    assert len(lin_exact) == 2478 + 4869, f"Unexpected lineage_exact rows: {len(lin_exact)}"
    dual = load_tsv(OUT / "lineage_dual_exact_180yr.tsv")
    assert len(dual) == 13
    assert any({r["a"], r["b"]} == {"Bot17.SG", "I10968.AG"} for r in dual)

    # 3. Part B calibration, duplicate guard, triggers, and Stage-2 invariants
    cal = load_tsv(OUT / "control_calibration.tsv")[0]
    assert cal["release"] == RELEASE
    assert int(cal["bundle_profiles"]) == 8173
    assert int(cal["total_pairs"]) == 8173 * 8172 // 2
    assert int(cal["cross_panel_identity_holds"]) == 0
    assert int(cal["cross_panel_identity_reviews"]) == 0
    assert int(cal["scorable_merged_links"]) == 2364
    assert int(cal["recovered_primary"]) == 2278
    assert int(cal["recovered_relaxed"]) == 2286

    x_id = load_tsv(OUT / "cross_panel_identity.tsv")
    assert len(x_id) == 0, f"Unexpected cross-panel identity rows: {len(x_id)}"

    trigs = load_tsv(OUT / "cross_panel_triggers.tsv")
    assert len(trigs) == 329
    assert not any("swahili_coast" in (r["panels_a"], r["panels_b"]) for r in trigs)

    val = load_tsv(OUT / "cross_panel_validated.tsv")
    assert len(val) == 99
    tracts = load_tsv(OUT / "cross_panel_tracts.tsv")
    assert len(tracts) == 14

    val_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in val}
    # Check key known bridges & zero-IBD separations
    assert float(val_by_pair[("ESZ001.AG", "KOT002")]["total_4way_cm"]) > 300.0
    assert int(val_by_pair[("ESZ001.AG", "KOT002")]["zero_null_tracts_tv"]) == 3
    assert float(val_by_pair[("OFU-168_MNT", "TMH-509.SG")]["pm_tv_total12"]) > 100.0
    assert val_by_pair[("Bot17.SG", "TAP003.AG")]["total_4way_cm"] == "0"
    assert val_by_pair[("Bot17.SG", "I10968.AG")]["gk_best_all"] == "unrelated"
    # Zero non-prior pairs carry any 4-way tract or zero-null tract
    non_prior_4w = [r for r in val if r["prior_record"] == "none" and float(r["total_4way_cm"]) > 0]
    assert not non_prior_4w, f"Unexpected non-prior 4-way hit: {non_prior_4w}"

    # 3b. Portable canonical-registry-v1 evidence_layer.jsonl contract
    ev_lines = [json.loads(line) for line in (OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    assert len(ev_lines) > 1
    hdr = ev_lines[0]
    assert hdr.get("kind") == "evidence_layer" and hdr.get("schema") == 1
    assert hdr.get("build") == "GRCh37" and hdr.get("map_id") == "grch37_1240k_std" and hdr.get("min_cm") == "4"
    pchecks = [r for r in ev_lines[1:] if r.get("kind") == "person_check"]
    elinks = [r for r in ev_lines[1:] if r.get("kind") == "link"]
    earms = [r for r in ev_lines[1:] if r.get("kind") == "arm"]
    assert len(pchecks) == 33 and len(elinks) == 62 and len(earms) == 27, (
        f"Unexpected evidence_layer counts: pchecks={len(pchecks)}, links={len(elinks)}, arms={len(earms)}"
    )
    assert len(ev_lines) == 1 + len(pchecks) + len(elinks) + len(earms)
    checked_ids = {r["id"] for r in pchecks}
    link_pairs = set()
    for lk in elinks:
        assert {lk["a"], lk["b"]} <= checked_ids
        c, sbp, ebp, scm, ecm = lk["span"]
        assert 1 <= int(c) <= 22 and int(sbp) < int(ebp) and Decimal(str(ecm)) - Decimal(str(scm)) >= Decimal("12")
        link_pairs.add(tuple(sorted((lk["a"], lk["b"]))))
    assert len(link_pairs) == 17, f"Expected 17 linked cross-panel pairs, got {len(link_pairs)}"
    assert ("ESZ001.AG", "KOT002") in link_pairs and ("ESZ003.AG", "KOT002") in link_pairs
    assert ("BRE024.AG", "I0562.AG") in link_pairs and ("BRE025.AG", "I0563.AG") in link_pairs
    # TMH-509.SG carries grch37_jewish_imputed links so OFU-168_MNT x TMH-509.SG must be arm-only
    assert ("OFU-168_MNT", "TMH-509.SG") not in link_pairs
    arm_pairs = {tuple(sorted((r["a"], r["b"]))) for r in earms}
    assert ("OFU-168_MNT", "TMH-509.SG") in arm_pairs

    # 4. Optional registry SHA verification
    if args.registry is not None:
        rel_dir = args.registry / "releases" / RELEASE
        for row in load_tsv(OUT / "registry_inputs.tsv"):
            fp = rel_dir / row["input_id"]
            assert fp.exists(), f"Missing registry input {fp}"
            assert sha256_file(fp) == row["sha256"], f"SHA mismatch on {fp}"

    # 5. Public-data boundary check across tracked scripts & docs
    bad_pat = re.compile("|".join(["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]))
    for fp in [HERE / "DESIGN.md", HERE / "README.md", *HERE.glob("*.py"), OUT / "evidence_layer.jsonl"]:
        txt = fp.read_text(encoding="utf-8")
        assert not bad_pat.search(txt), f"Private/local path leaked in {fp}"

    print(
        f"PASS: Study 53 verified (release={RELEASE[:12]}, profiles=8180/8173 screened, "
        f"xpanel_id=0, controls=2278/2364, exact_180yr=7347 [cw=122, dual=13], "
        f"stage2=99 [17 prior/known, 82 zero-4way], tracts=14, "
        f"evidence_layer=33pc/62links/27arms, public_boundary=OK)"
    )


if __name__ == "__main__":
    main()
