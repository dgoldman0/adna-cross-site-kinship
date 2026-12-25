#!/usr/bin/env python3
"""Standalone offline regression, provenance, schema, and privacy verifier for Study 61."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

EXPECTED_RELEASE = "ca634257abef6cd5e86aad45b3ee1530655a66a6a6e558ba88ae4988dbc09c35"
FORBIDDEN_PATTERNS = (
    "/media/projectspace/dna-analysis",
    "/media/projectspace/jewish-genetics",
    "/home/kir",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    # 1. Check required files exist
    required = [
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "cohort_spec_partitioned.json",
        HERE / "sweep_lineages.py",
        HERE / "triage_32panel.py",
        HERE / "build_stage2_targets.py",
        HERE / "merge_and_audit_stage2.py",
        HERE / "run_local_sensitivity.py",
        HERE / "run_trios_and_checks.py",
        HERE / "export_evidence_layer.py",
        HERE / "make_figure.py",
        OUT / "inputs.tsv",
        OUT / "registry_inputs.tsv",
        OUT / "graph_summary.tsv",
        OUT / "lineage_panel_counts.tsv",
        OUT / "lineage_exact_180yr.tsv",
        OUT / "lineage_dual_exact_180yr.tsv",
        OUT / "prescreen/cohort_manifest.tsv",
        OUT / "prescreen/prescreen_manifest.tsv",
        OUT / "prescreen/calibration.tsv",
        OUT / "prescreen/identity_audit.tsv",
        OUT / "triage/identity_triage.tsv",
        OUT / "triage/control_calibration.tsv",
        OUT / "triage/dual_exact_autosomal.tsv",
        OUT / "stage2/targets_all.tsv",
        OUT / "stage2/stage2_global_summary.tsv",
        OUT / "stage2/stage2_global_tracts.tsv",
        OUT / "local_sensitivity/local_sensitivity_summary.tsv",
        OUT / "local_sensitivity/local_sensitivity_tracts.tsv",
        OUT / "trios/extra_checks_summary.tsv",
        OUT / "trios/trios_summary.tsv",
        OUT / "evidence_layer.jsonl",
        FIG / "study61_network_sweep_32panel.png",
        FIG / "study61_network_sweep_32panel.pdf",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty: {p}"

    # 2. Cohort spec check
    spec = json.loads((HERE / "cohort_spec_partitioned.json").read_text(encoding="utf-8"))
    assert spec["cohort_schema"] == 1
    assert [r["role"] for r in spec["roles"]] == ["isolated", "connected"]

    # 3. Part A graph & lineage summary checks
    gs = read_tsv(OUT / "graph_summary.tsv")
    assert len(gs) == 1
    g = gs[0]
    assert g["release"] == EXPECTED_RELEASE
    assert int(g["main_panels"]) == 32 and int(g["evidence_layers"]) == 4
    assert int(g["historical_people"]) == 11510
    assert int(g["linked_pairs"]) == 3431
    assert int(g["family_isolated_people"]) == 8471
    assert int(g["family_connected_people"]) == 3039
    assert int(g["projected_Y_people"]) == 4477 and int(g["projected_mt_people"]) == 7331
    assert int(g["xpanel_180yr_exact_Y"]) == 5767 and int(g["xpanel_180yr_exact_mt"]) == 9122
    assert int(g["xpanel_180yr_dual_exact"]) == 24
    dual = read_tsv(OUT / "lineage_dual_exact_180yr.tsv")
    assert len(dual) == 24

    # 4. Prescreen manifest & calibration checks
    pm = {r["key"]: r["value"] for r in read_tsv(OUT / "prescreen/prescreen_manifest.tsv")}
    assert int(pm["profiles_screened"]) == 11503
    assert pm["basis_mode"] == "reference_projection"
    assert int(pm["basis_profiles"]) == 8470
    assert int(pm["duplicate_guard_markers"]) == 691045
    assert int(pm["het_profiles"]) == 0
    assert int(pm["prescreen_leads"]) == 69328

    cal = {r["mode"]: r for r in read_tsv(OUT / "prescreen/calibration.tsv")}
    assert abs(float(cal["all"]["med_z"])) < 0.05
    assert abs(float(cal["tv"]["med_z"])) < 0.05

    # Zero real cross-panel duplicate holds (only 1 low-overlap 5,642-yr M/F sparse_hold)
    idt = read_tsv(OUT / "triage/identity_triage.tsv")
    xp_holds = [r for r in idt if r["xpanel"] == "1" and r["status"] == "hold"]
    assert len(xp_holds) == 0, f"Unexpected cross-panel hold: {xp_holds}"

    # Built-in link recall checks
    cc = {r["group"]: r for r in read_tsv(OUT / "triage/control_calibration.tsv")}
    assert int(cc["ALL"]["n_links"]) == 3416
    assert float(cc["ALL"]["pct_primary"]) >= 97.0
    assert float(cc["51+"]["pct_primary"]) >= 99.5
    assert float(cc["NEW_58_60"]["pct_primary"]) >= 99.0

    # 5. Stage-2 global & regional local-peer sensitivity consistency
    s2 = read_tsv(OUT / "stage2/stage2_global_summary.tsv")
    assert len(s2) == 156
    pos_glob = [r for r in s2 if float(r["total_4way_cm"]) > 0.0]
    assert len(pos_glob) == 37

    loc = read_tsv(OUT / "local_sensitivity/local_sensitivity_summary.tsv")
    loc_map = {(r["local_pool"], tuple(sorted((r["a"], r["b"])))): r for r in loc}
    # Confirm Barc collapse to 0.0 cM on local peers
    assert float(loc_map[("local_central_eu_med", ("I13833.AG.TW", "I13836.AG.TW"))]["total_4way_cm"]) == 0.0
    # Confirm OST003 x TGM009 persistence across pure HG peers and OST002 x TGM009 0.0 cM control
    assert float(loc_map[("local_pure_whg", ("OST003.AG", "TGM009.AG"))]["total_4way_cm"]) >= 60.0
    assert float(loc_map[("local_pure_whg", ("OST002.AG", "TGM009.AG"))]["total_4way_cm"]) == 0.0
    # Confirm ATS001 x DA39 local East Steppe persistence
    assert float(loc_map[("local_steppe_east", ("ATS001.AG", "DA39.SG"))]["total_4way_cm"]) >= 120.0

    # Confirm 25 trios (50 rows: all + tv)
    trios = read_tsv(OUT / "trios/trios_summary.tsv")
    assert len(trios) == 50

    # 6. Portable evidence_layer.jsonl schema & integrity check
    lines = (OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines()
    recs = [json.loads(ln) for ln in lines]
    hdr = recs[0]
    assert hdr["kind"] == "evidence_layer" and hdr["schema"] == 1
    assert hdr["build"] == "GRCh37" and hdr["min_cm"] == "4" and hdr["map_id"] == "grch37_1240k_std"
    checks = [r for r in recs[1:] if r["kind"] == "person_check"]
    links = [r for r in recs[1:] if r["kind"] == "link"]
    arms = [r for r in recs[1:] if r["kind"] == "arm"]
    assert len(checks) == 63
    assert len(links) == 79
    assert len({(r["a"], r["b"]) for r in links}) == 31
    assert len(arms) == 35
    checked_ids = {r["id"] for r in checks}
    for lk in links:
        assert lk["a"] < lk["b"] and lk["a"] in checked_ids and lk["b"] in checked_ids
        ch, sbp, ebp, scm, ecm = lk["span"]
        assert 1 <= ch <= 22 and 0 < sbp < ebp and 0.0 <= float(scm) < float(ecm)
        assert float(ecm) - float(scm) >= 12.0
    # Verify Barc collapsed pair and Study 62-superseded OST003xTGM009 are absent from Study 61 evidence_layer.jsonl
    ev_pairs = {(r["a"], r["b"]) for r in arms}
    assert ("I13833.AG.TW", "I13836.AG.TW") not in ev_pairs
    assert ("OST003.AG", "TGM009.AG") not in ev_pairs

    # 7. Privacy & public-path hygiene across all tracked text files in Study 61
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix in (".png", ".pdf", ".pyc") or "work" in p.parts:
            continue
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in FORBIDDEN_PATTERNS:
            assert pat not in txt, f"Forbidden private path {pat!r} found in {p}"

    print(
        f"Study 61 verify.py PASSED: 32 panels (11,510 people, 11,503 genotyped, 8,470 basis), "
        f"0 cross-panel holds, 97.1% link recall, 156 Stage-2 targets, 50 trio rows, "
        f"evidence_layer.jsonl ({len(checks)} person_check, {len(links)} links/31 pairs, {len(arms)} arms; OST003xTGM009 handed off to Study 62)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
