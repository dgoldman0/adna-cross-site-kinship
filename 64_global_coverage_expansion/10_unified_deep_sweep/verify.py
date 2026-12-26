#!/usr/bin/env python3
"""Standalone offline regression, provenance, schema, and privacy verifier for Study 64 Wave 5."""
from __future__ import annotations

import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

EXPECTED_BASE_RELEASE = "a165601a485027b7ff3e443fe09cb8cd09b209a40a74c68fa9187f77eada8f4e"
FORBIDDEN_PATTERNS = (
    "/media/projectspace/dna-analysis",
    "/media/projectspace/jewish-genetics",
    "/home/kir",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    required = [
        HERE / "DESIGN.md",
        HERE / "README.md",
        HERE / "cohort_spec_partitioned.json",
        HERE / "assemble_s64_bundles.py",
        HERE / "sweep_lineages.py",
        HERE / "triage_41panel.py",
        HERE / "build_stage2_targets.py",
        HERE / "merge_and_audit_stage2.py",
        HERE / "run_local_sensitivity.py",
        HERE / "run_trios_and_checks.py",
        HERE / "export_evidence_layer.py",
        OUT / "registry_inputs.tsv",
        OUT / "graph_summary.tsv",
        OUT / "lineage_panel_counts.tsv",
        OUT / "lineage_dual_exact_180yr.tsv",
        OUT / "prescreen_manifest.tsv",
        OUT / "calibration.tsv",
        OUT / "triage/control_calibration.tsv",
        OUT / "triage/identity_triage.tsv",
        OUT / "triage/dual_exact_autosomal.tsv",
        OUT / "triage/s64_parked_reconciliation.tsv",
        OUT / "stage2/stage2_global_summary.tsv",
        OUT / "stage2/stage2_global_tracts.tsv",
        OUT / "stage2/stage2_global_peers.tsv",
        OUT / "stage2/stage2_global_substitutions.tsv",
        OUT / "local_sensitivity/local_sensitivity_summary.tsv",
        OUT / "local_sensitivity/local_sensitivity_tracts.tsv",
        OUT / "trios/trios_summary.tsv",
        OUT / "trios/rostovka_tatarka_alludg_summary.tsv",
        OUT / "final_disposition.tsv",
        OUT / "evidence_layer.jsonl",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty: {p}"

    # 1. Cohort spec check
    spec = json.loads((HERE / "cohort_spec_partitioned.json").read_text(encoding="utf-8"))
    assert spec["cohort_schema"] == 1
    assert [r["role"] for r in spec["roles"]] == ["isolated", "connected"]

    # 2. 41-panel graph & uniparental sweep checks
    gs = read_tsv(OUT / "graph_summary.tsv")
    assert len(gs) == 1
    g = gs[0]
    assert g["release"] == EXPECTED_BASE_RELEASE
    assert int(g["main_panels"]) == 41 and int(g["evidence_layers"]) == 6
    assert int(g["historical_people"]) == 13713
    assert int(g["linked_pairs"]) == 3720
    assert int(g["family_isolated_people"]) == 10251
    assert int(g["family_connected_people"]) == 3462
    assert int(g["xpanel_180yr_exact_Y"]) == 7105 and int(g["xpanel_180yr_exact_mt"]) == 11506
    assert int(g["xpanel_180yr_dual_exact"]) == 28
    assert int(g["xpanel_180yr_dual_exact_study64"]) == 4

    # 3. Unified OOF-SVD prescreen & built-in link recovery checks
    pm = {r["key"]: r["value"] for r in read_tsv(OUT / "prescreen_manifest.tsv")}
    assert int(pm["profiles_screened"]) == 13706
    assert pm["basis_mode"] == "reference_projection"
    assert int(pm["basis_profiles"]) == 10250
    assert int(pm["duplicate_guard_markers"]) == 691044
    assert int(pm["het_profiles"]) == 0
    assert int(pm["prescreen_leads"]) == 88243

    cal = {r["mode"]: r for r in read_tsv(OUT / "calibration.tsv")}
    assert abs(float(cal["all"]["med_z"])) < 0.05
    assert abs(float(cal["tv"]["med_z"])) < 0.05

    cc = {r["group"]: r for r in read_tsv(OUT / "triage/control_calibration.tsv")}
    assert int(cc["ALL"]["n_links"]) == 3705
    assert float(cc["ALL"]["pct_primary"]) >= 97.0
    assert int(cc["STUDY64_9"]["n_links"]) == 256
    assert float(cc["STUDY64_9"]["pct_primary"]) >= 99.5

    # 4. Global Stage-2 & regional local-peer sensitivity checks
    s2 = read_tsv(OUT / "stage2/stage2_global_summary.tsv")
    assert len(s2) == 356
    assert sum(1 for r in s2 if float(r["total_4way_cm"] or 0) > 0) == 123

    loc = read_tsv(OUT / "local_sensitivity/local_sensitivity_summary.tsv")
    assert len(loc) == 236
    loc_map = {(r["local_pool"], tuple(sorted((r["a"], r["b"])))): r for r in loc}
    # Confirm key local-peer collapses
    assert float(loc_map[("local_oceania_nm", ("FUT002.AG", "I4096.AG"))]["total_4way_cm"]) == 0.0
    assert float(loc_map[("local_oceania_alludg", ("MH6.SG", "WPAH4.SG"))]["total_4way_cm"]) == 0.0
    assert float(loc_map[("local_baikal_fareast_alludg", ("KMT002.SG", "M0831.SG"))]["total_4way_cm"]) == 0.0
    assert float(loc_map[("local_baikal_fareast_alludg", ("DA337.SG", "DA356.SG"))]["total_4way_cm"]) == 0.0
    # Confirm Beniamin cross-panel reunion & Okunevo & Shum Laka local persistence
    assert float(loc_map[("local_caucasus_nm", ("R11653.SG", "R11713.SG"))]["total_4way_12cm"]) >= 200.0
    assert float(loc_map[("local_siberia_steppe_nm", ("RISE662.AG", "RISE683.SG"))]["total_4way_12cm"]) >= 120.0
    assert float(loc_map[("local_africa_alludg", ("I10873.SG", "I10874.AG"))]["total_4way_12cm"]) >= 1800.0

    # 5. Unordered 152-history joint trios check (54 trios = 108 rows)
    trios = read_tsv(OUT / "trios/trios_summary.tsv")
    assert len(trios) == 108

    # 6. Final disposition ledger & portable evidence_layer.jsonl schema/integrity checks
    disp = read_tsv(OUT / "final_disposition.tsv")
    assert len(disp) == 356
    assert sum(1 for r in disp if r["disposition"] == "promoted_measured_link") == 85
    assert sum(1 for r in disp if r["disposition"] == "hold_emitted") == 4

    recs = [json.loads(ln) for ln in (OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines()]
    hdr = recs[0]
    assert hdr["kind"] == "evidence_layer" and hdr["schema"] == 1
    assert hdr["build"] == "GRCh37" and hdr["min_cm"] == "4" and hdr["map_id"] == "grch37_1240k_std"
    checks = [r for r in recs[1:] if r["kind"] == "person_check"]
    links = [r for r in recs[1:] if r["kind"] == "link"]
    arms = [r for r in recs[1:] if r["kind"] == "arm"]
    assert len(checks) == 130
    assert len(links) == 582
    assert len({(r["a"], r["b"]) for r in links}) == 85
    assert len(arms) == 89
    assert sum(1 for r in arms if r["evidence"] == "screen_segment") == 85
    assert sum(1 for r in arms if r["evidence"] == "hold") == 4

    checked_ids = {r["id"] for r in checks}
    hold_pairs = {(r["a"], r["b"]) for r in arms if r["evidence"] == "hold"}
    assert hold_pairs == {
        ("BQ4623.AG", "BQ4625.AG"),
        ("BSB004.AG", "KLK002.AG"),
        ("M21.TW", "M24_Wd.TW"),
        ("NAG012.AG.SG", "NAG038.AG.SG"),
    }
    for lk in links:
        assert lk["a"] < lk["b"] and lk["a"] in checked_ids and lk["b"] in checked_ids
        assert (lk["a"], lk["b"]) not in hold_pairs
        ch, sbp, ebp, scm, ecm = lk["span"]
        assert 1 <= ch <= 22 and 0 < sbp < ebp and 0.0 <= float(scm) < float(ecm)
        assert float(ecm) - float(scm) >= 12.0

    # Confirm excluded founder-drift and local-peer-collapse pairs are absent from links and arms
    link_pairs = {(r["a"], r["b"]) for r in links}
    for forbidden in (
        ("FUT002.AG", "I4096.AG"),
        ("I13886.AG", "JpKo13.SG"),
        ("OAK013.AG", "flo011.SG"),
        ("GMGM1.SG", "L5209.AG.SG"),
        ("MH6.SG", "WPAH4.SG"),
        ("KMT002.SG", "M0831.SG"),
        ("I11048.AG.TW", "I20305.AG"),
        ("KK1.SG", "NEO281.SG"),
        ("NE30.AG", "NE4.AG"),
    ):
        assert forbidden not in link_pairs, f"Unexpected measured link on withheld/excluded pair {forbidden}"

    # 7. Privacy & public-path hygiene across tracked text files
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix in (".png", ".pdf", ".pyc") or "work" in p.parts:
            continue
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in FORBIDDEN_PATTERNS:
            assert pat not in txt, f"Forbidden private path {pat!r} found in {p}"

    print(
        f"Study 64 Wave 5 verify.py PASSED: 41 panels (13,713 people, 13,706 genotyped, 10,250 basis), "
        f"97.3% overall / 99.6% Study-64 link recall, 356 Stage-2 targets, 15 regional local-peer pools (236 evals), "
        f"54 joint trios (108 rows), evidence_layer.jsonl ({len(checks)} person_check, {len(links)} links/85 pairs, {len(arms)} arms: 85 screen_segment + 4 hold)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
