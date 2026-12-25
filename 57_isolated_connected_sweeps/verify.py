#!/usr/bin/env python3
"""Offline verification suite for Study 57 (57_isolated_connected_sweeps)."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import sys

STUDY_DIR = Path(__file__).resolve().parent
OUT_DIR = STUDY_DIR / "outputs"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    assert path.is_file(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _read_kv(path: Path) -> dict[str, str]:
    rows = _read_tsv(path)
    return {r["key"]: r["value"] for r in rows}


def check_specs_and_inputs() -> None:
    inputs = _read_tsv(OUT_DIR / "inputs.tsv")
    assert len(inputs) == 9, f"Expected 9 public input rows, got {len(inputs)}"
    for r in inputs:
        assert re.fullmatch(r"[0-9a-f]{64}", r["sha256"]), f"Bad sha256 for {r['input_id']}"
        assert int(r["size_bytes"]) > 0, f"Bad size_bytes for {r['input_id']}"

    spec_iso = json.loads((STUDY_DIR / "cohort_spec_isolated.json").read_text(encoding="utf-8"))
    spec_part = json.loads((STUDY_DIR / "cohort_spec_partitioned.json").read_text(encoding="utf-8"))
    assert spec_iso["cohort_schema"] == 1
    assert spec_iso["roles"][0]["where"]["family_singletons_only"] is True
    assert spec_part["cohort_schema"] == 1
    assert len(spec_part["roles"]) == 2
    roles = {r["role"] for r in spec_part["roles"]}
    assert roles == {"isolated", "connected"}, f"Unexpected roles: {roles}"


def check_phase1() -> None:
    p1 = OUT_DIR / "phase1_isolated"
    man = _read_kv(p1 / "prescreen_manifest.tsv")
    assert int(man["profiles_screened"]) == 6902
    assert man["basis_mode"] == "full"
    assert int(man["basis_profiles"]) == 6902
    assert int(man["het_profiles"]) == 0
    assert int(man["duplicate_guard_markers"]) == 681475

    cal = {r["mode"]: r for r in _read_tsv(p1 / "calibration.tsv")}
    assert abs(float(cal["all"]["med_z"])) < 0.05
    assert 0.80 <= float(cal["all"]["mad_scale"]) <= 1.05
    assert abs(float(cal["tv"]["med_z"])) < 0.05

    lin = _read_tsv(p1 / "lineage_summary.tsv")
    assert len(lin) == 1
    assert int(lin[0]["people"]) == 6902
    assert int(lin[0]["exact_matches"]) == 23013
    assert int(lin[0]["dual_exact_matches"]) == 468

    s2 = _read_tsv(p1 / "phase1_stage2_summary.tsv")
    tracts = _read_tsv(p1 / "phase1_stage2_tracts.tsv")
    assert len(s2) == 55, f"Expected 55 Phase 1 Stage-2 rows, got {len(s2)}"
    pos = {tuple(sorted((r["a"], r["b"]))): float(r["total_4way_cm"]) for r in s2 if float(r["total_4way_cm"]) > 0}
    assert len(pos) == 29, f"Expected 29 raw global-peer positive rows in Phase 1, got {len(pos)}"
    assert len(tracts) > 0

    # Key cross-panel & cross-site Phase 1 findings
    assert pos[tuple(sorted(("BRE001.AG", "BRE020.AG")))] > 25.0
    assert pos[tuple(sorted(("CGG_2_018917.SG", "MGS054.AG")))] > 120.0
    assert pos[tuple(sorted(("CGG_2_011889.SG", "CGG_2_107494.SG")))] > 120.0
    assert pos[tuple(sorted(("ST0019.SG", "ST2542.SG")))] > 40.0

    # Guam local-peer collapse check
    guam = _read_tsv(p1 / "guam_local_sensitivity.tsv")
    assert len(guam) == 1
    assert tuple(sorted((guam[0]["a"], guam[0]["b"]))) == ("I24239.AG", "I25187.AG")
    assert float(guam[0]["total_4way_cm"]) == 0.0
    assert int(guam[0]["peers_selected"]) == 30


def check_phase2() -> None:
    p2 = OUT_DIR / "phase2_bipartite"
    man = _read_kv(p2 / "prescreen_manifest.tsv")
    assert int(man["profiles_screened"]) == 9240
    assert man["basis_mode"] == "reference_projection"
    assert int(man["basis_profiles"]) == 6902
    assert int(man["het_profiles"]) == 0
    assert int(man["duplicate_guard_markers"]) == 691045

    cal = {r["mode"]: r for r in _read_tsv(p2 / "calibration.tsv")}
    assert abs(float(cal["all"]["med_z"])) < 0.05
    assert 0.80 <= float(cal["all"]["mad_scale"]) <= 1.05

    lin = _read_tsv(p2 / "lineage_summary.tsv")
    assert len(lin) == 1
    assert int(lin[0]["people"]) == 9240
    assert int(lin[0]["exact_matches"]) == 48230
    assert int(lin[0]["dual_exact_matches"]) == 1114

    s2 = _read_tsv(p2 / "phase2_stage2_summary.tsv")
    tracts = _read_tsv(p2 / "phase2_stage2_tracts.tsv")
    assert len(s2) == 55, f"Expected 55 Phase 2 Stage-2 rows, got {len(s2)}"
    pos = {tuple(sorted((r["a"], r["b"]))): float(r["total_4way_cm"]) for r in s2 if float(r["total_4way_cm"]) > 0}
    assert len(pos) == 22, f"Expected 22 positive rows in Phase 2, got {len(pos)}"
    assert len(tracts) > 0

    # Key cross-panel & cross-site Phase 2 attachments
    assert pos[tuple(sorted(("QED-2.SG", "QED-4.SG")))] > 140.0
    assert pos[tuple(sorted(("CSP002.AG", "NUR002.AG")))] > 30.0
    assert pos[tuple(sorted(("BIY007.AG", "I30387.TW")))] > 180.0
    assert pos[tuple(sorted(("CGG_2_023659.SG", "CGG_2_023698.SG")))] > 60.0
    assert pos[tuple(sorted(("CGG_2_023659.SG", "CGG_2_023682.SG")))] > 40.0


def check_phase3() -> None:
    p3 = OUT_DIR / "phase3_connected"
    man = _read_kv(p3 / "naive_prescreen_manifest.tsv")
    assert int(man["profiles_screened"]) == 2338
    assert man["basis_mode"] == "full"
    assert int(man["basis_profiles"]) == 2338
    assert int(man["het_profiles"]) == 0

    abl = {r["comp_size_bin"]: r for r in _read_tsv(p3 / "connected_ablation_summary.tsv")}
    assert int(abl["ALL"]["n_links"]) == 2761
    assert int(abl["size_51_plus"]["n_links"]) == 1515
    assert float(abl["size_51_plus"]["med_shift"]) > 0.014
    assert float(abl["size_51_plus"]["pct_ref_le_095"]) > 99.0
    assert float(abl["size_51_plus"]["pct_naive_le_095"]) < 90.0
    assert float(abl["size_2"]["med_shift"]) < float(abl["size_51_plus"]["med_shift"])

    bridges = _read_tsv(p3 / "connected_comp_bridges_exact.tsv")
    assert len(bridges) == 480, f"Expected 480 actionable component bridges, got {len(bridges)}"

    s2 = _read_tsv(p3 / "phase3_stage2_summary.tsv")
    tracts = _read_tsv(p3 / "phase3_stage2_tracts.tsv")
    assert len(s2) == 60, f"Expected 60 Phase 3 Stage-2 rows, got {len(s2)}"
    pos = {tuple(sorted((r["a"], r["b"]))): float(r["total_4way_cm"]) for r in s2 if float(r["total_4way_cm"]) > 0}
    assert len(pos) == 21, f"Expected 21 raw global-peer positive rows in Phase 3, got {len(pos)}"
    assert len(tracts) == 149, f"Expected 149 Phase 3 tract rows, got {len(tracts)}"

    # Key Phase 3 bridges (5 jewish seams + key within-panel merges)
    for pair, min_cm in [
        (("KUP022.AG", "KUP026.AG"), 3000.0),
        (("LEO087.AG", "LEO097.AG"), 2000.0),
        (("MGS047.AG", "MGS316.AG"), 2000.0),
        (("WBK34.SG", "WBK40.SG"), 1500.0),
        (("MGS115.AG", "MGS167.AG"), 900.0),
        (("NDW084", "NDW158"), 2000.0),
        (("NDW047", "NDW107"), 100.0),
        (("NDW029", "NDW141"), 50.0),
        (("CGG_2_022426.SG", "CGG_2_022436.SG"), 900.0),
        (("CGG_2_023682.SG", "CGG_2_023702.SG"), 70.0),
    ]:
        assert pos[tuple(sorted(pair))] >= min_cm, f"Unexpected 4-way cM for {pair}"

    # Local-peer sensitivity outcomes (Mtwapa strengthened, CA-SRI-3 attenuated, Aguazuque collapsed)
    loc = {tuple(sorted((r["a"], r["b"]))): r for r in _read_tsv(p3 / "phase3_local_sensitivity.tsv")}
    assert len(loc) == 4
    assert float(loc[("I17409.AG", "I19401.AG")]["total_4way_cm"]) > 300.0
    assert int(loc[("I17409.AG", "I19401.AG")]["common_4way_sub_both6"]) == 6
    assert float(loc[("I17409.AG", "I23558.AG")]["total_4way_cm"]) > 350.0
    assert int(loc[("I17409.AG", "I23558.AG")]["common_4way_sub_both6"]) == 6
    assert 100.0 < float(loc[("I11558.AG", "I2711.AG")]["total_4way_cm"]) < 200.0
    assert float(loc[("I23672_bespokeKendraMerge.AG.TW", "I23787.AG.TW")]["total_4way_cm"]) == 0.0


def check_deep_dive_and_evidence_layer() -> None:
    dd = OUT_DIR / "deep_dive"
    s2 = _read_tsv(dd / "deepdive_stage2_summary.tsv")
    loc = _read_tsv(dd / "deepdive_local_sensitivity.tsv")
    ltracts = _read_tsv(dd / "deepdive_local_tracts.tsv")
    trios = _read_tsv(dd / "deepdive_trios.tsv")
    assert len(s2) == 100, f"Expected 100 deep-dive Stage-2 rows, got {len(s2)}"
    assert len(loc) == 21, f"Expected 21 regional local-peer rows, got {len(loc)}"
    assert len(ltracts) == 39, f"Expected 39 regional local-peer tracts, got {len(ltracts)}"
    assert len(trios) == 22, f"Expected 22 trio rows (11 trios x all/tv), got {len(trios)}"

    loc_map = {tuple(sorted((r["a"], r["b"]))): r for r in loc}
    # Regional local-peer validations and negative controls
    assert float(loc_map[("CGG_2_018917.SG", "MGS054.AG")]["total_4way_cm"]) > 140.0
    assert int(loc_map[("CGG_2_018917.SG", "MGS054.AG")]["common_4way_sub_both6"]) == 6
    assert float(loc_map[("CSP002.AG", "NUR002.AG")]["total_4way_cm"]) > 45.0
    assert int(loc_map[("CSP002.AG", "NUR002.AG")]["common_4way_sub_both6"]) == 6
    assert float(loc_map[("BIY007.AG", "I30387.TW")]["total_4way_cm"]) > 190.0
    assert float(loc_map[("BRE001.AG", "BRE020.AG")]["total_4way_cm"]) > 30.0
    assert float(loc_map[("BRE005.AG", "BRE006.AG")]["total_4way_cm"]) == 0.0
    assert float(loc_map[("NDW022", "SDN030")]["total_4way_cm"]) == 0.0
    assert float(loc_map[("CGG_2_023660.SG", "CGG_2_023690.SG")]["total_4way_cm"]) == 0.0

    # Within-site regional local-peer audit & 35 joint trios
    ws = OUT_DIR / "within_site_audit"
    ws_loc = _read_tsv(ws / "withinsite_local_sensitivity.tsv")
    ws_tracts = _read_tsv(ws / "withinsite_local_tracts.tsv")
    ws_trios = _read_tsv(ws / "withinsite_trios.tsv")
    assert len(ws_loc) == 47, f"Expected 47 within-site local-peer rows, got {len(ws_loc)}"
    assert len(ws_tracts) == 313, f"Expected 313 within-site local-peer tracts, got {len(ws_tracts)}"
    assert len(ws_trios) == 70, f"Expected 70 within-site trio rows (35 trios x all/tv), got {len(ws_trios)}"

    ws_map = {tuple(sorted((r["a"], r["b"]))): r for r in ws_loc}
    # 4 pairs collapsing to 0.0 cM on regional local peers
    for dropped in (
        ("NDW029", "NDW141"),
        ("CGG_2_022431.SG", "CGG_2_022461.SG"),
        ("WBK106.SG", "WBK12.SG"),
        ("C1646.AG.SG", "C1647.AG.SG"),
    ):
        assert float(ws_map[tuple(sorted(dropped))]["total_4way_cm"]) == 0.0, f"Expected 0 cM collapse for {dropped}"
    # Key locally replicated within-site rescues
    assert float(ws_map[("PCA0031.SG", "PCA0059.SG")]["total_4way_cm"]) > 2200.0
    assert float(ws_map[("I17412.AG", "I19384.AG")]["total_4way_cm"]) > 550.0
    assert float(ws_map[("I18470.AG", "I18481.AG")]["total_4way_cm"]) > 350.0
    assert float(ws_map[("HGC011.AG", "HGC017-023-029.AG")]["total_4way_cm"]) > 270.0
    assert float(ws_map[("BRC023_Brucken", "BRC024_Brucken")]["total_4way_cm"]) > 2800.0
    assert float(ws_map[("NDW044", "NDW082")]["total_4way_cm"]) > 3000.0

    # Portable canonical-registry-v1 evidence_layer.jsonl checks
    ev_path = OUT_DIR / "evidence_layer.jsonl"
    assert ev_path.is_file(), f"Missing {ev_path}"
    recs = [json.loads(ln) for ln in ev_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    hdr = recs[0]
    assert hdr["kind"] == "evidence_layer" and hdr["schema"] == 1
    assert hdr["build"] == "GRCh37" and hdr["min_cm"] == "4" and hdr["map_id"] == "grch37_1240k_std"

    checks = [r for r in recs[1:] if r["kind"] == "person_check"]
    links = [r for r in recs[1:] if r["kind"] == "link"]
    arms = [r for r in recs[1:] if r["kind"] == "arm"]
    assert len(checks) + len(links) + len(arms) == len(recs) - 1
    assert len(checks) == 102, f"Expected 102 person_check records, got {len(checks)}"
    assert len(links) == 454, f"Expected 454 measured link segments, got {len(links)}"
    assert len(arms) == 70, f"Expected 70 pedigree arms, got {len(arms)}"

    arm_only_expected = {
        ("QED-2.SG", "QED-4.SG"),
        ("I18470.AG", "I18481.AG"),
        ("NDW015", "NDW079"),
        ("NDW015", "NDW195"),
        ("DA57.SG", "DA58.SG"),
        ("I17409.AG", "I19401.AG"),
    }

    checked_ids = {r["id"] for r in checks}
    seen_spans = set()
    link_pairs = set()
    for lk in links:
        a, b = lk["a"], lk["b"]
        pk = tuple(sorted((a, b)))
        assert a != b and a in checked_ids and b in checked_ids
        assert pk not in arm_only_expected, f"Arm-only pair leaked into links: {pk}"
        chrom, sbp, ebp, scm, ecm = lk["span"]
        assert 1 <= int(chrom) <= 22 and 0 < int(sbp) < int(ebp)
        assert 0.0 <= float(scm) < float(ecm) and float(ecm) - float(scm) >= 12.0
        key = (pk, tuple(lk["span"]))
        assert key not in seen_spans, f"Duplicate span {key}"
        seen_spans.add(key)
        link_pairs.add(pk)
    assert len(link_pairs) == 64, f"Expected 64 measured pairs, got {len(link_pairs)}"

    arm_pairs = {}
    for arm in arms:
        assert set(arm) == {"kind", "source", "a", "b", "evidence", "copy", "markers", "parent", "detection"}
        assert arm["evidence"] in {"recorded", "hold", "parent_child", "lead", "screen_segment"}
        pk = tuple(sorted((arm["a"], arm["b"])))
        assert pk[0] in checked_ids and pk[1] in checked_ids and pk not in arm_pairs
        arm_pairs[pk] = arm["evidence"]
    for pk in arm_only_expected:
        assert arm_pairs[pk] == "lead", f"Expected arm-only lead on {pk}, got {arm_pairs.get(pk)}"


def check_public_path_hygiene() -> None:
    forbidden = re.compile(r"(/home/kir|/media/projectspace/(dna-analysis|jewish-genetics))")
    for p in STUDY_DIR.rglob("*"):
        if not p.is_file() or p.name == "verify.py":
            continue
        if p.suffix in {".py", ".md", ".json", ".tsv", ".jsonl"}:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            m = forbidden.search(txt)
            assert m is None, f"Forbidden private path {m.group(0)!r} in {p}"


def main() -> int:
    check_specs_and_inputs()
    check_phase1()
    check_phase2()
    check_phase3()
    check_deep_dive_and_evidence_layer()
    check_public_path_hygiene()
    print("Study 57 verification passed (all checks OK).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
