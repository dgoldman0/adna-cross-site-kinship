#!/usr/bin/env python3
"""Standalone Phase 1A + 1B verification suite for Study 66 (`66_historical_metadata_and_pedigrees`)."""
from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FORBIDDEN_PATHS = ("/media/projectspace/dna-analysis", "/media/projectspace/jewish-genetics")


def read_tsv(name: str) -> list[dict]:
    p = OUT / name
    assert p.is_file(), f"Missing output: {p}"
    with p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows, f"Empty TSV: {p}"
    return rows


def main() -> int:
    # 1. Zero hardcoded private paths in committed files
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for bad in FORBIDDEN_PATHS:
            assert bad not in txt, f"Forbidden private path {bad!r} in {p}"

    # 2. Phase 1A outputs: unified profiles, coverage, parent-child audit, queue, components, out-of-network AADR
    profs = read_tsv("unified_historical_profiles.tsv")
    assert len(profs) == 13713, f"Expected 13713 canonical profiles, got {len(profs)}"
    assert len({r["genetic_id"] for r in profs}) == 13713
    cov = read_tsv("profile_field_coverage.tsv")
    assert len(cov) == 41
    assert sum(int(r["n_people"]) for r in cov) == 13713

    aud = read_tsv("parent_child_metadata_audit.tsv")
    assert len(aud) == 452
    buckets = Counter(r["audit_bucket"] for r in aud)
    assert buckets["BLOCKED_HELD"] == 1
    assert buckets["UNIPARENTAL_CONFLICT_REVIEW"] == 3
    assert buckets["SELF_CONTRADICTORY_REVIEW"] == 2
    assert buckets["REVERSED_AADR_ORDER_CANDIDATE"] == 47
    rev = [r for r in aud if r["audit_bucket"] == "REVERSED_AADR_ORDER_CANDIDATE"]
    assert all(not r["mt_compat"].startswith("conflict") for r in rev)
    assert all(not r["y_compat"].startswith("conflict") for r in rev)

    queue = read_tsv("compute_queue_first_degree.tsv")
    assert len(queue) == 433
    assert all(r["audit_bucket"] not in ("BLOCKED_HELD", "ALREADY_DIRECTED_CLEAN") for r in queue)

    comps = read_tsv("top_components_dossier_queue.tsv")
    assert len(comps) == 104
    assert int(comps[0]["n_people"]) == 275

    oon = read_tsv("out_of_network_historical_aadr.tsv")
    assert len(oon) == 871
    o_stat = Counter(r["intake_status"] for r in oon)
    assert o_stat["unscreened_historical_candidate"] == 685
    assert o_stat["duplicate_master_id_already_in_network"] == 186

    # 3. Phase 1B outputs: birth-date typos, anomaly resolution, same-sex orientation, missing sex, dynastic ENA, flagship dossiers
    btypos = read_tsv("birth_date_typo_audit.tsv")
    assert len(btypos) == 15
    assert Counter(r["error_class"] for r in btypos)["AADR_FULL_DATE_BCE_FOR_CE_TYPO"] == 11

    anom = read_tsv("anomaly_resolution.tsv")
    assert len(anom) == 29
    assert all(r["root_cause"] != "UNCLASSIFIED_REVIEW" for r in anom)
    assert any(r["pair_a"] == "LAK002.AG" and r["root_cause"] == "AADR_AUTO_Y_CALLER_ERROR_ON_LAK009" for r in anom)
    assert any(r["pair_a"] == "I18695.AG" and r["resolved_parent"] == "I21827.AG" for r in anom)
    assert any(r["pair_a"] == "I14782.AG" and r["resolved_parent"] == "I14782.AG" for r in anom)
    assert any(r["pair_a"] == "MGS016.AG" and r["resolved_parent"] == "MGS016.AG" for r in anom)
    assert any(r["pair_a"] == "ldo048.SG" and r["resolved_parent"] == "BLOCKED_HELD" for r in anom)

    ss = read_tsv("samesex_graph_orientation.tsv")
    assert len(ss) == 194
    ss_tiers = Counter(r["orientation_tier"] for r in ss)
    assert ss_tiers["TIER1_CONFLICT_REVIEW"] == 0
    assert ss_tiers["TIER2_BOTH_HAVE_OPPOSITE_PARENTS"] == 0
    assert ss_tiers["TIER1_AIRTIGHT_ORIENTED"] == 121
    assert ss_tiers["TIER2_COPARENT_HYPOTHESIS"] == 16
    assert ss_tiers["UNORIENTED_NEEDS_PAPER_OR_COPY"] == 57
    assert sum(1 for r in ss if r["orientation_tier"] == "TIER1_AIRTIGHT_ORIENTED" and r["vs_aadr_order"] == "INVERTS_AADR") == 45

    msex = read_tsv("missing_pedigree_sex_audit.tsv")
    assert len(msex) == 927
    m_cat = Counter(r["audit_category"] for r in msex)
    assert m_cat["missing_birth_record_recoverable_M_F"] == 49
    assert m_cat["missing_birth_record_aadr_U"] == 7
    assert m_cat["genuinely_unknown_U"] == 866
    assert m_cat["audited_sex_chromosome_aneuploidy"] == 5
    # Verify all 56 missing birth records are owned by jewish
    assert all(r["primary_panel"] == "jewish" for r in msex if r["has_pedigrees_birth_record"] == "no")

    dyn = read_tsv("external_dynastic_availability.tsv")
    assert len(dyn) == 13
    dyn_accs = {r["accession"] for r in dyn}
    for req_acc in ("PRJEB78346", "PRJEB96153", "PRJNA490697", "PRJEB92396", "PRJEB47418", "PRJEB43107", "PRJEB71912"):
        assert req_acc in dyn_accs, f"Missing verified ENA accession {req_acc}"
    assert "e13276" not in (HERE / "DESIGN.md").read_text(encoding="utf-8")

    flag = read_tsv("flagship_cemetery_dossiers.tsv")
    assert len(flag) == 12
    assert int(flag[0]["n_people"]) == 275
    dossiers_md = HERE / "FLAGSHIP_DOSSIERS.md"
    assert dossiers_md.is_file() and dossiers_md.stat().st_size > 4000

    # 4. Phase 2A global 0.4.0 first-degree audit
    p2a = read_tsv("phase2a_first_degree_global.tsv")
    assert len(p2a) == 476, f"Expected 476 Phase 2A rows, got {len(p2a)}"
    assert all(r["panel_scope"] == "global_41panel" and int(r["panel_n"]) == 13706 for r in p2a)
    sibs = [r for r in p2a if r["pair_kind"] == "sibling_control"]
    pcs = [r for r in p2a if r["pair_kind"] == "audited_pc"]
    assert len(sibs) == 24 and all(r["autosomal_verdict"] == "SIBLINGS_SUPPORTED_WITH_IBD2" for r in sibs)
    assert len(pcs) == 452
    pc_v = Counter(r["autosomal_verdict"] for r in pcs)
    assert pc_v["PC_SUPPORTED_STRONG_BOTH"] == 408
    assert pc_v["NON_CONDITIONAL(unstable_prediction/unstable_prediction)"] == 14
    assert pc_v["NON_PC_HIGH_IBD0_NO_IBD2_DEG2_CANDIDATE"] == 2
    assert all(
        r["pair_a"].startswith("KFJ") or r["pair_b"].startswith("KFJ")
        for r in pcs if "unstable_prediction" in r["autosomal_verdict"]
    )

    print(
        "Study 66 Phase 1A+1B+2A verification PASSED "
        f"(13 TSVs + FLAGSHIP_DOSSIERS.md: {len(profs)} profiles, {len(aud)} PC pairs, "
        f"{len(anom)}/29 anomalies resolved, {len(btypos)} birth-date typos, "
        f"{ss_tiers['TIER1_AIRTIGHT_ORIENTED']}/194 Tier-1 same-sex oriented, "
        f"{m_cat['missing_birth_record_recoverable_M_F']}/927 recoverable sex rows, "
        f"{pc_v['PC_SUPPORTED_STRONG_BOTH']}/452 global 0.4.0 strong PC + {len(sibs)}/24 sib controls, "
        f"{len(dyn)} dynastic/historical targets, {len(flag)} flagship dossiers)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
