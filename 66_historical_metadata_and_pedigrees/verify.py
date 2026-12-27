#!/usr/bin/env python3
"""Standalone Phase 1A + 1B + 2A-Full (Module A1 Closure) verification suite for Study 66."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FORBIDDEN_PATHS = ("/media/projectspace/dna-analysis", "/media/projectspace/jewish-genetics")


def read_tsv(name: str) -> list[dict[str, str]]:
    p = OUT / name
    assert p.is_file(), f"Missing output: {p}"
    with p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows, f"Empty TSV: {p}"
    return rows


def norm_mt(m: str) -> str:
    m = (m or "").strip()
    if not m or m.lower() in ("..", "n/a", "na", "none", "unknown") or m.lower().startswith("n/a"):
        return ""
    return m.split()[0].rstrip("*'")


def mt_compat(m1: str, m2: str) -> str:
    m1, m2 = norm_mt(m1), norm_mt(m2)
    if not m1 or not m2:
        return "missing"
    if m1 == m2:
        return "exact"
    if m1.startswith(m2) or m2.startswith(m1):
        return "nested"
    return "conflict"


def main() -> int:
    # 1. Zero hardcoded private paths in committed files
    for p in (
        list(HERE.glob("*.py"))
        + list(HERE.glob("*.md"))
        + list(OUT.rglob("*.tsv"))
        + list(OUT.rglob("*.jsonl"))
        + list(OUT.rglob("*.json"))
        + list(HERE.glob("track_b_*/*.json"))
        + list(HERE.glob("track_b_*/outputs/*.tsv"))
        + list(HERE.glob("track_b_*/outputs/*.jsonl"))
    ):
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for bad in FORBIDDEN_PATHS:
            assert bad not in txt, f"Forbidden private path {bad!r} in {p}"

    # 2. Phase 1A + Track B outputs: unified profiles, coverage, parent-child audit, queue, components, out-of-network AADR
    profs = read_tsv("unified_historical_profiles.tsv")
    assert len(profs) == 13955, f"Expected 13955 canonical profiles (43 panels), got {len(profs)}"
    assert len({r["genetic_id"] for r in profs}) == 13955
    prof_map = {r["genetic_id"]: r for r in profs}
    assert prof_map["BPDOM01.AG"]["attribution_tier"] == "tier1_named_historical_figure"
    assert prof_map["win001.SG"]["attribution_tier"] == "tier1_named_historical_figure"
    assert prof_map["win002.SG"]["attribution_tier"] == "tier2_documented_relative_of_named_figure"

    cov = read_tsv("profile_field_coverage.tsv")
    assert len(cov) == 43
    assert sum(int(r["n_people"]) for r in cov) == 13955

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
    assert all(r["primary_panel"] == "jewish" for r in msex if r["has_pedigrees_birth_record"] == "no")

    dyn = read_tsv("external_dynastic_availability.tsv")
    assert len(dyn) == 13
    dyn_accs = {r["accession"] for r in dyn}
    for req_acc in ("PRJEB78346", "PRJEB96153", "PRJNA490697", "PRJEB92396", "PRJEB47418", "PRJEB43107", "PRJEB71912"):
        assert req_acc in dyn_accs, f"Missing verified ENA accession {req_acc}"
    for r in dyn:
        if int(r["in_network_now"]) > 0:
            assert "0 currently in network" not in r["phase2_focal_scope"], (
                f"Stale '0 currently in network' text on {r['cohort_name']}"
            )
    assert "e13276" not in (HERE / "DESIGN.md").read_text(encoding="utf-8")

    # 3b. Track B1 zero-compute AADR cohort audit
    b1_aud = read_tsv("track_b1_aadr_cohort_audit.tsv")
    assert len(b1_aud) == 685
    assert len({r["genetic_id"] for r in b1_aud}) == 685
    b1_st = Counter(r["audit_status"] for r in b1_aud)
    assert b1_st["GENUINELY_UNSCREENED_CANDIDATE"] == 347
    assert b1_st["PRIOR_EXCLUDED_COVERAGE"] == 275
    assert b1_st["PRIOR_EXCLUDED_DAMAGE_RESTRICTED"] == 43
    assert b1_st["UNOWNED_ANCHOR_OR_JEWISH_GAP"] == 16
    assert b1_st["PRIOR_DUPLICATE_DROPPED"] == 3
    assert b1_st["UNAUDITED_DAMAGE_RESTRICTED"] == 1
    b1_coh = read_tsv("track_b1_candidate_cohorts.tsv")
    assert len(b1_coh) == 8
    assert sum(int(r["n_total"]) for r in b1_coh) == 363
    assert sum(int(r["n_ge100k"]) for r in b1_coh) == 301
    b1_by_grp = {r["candidate_cohort_group"]: r for r in b1_coh}
    assert int(b1_by_grp["B1A_NORDIC_POST1200_LATE_MED_EARLY_MOD"]["n_total"]) == 95
    assert int(b1_by_grp["B1B_EAST_EUR_VOLGA_POST1200"]["n_total"]) == 54
    assert (
        int(b1_by_grp["B1A_NORDIC_POST1200_LATE_MED_EARLY_MOD"]["n_ge100k"])
        + int(b1_by_grp["B1B_EAST_EUR_VOLGA_POST1200"]["n_ge100k"])
        == 126
    )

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

    # 5. Phase 2A-Full Module A1 closure outputs: hapROH + --roh, trios, explicit LOCO comparisons, oppsex audit, targeted checks
    hsum = read_tsv("phase2a_haproh_summary.tsv")
    assert len(hsum) == 20
    hseg = read_tsv("phase2a_haproh_segments.tsv")
    assert len(hseg) == 187
    roh_iv = read_tsv("phase2a_roh_intervals.tsv")
    assert len(roh_iv) == 187
    roh_rev = read_tsv("phase2a_roh_masked_review.tsv")
    assert len(roh_rev) == 11
    roh_strong = [
        r for r in roh_rev
        if r["masked_all_favored"] == "parent_child" and r["masked_tv_favored"] == "parent_child"
        and r["masked_all_strength"] == "strong" and r["masked_tv_strength"] == "strong"
    ]
    assert len(roh_strong) == 4, f"Expected 4 ROH-masked strong PC recoveries, got {len(roh_strong)}"

    trios = read_tsv("phase2a_afull_trios.tsv")
    assert len(trios) == 151

    comps = read_tsv("phase2a_explicit_comparisons.tsv")
    assert len(comps) == 66
    # Verify all 16 Tier-2 co-parent hypotheses hit stable_preference
    t2_comps = [r for r in comps if r["group"] == "TIER2_LOCO"]
    assert len(t2_comps) == 16 and all(r["status"] == "stable_preference" for r in t2_comps)

    opp = read_tsv("phase2a_oppsex_role_audit.tsv")
    assert len(opp) == 423

    targ = read_tsv("phase2a_targeted_checks.tsv")
    assert len(targ) == 36
    # Verify all 3 negative controls eliminated spurious sep_3 calls
    neg = [r for r in targ if r["group"] == "NEG_CTRL"]
    assert len(neg) == 3 and all(r["status"] != "stable_preference" for r in neg)

    # 6. Unified 452-pair final disposition + strict DAG / biological integrity invariants
    disp = read_tsv("module_a1_final_disposition.tsv")
    assert len(disp) == 452
    assert len({(r["pair_a"], r["pair_b"]) for r in disp}) == 452

    a_tiers = Counter(r["autosomal_tier"] for r in disp)
    assert a_tiers["VERIFIED_PC_GLOBAL_STRONG"] == 407
    assert a_tiers["VERIFIED_PC_KFJ_TRIO_LOCO"] == 14
    assert a_tiers["VERIFIED_PC_ROH_MASKED_STRONG"] == 4
    assert a_tiers["VERIFIED_PC_TRIO_LOCO_PLUS_ALL_STRONG"] == 1
    assert a_tiers["VERIFIED_PC_LOW_TV_OR_WEAK"] == 22
    assert a_tiers["REJECTED_NON_PC_DEG2_GRANDPARENT"] == 2
    assert a_tiers["REJECTED_NON_PC_DEG2_LOCAL_BASELINE"] == 1
    assert a_tiers["BLOCKED_IDENTITY_HOLD"] == 1

    acts = Counter(r["phase3_action"] for r in disp)
    assert acts["PROMOTE_DIRECTED_PC"] == 384
    assert acts["PROMOTE_DIRECTED_PC_LOW_TV_CAVEAT"] == 19
    assert acts["KEEP_UNDIRECTED_OR_TIER2_REVIEW"] == 18
    assert acts["KEEP_UNDIRECTED_RECORDED"] == 27
    assert acts["REJECT_NON_PC_AADR_ERROR"] == 3
    assert acts["BLOCKED_HOLD"] == 1

    ori_tiers = Counter(r["orientation_tier"] for r in disp)
    assert ori_tiers["TIER1_OPPOSITE_SEX_LOCO_INVERTS_AADR"] == 27
    assert ori_tiers["UNORIENTED_OPPSEX_ROLE_SWAP_REVIEW"] == 9

    # Biological & DAG invariants across ALL promoted directed edges (n=403)
    promoted = [r for r in disp if r["phase3_action"].startswith("PROMOTE_DIRECTED_PC")]
    assert len(promoted) == 403
    parents_of: dict[str, list[tuple[str, str]]] = defaultdict(list)
    children_of: dict[str, list[str]] = defaultdict(list)
    for r in promoted:
        p, c = r["final_parent"], r["final_child"]
        assert p in (r["pair_a"], r["pair_b"]) and c in (r["pair_a"], r["pair_b"]) and p != c
        parents_of[c].append((p, prof_map[p]["sex_aadr"]))
        children_of[p].append(c)
        if "WangHofman" not in r["publication"] and prof_map[p]["sex_aadr"] == "F":
            assert mt_compat(prof_map[p]["mt_branch"], prof_map[c]["mt_branch"]) != "conflict", (
                f"Maternal mtDNA conflict on promoted edge {p} -> {c}"
            )

    for c, plist in parents_of.items():
        assert len(plist) <= 2, f"More than 2 parents for {c}: {plist}"
        assert sum(1 for _, sx in plist if sx == "M") <= 1, f"Multiple fathers for {c}: {plist}"
        assert sum(1 for _, sx in plist if sx == "F") <= 1, f"Multiple mothers for {c}: {plist}"

    # 3-color DFS strict DAG verification
    color: dict[str, int] = {}
    def dfs(u: str) -> None:
        color[u] = 1
        for v in children_of.get(u, ()):
            st = color.get(v, 0)
            assert st != 1, f"Directed cycle involving {u} -> {v}"
            if st == 0:
                dfs(v)
        color[u] = 2

    for node in list(children_of.keys()):
        if color.get(node, 0) == 0:
            dfs(node)

    # 7. Phase 3 exports: evidence_layer.jsonl, birth_date_overrides.tsv, supplemental_lineages.tsv, LAK009 YFull audit, inputs.tsv
    ev_lines = [json.loads(ln) for ln in (OUT / "evidence_layer.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    ev_hdr, ev_body = ev_lines[0], ev_lines[1:]
    assert ev_hdr["kind"] == "evidence_layer" and ev_hdr["schema"] == 1 and ev_hdr["build"] == "GRCh37"
    assert ev_hdr["min_cm"] == "4" and ev_hdr["map_id"] == "grch37_1240k_std"
    ev_checks = [r for r in ev_body if r["kind"] == "person_check"]
    ev_arms = [r for r in ev_body if r["kind"] == "arm"]
    ev_links = [r for r in ev_body if r["kind"] == "link"]
    assert len(ev_links) == 0, "Study 66 Phase 3 evidence layer must carry 0 coordinate links"
    assert len(ev_arms) == 384, f"Expected 384 strict Tier-1 arms, got {len(ev_arms)}"
    strict_disp = {
        (r["pair_a"], r["pair_b"]): r for r in disp if r["phase3_action"] == "PROMOTE_DIRECTED_PC"
    }
    assert len(strict_disp) == 384
    expected_people = sorted({p for ab in strict_disp for p in ab})
    assert [r["id"] for r in ev_checks] == expected_people
    assert all(r["master_id"] == prof_map[r["id"]]["master_id"] for r in ev_checks)
    arm_map = {(r["a"], r["b"]): r for r in ev_arms}
    assert arm_map.keys() == strict_disp.keys()
    for ab, arm in arm_map.items():
        assert arm["evidence"] == "parent_child" and arm["parent"] == strict_disp[ab]["final_parent"]
        assert arm["copy"] == "unknown" and arm["detection"] is None and isinstance(arm["markers"], int) and arm["markers"] >= 0

    ov_rows = read_tsv("birth_date_overrides.tsv")
    assert len(ov_rows) == 15
    assert {r["person"] for r in ov_rows} == {r["genetic_id"] for r in btypos}
    assert all(r["kind"] == "burial" and int(r["early"]) <= int(r["late"]) and r["age_min"] == "0" and r["age_max"] == "100" for r in ov_rows)

    supp_rows = read_tsv("supplemental_lineages.tsv")
    assert len(supp_rows) == 1
    expected_supp_cols = [
        "genetic_id", "master_id", "system", "assay", "method", "branch",
        "tree", "version", "resolution", "support", "flags",
        "source_accession", "source_run", "source_sha256",
        "build", "orientation", "supporting_ref", "conflicting_ref",
        "missing_ref", "callable_ref", "qc_tier",
    ]
    assert list(supp_rows[0].keys()) == expected_supp_cols
    sr = supp_rows[0]
    assert (sr["genetic_id"], sr["master_id"], sr["system"], sr["assay"], sr["method"],
            sr["branch"], sr["tree"], sr["version"], sr["support"], sr["flags"], sr["qc_tier"]) == (
        "LAK009.AG", "LAK009", "Y", "1240k", "markers", "I-Z58", "YFull", "12.03", "supported", "[]", "HIGH"
    )
    assert sr["source_run"] == "ERR10036376"
    assert sr["source_sha256"] == "9104329634ea7092e1ff661c7deb4846925df066fddab7289cf1a9c5747ff5aa"

    lak_path = read_tsv("lak009_yfull_path.tsv")
    assert any(r["role"] == "path" and r["branch"] == "I-Z58" and int(r["n_der_snps"]) == 1 and int(r["der_reads"]) == 2 for r in lak_path)
    lak_sum = json.loads((OUT / "lak009_yfull_summary.json").read_text(encoding="utf-8"))
    assert lak_sum["sample_id"] == "LAK009.AG" and lak_sum["mq30_reads_scanned"] == 100639

    inp_rows = read_tsv("inputs.tsv")
    assert len(inp_rows) == 3 and any(r["input_id"] == "ERR10036376.bam" for r in inp_rows)

    # 8. Track B1/B2 BAM QC, YFull paths, exported panels, and Stage-2 evidence layer
    b2_qc = read_tsv("track_b2_bam_qc.tsv")
    assert len(b2_qc) == 12
    b2_by_id = {r["genetic_id"]: r for r in b2_qc}
    assert b2_by_id["BPDOM01.AG"]["disposition"] == "ADMITTED_AUTOSOMAL" and b2_by_id["BPDOM01.AG"]["yfull_branch"] == "N-Y4341"
    assert b2_by_id["win001.SG"]["disposition"] == "ADMITTED_AUTOSOMAL" and b2_by_id["win001.SG"]["yfull_branch"] == "R-P312"
    assert b2_by_id["win002.SG"]["disposition"] == "ADMITTED_AUTOSOMAL" and b2_by_id["win002.SG"]["yfull_branch"] == "R-CTS13028"
    assert b2_by_id["HU3B.YCAP"]["yfull_branch"] == "R-ARP5" and b2_by_id["HU52.YCAP"]["yfull_branch"] == "R-ARP5"
    assert sum(1 for r in b2_qc if r["disposition"] == "EXCLUDED_Y_MT_CAPTURE_0_AUT_SNPS") == 9
    for ystem in ("bpdom01", "win001", "win002", "hu3b", "hu52"):
        assert read_tsv(f"{ystem}_yfull_path.tsv")

    lmeu_ppl = list(csv.DictReader((HERE / "track_b_late_medieval_europe/outputs/people.tsv").open(encoding="utf-8"), delimiter="\t"))
    bkia_ppl = list(csv.DictReader((HERE / "track_b_balkans_adriatic_ia/outputs/people.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert len([r for r in lmeu_ppl if r["group"] == "focal"]) == 158
    assert len([r for r in bkia_ppl if r["group"] == "focal"]) == 84

    s2_glob = read_tsv("track_b_stage2/stage2_global_summary.tsv")
    assert len(s2_glob) == 59
    s2_loc = read_tsv("track_b_stage2/local_sensitivity_summary.tsv")
    assert len(s2_loc) == 31
    s2_tracts = read_tsv("track_b_stage2/local_sensitivity_tracts.tsv")
    assert len(s2_tracts) == 90
    s2_trios = read_tsv("track_b_stage2/local_sensitivity_trios.tsv")
    assert len(s2_trios) == 30
    s2_disp = read_tsv("track_b_stage2/final_disposition.tsv")
    assert len(s2_disp) == 59
    s2_dc = Counter(r["disposition"] for r in s2_disp)
    assert s2_dc["promoted_measured_link"] == 13
    assert s2_dc["control_already_surface_linked"] == 1
    assert s2_dc["null_global_0cm"] == 45

    tb_ev_lines = [
        json.loads(ln)
        for ln in (OUT / "track_b_stage2/evidence_layer.jsonl").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    tb_hdr, tb_body = tb_ev_lines[0], tb_ev_lines[1:]
    assert tb_hdr["kind"] == "evidence_layer" and tb_hdr["schema"] == 1 and tb_hdr["build"] == "GRCh37"
    assert tb_hdr["min_cm"] == "4" and tb_hdr["map_id"] == "grch37_1240k_std"
    tb_checks = [r for r in tb_body if r["kind"] == "person_check"]
    tb_links = [r for r in tb_body if r["kind"] == "link"]
    tb_arms = [r for r in tb_body if r["kind"] == "arm"]
    assert len(tb_checks) == 13 and len(tb_links) == 64 and len(tb_arms) == 13
    assert len({(r["a"], r["b"]) for r in tb_links}) == 13

    print(
        "Study 66 Track A + Track B verification PASSED "
        f"(34+ TSVs + Track A evidence_layer.jsonl [384 directed PC, 509 person_check] + "
        f"Track B panels [late_medieval_early_modern_europe 158, balkans_adriatic_ia 84] + "
        f"Track B Stage-2 evidence_layer.jsonl [64 zero-null tracts across 13 pairs, 13 person_check] + "
        f"birth_date_overrides.tsv [15] + supplemental_lineages.tsv [LAK009.AG I-Z58] + "
        f"FLAGSHIP_DOSSIERS.md: {len(profs)} profiles across {len(cov)} panels, {len(disp)} audited PC pairs -> "
        f"{acts['PROMOTE_DIRECTED_PC']} strict + {acts['PROMOTE_DIRECTED_PC_LOW_TV_CAVEAT']} low-TV-caveat directed PC "
        f"[0 cycles, 0 multi-father/mother, 0 non-Wang maternal mt conflicts], "
        f"{ori_tiers['TIER1_OPPOSITE_SEX_LOCO_INVERTS_AADR'] + 1} opposite-sex AADR role swaps fixed, "
        f"{acts['REJECT_NON_PC_AADR_ERROR']} non-PC rejected, {acts['BLOCKED_HOLD']} held)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
