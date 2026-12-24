#!/usr/bin/env python3
"""Standalone offline verification suite for Study 54 (54_slavic_period/).

Verifies:
  1. Provenance digests (outputs/inputs.tsv) and exclusion ledger (outputs/excluded.tsv).
  2. Cohort deduplication (526 >=20k -> 492 unique focal + 34 duplicate_within_pkg),
     PC2001 inverted-date fix, and 22-autosome duplicate audit (42 holds across 27 clusters
     + 4 refuted .janno Relation_To=identical typos + 4 mt-discordant clusters).
  3. Regional Adaptive Kinship main + tv_only screens (schedule-replay invariance,
     both_alleles_excess + TV-deficit gates, 295 main + 40 tv_only-rescued links).
  4. Cross-panel null (0 duplicates, 0 biological kin vs 27-panel release) and
     6/6 Niederwünsch <-> Steuden Stage-2 validation + 4/4 Steuden first-degree calls.
  5. Standalone portable panel.jsonl / evidence.jsonl integrity (optional Panel.read
     check via --builder), clusters.tsv (42 clusters, 2 cross-site), and monotonic
     trees.tsv extension (5,721 -> 5,777).
  6. Public-data path boundary (zero private/machine paths in tracked files).
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pair_lookup(rows: list[dict[str, str]], k1: str = "a", k2: str = "b") -> dict[tuple[str, str], dict[str, str]]:
    return {tuple(sorted((r[k1], r[k2]))): r for r in rows}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional path to genetic-network-discovery checkout")
    args = ap.parse_args()

    # 1. Provenance & exclusions
    inputs = load_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 12, f"Expected 12 provenance inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0

    excluded = load_tsv(OUT / "excluded.tsv")
    assert len(excluded) == 64, f"Expected 64 <20k exclusions, got {len(excluded)}"
    assert any(r["genetic_id"] == "LAU001" for r in excluded)

    # 2. People, PC2001 date correction, and 22-autosome duplicate audit
    people = load_tsv(OUT / "people.tsv")
    assert len(people) == 526, f"Expected 526 >=20k profiles, got {len(people)}"
    focal = [r for r in people if r["group"] == "focal"]
    dups_dropped = [r for r in people if r["group"] == "duplicate_within_pkg"]
    assert len(focal) == 492 and len(dups_dropped) == 34
    pby = {r["genetic_id"]: r for r in people}
    assert pby["PC2001"]["early"] == "634" and pby["PC2001"]["late"] == "776"
    assert "inverted_janno_date_corrected" in pby["PC2001"]["qc_flags"]

    ident = load_tsv(OUT / "identity.tsv")
    holds = [r for r in ident if r["status"] in ("hold", "sparse_hold")]
    typos = [r for r in ident if r["status"] == "janno_typo_unrelated"]
    assert len(holds) == 42, f"Expected 42 autosomal duplicate holds, got {len(holds)}"
    assert sum(1 for r in holds if r["janno_identical"] == "0") == 7
    assert len(typos) == 4, f"Expected 4 refuted janno typo pairs, got {len(typos)}"
    typo_pairs = {tuple(sorted((r["a"], r["b"]))) for r in typos}
    assert typo_pairs == {
        ("BBC033", "OBM004"),
        ("NDW039", "NDW106"),
        ("NDW039", "NDW170"),
        ("NDW118", "NDW131"),
    }
    for rescued in ("OBM004", "NDW039", "NDW118"):
        assert pby[rescued]["group"] == "focal", f"Typo victim {rescued} must remain focal"

    dup_cl = load_tsv(OUT / "duplicate_clusters.tsv")
    assert len(dup_cl) == 27
    assert sum(1 for r in dup_cl if r["mt_discordant"] == "1") == 4

    # 3. Regional Adaptive Kinship main + tv_only screens
    assert len(load_tsv(OUT / "main_fit.tsv")) == 6
    assert len(load_tsv(OUT / "tv_only_fit.tsv")) == 6

    ml = load_tsv(OUT / "main_leads.tsv")
    mw = load_tsv(OUT / "main_windows.tsv")
    tl = load_tsv(OUT / "tv_only_leads.tsv")
    tw = load_tsv(OUT / "tv_only_windows.tsv")
    assert len(ml) == 378 and len(mw) == 317
    assert len(tl) == 411 and len(tw) == 357
    for r in ml + tl:
        assert r["priority_votes_fwd"] == r["priority_votes_rev"], f"Schedule mismatch on {r['a']} x {r['b']}"
        assert r["priority_window_fwd"] == r["priority_window_rev"]

    ml_by = pair_lookup(ml)
    tl_by = pair_lookup(tl)
    ndw159_10 = ml_by[("NDW159", "SDN010")]
    assert int(ndw159_10["reproducible"]) == 1 and int(ndw159_10["priority_votes_fwd"]) == 18
    assert ndw159_10["priority_window_fwd"] == "5:81.86:93.86"
    assert int(tl_by[("NDW159", "SDN010")]["reproducible"]) == 1
    assert tl_by[("NDW159", "SDN010")]["priority_window_fwd"] == "5:81.86:93.86"
    assert int(ml_by[("NDW159", "SDN011")]["reproducible"]) == 1
    assert int(ml_by[("NDW159", "SDN011")]["priority_votes_fwd"]) == 20

    # 4. Stage-2 cross-panel null & Niederwünsch <-> Steuden validation + first-degree review
    s2 = pair_lookup(load_tsv(OUT / "cross_panel_and_stage2.tsv"))
    assert len(s2) == 8
    for cp in (("BRC013_Brucken", "I13128.AG"), ("KRW009", "PCA0146.SG")):
        assert s2[cp]["verdict"] == "unrelated_background"
        assert int(s2[cp]["n_tracts_4way"]) == 0
    for cs in (
        ("NDW159", "SDN010"),
        ("NDW159", "SDN011"),
        ("NDW159", "SDN009"),
        ("NDW159", "SDN008"),
        ("NDW159", "SDN007"),
        ("NDW061", "SDN022"),
    ):
        assert s2[cs]["verdict"] == "validated_cross_site_kin"
        assert s2[cs]["loco_tv"] == "22/22"

    fd = load_tsv(OUT / "first_degree_steuden.tsv")
    assert len(fd) == 8
    fd_map = {(r["id1"], r["id2"], r["mode"]): r for r in fd}
    for pair in (("SDN008", "SDN010"), ("SDN009", "SDN010"), ("SDN009", "SDN011")):
        for mode in ("all", "tv"):
            r = fd_map[(pair[0], pair[1], mode)]
            assert r["favored"] == "parent_child" and r["strength"] == "strong"
    for mode in ("all", "tv"):
        r = fd_map[("SDN012", "SDN014", mode)]
        assert r["favored"] == "siblings" and r["strength"] == "strong"

    # 5. Standalone panel.jsonl, evidence.jsonl, clusters.tsv, trees.tsv, panel_summary.tsv
    summary = load_tsv(OUT / "panel_summary.tsv")[0]
    assert int(summary["focal_unique_people"]) == 492
    assert int(summary["panel_links_total"]) == 335
    assert int(summary["panel_links_main"]) == 295
    assert int(summary["panel_links_tv_rescued"]) == 40
    assert int(summary["cross_site_panel_links"]) == 2
    assert int(summary["stage2_cross_site_lead_arms"]) == 4
    assert int(summary["evidence_arms_total"]) == 339
    assert int(summary["family_clusters"]) == 42
    assert int(summary["cross_site_clusters"]) == 2

    panel_lines = [json.loads(line) for line in (OUT / "panel.jsonl").read_text(encoding="utf-8").splitlines() if line]
    p_people = [r for r in panel_lines if r["kind"] == "person"]
    p_links = [r for r in panel_lines if r["kind"] == "link"]
    assert len(p_people) == 492 and len(p_links) == 335
    if args.builder is not None:
        sys.path.insert(0, str(args.builder.resolve()))
        from genetic_network.model import Panel
        reloaded = Panel.read(OUT / "panel.jsonl")
        assert reloaded.digest == summary["panel_digest"]
        assert len(reloaded.people) == 492

    ev_lines = [json.loads(line) for line in (OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line]
    ev_births = [r for r in ev_lines if r["kind"] == "birth"]
    ev_arms = [r for r in ev_lines if r["kind"] == "arm"]
    assert len(ev_births) == 492 and len(ev_arms) == 339
    assert sum(1 for r in ev_arms if r["evidence"] == "screen_segment") == 335
    assert sum(1 for r in ev_arms if r["evidence"] == "lead") == 4

    clusters = load_tsv(OUT / "clusters.tsv")
    assert len(clusters) == 42
    assert sum(int(r["cross_site"]) for r in clusters) == 2

    trees = load_tsv(OUT / "trees.tsv")
    assert len(trees) == 5804 and int(summary["trees_added_mt"]) == 56 and int(summary["trees_added_y"]) == 27

    # 5b. Follow-up audits: ISOGG v15.73 Y crosswalk, cross-panel uniparental sweep, SP_C008/C010 trios & fold diagnostic
    ycw = load_tsv(OUT / "y_crosswalk_isogg1573.tsv")
    assert len(ycw) == 228
    assert sum(1 for r in ycw if r["status"] == "exact_observation") == 6
    assert sum(1 for r in ycw if r["status"] == "mapped") == 194
    assert sum(1 for r in ycw if r["status"] == "unmapped") == 28
    ycw_by = {r["person"]: r for r in ycw}
    assert ycw_by["NDW068"]["target_yfull14"] == "R-Y2608"
    assert ycw_by["SDN009"]["target_yfull14"] == "I-CTS10228"
    assert ycw_by["DRH031"]["status"] == "unmapped"  # rejected coarse macro-clade R1

    cum_cw = load_tsv(OUT / "y_crosswalk.tsv")
    assert len(cum_cw) > 250
    sp_cw = [r for r in cum_cw if r["panel"] == "slavic_period"]
    assert sum(1 for r in sp_cw if r["status"] == "mapped") >= 180

    uni = load_tsv(OUT / "uniparental_cross_panel.tsv")
    assert len(uni) == 2294
    assert sum(1 for r in uni if r["system"] == "Y") == 702
    assert sum(1 for r in uni if r["system"] == "mt") == 1592
    assert len({(r["slavic_id"], r["ext_id"]) for r in uni if r["dual_exact"] == "1"}) == 1

    trios = load_tsv(OUT / "sp_c008_c010_trios.tsv")
    assert len(trios) == 130
    t_top = {(r["trio"], r["mode"]): r for r in trios if r["rank"] == "1"}
    assert t_top[("SDN008,SDN009,SDN010", "tv")]["model"] == "ACB/separate_1_1" and int(t_top[("SDN008,SDN009,SDN010", "tv")]["n_within_2ll"]) == 1
    assert t_top[("SDN008,SDN009,NDW159", "tv")]["model"] == "BAC/separate_2_2"
    assert t_top[("SDN013,SDN012,SDN014", "tv")]["model"] == "ABC/parent_siblings" and int(t_top[("SDN013,SDN012,SDN014", "tv")]["n_within_2ll"]) == 1

    fdiag = load_tsv(OUT / "niederwuensch_fold_diagnostic.tsv")
    assert len(fdiag) == 53
    assert sum(1 for r in fdiag if r["main_reason"] == "unstable_prediction") == 33
    assert any(r["leaf_a_f2"] == "R101" or r["leaf_b_f2"] == "R101" for r in fdiag)

    fig_path = HERE / "figures" / "slavic_period_summary.png"
    assert fig_path.exists() and fig_path.stat().st_size > 50_000

    # 6. Public-data path boundary across tracked Study 54 text files
    forbidden = re.compile(
        r"/media/" + r"projectspace|/home/" + r"kir|jewish-" + r"genetics|dna-" + r"analysis",
        re.IGNORECASE,
    )
    checked = 0
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")) + list(OUT.glob("*.jsonl")):
        txt = p.read_text(encoding="utf-8", errors="replace")
        m = forbidden.search(txt)
        assert m is None, f"Forbidden private/local path {m.group(0)!r} found in {p}"
        checked += 1

    print(
        f"PASS: Study 54 verified ({len(focal)} unique focal, {len(p_links)} 12-cM links, "
        f"{len(ev_arms)} evidence arms, {len(holds)} duplicate holds + {len(typos)} refuted janno typos, "
        f"0 cross-panel kin, 2 Niederwünsch<->Steuden female bridges, {len(trees)} tree nodes, "
        f"{checked} tracked files clean)."
    )


if __name__ == "__main__":
    main()
