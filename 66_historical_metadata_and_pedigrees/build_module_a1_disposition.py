#!/usr/bin/env python3
"""Study 66 Module A1 — Unified 452-Pair Final Disposition Builder.

Synthesizes all Phase 1A, Phase 1B, Phase 2A global `0.4.0`, official `hapROH` + `--roh`,
`genetic_kinship 0.2.3` unordered trios, 22-chromosome LOCO `Comparison` checks, the
423-trio opposite-sex role-swap audit (`phase2a_oppsex_role_audit.tsv`), and the
33-trio unconfounded targeted verification pass (`phase2a_targeted_checks.tsv`) into
one auditable `outputs/module_a1_final_disposition.tsv` (452 rows, zero DAG/biology violations).
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def read_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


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


def parse_comparison_orientation(row: dict[str, str], allow_distant: bool = False) -> tuple[str, str, str] | None:
    """Extract airtight (parent, child, rule) from a `stable_preference` (0/22 LOCO) Comparison row."""
    if row["status"] != "stable_preference":
        return None
    people = row["people"].split(",")
    pref = row["preference"]
    if len(people) != 3:
        return None
    a, b, c = people
    # Avoid Island-bottleneck confounded full-sibs calls
    if pref in ("all_three_full_sibs", "c_unrelated"):
        return None
    if pref.startswith("avuncular_") and pref.endswith("_parent"):
        par = pref[len("avuncular_"):-len("_parent")]
        ch = b if par == a else a
        return (par, ch, f"loco_stable:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
    if pref.startswith("parent_sibs_"):
        par = pref[len("parent_sibs_"):]
        ch = b if par == a else a
        return (par, ch, f"loco_stable:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
    if pref.startswith("coparents_of_"):
        ch = pref[len("coparents_of_"):]
        par = b if ch == a else a
        return (par, ch, f"loco_stable:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
    if pref.startswith("half_sibs_of_"):
        par = pref[len("half_sibs_of_"):]
        ch = b if par == a else a
        return (par, ch, f"loco_stable:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
    if allow_distant:
        if pref.startswith("branch_1_2_") and pref.endswith("_parent"):
            par = pref[len("branch_1_2_"):-len("_parent")]
            ch = b if par == a else a
            return (par, ch, f"loco_stable_unconfounded:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
        if pref.startswith("sep_2_") and pref.endswith("_child"):
            ch = pref[len("sep_2_"):-len("_child")]
            par = b if ch == a else a
            return (par, ch, f"loco_stable_unconfounded:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
        if pref.startswith("sep_3_") and pref.endswith("_child"):
            ch = pref[len("sep_3_"):-len("_child")]
            par = b if ch == a else a
            return (par, ch, f"loco_stable_unconfounded:{pref}(+{c},gap={row['all_gap']}/{row['tv_gap']})")
    return None


def main() -> int:
    aud = read_tsv("parent_child_metadata_audit.tsv")
    profs = {r["genetic_id"]: r for r in read_tsv("unified_historical_profiles.tsv")}
    anom = {tuple(sorted((r["pair_a"], r["pair_b"]))): r for r in read_tsv("anomaly_resolution.tsv")}
    ss_map = {tuple(sorted((r["pair_a"], r["pair_b"]))): r for r in read_tsv("samesex_graph_orientation.tsv")}
    p2a = {
        tuple(sorted((r["pair_a"], r["pair_b"]))): r
        for r in read_tsv("phase2a_first_degree_global.tsv")
        if r["pair_kind"] == "audited_pc"
    }
    roh_map = {tuple(sorted((r["pair_a"], r["pair_b"]))): r for r in read_tsv("phase2a_roh_masked_review.tsv")}
    trios = read_tsv("phase2a_afull_trios.tsv")
    comps = read_tsv("phase2a_explicit_comparisons.tsv")
    opp_audit = read_tsv("phase2a_oppsex_role_audit.tsv")
    targeted = read_tsv("phase2a_targeted_checks.tsv")

    assert len(aud) == 452 and len(p2a) == 452

    # Index KFJ LOCO verifications by focal pair
    kfj_pair_loco: dict[tuple[str, str], str] = {}
    for r in comps:
        if r["group"] != "KFJ_LOCO":
            continue
        ppl = r["people"].split(",")
        if r["status"] == "stable_preference":
            if r["preference"] == "coparents_to_child":
                p1, p2, ch = ppl
                kfj_pair_loco[tuple(sorted((p1, ch)))] = f"loco_stable:coparents({p1},{p2}->{ch},gap={r['all_gap']}/{r['tv_gap']})"
                kfj_pair_loco[tuple(sorted((p2, ch)))] = f"loco_stable:coparents({p1},{p2}->{ch},gap={r['all_gap']}/{r['tv_gap']})"
            elif r["preference"] == "p1_parent_p2_uncle":
                p1, p2, ch = ppl
                kfj_pair_loco[tuple(sorted((p1, ch)))] = f"loco_stable:levirate_mother_uncle({p1}->{ch},uncle={p2},gap={r['all_gap']}/{r['tv_gap']})"
            elif r["preference"] == "parent_sibs_KFJ016.AG":
                a, b, c = ppl
                kfj_pair_loco[tuple(sorted((a, b)))] = f"loco_stable:parent_sibs(KFJ016->{a},{c},gap={r['all_gap']}/{r['tv_gap']})"
        elif r["label"] == "KFJ017_KFJ018_KFJ020":
            kfj_pair_loco[("KFJ017.AG", "KFJ018.AG")] = f"trio_grand_mid_KFJ017(+KFJ020,all_gap={r['all_gap']}[L0],tv_gap={r['tv_gap']})"

    # Index 22-chr LOCO same-sex orientations:
    # Only accept 1st-degree models from `comps` (`parent_sibs`, `coparents`, `avuncular`, `half_sibs`),
    # plus `branch_1_2` / `sep_2` / `sep_3` ONLY when verified by the unconfounded `phase2a_targeted_checks.tsv`
    # (which includes `c_unrelated` and `parent_3rd_deg` null guards).
    loco_ss_orient: dict[tuple[str, str], tuple[str, str, str]] = {}
    for r in comps:
        if r["group"] not in ("TIER2_LOCO", "SS_LOCO", "AVUNC_SS", "KFJ_LOCO"):
            continue
        parsed = parse_comparison_orientation(r, allow_distant=False)
        if parsed is None:
            continue
        ppl = r["people"].split(",")
        pair = tuple(sorted((ppl[0], ppl[1])))
        if pair in loco_ss_orient:
            assert loco_ss_orient[pair][:2] == parsed[:2], f"LOCO contradiction on {pair}: {loco_ss_orient[pair]} vs {parsed}"
        else:
            loco_ss_orient[pair] = parsed

    for r in targeted:
        if r["group"] != "SS_RECHECK":
            continue
        parsed = parse_comparison_orientation(r, allow_distant=True)
        if parsed is None:
            continue
        ppl = r["people"].split(",")
        pair = tuple(sorted((ppl[0], ppl[1])))
        if pair in loco_ss_orient:
            assert loco_ss_orient[pair][:2] == parsed[:2], f"Targeted SS contradiction on {pair}: {loco_ss_orient[pair]} vs {parsed}"
        else:
            loco_ss_orient[pair] = parsed

    # Index 22-chr LOCO opposite-sex orientations from `phase2a_oppsex_role_audit.tsv` (1st-degree core ONLY)
    # and `phase2a_targeted_checks.tsv` (unconfounded extended set with `c_unrelated` + `parent_3rd_deg` guards).
    # Explicitly exclude the confounded 3/4-sibling levirate trio (MGS289, MGS323, MGS478), which is resolved
    # by the 4-person levirate comparison + coparents_of_MGS289(MGS323, MGS413).
    loco_opp_orient: dict[tuple[str, str], list[tuple[str, str, str]]] = defaultdict(list)
    for r in opp_audit:
        if r["status"] != "stable_preference":
            continue
        pref = r["preference"]
        if not pref.startswith(("parent_sibs_", "coparents_of_", "avuncular_", "half_sibs_of_")):
            continue
        a, b, c = r["pair_a"], r["pair_b"], r["third"]
        pair = (a, b)
        if pair == ("MGS289.AG", "MGS323.AG") and c == "MGS478.AG":
            # 3/4-sibling Avar levirate marriage (proven in 4-person LEVIRATE_4P check)
            continue
        par, ch = r["resolved_parent"], r["resolved_child"]
        if par in pair and ch in pair:
            loco_opp_orient[pair].append((par, ch, f"loco_oppsex:{pref}(+{c},gap={r['all_gap']}/{r['tv_gap']})"))

    for r in targeted:
        if r["group"] not in ("OPP_RECHECK", "LEVIRATE_CHECK"):
            continue
        parsed = parse_comparison_orientation(r, allow_distant=True)
        if parsed is None:
            continue
        ppl = r["people"].split(",")
        pair = tuple(sorted((ppl[0], ppl[1])))
        if pair in ss_map:
            continue
        loco_opp_orient[pair].append(parsed)

    # Verify ZERO contradictions across all unconfounded opposite-sex LOCO orientations!
    loco_opp_resolved: dict[tuple[str, str], tuple[str, str, str]] = {}
    for pair, evs in loco_opp_orient.items():
        dirs = {(p, c) for p, c, _ in evs}
        assert len(dirs) == 1, f"Opposite-sex LOCO contradiction on {pair}: {evs}"
        par, ch = next(iter(dirs))
        # Prefer shortest/strongest 1st-degree proof first
        evs_sorted = sorted(evs, key=lambda x: (0 if ("parent_sibs" in x[2] or "coparents" in x[2] or "avuncular" in x[2]) else 1, x[2]))
        loco_opp_resolved[pair] = (par, ch, "; ".join(e[2] for e in evs_sorted[:2]))

    # Step 1: Collect Tier-1 airtight orientations for every pair (excluding blocked/rejected pairs)
    non_pc_pairs = {("KFJ017.AG", "KFJ043.AG"), ("MGS022.AG", "MGS423.AG"), ("I1946.AG", "I1947.AG")}
    blocked_pairs = {("ldo048.SG", "ldo249.SG")}

    # Opposite-sex pairs that MUST fail closed (no autosomal 0/22 LOCO verification AND high role-swap risk:
    # unverified WangHofmanováNature2025 M->F pairs, or isolated missing-mtDNA dyads with no 3rd-relative proof)
    oppsex_fail_closed: dict[tuple[str, str], str] = {
        ("ALA001.AG", "ALA038.AG"): "missing_mt_isolated_dyad(ALA001_mt=missing,no_3rd_rel)",
        ("EAS001.SG", "EAS006.AG"): "missing_mt_ambiguous_trio(EAS001_EAS006_mt=missing,trio_ambig)",
        ("RKF103.AG", "RKF107.AG"): "missing_mt_isolated_dyad_age_inverted(RKF103_50-59y_mt=NA_vs_RKF107_35-45y_H5)",
        ("LEO045.AG", "LEO131.AG"): "wang2025_unverified_MF_trio_ambiguous(AADR_wang_mt_corrupted_fail_closed)",
        ("MGS010.AG", "MGS165.AG"): "wang2025_unverified_MF_trio_ambiguous(grand_mid_vs_half_sibs_unresolved)",
        ("MGS069.AG", "MGS126.AG"): "wang2025_unverified_MF_missing_MGS068_in_panel(branch_1_2_non_loco)",
        ("MGS291.AG", "MGS411.AG"): "wang2025_unverified_MF_trio_ambiguous(no_1d_3rd_rel)",
        ("MGS453.AG", "MGS457.AG"): "wang2025_unverified_MF_trio_ambiguous(grand_mid_MGS457_unanchored)",
        ("MLE002.AG", "MLE003.AG"): "wang2025_nested_mt_isolated_dyad(T2f1a_vs_T2f1a1,probable_mother_son_needs_paper_check)",
    }

    # Map pair -> (parent, child, tier, evidence)
    oriented: dict[tuple[str, str], tuple[str, str, str, str]] = {}

    for r in aud:
        pair = tuple(sorted((r["pair_a"], r["pair_b"])))
        if pair in non_pc_pairs or pair in blocked_pairs:
            continue
        if pair in oppsex_fail_closed:
            continue

        # Check explicit anomaly_resolution.tsv (only when resolved_parent is an actual genetic ID in pair)
        if pair in anom:
            ar = anom[pair]
            rp = ar["resolved_parent"]
            if rp in pair:
                rc = pair[1] if rp == pair[0] else pair[0]
                oriented[pair] = (rp, rc, "TIER1_ANOMALY_RESOLVED", f"anomaly_resolution:{ar['root_cause']}")
                continue

        # Opposite-sex pairs: prioritize autosomal LOCO verification (`loco_opp_resolved`),
        # which catches and corrects all AADR opposite-sex role-swap errors!
        sa, sb = profs[pair[0]]["sex_aadr"], profs[pair[1]]["sex_aadr"]
        if {sa, sb} == {"F", "M"}:
            ep, ec = r["effective_parent"], r["effective_child"]
            if pair in loco_opp_resolved:
                par, ch, ev = loco_opp_resolved[pair]
                if par != ep:
                    tier = "TIER1_OPPOSITE_SEX_LOCO_INVERTS_AADR"
                elif r["audit_bucket"] == "REVERSED_AADR_ORDER_CANDIDATE":
                    tier = "TIER1_OPPOSITE_SEX_REVERSED_AADR"
                else:
                    tier = "TIER1_OPPOSITE_SEX_LOCO_VERIFIED"
                oriented[pair] = (par, ch, tier, f"{ev}; sex=({profs[par]['sex_aadr']}->{profs[ch]['sex_aadr']})")
            else:
                # No 1st-degree/unconfounded LOCO proof (e.g. clean isolated dyads with verified mtDNA,
                # or clean Wang F->M exact-mt pairs where 0/28 tested ever inverted, or anchored MGS001->MGS426)
                tier = "TIER1_OPPOSITE_SEX_REVERSED_AADR" if r["audit_bucket"] == "REVERSED_AADR_ORDER_CANDIDATE" else "TIER1_OPPOSITE_SEX"
                mc = mt_compat(profs[ep]["mt_branch"], profs[ec]["mt_branch"])
                ev = f"molecular_sex({profs[ep]['sex_aadr']}->{profs[ec]['sex_aadr']}); mt={mc}"
                if pair == ("MGS001.AG", "MGS426.AG"):
                    ev = "anchored_grand_mid_MGS426(+MGS013,4.29/3.93[L0],MGS426->MGS013); mt=exact(H13a1b)"
                    tier = "TIER1_OPPOSITE_SEX_LOCO_VERIFIED"
                oriented[pair] = (ep, ec, tier, ev)
        elif pair in ss_map:
            sr = ss_map[pair]
            if sr["orientation_tier"] == "TIER1_AIRTIGHT_ORIENTED":
                oriented[pair] = (sr["resolved_parent"], sr["resolved_child"], "TIER1_SAMESEX_MENDELIAN_P1B", sr["tier1_evidence"])
            elif pair in loco_ss_orient:
                par, ch, ev = loco_ss_orient[pair]
                tier = "TIER1_SAMESEX_TIER2_UPGRADED_LOCO" if sr["orientation_tier"] == "TIER2_COPARENT_HYPOTHESIS" else "TIER1_SAMESEX_TRIO_LOCO"
                oriented[pair] = (par, ch, tier, ev)

    # Verify zero contradictions between Phase 1B Tier-1 and LOCO comparisons where both exist
    for pair, (par, ch, ev) in loco_ss_orient.items():
        if pair in oriented:
            assert oriented[pair][:2] == (par, ch), f"Conflict on {pair}: {oriented[pair]} vs {(par, ch, ev)}"

    # Direct non-overlapping radiocarbon orientation for Barc I13837 -> I13835
    if ("I13835.AG", "I13837.AG") not in oriented:
        oriented[("I13835.AG", "I13837.AG")] = (
            "I13837.AG", "I13835.AG", "TIER1_SAMESEX_DIRECT_C14_5SIGMA",
            "direct_c14(I13837:340+-15BP[1481-1635calCE,20-25y] vs I13835:235+-15BP[1644-1797calCE,30-40y])",
        )

    # Step 2: Iterative propagation through:
    # (A) 0/22 LOCO `stable_preference` `grand_mid_*` trios from `phase2a_targeted_checks.tsv`
    #     anchored to a locked Tier-1 directed edge, and
    # (B) Exact Mendelian `<= 1 father / <= 1 mother` uniqueness: if same-sex pair (a, b) of sex S
    #     has node `a` already possessing a locked Tier-1 parent of sex S, then `b` cannot be a second
    #     parent of sex S, mathematically forcing `a -> b`.
    loco_grand_trios: list[tuple[tuple[str, str], str, str, str]] = []
    for r in targeted:
        if r["status"] != "stable_preference" or not r["preference"].startswith("grand_mid_"):
            continue
        ppl = r["people"].split(",")
        if len(ppl) != 3:
            continue
        a, b, c = ppl
        mid = r["preference"][len("grand_mid_"):]
        if mid in (a, b):
            loco_grand_trios.append((
                tuple(sorted((a, b))), c, mid,
                f"loco_stable:grand_mid_{mid}(+{c},gap={r['all_gap']}/{r['tv_gap']})",
            ))

    for _ in range(8):
        added = 0
        # 2A: 0/22 LOCO anchored grand_mid propagation
        for pair, c, mid, desc in loco_grand_trios:
            if pair in oriented or pair in non_pc_pairs or pair in blocked_pairs or pair in oppsex_fail_closed:
                continue
            other = pair[1] if mid == pair[0] else pair[0]
            anchor = oriented.get(tuple(sorted((mid, c))))
            if anchor is None:
                continue
            par_mc, ch_mc, _, _ = anchor
            par_p, ch_p = (other, mid) if par_mc == mid else (mid, other)
            oriented[pair] = (par_p, ch_p, "TIER1_SAMESEX_ANCHORED_DESCENT", f"{desc};anchor={par_mc}->{ch_mc}")
            added += 1

        # 2B: Exact Mendelian <= 1 father / <= 1 mother uniqueness propagation
        parent_by_sex: dict[tuple[str, str], str] = {}
        for _, (par, ch, _, _) in oriented.items():
            sx = profs[par]["sex_aadr"]
            if sx in ("M", "F"):
                parent_by_sex[(ch, sx)] = par
        for r in aud:
            pair = tuple(sorted((r["pair_a"], r["pair_b"])))
            if pair in oriented or pair in non_pc_pairs or pair in blocked_pairs or pair in oppsex_fail_closed:
                continue
            a, b = pair
            sa, sb = profs[a]["sex_aadr"], profs[b]["sex_aadr"]
            if sa != sb or sa not in ("M", "F"):
                continue
            pa = parent_by_sex.get((a, sa))
            pb = parent_by_sex.get((b, sb))
            if pa and not pb:
                oriented[pair] = (a, b, "TIER1_SAMESEX_UNIQUE_PARENT_PROP", f"mendelian_unique_parent({a}_already_has_{sa}_parent={pa}=>{a}->{b})")
                added += 1
            elif pb and not pa:
                oriented[pair] = (b, a, "TIER1_SAMESEX_UNIQUE_PARENT_PROP", f"mendelian_unique_parent({b}_already_has_{sb}_parent={pb}=>{b}->{a})")
                added += 1
            elif pa and pb:
                raise AssertionError(f"Both {a} (parent {pa}) and {b} (parent {pb}) already have a {sa} parent!")
        if not added:
            break

    # Step 3: Classify remaining corroborated (osteology + non-LOCO trio) vs strictly unoriented pairs
    corroborated_tier2: dict[tuple[str, str], tuple[str, str, str]] = {
        ("HNJ014.AG", "HNJ016.AG"): ("HNJ016.AG", "HNJ014.AG", "age(middle vs adolescent)+half_sibs_HNJ016(all_gap=5.35[L0],tv=2.01)"),
        ("I14599.AG", "I16009.AG"): ("I14599.AG", "I16009.AG", "age(mature vs juvenile)+sep_3_I16009(all_gap=5.61[L0],tv=2.96[L1])"),
        ("I6403.AG",  "I6406.AG"):  ("I6403.AG",  "I6406.AG",  "avuncular_I6403(all_gap=18.23[L0],tv=2.99[L1])"),
        ("I8455.AG",  "I8744.AG.TW"): ("I8455.AG", "I8744.AG.TW", "chrom_sens_grand_mid_I8744(+I8454,all=3.63[L1],tv=5.76[L0];anchor=I8744->I8454)"),
        ("RKC033.AG", "RKC042.AG"): ("RKC033.AG", "RKC042.AG", "half_sibs_RKC033(all_gap=2.75[L3],tv=4.96[L0])"),
        ("RKF113.AG", "RKF116.AG"): ("RKF116.AG", "RKF113.AG", "age(middle vs adolescent)+sep_3_RKF113(all=1.52,tv=2.67)"),
        ("RKF026.AG", "RKF027.AG"): ("RKF026.AG", "RKF027.AG", "age_adjacent_graves(25-30y vs 11-13y)"),
        ("I19869.AG", "I19870.AG"): ("I19870.AG", "I19869.AG", "double_burial_ID147255(>50y vs 25-35y)"),
        ("TAQ005.AG", "TAQ018.AG"): ("TAQ018.AG", "TAQ005.AG", "chrom_sens_grand_mid_TAQ005(+TAQ015,all=4.66[L0],tv=2.38[L3];anchor=TAQ005->TAQ015)"),
    }

    # Build final 452-row table
    out_rows = []
    for r in aud:
        a, b = sorted((r["pair_a"], r["pair_b"]))
        pair = (a, b)
        g = p2a[pair]

        # Autosomal verification tier
        if pair in blocked_pairs:
            auto_tier = "BLOCKED_IDENTITY_HOLD"
            auto_ev = f"active_hold(roman_iberia);global_040=({g['all_delta']}/{g['tv_delta']})"
        elif pair == ("KFJ017.AG", "KFJ043.AG"):
            auto_tier = "REJECTED_NON_PC_DEG2_GRANDPARENT"
            auto_ev = f"global_040=({g['all_delta']}/{g['tv_delta']});loco_stable:grand_KFJ043->KFJ020->KFJ017(gap=8.78/10.8)"
        elif pair == ("MGS022.AG", "MGS423.AG"):
            auto_tier = "REJECTED_NON_PC_DEG2_GRANDPARENT"
            auto_ev = f"global_040=({g['all_delta']}/{g['tv_delta']});loco_stable_4p:MGS423->MGS417->MGS022/MGS306(gap=28.87/16.32,40.80/21.88)"
        elif pair == ("I1946.AG", "I1947.AG"):
            auto_tier = "REJECTED_NON_PC_DEG2_LOCAL_BASELINE"
            auto_ev = f"global_040_roh_masked=(+35.79/+0.92,ROH=0/27cM);local_GanjDareh_ratio=0.860/0.844(n=32_pairs,deg2_range)"
        elif g["autosomal_verdict"] == "PC_SUPPORTED_STRONG_BOTH":
            auto_tier = "VERIFIED_PC_GLOBAL_STRONG"
            auto_ev = f"global_040_strong({g['all_delta']}/{g['tv_delta']})"
        elif pair in roh_map and roh_map[pair]["masked_all_favored"] == "parent_child" and roh_map[pair]["masked_tv_favored"] == "parent_child" and roh_map[pair]["masked_all_strength"] == "strong" and roh_map[pair]["masked_tv_strength"] == "strong":
            rm = roh_map[pair]
            auto_tier = "VERIFIED_PC_ROH_MASKED_STRONG"
            auto_ev = f"hapROH=({rm['roh_ge4_a_cm']},{rm['roh_ge4_b_cm']}cM);masked=({rm['masked_all_delta']}/{rm['masked_tv_delta']})"
        elif pair in kfj_pair_loco:
            auto_tier = "VERIFIED_PC_KFJ_TRIO_LOCO"
            auto_ev = kfj_pair_loco[pair]
        elif pair == ("I3718.AG", "I5879.AG"):
            auto_tier = "VERIFIED_PC_TRIO_LOCO_PLUS_ALL_STRONG"
            auto_ev = f"global_040_all={g['all_delta']};loco_stable:avuncular_I5879_parent(+I5890,gap=42.04/18.21)"
        elif g["autosomal_verdict"] in ("PC_SUPPORTED_WEAK_BOTH", "PC_SUPPORTED_TV_STRONG_ALL_BG_OR_DAMAGE_SENSITIVE", "AMBIGUOUS_WEAK"):
            auto_tier = "VERIFIED_PC_LOW_TV_OR_WEAK"
            auto_ev = f"global_040={g['autosomal_verdict']}({g['all_delta']}/{g['tv_delta']},ov={g['raw_ov_all']}/{g['raw_ov_tv']})"
        elif pair == ("I17109.AG", "I8239.AG"):
            rm = roh_map[pair]
            auto_tier = "VERIFIED_PC_LOW_TV_OR_WEAK"
            auto_ev = f"founder_endogamy(adj_tv=0.678,ROH=35/76cM);masked_all={rm['masked_all_delta']}(loco=-23.1..-17.6)"
        else:
            raise AssertionError(f"Unclassified autosomal pair: {pair} ({g['autosomal_verdict']})")

        # Orientation tier & Phase 3 action
        if pair in blocked_pairs:
            ori_tier, fin_par, fin_ch, ori_ev = "BLOCKED_HOLD", "BLOCKED", "BLOCKED", "fail_closed_identity_hold"
            action = "BLOCKED_HOLD"
        elif pair in non_pc_pairs:
            ori_tier, fin_par, fin_ch, ori_ev = "NOT_PARENT_CHILD", "NONE", "NONE", "rejected_non_pc"
            action = "REJECT_NON_PC_AADR_ERROR"
        elif pair in oppsex_fail_closed:
            ori_tier = "UNORIENTED_OPPSEX_ROLE_SWAP_REVIEW"
            fin_par, fin_ch = "unknown", "unknown"
            ori_ev = oppsex_fail_closed[pair]
            action = "KEEP_UNDIRECTED_OR_TIER2_REVIEW"
        elif pair in oriented:
            fin_par, fin_ch, ori_tier, ori_ev = oriented[pair]
            action = "PROMOTE_DIRECTED_PC" if auto_tier != "VERIFIED_PC_LOW_TV_OR_WEAK" else "PROMOTE_DIRECTED_PC_LOW_TV_CAVEAT"
        elif pair in corroborated_tier2:
            fin_par, fin_ch, ori_ev = corroborated_tier2[pair]
            ori_tier = "TIER2_CORROBORATED_NEEDS_PAPER_OR_APPROVAL"
            action = "KEEP_UNDIRECTED_OR_TIER2_REVIEW"
        else:
            ori_tier, fin_par, fin_ch, ori_ev = "UNORIENTED_NO_AIRTIGHT_DIRECTION", "unknown", "unknown", "symmetric_trio_or_isolated_dyad"
            action = "KEEP_UNDIRECTED_RECORDED"

        vs_aadr = "NA"
        if fin_par in pair:
            vs_aadr = "MATCHES_AADR" if fin_par == r["stated_parent"] else "INVERTS_AADR"

        out_rows.append(dict(
            pair_a=a, pair_b=b,
            primary_panel=r["primary_panel"], site=r["site"], publication=r["publication"],
            sex_a=profs[a]["sex_aadr"], sex_b=profs[b]["sex_aadr"],
            aadr_stated_parent=r["stated_parent"], aadr_stated_child=r["stated_child"],
            current_arm_evidence=r["current_arm_evidence"],
            autosomal_tier=auto_tier, autosomal_evidence=auto_ev,
            orientation_tier=ori_tier, final_parent=fin_par, final_child=fin_ch,
            vs_aadr_order=vs_aadr, orientation_evidence=ori_ev,
            phase3_action=action,
        ))

    # =========================================================================
    # STRICT BIOLOGICAL & GRAPH INTEGRITY ASSERTIONS ON ALL PROMOTED DIRECTED EDGES
    # =========================================================================
    promoted = [r for r in out_rows if r["phase3_action"].startswith("PROMOTE_DIRECTED_PC")]
    parents_of: dict[str, list[tuple[str, str]]] = defaultdict(list)
    children_of: dict[str, list[str]] = defaultdict(list)
    for r in promoted:
        p, c = r["final_parent"], r["final_child"]
        assert p in (r["pair_a"], r["pair_b"]) and c in (r["pair_a"], r["pair_b"]) and p != c
        parents_of[c].append((p, profs[p]["sex_aadr"]))
        children_of[p].append(c)

    # 1. Zero multi-father, zero multi-mother, zero >2 parents
    multi_parent_errs = []
    for c, plist in parents_of.items():
        f_pars = [p for p, sx in plist if sx == "F"]
        m_pars = [p for p, sx in plist if sx == "M"]
        if len(plist) > 2 or len(f_pars) > 1 or len(m_pars) > 1:
            multi_parent_errs.append((c, plist))
    assert not multi_parent_errs, f"MULTI-PARENT BIOLOGICAL VIOLATION: {multi_parent_errs}"

    # 2. Strict DAG (zero directed cycles via DFS 3-color)
    color: dict[str, int] = {}
    def dfs(u: str) -> None:
        color[u] = 1
        for v in children_of.get(u, ()):
            st = color.get(v, 0)
            if st == 1:
                raise AssertionError(f"DIRECTED CYCLE DETECTED involving {u} -> {v}")
            if st == 0:
                dfs(v)
        color[u] = 2

    for node in list(children_of.keys()):
        if color.get(node, 0) == 0:
            dfs(node)

    # 3. Zero maternal mtDNA transmission conflicts outside WangHofmanováNature2025
    mt_errs = []
    for r in promoted:
        if "WangHofman" in r["publication"]:
            continue
        p, c = r["final_parent"], r["final_child"]
        if profs[p]["sex_aadr"] == "F":
            mc = mt_compat(profs[p]["mt_branch"], profs[c]["mt_branch"])
            if mc == "conflict":
                mt_errs.append((p, profs[p]["mt_branch"], c, profs[c]["mt_branch"], r["publication"]))
    assert not mt_errs, f"MATERNAL mtDNA TRANSMISSION CONFLICT: {mt_errs}"

    write_tsv(OUT / "module_a1_final_disposition.tsv", out_rows)

    print("=== MODULE A1 FINAL DISPOSITION (n=452 audited AADR parent-child pairs) ===")
    print("INTEGRITY CHECKS PASSED: 0 directed cycles, 0 multi-father/multi-mother/3-parent nodes, 0 non-Wang maternal mtDNA conflicts.")
    print("\nBy autosomal_tier:")
    for k, v in Counter(r["autosomal_tier"] for r in out_rows).most_common():
        print(f"  {k:42s}: {v:3d}")
    print("\nBy orientation_tier:")
    for k, v in Counter(r["orientation_tier"] for r in out_rows).most_common():
        print(f"  {k:44s}: {v:3d}")
    print("\nBy phase3_action:")
    for k, v in Counter(r["phase3_action"] for r in out_rows).most_common():
        print(f"  {k:40s}: {v:3d}")

    ss_out = [r for r in out_rows if (r["pair_a"], r["pair_b"]) in ss_map]
    opp_out = [r for r in out_rows if {r["sex_a"], r["sex_b"]} == {"F", "M"}]
    print(f"\nSame-sex (n={len(ss_out)}) Tier-1 airtight oriented: {sum(1 for r in ss_out if r['orientation_tier'].startswith('TIER1_'))}/{len(ss_out)}")
    for k, v in Counter(r["orientation_tier"] for r in ss_out).most_common():
        print(f"  {k:44s}: {v:3d}")
    print(f"\nOpposite-sex (n={len(opp_out)}) Tier-1 airtight oriented: {sum(1 for r in opp_out if r['orientation_tier'].startswith('TIER1_'))}/{len(opp_out)}")
    for k, v in Counter(r["orientation_tier"] for r in opp_out).most_common():
        print(f"  {k:44s}: {v:3d}")
    print(f"\nTotal Tier-1 oriented pairs inverting AADR stated order: {sum(1 for r in out_rows if r['orientation_tier'].startswith('TIER1_') and r['vs_aadr_order'] == 'INVERTS_AADR')}")
    print(f"  Opposite-sex AADR role swaps fixed (LOCO + Gelabert): {sum(1 for r in out_rows if r['orientation_tier'] == 'TIER1_OPPOSITE_SEX_LOCO_INVERTS_AADR') + 1}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
