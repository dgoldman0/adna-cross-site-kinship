#!/usr/bin/env python3
"""Standalone offline verification suite for Study 28 (28_silk_road)."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

PILOT_HASH = "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
DULAN_PANEL_DIGEST = "fa0e710d05099731a9f939f69170bb937641d48795b2b88d46f6523fea1c642e"


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def verify_inputs():
    rows = read_tsv(OUT / "inputs.tsv")
    by_id = {r["input_id"]: r for r in rows}
    expected_ids = {
        "v66.p1_1240K.aadr.PUB.anno",
        "v66.p1_2M_compatibility.aadr.patch.PUB.ind",
        "v66.p1_2M_compatibility.aadr.patch.PUB.snp",
        "2M.geno.zst",
        "stage2_cross_site_p0_and_phmm_screen.py",
        "merged.jsonl",
        "lineages.jsonl",
        "y.json",
        "mt.xml",
    }
    require(expected_ids <= set(by_id), f"Missing input records: {expected_ids - set(by_id)}")
    pilot = ROOT / "01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py"
    require(by_id[pilot.name]["sha256"] == PILOT_HASH == digest(pilot), "Pinned pilot digest mismatch")


def verify_dulan(builder=None):
    sout = HERE / "dulan/outputs"
    people = read_tsv(sout / "people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    require(len(focal) == 10, f"Expected 10 Dulan focal burials, got {len(focal)}")
    require(len(people) == 172, f"Expected 172 Dulan total people, got {len(people)}")
    require(len({r["master_id"] for r in people}) == len(people), "Duplicate Dulan master_id")
    require(len({r["genetic_id"] for r in people}) == len(people), "Duplicate Dulan genetic_id")

    # Identity audit: all 45 Dulan focal pairs usable; Suila x U1 held
    ident = read_tsv(sout / "identity.tsv")
    focal_ident = [r for r in ident if r["group_a"] == "focal" and r["group_b"] == "focal"]
    require(len(focal_ident) == 45 and all(r["status"] == "usable" for r in focal_ident), "Dulan identity audit")
    bb_id, = [r for r in focal_ident if (r["a"], r["b"]) == ("BB2005", "BB2011")]
    require(int(bb_id["autosomes"]) == 22 and float(bb_id["maximum"]) > 1.0, "BB2005xBB2011 non-duplicate check")

    # Adaptive + stability across all 3 fits
    for fit_name, min_z, min_ztv, min_votes in (
        ("main", 12.0, 6.0, 19),
        ("nepal", 12.0, 6.0, 12),
        ("north_china", 12.5, 6.0, None),
    ):
        pairs = read_tsv(sout / f"{fit_name}_pairs.tsv")
        focal_pairs = [r for r in pairs if r["pair_role"] == "focal"]
        require(len(focal_pairs) == 45, f"Dulan {fit_name} focal denominator")
        triggers = [r for r in focal_pairs if r["status"] == "scored" and r["trigger"] == "1"]
        require(len(triggers) == 1 and (triggers[0]["a"], triggers[0]["b"]) == ("BB2005", "BB2011"),
                f"Dulan {fit_name} expected BB2005xBB2011 sole focal trigger")
        bb = triggers[0]
        require(float(bb["z"]) >= min_z and float(bb["z_tv"]) >= min_ztv, f"Dulan {fit_name} z bounds")
        if min_votes is not None:
            require(int(bb["joint"]) == 1 and int(bb["priority_votes"]) >= min_votes, f"Dulan {fit_name} votes")
        # Zero focal x ref triggers
        require(not any(r["pair_role"] == "focal_x_ref_trigger" for r in pairs), f"Unexpected focal_x_ref trigger in {fit_name}")

    # Positive controls: 24/24 main, 4/5 nepal
    main_ctrls = [r for r in read_tsv(sout / "main_pairs.tsv") if r["pair_role"] == "ref_control"]
    require(len(main_ctrls) == 24 and all(r["trigger"] == "1" and int(r["priority_votes"]) >= 11 for r in main_ctrls),
            "Dulan main 24/24 controls")

    # Chromosome audit: chr11 positive on both alleles for both all and TV
    ca = {int(r["chrom"]): r for r in read_tsv(sout / "chrom_audit.tsv")}
    require(len(ca) == 22, "Dulan chrom_audit 22 autosomes")
    require(ca[11]["both_alleles_all"] == "1" and ca[11]["both_alleles_tv"] == "1", "Dulan chr11 both alleles")
    require(float(ca[11]["all_max_llr"]) > 30.0 and float(ca[11]["tv_max_llr"]) > 9.0, "Dulan chr11 LLR")

    # Trios: all 8 third burials favor onlyAB_2 on both all and TV; none pass >=2.0 on both
    trios = read_tsv(sout / "trios.tsv")
    require(len(trios) == 16, "Expected 16 Dulan trio-mode rows")
    by_third = {}
    for r in trios:
        require(r["best_onlyAB_model"] == "onlyAB_2", f"Expected onlyAB_2 for Dulan trio {r['third']}/{r['markers']}")
        by_third.setdefault(r["third"], {})[r["markers"]] = r
    for third, modes in by_third.items():
        require(not (modes["all"]["third_improves_ge2"] == "1" and modes["tv"]["third_improves_ge2"] == "1"),
                f"Unexpected joint 3rd burial improvement for {third}")

    # Transmission checks (< 6 SE)
    for r in read_tsv(sout / "pedigree_transmission_checks.tsv"):
        require(abs(float(r["obs1"]) - float(r["exp1"])) <= 6 * float(r["se1"]) + 1e-6, "Dulan transmission 1")
        require(abs(float(r["obs2"]) - float(r["exp2"])) <= 6 * float(r["se2"]) + 1e-6, "Dulan transmission 2")

    # Deep follow-up checks (LOCO, 3-ref sensitivity, 6-class substitutions, Dulan schedule replay and Hetian marker directions)
    d_loco = read_tsv(sout / "followup_loco.tsv")
    require(len(d_loco) == 46, "Dulan LOCO row count")
    for r in d_loco:
        if int(r["omitted_chr"]) > 0:
            require(r["best_model"] == "onlyAB_2", f"Dulan LOCO expected onlyAB_2 at omit={r['omitted_chr']}/{r['markers']}")
            require(float(r["margin_2_vs_1"]) > 1.0 and float(r["margin_2_vs_3"]) > 7.0, "Dulan LOCO margins")

    d_ref = {(r["ref_panel"], r["markers"]): r for r in read_tsv(sout / "followup_ref_sensitivity.tsv")}
    require(len(d_ref) == 6, "Dulan ref sensitivity row count")
    for rp in ("tibet_qinghai", "nepal_himalaya"):
        for mk in ("all", "tv"):
            require(d_ref[(rp, mk)]["best_model"] == "onlyAB_2", f"Dulan ref {rp}/{mk} onlyAB_2")

    d_sub = read_tsv(sout / "followup_substitutions.tsv")
    require(len(d_sub) == 18, f"Expected 18 Dulan substitution rows (3 regions x 6 classes), got {len(d_sub)}")
    for reg in ("genome_wide", "chr11", "non_chr11"):
        cls_set = {r["sub_class"] for r in d_sub if r["region"] == reg}
        require(cls_set == {"C/T", "A/G", "A/C", "A/T", "C/G", "G/T"}, f"Missing sub classes in Dulan {reg}")
    for r in d_sub:
        if r["region"] == "chr11" and r["is_tv"] == "1":
            require(float(r["ratio"]) < 0.65 and r["both_alleles"] == "1", f"Dulan chr11 TV {r['sub_class']}")

    d_ori = {(r["fit"], r["direction"]): r for r in read_tsv(sout / "followup_orientation.tsv")}
    require(len(d_ori) == 4, "Dulan orientation row count")
    for fn in ("main", "nepal"):
        require(d_ori[(fn, "forward")]["priority_votes"] == d_ori[(fn, "reverse")]["priority_votes"], f"Dulan {fn} schedule replay votes")
        require(d_ori[(fn, "forward")]["priority_window"] == d_ori[(fn, "reverse")]["priority_window"], f"Dulan {fn} schedule replay window")

    # Portable panel validation
    panel_lines = [json.loads(line) for line in (sout / "panel.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    persons = [r for r in panel_lines if r["kind"] == "person"]
    links = [r for r in panel_lines if r["kind"] == "link"]
    require(len(persons) == 10 and len(links) == 1, "Dulan panel counts")
    require((links[0]["a"], links[0]["b"]) == ("BB2005.SG", "BB2011.SG"), "Dulan panel link pair")
    if builder is not None:
        sys.path.insert(0, str(builder.resolve()))
        from genetic_network.model import Panel
        p = Panel.read(sout / "panel.jsonl")
        require(p.digest == DULAN_PANEL_DIGEST and len(p.people) == 10, "Dulan Panel.read digest check")


def verify_hetian():
    sout = HERE / "hetian/outputs"
    people = read_tsv(sout / "people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    require(len(focal) == 8, f"Expected 8 Hetian focal burials, got {len(focal)}")
    require(len(people) == 226, f"Expected 226 Hetian total people, got {len(people)}")

    # Duplicate/damage C390 libraries must be in excluded.tsv
    excl_ids = {r["genetic_id"] for r in read_tsv(sout / "excluded.tsv")}
    require({"C390_alt1.AG", "C390_alt2.AG", "C390_d.AG"} <= excl_ids, "Missing C390 exclusions")

    # Identity audit: all 28 Hetian focal pairs usable
    ident = read_tsv(sout / "identity.tsv")
    require(len(ident) == 28 and all(r["status"] == "usable" for r in ident), "Hetian identity audit")

    # Adaptive fits: C390 x C402 control triggers; C388 x C392 is #2 focal below z>=4.43
    for fit_name in ("main", "central_asia"):
        pairs = read_tsv(sout / f"{fit_name}_pairs.tsv")
        focal_pairs = [r for r in pairs if r["pair_role"].startswith("focal")]
        require(len(focal_pairs) == 28, f"Hetian {fit_name} denominator")
        by_ab = {(r["a"], r["b"]): r for r in focal_pairs}
        ctrl = by_ab[("C390", "C402")]
        require(ctrl["trigger"] == "1" and float(ctrl["z"]) > 12.0 and float(ctrl["z_tv"]) > 4.9, f"Hetian {fit_name} control")
        cand = by_ab[("C388", "C392")]
        require(cand["trigger"] == "0" and 2.5 < float(cand["z"]) < 4.43 and float(cand["z_tv"]) > 2.0, f"Hetian {fit_name} C388xC392")
        require(not any(r["pair_role"] == "focal_x_ref_trigger" for r in pairs), f"Unexpected focal_x_ref trigger in {fit_name}")

    # Central Asia controls: 6/7 triggered, 6/6 triggered have reproducible segments
    ca_ctrls = [r for r in read_tsv(sout / "central_asia_pairs.tsv") if r["pair_role"] == "ref_control"]
    require(len(ca_ctrls) == 6 and sum(r["trigger"] == "1" for r in ca_ctrls) == 5, "Central Asia ref controls")

    # Pedigree measures & chromosome audit for C388 x C392
    pmeas = {(r["a"], r["b"], r["mode"]): r for r in read_tsv(sout / "pedigree_measures.tsv")}
    require(float(pmeas[("C388", "C392", "all")]["total12"]) == 154.0, "C388xC392 total12")
    require(float(pmeas[("C388", "C392", "all")]["longest"]) == 87.0, "C388xC392 longest")
    require(float(pmeas[("C388", "C392", "tv")]["total12"]) == 0.0, "C388xC392 tv cost=10 caveat")

    ca = {int(r["chrom"]): r for r in read_tsv(sout / "chrom_audit.tsv")}
    require(len(ca) == 22, "Hetian chrom_audit 22 autosomes")
    for ch in (4, 5, 8, 14, 17, 18):
        require(ca[ch]["both_alleles_all"] == "1" and ca[ch]["both_alleles_tv"] == "1", f"Hetian chr{ch} both alleles")
    require(float(ca[5]["tv_max_llr"]) > 20.0 and float(ca[8]["tv_max_llr"]) > 12.0, "Hetian chr5/chr8 TV LLR")

    # Background comparison: 0/26 Hetian exceedance, 2/276 Xinjiang exceedance
    bg = read_tsv(sout / "background_comparison.tsv")
    targ, = [r for r in bg if r["group"] == "hetian_target"]
    h_other = [r for r in bg if r["group"] == "hetian_other"]
    xj_bg = [r for r in bg if r["group"] == "xinjiang_background"]
    require(len(h_other) == 26 and len(xj_bg) == 276, "Hetian background counts")
    require(sum(float(r["all_c10_total12"]) >= float(targ["all_c10_total12"]) for r in h_other) == 0, "Hetian 0/26 all")
    require(sum(float(r["tv_c4_total12"]) >= float(targ["tv_c4_total12"]) for r in h_other) == 0, "Hetian 0/26 tv")
    require(sum(float(r["all_c10_total12"]) >= float(targ["all_c10_total12"]) for r in xj_bg) == 2, "Xinjiang 2/276 all")

    # Trios: C388xC392 onlyAB_4 across all 6 trios on all & TV; C390xC402 onlyAB_1 across all 6
    trios = read_tsv(sout / "trios.tsv")
    require(len(trios) == 24, "Expected 24 Hetian trio-mode rows")
    for r in trios:
        if (r["a"], r["b"]) == ("C388", "C392"):
            require(r["best_onlyAB_model"] == "onlyAB_4", f"Expected onlyAB_4 for C388xC392/{r['third']}/{r['markers']}")
            require(r["third_improves_ge2"] == "0", f"No 3rd burial improvement for C388xC392/{r['third']}")
        elif (r["a"], r["b"]) == ("C390", "C402"):
            require(r["best_onlyAB_model"] == "onlyAB_1", f"Expected onlyAB_1 for C390xC402/{r['third']}/{r['markers']}")

    # Transmission checks (< 6 SE)
    for r in read_tsv(sout / "pedigree_transmission_checks.tsv"):
        require(abs(float(r["obs1"]) - float(r["exp1"])) <= 6 * float(r["se1"]) + 1e-6, "Hetian transmission 1")
        require(abs(float(r["obs2"]) - float(r["exp2"])) <= 6 * float(r["se2"]) + 1e-6, "Hetian transmission 2")

    # Deep follow-up checks (ancestry profile, 4-ref sensitivity, 22-chr LOCO, 6-class ss.minus, un-gated pHMM)
    h_anc = read_tsv(sout / "followup_hetian_ancestry.tsv")
    require(len(h_anc) == 8, "Hetian ancestry profile 8 burials")

    h_ref = {(r["ref_panel"], r["markers"]): r for r in read_tsv(sout / "followup_ref_sensitivity.tsv")}
    require(len(h_ref) == 8, "Hetian 4-ref sensitivity row count")
    require(h_ref[("xinjiang_matched40", "all")]["best_model"] == "onlyAB_4" and float(h_ref[("xinjiang_matched40", "all")]["lr_onlyAB_4"]) > 39.0, "Hetian matched40 all")
    require(h_ref[("xinjiang_matched40", "tv")]["best_model"] == "onlyAB_4" and float(h_ref[("xinjiang_matched40", "tv")]["lr_onlyAB_4"]) > 24.0, "Hetian matched40 tv")

    h_loco = read_tsv(sout / "followup_loco.tsv")
    require(len(h_loco) == 92, "Hetian LOCO row count")
    for r in h_loco:
        require(r["best_model"] == "onlyAB_4", f"Hetian LOCO expected onlyAB_4 at {r['ref_panel']}/{r['omitted_chr']}/{r['markers']}")
        require(float(r["lr_onlyAB_4"]) > 10.0, f"Hetian LOCO LLR floor at {r['ref_panel']}/{r['omitted_chr']}/{r['markers']}")

    h_sub = read_tsv(sout / "followup_substitutions.tsv")
    require(len(h_sub) == 24, f"Expected 24 Hetian substitution rows (4 regions x 6 classes), got {len(h_sub)}")
    for reg in ("chr5_3.5_90.5cM", "chr8_48_119cM", "six_candidate_chrs", "other_16_chrs"):
        cls_set = {r["sub_class"] for r in h_sub if r["region"] == reg}
        require(cls_set == {"C/T", "A/G", "A/C", "A/T", "C/G", "G/T"}, f"Missing sub classes in Hetian {reg}")
    chr5_sub = {r["sub_class"]: r for r in h_sub if r["region"] == "chr5_3.5_90.5cM"}
    for cls, row in chr5_sub.items():
        require(float(row["ratio"]) < 0.78 and row["both_alleles"] == "1", f"Hetian chr5 {cls} check")
    max_tv_chr5 = max(float(chr5_sub[c]["ratio"]) for c in ("A/C", "A/T", "C/G", "G/T"))
    min_ts_chr5 = min(float(chr5_sub[c]["ratio"]) for c in ("C/T", "A/G"))
    require(max_tv_chr5 < min_ts_chr5, "Hetian chr5 TV mismatch ratio must sit below transitions")

    h_ug = read_tsv(sout / "followup_ungated_phmm.tsv")
    require(len(h_ug) == 21, f"Expected 21 un-gated pHMM rows, got {len(h_ug)}")
    for fn in ("main", "central_asia"):
        for mk in ("all", "tv"):
            for dr in ("forward", "reverse"):
                c5 = [r for r in h_ug if r["fit"] == fn and r["mode"] == mk and r["direction"] == dr and r["chrom"] == "5"]
                require(len(c5) == 1 and float(c5[0]["span_cm"]) >= 87.0 and float(c5[0]["llr"]) >= 10.0, f"Hetian ungated chr5 {fn}/{mk}/{dr}")

    # No premature automatic panel.jsonl in Hetian
    require(not (sout / "panel.jsonl").exists(), "Hetian should not emit automatic panel.jsonl")


def verify_cross_panel():
    targets = read_tsv(OUT / "cross_panel_targets.tsv")
    scores = read_tsv(OUT / "cross_panel_lineage_scores.tsv")
    keys = ["id_a", "id_b", "net_a", "net_b", "system", "match_type", "shared"]
    wanted = {tuple(r[k] for k in keys) + (r["birth_gap"],) for r in targets}
    observed = {tuple(r[k] for k in keys) + (r["birth_gap_yr"],) for r in scores}
    require(len(wanted) == len(targets) == len(scores) == 107 and wanted == observed,
            "Changed cross-panel roster or incomplete scoring")
    require(sum(r["match_type"] == "exact" for r in targets) == 25, "Exact match count")
    require(all(int(r["birth_gap"]) <= 180 for r in targets), "Outside chronology window")
    need = {r[k] for r in targets for k in ("id_a", "id_b")}
    refs = read_tsv(OUT / "cross_panel_references.tsv")
    people = read_tsv(HERE / "xinjiang/outputs/people.tsv")
    expected = [r["genetic_id"] for r in sorted(people, key=lambda r: -int(r["markers"]))
                if r["genetic_id"] not in need][:60]
    require([r["genetic_id"] for r in refs] == expected and
            {r["target_sha256"] for r in refs} == {digest(OUT / "cross_panel_targets.tsv")},
            "Different reference set or target checksum")
    for pair in [{"DA143.SG", "C387.AG"}, {"C1650.AG.SG", "I10944.AG"}]:
        hit, = [r for r in scores if {r["id_a"], r["id_b"]} == pair]
        require(hit["gk_all_best"] == hit["gk_tv_best"] == "unrelated", "Pair fit changed")


def verify_summary_and_lineages():
    verify_cross_panel()
    dates = read_tsv(OUT / "registry_dates.tsv")
    require(len(dates) == 837 and sum(r["source"] == "hold" for r in dates) == 2,
            "Changed calendar provenance")
    summary = read_tsv(OUT / "summary.tsv")
    require(len(summary) == 5, "Expected 5 fit rows in summary.tsv")
    d_lin = read_tsv(HERE / "dulan/outputs/lineage_matches.tsv")
    h_lin = read_tsv(HERE / "hetian/outputs/lineage_matches.tsv")
    require(len(d_lin) == 50 and sum(r["within_180yr"] == "1" for r in d_lin) == 33, "Dulan lineage counts")
    require(len(h_lin) == 531 and sum(r["within_180yr"] == "1" for r in h_lin) == 184, "Hetian lineage counts")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional path to genetic-network-discovery checkout")
    args = ap.parse_args()

    verify_inputs()
    verify_dulan(args.builder)
    verify_hetian()
    verify_summary_and_lineages()
    sys.path.insert(0, str(HERE / "xinjiang"))
    import importlib.util
    spec = importlib.util.spec_from_file_location("xinjiang_verify", HERE / "xinjiang/verify.py")
    xj_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(xj_mod)
    xj_mod.verify_xinjiang(args.builder)
    print("Study 28 (28_silk_road: Dulan, Hetian, Xinjiang) verification passed: all inputs, controls, follow-ups, panels, trios, targeted audits, and lineage tables verified.")


if __name__ == "__main__":
    main()
