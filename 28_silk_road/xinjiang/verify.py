#!/usr/bin/env python3
"""Standalone offline verification suite for Substudy 28C (28_silk_road/xinjiang)."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
ROOT = STUDY.parent
sys.path.insert(0, str(ROOT / "03_adaptive_kinship"))
from schedule_replay import check_export

OUT = HERE / "outputs"

PILOT_HASH = "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
XINJIANG_PANEL_DIGEST = "3db565058290aca6d2ad44e901836960e8f2d8cc0ce53d3c56fa78df37ba7d66"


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


def verify_xinjiang(builder=None):
    # 1. Inputs & pinned pilot hash
    inputs = {r["input_id"]: r for r in read_tsv(OUT / "inputs.tsv")}
    expected_ids = {
        "v66.p1_1240K.aadr.PUB.anno",
        "v66.p1_2M_compatibility.aadr.patch.PUB.ind",
        "v66.p1_2M_compatibility.aadr.patch.PUB.snp",
        "2M.geno.zst",
        "stage2_cross_site_p0_and_phmm_screen.py",
    }
    require(expected_ids <= set(inputs), f"Missing Xinjiang inputs: {expected_ids - set(inputs)}")
    pilot = ROOT / "01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py"
    require(inputs[pilot.name]["sha256"] == PILOT_HASH == digest(pilot), "Xinjiang pinned pilot hash mismatch")

    # 2. Roster, exclusions, and recorded controls
    people = read_tsv(OUT / "people.tsv")
    require(len(people) == 153, f"Expected 153 Xinjiang people, got {len(people)}")
    require(len({r["master_id"] for r in people}) == 153, "Duplicate Xinjiang master_id")
    require(len({r["genetic_id"] for r in people}) == 153, "Duplicate Xinjiang genetic_id")
    require(len({r["site"] for r in people}) == 38, "Expected 38 Xinjiang sites")
    eras = {e: sum(r["era"] == e for r in people) for e in ("bronze_age", "iron_age", "historical")}
    require(eras == {"bronze_age": 27, "iron_age": 109, "historical": 17}, f"Unexpected era split: {eras}")

    excluded = read_tsv(OUT / "excluded.tsv")
    require(len(excluded) == 50, f"Expected 50 excluded Xinjiang rows, got {len(excluded)}")
    rels = read_tsv(OUT / "relationships.tsv")
    rel_pairs = {(r["a"], r["b"]): r["archive_relation"] for r in rels}
    require(rel_pairs == {("C1699", "C1703"): "2.0d", ("C390", "C402"): "1.0d"}, f"Unexpected AADR controls: {rel_pairs}")

    # 3. Identity audit: 0 holds, 22 autosome centers
    ident = read_tsv(OUT / "identity.tsv")
    require(not any(r["status"] == "hold" for r in ident), "Unexpected identity hold in Xinjiang")
    centers = read_tsv(OUT / "identity_centers.tsv")
    require(len(centers) == 22, "Expected 22 autosome centers")

    # 4. Summary & era-stratified leads
    summary = {r["fit"]: r for r in read_tsv(OUT / "summary.tsv")}
    require(set(summary) == {"main", "ia_hist", "bronze_age"}, "Expected 3 fits in summary.tsv")
    require(int(summary["main"]["triggered"]) == 19 and int(summary["main"]["reproducible_segments"]) == 15, "main counts")
    require(int(summary["main"]["aadr_controls_triggered"]) == 2, "main 2/2 controls")
    require(int(summary["ia_hist"]["triggered"]) == 16 and int(summary["ia_hist"]["reproducible_segments"]) == 14, "ia_hist counts")
    require(int(summary["bronze_age"]["triggered"]) == 2 and int(summary["bronze_age"]["reproducible_segments"]) == 1, "bronze_age counts")

    check_export(OUT, read_tsv)
    main_leads = read_tsv(OUT / "main_leads.tsv")
    repro_main = [
        r for r in main_leads
        if r["trigger"] == "1" and r["joint"] == "1" and r["priority_votes_fwd"] != "NA" and int(r["priority_votes_fwd"]) >= 11
    ]
    require(len(repro_main) == 15, f"Expected 15 reproducible main pairs, got {len(repro_main)}")
    for r in repro_main:
        require(r["geography"] == "within_site", f"Unexpected cross-site reproducible trigger: {r['a']}x{r['b']}")
        require(r["priority_votes_fwd"] == r["priority_votes_rev"], f"Schedule replay mismatch on {r['a']}x{r['b']}")

    # Bronze Age check on C1701 x C3349
    ba_by_ab = {(r["a"], r["b"]): r for r in read_tsv(OUT / "bronze_age_leads.tsv")}
    require(ba_by_ab[("C1701", "C3349")]["joint"] == "0", "C1701xC3349 must have joint==0 in bronze_age fit")
    require(ba_by_ab[("C1699", "C1703")]["priority_votes_fwd"] == "20", "C1699xC1703 BA control votes")

    # Consensus windows
    wins = {(r["a"], r["b"]): r for r in read_tsv(OUT / "main_windows.tsv")}
    require(len(wins) == 16, f"Expected 16 main_windows rows, got {len(wins)}")
    require(wins[("C812", "C822")]["both_alleles_excess"] == "0", "C812xC822 narrow window r11 note")

    # 5. Pedigree measures, clusters, hub-centered trios, and targeted era/edge audit
    pmeas = read_tsv(OUT / "pedigree_measures.tsv")
    require(len(pmeas) == 57, f"Expected 57 pedigree_measures rows, got {len(pmeas)}")
    pm_by_abm = {(r["a"], r["b"], r["mode"]): float(r["total12"]) for r in pmeas}
    for pair in (("C2032", "C2043"), ("C1235", "C1633"), ("C2043", "C2045")):
        require(pm_by_abm[(pair[0], pair[1], "all")] == 0.0, f"Expected 0 cM on {pair}")

    clusters = read_tsv(OUT / "clusters.tsv")
    require(len(clusters) == 15 and sum(int(r["size"]) >= 3 for r in clusters) == 4, "Cluster counts")
    trios = {(r["cluster_id"], r["markers"]): r for r in read_tsv(OUT / "trios.tsv")}
    require(len(trios) == 8, "Expected 8 trio-mode rows")
    # Hub-centered Zhagunluke trios
    c10_all, c10_tv = trios[("XJ_C10", "all")], trios[("XJ_C10", "tv")]
    require((c10_all["a"], c10_all["b"], c10_all["c"]) == ("C3671", "C833", "C830"), "XJ_C10 hub ordering")
    require(float(c10_all["best_log_ratio"]) > 490.0 and float(c10_tv["best_log_ratio"]) > 320.0, "XJ_C10 LLR")
    require(set(c10_tv["models_within_2ll"].split(",")) == {"descent_2_3", "reverse_2_3", "branches_2_3"}, "XJ_C10 TV models")
    c15_all, c15_tv = trios[("XJ_C15", "all")], trios[("XJ_C15", "tv")]
    require((c15_all["a"], c15_all["b"], c15_all["c"]) == ("C814", "C812", "C822"), "XJ_C15 hub ordering")
    require(float(c15_all["best_log_ratio"]) > 330.0 and c15_tv["models_within_2ll"] == "separate_2_1", "XJ_C15 TV separate_2_1")

    audit = {(r["a"], r["b"], r["ref_panel"], r["markers"]): r for r in read_tsv(OUT / "targeted_audit.tsv")}
    require(len(audit) == 30, f"Expected 30 targeted_audit rows, got {len(audit)}")
    # C1701 x C3349 collapse on ba_only
    for mode in ("all", "tv"):
        row = audit[("C1701", "C3349", "ba_only", mode)]
        require(float(row["pm_all_c10_total12"]) == 0.0 and row["gw_both_alleles"] == "0", f"C1701xC3349 ba_only {mode}")
    # C3671 x C830 third edge of XJ_C10
    for ref in ("all100", "ia_hist"):
        require(float(audit[("C3671", "C830", ref, "all")]["lr_best"]) > 95.0, f"C3671xC830 {ref} all")
        require(float(audit[("C3671", "C830", ref, "tv")]["lr_best"]) > 40.0, f"C3671xC830 {ref} tv")
        require(float(audit[("C3671", "C830", ref, "tv")]["pm_tv_c6_total12"]) >= 290.0, f"C3671xC830 {ref} pm_tv_c6")
    # C814 x C822 third edge of XJ_C15 unrelated
    for ref in ("all100", "ia_hist"):
        for mode in ("all", "tv"):
            require(audit[("C814", "C822", ref, mode)]["best_model"] == "unrelated", f"C814xC822 {ref}/{mode} unrelated")
    # C812 x C822 genome-wide both alleles positive & onlyAB_1
    for ref in ("all100", "ia_hist"):
        for mode in ("all", "tv"):
            row = audit[("C812", "C822", ref, mode)]
            require(row["best_model"] == "onlyAB_1" and row["gw_both_alleles"] == "1", f"C812xC822 {ref}/{mode}")

    # 5b. Unordered 0.2.1 distant-kinship trios and third-edge / Simutasi checks
    dtrios = {(r["cluster_id"], r["ref_panel"], r["markers"]): r for r in read_tsv(OUT / "distant_trios.tsv")}
    require(len(dtrios) == 12, f"Expected 12 distant_trios rows, got {len(dtrios)}")
    for ref in ("all_outside", "ia_hist_outside"):
        for mode in ("all", "tv"):
            d1 = dtrios[("XJ_D01", ref, mode)]
            require(d1["centres_within_2ll"] == "C1647" and float(d1["gain_over_single_pair"]) > 20.0, f"XJ_D01 {ref}/{mode}")
            d2 = dtrios[("XJ_D02", ref, mode)]
            require(d2["top_templates"] == "siblingsAB" and float(d2["gain_over_single_pair"]) == 0.0, f"XJ_D02 {ref}/{mode}")
            d3 = dtrios[("XJ_D03", ref, mode)]
            require(d3["centres_within_2ll"] == "C785" and float(d3["gain_over_single_pair"]) > 19.0, f"XJ_D03 {ref}/{mode}")
    dcent = read_tsv(OUT / "distant_trio_centres.tsv")
    require(len(dcent) == 36, f"Expected 36 distant_trio_centres rows, got {len(dcent)}")
    dedges = {(r["a"], r["b"], r["ref_panel"], r["markers"]): r for r in read_tsv(OUT / "distant_third_edges.tsv")}
    require(len(dedges) == 32, f"Expected 32 distant_third_edges rows, got {len(dedges)}")
    for ref in ("all_outside", "ia_hist_outside"):
        for mode in ("all", "tv"):
            require(dedges[("C1646", "C1649", ref, mode)]["best_model"] == "unrelated", f"C1646xC1649 {ref}/{mode}")
            require(float(dedges[("C1646", "C1647", ref, mode)]["pm_tv_c6_total12"]) >= 280.0, f"C1646xC1647 {ref}/{mode}")
            require(float(dedges[("C1647", "C1649", ref, mode)]["pm_tv_c6_total12"]) >= 220.0, f"C1647xC1649 {ref}/{mode}")
            require(dedges[("C1678", "C1679", ref, mode)]["best_model"] == "onlyAB_4", f"C1678xC1679 {ref}/{mode}")

    # 5c. Kumar et al. (2022, Science) Supplementary Tables S1 & S2 cross-check
    kcc = read_tsv(OUT / "kumar2022_crosscheck.tsv")
    ksum = {r["metric"]: r["value"] for r in read_tsv(OUT / "kumar2022_s2_summary.tsv")}
    require(len(kcc) == 31 and len(ksum) == 11, "Kumar 2022 cross-check table counts")
    require(ksum["kumar_table_s2_total_pairs"] == "87" and ksum["kumar_table_s2_in_153_pass_roster"] == "48", "Kumar S2 counts")
    require(ksum["s2_recovered_ordinary_within_repro"] == "12", "Kumar S2 recovered count")
    require(ksum["study28_ordinary_repro_absent_from_s2"] == "3", "Ordinary repro absent from S2")
    require(ksum["study28_distant_followup_absent_from_s2"] == "7", "Distant leads absent from S2")
    k_by_pair = {(r["a"], r["b"]): r for r in kcc}
    for pair in (("C1673", "C1675"), ("C830", "C833"), ("C388", "C392"), ("C1646", "C1647"), ("C1647", "C1649"), ("C1678", "C1679")):
        row = k_by_pair[pair]
        require(row["in_kumar_table_s2"] == "0" and row["both_included_in_kumar_s1"] == "1", f"Kumar S1/S2 check {pair}")

    # 6. Lineage matches
    lin = read_tsv(OUT / "lineage_matches.tsv")
    require(len(lin) == 1003, f"Expected 1003 Xinjiang lineage matches, got {len(lin)}")
    require(sum(r["within_180yr"] == "1" for r in lin) == 304, "Xinjiang lineage <=180yr count")
    require(sum(r["within_180yr"] == "1" and r["match_type"] == "exact" for r in lin) == 4, "Xinjiang exact<=180yr count")

    # 7. Portable panel & evidence validation
    panel_lines = [json.loads(line) for line in (OUT / "panel.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    header = panel_lines[0]
    require(header["inputs"] == digest(OUT / "inputs.tsv"), "Xinjiang panel inputs digest mismatch")
    require(header["measurements"] == digest(OUT / "main_leads.tsv"), "Xinjiang panel measurements digest mismatch")
    persons = [r for r in panel_lines if r["kind"] == "person"]
    links = [r for r in panel_lines if r["kind"] == "link"]
    require(len(persons) == 153 and len(links) == 13, f"Xinjiang panel counts: {len(persons)} / {len(links)}")

    ev_lines = [json.loads(line) for line in (OUT / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    require(sum(r["kind"] == "birth" for r in ev_lines) == 153, "Xinjiang evidence birth count")
    require(sum(r["kind"] == "arm" for r in ev_lines) == 14, "Xinjiang evidence arm count")

    if builder is not None:
        sys.path.insert(0, str(Path(builder).resolve()))
        from genetic_network.model import Panel
        p = Panel.read(OUT / "panel.jsonl")
        require(p.digest == XINJIANG_PANEL_DIGEST and len(p.people) == 153, "Xinjiang Panel.read digest check")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional path to genetic-network-discovery checkout")
    args = ap.parse_args()
    verify_xinjiang(args.builder)
    print("Substudy 28C (28_silk_road/xinjiang) verification passed: 153 people, 0 identity holds, 2/2 controls, 15 reproducible pairs, hub-centered trios, targeted audit, lineages, and 13-link panel verified.")


if __name__ == "__main__":
    main()
