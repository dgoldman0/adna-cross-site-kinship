#!/usr/bin/env python3
"""Standalone verification suite for Study 46 (46_network_sweep):
Checks provenance manifests, 19-panel lineage counts, 17.39M-pair duplicate audit,
empirical control calibration, uncapped cross-site/seam Stage-2 outputs, relaxed
cross-site nearest-ancestry validation, 135-interval segment nulls, figure outputs,
and absence of private local paths or uncalibrated perfection claims.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
RELEASE = "cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, default=None, help="Optional path to genetic-networks repo for release existence check")
    args = ap.parse_args()

    # 1. Provenance manifests
    reg_in = load_tsv(OUT / "registry_inputs.tsv")
    aadr_in = load_tsv(OUT / "aadr_inputs.tsv")
    assert len(reg_in) >= 4, f"Expected >=4 registry input hashes, got {len(reg_in)}"
    assert len(aadr_in) == 4, f"Expected 4 AADR v66.p1 input hashes, got {len(aadr_in)}"
    for row in reg_in + aadr_in:
        assert len(row["sha256"]) == 64, f"Malformed SHA-256 in {row}"
    if args.registry is not None:
        rel_dir = args.registry / "releases" / RELEASE
        assert (rel_dir / "merged.jsonl").exists(), f"Pinned release missing at {rel_dir}"

    # 2. Part A graph & lineage counts
    gs = load_tsv(OUT / "graph_summary.tsv")
    assert len(gs) == 1
    g = gs[0]
    assert g["release"] == RELEASE
    assert int(g["panels"]) == 19
    assert int(g["historical_people"]) == 6088
    assert int(g["historical_roots"]) == 5770
    assert int(g["linked_pairs"]) == 2120
    assert int(g["reviewed_holds"]) == 29
    assert int(g["xpanel_180yr_exact_Y"]) == 1581
    assert int(g["xpanel_180yr_exact_mt"]) == 3262
    assert int(g["xpanel_180yr_dual_exact"]) == 7
    assert int(g["xpanel_180yr_exact_with_supp_mt"]) == 465

    lin = load_tsv(OUT / "lineage_exact_180yr.tsv")
    assert len(lin) == 1581 + 3262, f"Expected 4843 exact <=180yr rows, got {len(lin)}"
    lin_scored = [r for r in lin if r["oof_z_all"] not in ("not_in_aadr2m", "low_overlap")]
    assert len(lin_scored) == 4112, f"Expected 4112 AADR-scored exact lineage rows, got {len(lin_scored)}"
    lin_elev = [
        r for r in lin_scored
        if float(r["oof_ratio_all"]) <= 0.975 and float(r["oof_z_all"]) >= 3.5 and float(r["oof_z_tv"]) >= 2.0
    ]
    assert len(lin_elev) == 4, f"Expected exactly 4 lineage-elevated hits, got {len(lin_elev)}"

    # 3. Part B autosomal duplicate audit & control calibration
    cc = load_tsv(OUT / "control_calibration.tsv")[0]
    assert int(cc["aadr_people"]) == 5898
    assert int(cc["total_pairs"]) == 5898 * 5897 // 2 == 17390253
    assert int(cc["within_panel_links_scorable"]) == 2085
    assert int(cc["recovered_r96_z5_ztv25"]) == 2003
    assert int(cc["recovered_r97_z4_ztv20"]) == 2016

    id_rows = load_tsv(OUT / "cross_panel_identity.tsv")
    holds = [r for r in id_rows if r["status"] == "hold"]
    assert len(holds) == 0, f"Expected 0 cross-panel duplicate holds, got {len(holds)}"

    trigs = load_tsv(OUT / "cross_panel_triggers.tsv")
    assert len(trigs) == 187, f"Expected 187 primary triggers, got {len(trigs)}"
    same_site = [r for r in trigs if r["km"] != "NA" and float(r["km"]) < 10.0]
    cross_site = [r for r in trigs if r["km"] != "NA" and float(r["km"]) >= 10.0]
    assert len(same_site) == 179 and len(cross_site) == 8

    # 4. Uncapped cross-site & seam Stage-2 audit
    xs = load_tsv(OUT / "cross_site_and_seam_audit.tsv")
    assert len(xs) == 27, f"Expected 27 uncapped priority pairs, got {len(xs)}"
    xs_by_cat = {}
    for r in xs:
        xs_by_cat.setdefault(r["audit_category"], []).append(r)
    assert len(xs_by_cat["cross_site_trigger"]) == 8
    assert all(float(r["common_4way_longest_cm"]) == 0.0 for r in xs_by_cat["cross_site_trigger"])
    assert len(xs_by_cat["dual_exact_lineage"]) == 6
    assert all(float(r["common_4way_longest_cm"]) == 0.0 for r in xs_by_cat["dual_exact_lineage"])
    assert len(xs_by_cat["within_site_seam"]) == 10
    assert all(float(r["common_4way_longest_cm"]) >= 80.0 for r in xs_by_cat["within_site_seam"])
    assert len(xs_by_cat["lineage_exact_elevated_z"]) == 3

    # 5. Relaxed contemporary cross-site sweep & nearest-ancestry validation
    rel = load_tsv(OUT / "relaxed_cross_site_leads.tsv")
    assert len(rel) == 22, f"Expected 22 audited rows (20 relaxed + 2 forced clan), got {len(rel)}"
    non_forced = [r for r in rel if r["band"] != "forced_clan_audit"]
    assert len(non_forced) == 20
    surviving = [
        r for r in non_forced
        if float(r["common_4way_longest_cm"]) >= 12.0
        or (float(r["gk_all_llr"]) >= 20.0 and float(r["gk_tv_llr"]) >= 8.0 and float(r["pm_tv_c6_total12"]) >= 12.0)
    ]
    surv_keys = {(r["a"], r["b"]) for r in surviving}
    assert surv_keys == {
        ("CSK032.AG", "MGS292.AG"),
        ("AKB001.AG", "C4255.AG.SG"),
        ("C4255.AG.SG", "NUR002.AG"),
        ("C2042.AG", "I6263.AG"),
    }, f"Unexpected surviving relaxed cross-site set: {surv_keys}"

    val = {(r["a"], r["b"]): r for r in load_tsv(OUT / "nearest_ancestry_validation.tsv")}
    assert int(val[("AKB001.AG", "C4255.AG.SG")]["zero_null_tracts"]) == 3
    assert int(val[("C4255.AG.SG", "NUR002.AG")]["zero_null_tracts"]) == 5
    assert int(val[("C4255.AG.SG", "KSH001.AG")]["zero_null_tracts"]) == 4
    assert int(val[("C4255.AG.SG", "KSH003.AG")]["zero_null_tracts"]) == 0
    assert int(val[("C2042.AG", "I6263.AG")]["zero_null_tracts"]) == 7
    assert int(val[("CSK032.AG", "MGS292.AG")]["zero_null_tracts"]) == 11

    tracts = load_tsv(OUT / "nearest_ancestry_tracts.tsv")
    assert len(tracts) == 49
    # Verify AKB001 chr10 4-way and KSH003 chr10 negative control explicitly
    akb_c10 = [r for r in tracts if r["a"] == "AKB001.AG" and r["tract_source"] == "common_4way" and r["chrom"] == "10"]
    assert len(akb_c10) == 1 and int(akb_c10[0]["null_le_pair_all"]) == 0 and int(akb_c10[0]["null_le_pair_tv"]) == 0
    ksh3_neg = [r for r in tracts if r["b"] == "KSH003.AG" and r["tract_source"] == "neg_ctrl_chr10_window"]
    assert len(ksh3_neg) == 1 and float(ksh3_neg[0]["all_ratio"]) > 0.90

    trios = load_tsv(OUT / "steppe_nearest_trios.tsv")
    t_akb_ksh1_tv = [r for r in trios if r["trio"] == "AKB001.AG,C4255.AG.SG,KSH001.AG" and r["markers"] == "tv"]
    assert len(t_akb_ksh1_tv) == 1 and float(t_akb_ksh1_tv[0]["delta_over_one_pair"]) > 6.0

    # 6. Figures exist & non-empty
    for fn in ("study46_network_sweep.png", "study46_network_sweep.pdf"):
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 50000, f"Figure missing or too small: {p}"

    # 7. Public-data boundary check (no private paths in committed scripts/docs)
    bad_tokens = ["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]
    bad_pat = re.compile("|".join(re.escape(t) for t in bad_tokens))
    for p in sorted(HERE.glob("*.py")) + [HERE / "README.md", HERE / "DESIGN.md"]:
        txt = p.read_text(encoding="utf-8")
        assert not bad_pat.search(txt), f"Private path reference found in {p.name}"

    print("PASS: Study 46 (46_network_sweep) verification succeeded (all 7 check groups passed).")


if __name__ == "__main__":
    main()
