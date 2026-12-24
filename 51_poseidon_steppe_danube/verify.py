#!/usr/bin/env python3
"""Standalone offline verification suite for Study 51 (51_poseidon_steppe_danube/).
Verifies provenance manifests, pack_panel.py harmonization audit, global 7,657-profile
uniform 1240K x 2M duplicate-skeleton holds, regional Adaptive Kinship screens (51A & 51B)
with schedule-replay invariance, ancestry-matched regional Stage-2 audits, uniparental
matches, Stage-3 raw-BAM diploid validation (1A + 1B + 2A), portable genetic-networks
panel exports (sarmatian_wielbark & kazakh_elite_nomads), monotonic trees.tsv extension,
and public-data path boundaries.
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
SW_OUT = HERE / "sarmatian_wielbark" / "outputs"
KE_OUT = HERE / "kazakh_elite_nomads" / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pair_lookup(rows: list[dict[str, str]], k1: str = "a", k2: str = "b") -> dict[tuple[str, str], dict[str, str]]:
    return {tuple(sorted((r[k1], r[k2]))): r for r in rows}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--builder", type=Path, default=None, help="Optional path to genetic-network-discovery checkout")
    args = ap.parse_args()

    # 1. Provenance & pack_panel.py harmonization audit
    inputs = load_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 11, f"Expected 11 provenance inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0

    pa = {r["cohort"]: r for r in load_tsv(OUT / "pack_audit.tsv")}
    assert set(pa) == {"schuetz_sarmatians", "ghalichi_nomads", "golubinski_maslomecz"}
    assert int(pa["schuetz_sarmatians"]["matched_direct"]) == 711580
    assert int(pa["ghalichi_nomads"]["matched_direct"]) == 711580
    assert int(pa["golubinski_maslomecz"]["matched_direct"]) == 700585
    for r in pa.values():
        assert int(r["matched_polarity_flip"]) == 0
        assert int(r["allele_mismatch"]) == 0
        assert int(r["raw_heterozygotes"]) == 0

    people = load_tsv(OUT / "poseidon_people.tsv")
    assert len(people) == 238, f"Expected 238 scorable Poseidon profiles, got {len(people)}"

    # 2. Global calibration & 4/4 cross-archive duplicate holds
    cal = load_tsv(OUT / "control_calibration.tsv")[0]
    assert int(cal["total_people"]) == 7657 and int(cal["poseidon_people"]) == 238
    assert int(cal["recovered_r97_z4_ztv20"]) >= 2170

    id_centers = load_tsv(OUT / "identity_centers.tsv")
    assert len(id_centers) == 22
    assert all(0.20 <= float(r["median"]) <= 0.30 for r in id_centers)

    dups = pair_lookup(load_tsv(OUT / "poseidon_identity.tsv"))
    expected_dups = {
        ("BIR003", "I3867.SG"),
        ("BIR007", "DA17.SG"),
        ("CGG_2_021898.SG", "MDH-342_MNT"),
        ("PCA0113.SG", "PL085"),
    }
    assert set(dups) == expected_dups, f"Unexpected duplicate set: {set(dups)}"
    for pk, r in dups.items():
        assert r["status"] == "hold" and int(r["autosomes"]) == 22
        assert 0.45 <= float(r["median"]) <= 0.55 and float(r["maximum"]) <= 0.60, f"Bad dup ratio on {pk}"

    # 3. Regional Adaptive Kinship screens (51A sarmatian_wielbark & 51B kazakh_elite_nomads)
    leads_51a = pair_lookup(load_tsv(OUT / "sarmatian_wielbark" / "main_leads.tsv"))
    wins_51a = pair_lookup(load_tsv(OUT / "sarmatian_wielbark" / "main_windows.tsv"))
    for r in leads_51a.values():
        assert r["priority_votes_fwd"] == r["priority_votes_rev"], f"51A schedule mismatch on {r['a']} x {r['b']}"
        assert r["priority_window_fwd"] == r["priority_window_rev"]

    cgg_kds = leads_51a[("CGG_2_021922.SG", "KDS-138_MNT")]
    assert int(cgg_kds["reproducible"]) == 1 and int(cgg_kds["priority_votes_fwd"]) == 19
    assert int(wins_51a[("CGG_2_021922.SG", "KDS-138_MNT")]["both_alleles_excess"]) == 1

    and_mij = leads_51a[("AND-145_MNT", "MIJ-4_MNT")]
    assert int(and_mij["reproducible"]) == 1 and int(and_mij["priority_votes_fwd"]) == 18
    assert int(wins_51a[("AND-145_MNT", "MIJ-4_MNT")]["both_alleles_excess"]) == 1

    assert int(leads_51a[("OFU-168_MNT", "TMH-509.SG")]["priority_votes_fwd"]) == 20
    assert int(leads_51a[("OFU-422_MNT", "TMH-199.SG")]["priority_votes_fwd"]) == 14

    leads_51b = pair_lookup(load_tsv(OUT / "kazakh_elite_nomads" / "main_leads.tsv"))
    wins_51b = pair_lookup(load_tsv(OUT / "kazakh_elite_nomads" / "main_windows.tsv"))
    for r in leads_51b.values():
        assert r["priority_votes_fwd"] == r["priority_votes_rev"], f"51B schedule mismatch on {r['a']} x {r['b']}"
        assert r["priority_window_fwd"] == r["priority_window_rev"]

    shi_c4 = leads_51b[("C4255.AG.SG", "SHI008")]
    assert int(shi_c4["reproducible"]) == 1 and int(shi_c4["priority_votes_fwd"]) == 11
    w_shi = wins_51b[("C4255.AG.SG", "SHI008")]
    assert int(w_shi["both_alleles_excess"]) == 1 and float(w_shi["tv_ratio"]) < 0.50

    assert int(leads_51b[("BRE027", "I0562.AG")]["priority_votes_fwd"]) == 16
    assert int(leads_51b[("ESZ001.AG", "KOT002")]["priority_votes_fwd"]) == 20
    assert int(leads_51b[("ESZ003.AG", "KOT002")]["priority_votes_fwd"]) == 19
    assert int(leads_51b[("AKB003", "NUR002.AG")]["priority_votes_fwd"]) == 13
    assert int(leads_51b[("ESZ011", "ESZ012")]["priority_votes_fwd"]) == 20

    assert float(leads_51b[("BIR002", "SHI002")]["ratio"]) > 0.995 and int(leads_51b[("BIR002", "SHI002")]["joint"]) == 0
    assert float(leads_51b[("BIR012.AG", "SHI002")]["ratio"]) > 0.990 and int(leads_51b[("BIR012.AG", "SHI002")]["joint"]) == 0

    # 4. Ancestry-matched regional Stage-2 audit & uniparental sweep
    s2 = pair_lookup(load_tsv(OUT / "regional_stage2_audit.tsv"))
    assert s2[("BIR002", "SHI002")]["gk_all_best"] == "unrelated" and s2[("BIR002", "SHI002")]["gk_tv_best"] == "unrelated"
    assert s2[("BIR012.AG", "SHI002")]["gk_all_best"] == "unrelated" and s2[("BIR012.AG", "SHI002")]["gk_tv_best"] == "unrelated"
    assert s2[("CGG_2_021922.SG", "KDS-138_MNT")]["gk_all_best"] == "onlyAB_4" and int(s2[("CGG_2_021922.SG", "KDS-138_MNT")]["loco_tv"]) == 22
    assert float(s2[("AND-145_MNT", "MIJ-4_MNT")]["t4_sum8_cm"]) >= 40.0 and int(s2[("AND-145_MNT", "MIJ-4_MNT")]["sub_4way_both"]) == 6
    assert float(s2[("BRE027", "I0562.AG")]["t4_sum8_cm"]) >= 50.0 and int(s2[("BRE027", "I0562.AG")]["loco_tv"]) == 22
    assert float(s2[("ESZ001.AG", "KOT002")]["t4_sum8_cm"]) >= 300.0 and int(s2[("ESZ001.AG", "KOT002")]["sub_4way_both"]) == 6

    uni = load_tsv(OUT / "uniparental_matches.tsv")
    assert len(uni) >= 60

    # 5. Stage-3 raw-BAM diploid validation (1A + 1B + 2A)
    s3_prov = load_tsv(OUT / "stage3_provenance.tsv")
    assert len(s3_prov) == 10
    for r in s3_prov:
        assert len(r["sha256"]) == 64 and len(r["md5"]) == 32 and int(r["size_bytes"]) > 0

    s3_qc = {r["genetic_id"]: r for r in load_tsv(OUT / "stage3_qc_and_roh.tsv")}
    assert len(s3_qc) == 10
    for gid, r in s3_qc.items():
        assert float(r["panel_imp_gp99_tv_conc"]) >= 0.998, f"Low GP99 TV conc on {gid}"
    assert float(s3_qc["SHI008"]["roh_sum_ge4_cm"]) >= 450.0
    assert float(s3_qc["AKB001.AG"]["roh_sum_ge4_cm"]) >= 290.0
    assert float(s3_qc["NUR002.AG"]["roh_sum_ge4_cm"]) <= 25.0
    assert float(s3_qc["KDS-138_MNT"]["roh_sum_ge4_cm"]) >= 180.0

    s3_pairs = load_tsv(OUT / "stage3_pair_summary.tsv")
    assert len(s3_pairs) == 45
    s3_by_pair = pair_lookup(s3_pairs, "id1", "id2")
    assert float(s3_by_pair[("CGG_2_021922.SG", "KDS-138_MNT")]["sum_ge8_cm"]) >= 260.0
    assert float(s3_by_pair[("BRE027", "I0562.AG")]["sum_ge8_cm"]) >= 280.0
    assert float(s3_by_pair[("BRE016", "BRE027")]["sum_ge12_cm"]) >= 45.0
    assert float(s3_by_pair[("AKB001.AG", "NUR002.AG")]["sum_ge8_cm"]) >= 1940.0
    assert float(s3_by_pair[("I0562.AG", "NUR002.AG")]["sum_ge12_cm"]) >= 25.0
    assert float(s3_by_pair[("I0562.AG", "SHI008")]["sum_ge12_cm"]) >= 20.0
    assert float(s3_by_pair[("NUR002.AG", "SHI008")]["sum_ge8_cm"]) >= 25.0

    # Zero cross-continental negative control pairs >= 8 cM
    cross_cont = [r for r in s3_pairs if "2A_sarmatian" in (r["group1"], r["group2"]) and r["group1"] != r["group2"]]
    assert len(cross_cont) == 16
    assert all(int(r["n_ge8"]) == 0 for r in cross_cont)

    # AKB001 x NUR002 has 0.0 cM of IBD2 >= 8 cM
    s3_tracts = load_tsv(OUT / "stage3_ancibd_tracts_ge4cm.tsv")
    akb_ibd2_ge8 = [
        r for r in s3_tracts
        if {r["iid1"], r["iid2"]} == {"AKB001.AG", "NUR002.AG"}
        and r["segment_type"] == "IBD2"
        and r["passes_snp_cm_220"] == "1"
        and float(r["len_cm"]) >= 8.0
    ]
    assert len(akb_ibd2_ge8) == 0

    # SHI008 x C4255 chr1 IBS0 depression across 44.5-57.8 Mb and 57.8-72 Mb vs 30-44.5 Mb ROH flank
    shi_audit = {(r["target_id"], r["region"]): r for r in load_tsv(OUT / "stage3_shi008_c4255_audit.tsv")}
    assert float(shi_audit[("SHI008", "chr1_flank_30_44.5Mb")]["gp99_ibs0_rate_tv"]) >= 0.20
    assert float(shi_audit[("SHI008", "chr1_shi008_win_44.5_57.8Mb")]["gp99_ibs0_rate_tv"]) <= 0.07
    assert float(shi_audit[("SHI008", "chr1_flank_57.8_72Mb")]["gp99_ibs0_rate_tv"]) <= 0.07
    assert float(shi_audit[("SHI008", "chr1_flank_57.8_72Mb")]["gp_mean_het"]) >= 0.20

    assert len(load_tsv(OUT / "stage3_roh_tracts.tsv")) >= 80
    assert len(load_tsv(OUT / "stage3_tract_audit.tsv")) >= 500

    # 6. Portable genetic-networks panels & monotonic trees.tsv extension
    psumm = {r["panel"]: r for r in load_tsv(OUT / "panel_summary.tsv")}
    assert set(psumm) == {"sarmatian_wielbark", "kazakh_elite_nomads"}

    for slug, out_dir, exp_people, exp_links, exp_arms, exp_seams in (
        ("sarmatian_wielbark", SW_OUT, 192, 7, 70, 6),
        ("kazakh_elite_nomads", KE_OUT, 43, 1, 5, 15),
    ):
        prows = [r for r in load_tsv(out_dir / "people.tsv") if r["group"] == "focal"]
        assert len(prows) == exp_people, f"{slug} people count mismatch"
        p_lines = [json.loads(l) for l in (out_dir / "panel.jsonl").read_text(encoding="utf-8").splitlines()]
        assert sum(r["kind"] == "person" for r in p_lines) == exp_people
        assert sum(r["kind"] == "link" for r in p_lines) == exp_links
        ev_lines = [json.loads(l) for l in (out_dir / "evidence.jsonl").read_text(encoding="utf-8").splitlines()]
        assert sum(r["kind"] == "birth" for r in ev_lines) == exp_people
        assert sum(r["kind"] == "arm" for r in ev_lines) == exp_arms
        assert sum(r.get("evidence") == "hold" for r in ev_lines) == 0
        assert len(load_tsv(out_dir / "seam_bridges.tsv")) == exp_seams
        if args.builder is not None:
            sys.path.insert(0, str(args.builder.resolve()))
            from genetic_network.model import Panel
            pnl = Panel.read(out_dir / "panel.jsonl")
            assert pnl.digest == psumm[slug]["panel_digest"]
            assert {r["release"] for r in ev_lines} == {pnl.digest}

    # Verify BIR002 x SHI002 excluded from kazakh_elite_nomads relationships/arms
    ke_rels = load_tsv(KE_OUT / "relationships.tsv")
    assert all({r["a"], r["b"]} != {"BIR002", "SHI002"} for r in ke_rels)

    trees = load_tsv(OUT / "trees.tsv")
    assert len(trees) == 5610, f"Expected 5610 tree nodes, got {len(trees)}"
    assert len({(r["system"], r["branch"]) for r in trees}) == 5610
    y_tree_nodes = {r["branch"] for r in trees if r["system"] == "Y"}

    # Audited Y-DNA crosswalk for non-AADR/Poseidon archive Y observations (Discovery b0f0666 contract)
    cw = load_tsv(OUT / "y_crosswalk.tsv")
    mapped = [r for r in cw if r["status"] == "mapped"]
    unmapped = [r for r in cw if r["status"] == "unmapped"]
    assert len(mapped) == 80 and len(unmapped) == 23, f"Unexpected y_crosswalk counts: {len(mapped)}/{len(unmapped)}"
    assert len({(r["source_sha256"], r["observation_id"]) for r in cw}) == len(cw)
    for r in mapped:
        assert r["target_branch"] in y_tree_nodes, f"Crosswalk target missing from trees.tsv: {r['target_branch']}"
        assert r["target_branch"] != r["raw_branch"], f"Identical branch inside crosswalk: {r['raw_branch']}"
    unmapped_people = {r["person"] for r in unmapped}
    assert {"PL082", "CSO-502_MNT", "MIJ-3_MNT", "SIG002.A_merged"} <= unmapped_people

    # 7. Public-data path boundary guard across all code & docs
    bad_tokens = ["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]
    bad_pat = re.compile("|".join(re.escape(t) for t in bad_tokens))
    for p in sorted(HERE.glob("*.py")) + [HERE / "README.md", HERE / "DESIGN.md"]:
        assert not bad_pat.search(p.read_text(encoding="utf-8")), f"Private path found in {p.name}"

    print("PASS: Study 51 (51_poseidon_steppe_danube) verification succeeded.")


if __name__ == "__main__":
    main()
