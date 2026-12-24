#!/usr/bin/env python3
"""Standalone offline verification suite for Study 51 (51_poseidon_steppe_danube/).
Verifies provenance manifests, pack_panel.py harmonization audit, global 7,657-profile
uniform 1240K x 2M duplicate-skeleton holds, regional Adaptive Kinship screens (51A & 51B)
with schedule-replay invariance, ancestry-matched regional Stage-2 audits, uniparental
matches, and public-data path boundaries.
"""
from __future__ import annotations

import csv
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def load_tsv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing required TSV: {path}"
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pair_lookup(rows: list[dict[str, str]], k1: str = "a", k2: str = "b") -> dict[tuple[str, str], dict[str, str]]:
    return {tuple(sorted((r[k1], r[k2]))): r for r in rows}


def main() -> None:
    # 1. Provenance & pack_panel.py harmonization audit
    inputs = load_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 9, f"Expected 9 provenance inputs, got {len(inputs)}"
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

    # Ghalichi structure-confounded .janno 2nd-degree pairs collapse to ~1.00 in Steppe screen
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

    # 5. Public-data path boundary guard across all code & docs
    bad_tokens = ["/" + "media/", "/" + "home/", "jewish-" + "genetics", "dna-" + "analysis"]
    bad_pat = re.compile("|".join(re.escape(t) for t in bad_tokens))
    for p in sorted(HERE.glob("*.py")) + [HERE / "README.md", HERE / "DESIGN.md"]:
        assert not bad_pat.search(p.read_text(encoding="utf-8")), f"Private path found in {p.name}"

    print("PASS: Study 51 (51_poseidon_steppe_danube) verification succeeded.")


if __name__ == "__main__":
    main()
