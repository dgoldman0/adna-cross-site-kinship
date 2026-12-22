#!/usr/bin/env python3
"""Standalone offline verifier for Study 37 (37_carpathian_migration).
Checks committed provenance digests, cohort counts (1,718 single-allele genomes,
zero negative-longitude Bering Strait records), Kunpeszér cross-lab identity hold
(KFP-7 x KUP004), schedule-replay reproducibility, cross-country Slovakia-Austria
discovery (CGG_2_018927 x MGS231), Hungarian Great Plain long-range links
(SZOD1-829 x TMH-199; HMSZ-231 x SP-2), Kunpeszér cross-lab pedigree bridge
(A1821/A1822 x KFP-6), European-reference multi-chromosome tracts, pedigree-
amplified trios, and summary figures.
"""
from __future__ import annotations

import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
sys.path.insert(0, str(ROOT / "03_adaptive_kinship"))
from schedule_replay import check_export


def req(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(path: Path) -> list[dict]:
    req(path.exists(), f"Missing file: {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Provenance & schedule-replay integrity
    inputs = read_tsv(OUT / "inputs.tsv")
    req(len(inputs) == 5, f"Expected 5 input entries, got {len(inputs)}")
    req(all(len(r["sha256"]) == 64 and r["public_source_accession"] for r in inputs), "Bad inputs.tsv row")
    check_export(OUT, read_tsv)

    # 2. Cohort & longitude hygiene
    people = read_tsv(OUT / "people.tsv")
    req(len(people) == 1718, f"Total people={len(people)} != 1718")
    req(len({r["master_id"] for r in people}) == 1718, "Duplicate master_id in people.tsv")
    for r in people:
        if r["lon"] not in ("", "..", "NA"):
            lon = float(r["lon"])
            req(0.0 <= lon <= 65.0, f"Unexpected longitude {lon} for {r['master_id']}")
    groups = {}
    for r in people:
        groups[r["group"]] = groups.get(r["group"], 0) + 1
    req(groups == {"focal": 1526, "steppe_bridge": 114, "balkan_anchor": 75, "med_anchor": 1, "jewish_anchor": 2},
        f"Unexpected group counts: {groups}")

    # 3. Summary & control recovery
    summary = read_tsv(OUT / "summary.tsv")
    req(len(summary) == 1, "Expected 1 summary row")
    s = summary[0]
    req(int(s["people"]) == 1718 and int(s["scored_pairs"]) == 1474752, f"Summary mismatch: {s}")
    req(int(s["identity_holds"]) == 1 and int(s["validated_4way_or_gk"]) == 38, f"Summary counts mismatch: {s}")
    req(int(s["pedigree_trio_rows"]) == 122, f"Expected 122 trio rows, got {s['pedigree_trio_rows']}")

    ctrls = {r["category"]: r for r in read_tsv(OUT / "control_recovery.tsv")}
    req(int(ctrls["all"]["total"]) == 4470 and int(ctrls["all"]["scored"]) == 4382 and int(ctrls["all"]["triggered"]) == 1849,
        f"Control recovery mismatch: {ctrls}")
    req(int(ctrls["cross_site"]["triggered"]) == 24 and int(ctrls["cross_pub"]["triggered"]) == 7,
        f"Cross-site/cross-pub control mismatch: {ctrls}")

    # 4. Identity audit (Kunpeszér cross-lab duplicate hold KFP-7 x KUP004)
    req(len(read_tsv(OUT / "identity_centers.tsv")) == 22, "Expected 22 identity centers")
    id_rows = read_tsv(OUT / "identity.tsv")
    req(len(id_rows) == 1 and id_rows[0]["a"] == "KFP-7" and id_rows[0]["b"] == "KUP004"
        and id_rows[0]["status"] == "hold" and id_rows[0]["cross_pub"] == "1"
        and int(id_rows[0]["n_le65"]) == 22,
        f"Expected single KFP-7 x KUP004 cross-pub identity hold, got {id_rows}")

    # 5. Headline cross-site & cross-lab discoveries
    dl = {(r["a"], r["b"]): r for r in read_tsv(OUT / "distant_leads.tsv")}
    req(len(dl) == 44, f"Expected 44 deep-audited leads, got {len(dl)}")
    subs = read_tsv(OUT / "distant_substitutions.tsv")

    def sub_bal(a: str, b: str, reg: str) -> tuple[int, int]:
        rows = [r for r in subs if r["a"] == a and r["b"] == b and r["region"] == reg]
        return len(rows), sum(1 for r in rows if r["both_alleles"] == "1")

    # Slovakia-Austria cross-lab bridge (CGG_2_018927 x MGS231)
    sk_at = dl[("CGG_2_018927", "MGS231")]
    req(sk_at["cross_pub"] == "1" and sk_at["country_a"] == "Slovakia" and sk_at["country_b"] == "Austria",
        "Slovakia-Austria metadata mismatch")
    req(float(sk_at["common_4way_longest_cm"]) >= 42.0 and sk_at["loco_all_same"] == "22" and sk_at["loco_tv_same"] == "22",
        f"CGG_2_018927 x MGS231 4-way/LOCO check failed: {sk_at}")
    req(sub_bal("CGG_2_018927", "MGS231", "common_4way") == (6, 6), "CGG_2_018927 x MGS231 sub balance failed")

    # Tisza River Avar pair (SZOD1-829 x TMH-199, 118.77 km)
    tisza = dl[("SZOD1-829", "TMH-199")]
    req(float(tisza["km"]) >= 118.0 and float(tisza["common_4way_total_cm"]) >= 190.0
        and tisza["loco_all_same"] == "22" and tisza["loco_tv_same"] == "22",
        f"SZOD1-829 x TMH-199 check failed: {tisza}")
    req(sub_bal("SZOD1-829", "TMH-199", "common_4way") == (6, 6), "SZOD1-829 x TMH-199 sub balance failed")

    # Conquest Great Plain pair (HMSZ-231 x SP-2, 179.74 km)
    plain = dl[("HMSZ-231", "SP-2")]
    req(float(plain["km"]) >= 179.0 and float(plain["common_4way_total_cm"]) >= 115.0
        and plain["loco_all_same"] == "22" and plain["loco_tv_same"] == "22",
        f"HMSZ-231 x SP-2 check failed: {plain}")
    req(sub_bal("HMSZ-231", "SP-2", "common_4way") == (6, 5), "HMSZ-231 x SP-2 sub balance failed")

    # Kunpeszér cross-lab pedigree stitch (A1821/A1822 x KFP-6)
    req(float(dl[("A1821", "KFP-6")]["common_4way_total_cm"]) >= 400.0 and dl[("A1821", "KFP-6")]["loco_all_same"] == "22",
        "A1821 x KFP-6 check failed")
    req(float(dl[("A1822", "KFP-6")]["common_4way_total_cm"]) >= 200.0 and dl[("A1822", "KFP-6")]["loco_tv_same"] == "22",
        "A1822 x KFP-6 check failed")

    # Unconfirmed low-overlap cross-country nomination
    req(float(dl[("BIM37b", "MGS155")]["common_4way_longest_cm"]) == 0.0, "BIM37b x MGS155 should be 0 cM 4-way")

    # 6. Multi-chromosome European-reference tracts
    tracts = read_tsv(OUT / "headline_tracts.tsv")
    sk_all = [r for r in tracts if r["a"] == "CGG_2_018927" and r["b"] == "MGS231" and r["mode"] == "all_c10"]
    sk_tv = [r for r in tracts if r["a"] == "CGG_2_018927" and r["b"] == "MGS231" and r["mode"] == "tv_c6"]
    req(len(sk_all) == 5 and all(r["both_alleles"] == "1" for r in sk_all) and float(sk_all[0]["total12_cm"]) >= 160.0,
        f"CGG_2_018927 x MGS231 all_c10 tracts mismatch: {sk_all}")
    req(len(sk_tv) == 5 and all(r["both_alleles"] == "1" for r in sk_tv) and float(sk_tv[0]["total12_cm"]) >= 140.0,
        f"CGG_2_018927 x MGS231 tv_c6 tracts mismatch: {sk_tv}")

    sz_tv = [r for r in tracts if r["a"] == "SZOD1-829" and r["b"] == "TMH-199" and r["mode"] == "tv_c6"]
    req(len(sz_tv) >= 19 and all(r["both_alleles"] == "1" for r in sz_tv) and float(sz_tv[0]["total12_cm"]) >= 550.0,
        "SZOD1-829 x TMH-199 tv_c6 tracts mismatch")

    hm_tv = [r for r in tracts if r["a"] == "HMSZ-231" and r["b"] == "SP-2" and r["mode"] == "tv_c6"]
    req(len(hm_tv) >= 6 and all(r["both_alleles"] == "1" for r in hm_tv) and float(hm_tv[0]["total12_cm"]) >= 150.0,
        "HMSZ-231 x SP-2 tv_c6 tracts mismatch")

    # 7. Pedigree-amplified trios
    trios = read_tsv(OUT / "trios.tsv")
    req(len(trios) == 122, f"Expected 122 trio rows, got {len(trios)}")
    tmap = {(r["members"], r["markers"]): r for r in trios}
    req(tmap[("A1822,KFP-6,KUP027", "tv")]["top_templates"] == "siblings", "Kunpeszér sibling trio mismatch")
    req(tmap[("A1821,KFP-6,KUP027", "tv")]["centres_within_2ll"] == "A1821", "Kunpeszér A1821 trio centre mismatch")
    req(tmap[("LEO105,LEO108,MGS457", "tv")]["top_templates"] == "LEO105:separate_2_3", "Leobersdorf-Mödling separate trio mismatch")

    # 8. Summary figures
    for fig in ("carpathian_migration_summary.png", "carpathian_migration_summary.pdf"):
        fp = HERE / "figures" / fig
        req(fp.exists() and fp.stat().st_size > 10000, f"Missing or empty figure {fp}")

    print("Study 37 (37_carpathian_migration) verification PASSED.")


if __name__ == "__main__":
    main()
