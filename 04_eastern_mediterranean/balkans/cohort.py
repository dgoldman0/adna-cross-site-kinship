#!/usr/bin/env python3
"""Freeze public Roman and Late Antique Balkans/Adriatic cohort (AADR v66.p1),
anchor splits for registry disjointness, Mediterranean background references,
positive controls, and provenance manifest for Phase 2 (04_eastern_mediterranean/balkans/).
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "03_adaptive_kinship"),
]
from cohort import (
    ANNO, IND, SNP, GENO, PILOT_FILE, PILOT_HASH,
    assign_families, extract_relationships, is_damage_restricted, is_pass,
    load_anno_and_ind, parse_bp, parse_dates, require,
)
from panels import digest, write

BALKAN_COUNTRIES = {
    "Croatia", "Serbia", "Slovenia", "Bulgaria", "Montenegro",
    "Albania", "North Macedonia", "Greece", "Romania", "Bosnia and Herzegovina",
}

# Already owned by `mediterranean` regional panel (scored in full, excluded from roman_balkans/panel.jsonl)
MED_ANCHOR_IDS = {"I26709", "I26753"}
# Already carrying 17 active segments (I33809xI33893) or Hungarian-family arms (ASZK-1) in `jewish`
JEWISH_ANCHOR_IDS = {"I33809", "I33893", "ASZK-1"}

WEST_ANATOLIA_IDS = {
    "I10546", "I14833", "I14839", "I14842", "I14843", "I19539", "I20141", "I20142",
    "I20144", "I20145", "I20146", "I20147", "I20187", "I20259", "I20260", "I20261",
    "I20265", "I20266", "I20320", "I20574", "I8366", "I8370", "I8371", "I8373",
}
IBERIA_IA_IDS = {
    "I12561", "I12640", "I12641", "I12877", "I12878", "I12879", "I19722", "I19987",
    "I19989", "I19990", "I19991", "I2469", "I27836", "I3320", "I3321", "I3322",
    "I3323", "I3327", "I4556",
}


def ce_in(r: list[str], lo: float, hi: float) -> bool:
    bp = parse_bp(r)
    if bp is None:
        return False
    ce = 1950.0 - bp
    return lo <= ce <= hi


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory with AADR v66.p1 2M files")
    args = ap.parse_args()

    rows, ind = load_anno_and_ind(args.archive)

    group_specs = [
        ("med_anchor", 50000, lambda r: r[16] in BALKAN_COUNTRIES and ce_in(r, -200.0, 1000.0) and r[2] in MED_ANCHOR_IDS),
        ("jewish_anchor", 50000, lambda r: r[16] in BALKAN_COUNTRIES and ce_in(r, -200.0, 1000.0) and r[2] in JEWISH_ANCHOR_IDS),
        ("focal", 50000, lambda r: r[16] in BALKAN_COUNTRIES and ce_in(r, -200.0, 1000.0) and r[2] not in MED_ANCHOR_IDS and r[2] not in JEWISH_ANCHOR_IDS),
        ("ref_west_anatolia", 50000, lambda r: r[2] in WEST_ANATOLIA_IDS),
        ("ref_iberia_ia", 50000, lambda r: r[2] in IBERIA_IA_IDS),
    ]
    group_priority = {g: idx for idx, (g, _, _) in enumerate(group_specs)}

    kept: dict[str, tuple[str, list[str]]] = {}
    excluded: list[dict] = []

    for r in rows:
        matched_group, matched_min = None, None
        for glabel, min_snps, pred in group_specs:
            if pred(r):
                matched_group, matched_min = glabel, min_snps
                break
        if matched_group is None:
            continue
        bp = parse_bp(r)
        if r[0] not in ind:
            reason = "absent_from_ind"
        elif not is_pass(r):
            reason = "assessment"
        elif is_damage_restricted(r):
            reason = "damage_restricted"
        elif not r[26].isdigit() or int(r[26]) < matched_min:
            reason = "coverage"
        elif bp is None:
            reason = "missing_date"
        else:
            m = r[2]
            if m in kept:
                prev_g, prev_r = kept[m]
                rank_new = (group_priority[matched_group], -int(r[26]), r[0])
                rank_old = (group_priority[prev_g], -int(prev_r[26]), prev_r[0])
                if rank_new < rank_old:
                    kept[m] = (matched_group, r)
                    r_drop, g_drop = prev_r, prev_g
                else:
                    r_drop, g_drop = r, matched_group
                excluded.append(dict(
                    genetic_id=r_drop[0], master_id=r_drop[2], group=g_drop, site=r_drop[15],
                    date=r_drop[12], markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay",
                ))
                continue
            kept[m] = (matched_group, r)
            continue

        if matched_group in ("focal", "med_anchor", "jewish_anchor") or reason in ("assessment", "damage_restricted"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=r[12], markers=r[26], assessment=r[47], reason=reason,
            ))

    people: dict[str, dict] = {}
    for m in sorted(kept):
        glabel, r = kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        ce = round(1950.0 - bp, 1)
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            in_core_window=str(int(-200.0 <= ce <= 1000.0)),
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0],
            locality=r[15],
            lat=r[17],
            lon=r[18],
            date=r[12],
            early=str(lo),
            late=str(hi),
            mean_ce=str(ce),
            direct=str(int(r[9].startswith("Direct"))),
            sex=r[30],
            skeletal_code=r[3],
            mt=r[38],
            y=r[34],
            y_isogg=r[35],
            assay=r[21],
            markers=r[26],
            library_type=r[44],
            damage="0",
            assessment=r[47],
            warnings=r[48],
            publication=r[6],
            doi=r[7],
            accession=r[8],
            family_labels=r[31],
            family="",
            representative="1",
        )

    rels = extract_relationships(people)
    assign_families(people, rels)

    write(OUT / "people.tsv", list(people.values()))
    write(
        OUT / "excluded.tsv",
        sorted(excluded, key=lambda x: (x["group"] not in ("focal", "med_anchor", "jewish_anchor"), x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(out_path := OUT / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

    inputs = []
    for fname in (ANNO, IND, SNP, GENO):
        p = args.archive / fname
        inputs.append(dict(
            input_id=fname,
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            size_bytes=p.stat().st_size,
            sha256=digest(p),
        ))
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")
    inputs.append(dict(
        input_id=PILOT_FILE.name,
        public_source_accession="01_viking_age_pilot",
        size_bytes=PILOT_FILE.stat().st_size,
        sha256=PILOT_HASH,
    ))
    write(OUT / "inputs.tsv", inputs)

    gcnt = Counter(p["group"] for p in people.values())
    f_rels = [r for r in rels if r["group_a"] == "focal" and r["group_b"] == "focal"]
    bk_rels = [r for r in rels if r["group_a"] in ("focal", "med_anchor", "jewish_anchor") and r["group_b"] in ("focal", "med_anchor", "jewish_anchor")]
    print(f"Balkans cohort frozen: groups={dict(gcnt)} (total={len(people)}) | focal_rels={len(f_rels)} (balkans_rels={len(bk_rels)}, total_rels={len(rels)}) | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
