#!/usr/bin/env python3
"""Freeze public Iron Age and Roman-Era NW/Central Europe cohort (AADR v66.p1,
950 BCE-399 CE, >=50k SNPs), registry-disjoint anchor splits (punic_anchor, med_anchor,
jewish_anchor, and 400-450 CE carpathian_anchor), archive positive controls, and
provenance manifest for Study 42 (42_iron_age_nw_europe/).
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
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

CORE_COUNTRIES = {
    "United Kingdom", "Ireland", "France", "Germany", "Switzerland",
    "Netherlands", "Belgium", "Luxembourg", "Denmark", "Sweden", "Norway",
    "Czechia", "Czech Republic", "Austria", "Slovakia", "Hungary", "Poland",
    "Estonia", "Latvia", "Lithuania", "Finland", "Ukraine",
}

# Already owned by `punic_greek_med` (Mediterranean France lat <= 44.5N, -950..-201 BCE)
PUNIC_ANCHOR_IDS = {
    "BES1154", "BES1248", "CLR23", "CLR35", "I13620", "I13623",
    "I19916", "I19917", "I19918", "PECH3", "PECH5", "PECH8", "PECH9",
    "PEY163", "PEY53", "PT2", "PT7",
}

# Already owned by `mediterranean` (Driffield Terrace, York, 200 CE)
MED_ANCHOR_IDS = {"3DT26"}

# Carrying active links or pedigree arms in `jewish` (scored in full, excluded from panel.jsonl)
JEWISH_ANCHOR_IDS = {"HUN001", "WBK105", "WBK40"}

# Earliest 400-450 CE `carpathian_migration` border burials within CORE_COUNTRIES
CARPATHIAN_ANCHOR_IDS = {
    "A181013", "A181014", "A181015", "A181016", "A181017", "A181018",
    "A181019", "A181020", "A181021", "A181022", "A181023", "A181024",
    "A181025", "A181026", "A181027", "A181028", "A181029", "AED513",
    "AEHIb", "Alh1", "CGG_2_021912", "CSB-3", "HID001", "HID002",
    "HID003", "HID004", "ISS001", "LBU006", "MJ-19", "NEP1", "NEP2",
    "R11866", "R11867", "R11868", "R11872", "R11873", "R11875", "R11877",
    "R2206", "R2207", "R2209", "R2210", "R2211", "SEI-1", "SEI-5", "SEI-6",
}


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory with AADR v66.p1 2M files")
    args = ap.parse_args()

    rows, ind = load_anno_and_ind(args.archive)

    group_specs = [
        ("punic_anchor", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -950.0 <= ce < 400.0 and r[2] in PUNIC_ANCHOR_IDS),
        ("med_anchor", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -950.0 <= ce < 400.0 and r[2] in MED_ANCHOR_IDS),
        ("jewish_anchor", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -950.0 <= ce < 400.0 and r[2] in JEWISH_ANCHOR_IDS),
        ("focal", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -950.0 <= ce < 400.0 and r[2] not in (PUNIC_ANCHOR_IDS | MED_ANCHOR_IDS | JEWISH_ANCHOR_IDS)),
        ("carpathian_anchor", 100000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and 400.0 <= ce <= 450.0 and r[2] in CARPATHIAN_ANCHOR_IDS),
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
                    date=clean_str(r_drop[12]), markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay",
                ))
                continue
            kept[m] = (matched_group, r)
            continue

        excluded.append(dict(
            genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
            date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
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
            in_core_window=str(int(-950.0 <= ce < 400.0)),
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0],
            locality=r[15],
            lat=r[17],
            lon=r[18],
            date=clean_str(r[12]),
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
        sorted(excluded, key=lambda x: (x["group"] != "focal", x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(OUT / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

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
    print(f"Iron Age & Roman NW/Central Europe cohort frozen: groups={dict(gcnt)} (total={len(people)}) | focal_rels={len(f_rels)} (total_rels={len(rels)}) | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
