#!/usr/bin/env python3
"""Freeze public Phoenician, Punic, Greek, and Etruscan Maritime Mediterranean cohort (AADR v66.p1,
950-201 BCE), med_anchor and roman_anchor splits for registry disjointness, Bronze Age Mediterranean
background references, positive controls, and provenance manifest for Study 36 (36_punic_greek_med/).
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

MED_COUNTRIES = {
    "Italy", "Spain", "Portugal", "Tunisia", "Algeria", "Morocco", "Malta",
    "Greece", "Cyprus", "Lebanon", "Israel", "Palestine", "Jordan", "Syria",
    "Egypt", "Turkey", "Croatia", "Montenegro", "Albania", "Libya", "France",
}
BG_COUNTRIES = {"Israel", "Lebanon", "Jordan", "Turkey", "Italy", "Spain", "Greece"}

# Already owned by `mediterranean` regional panel (scored in full, excluded from punic_greek_med/panel.jsonl)
MED_ANCHOR_IDS = {"I2201", "I35325", "I7221"}

# Already owned by `roman_italy` / `roman_iberia` / `roman_anatolia` across -200..-140 CE
ROMAN_ANCHOR_IDS = {
    "I22113", "I22088", "TAQ015", "I21859", "I22125", "I12846", "SFI-12",
    "I8203", "I8205", "I3321", "I3320", "I8206", "EphesosOctagonI",
    "I3308", "I3311", "I3310", "I4030", "I4472", "I4473", "I6573",
    "MA2197", "MA2198", "Gordion002",
}


def in_med_geo(r: list[str]) -> bool:
    ctry = r[16]
    if ctry not in MED_COUNTRIES:
        return False
    if ctry == "France":
        try:
            lat = float(r[17])
        except ValueError:
            return False
        return lat <= 44.5
    return True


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
        ("med_anchor", 50000, lambda r: in_med_geo(r) and (ce := ce_of(r)) is not None and -950.0 <= ce < -200.0 and r[2] in MED_ANCHOR_IDS),
        ("focal", 50000, lambda r: in_med_geo(r) and (ce := ce_of(r)) is not None and -950.0 <= ce < -200.0 and r[2] not in MED_ANCHOR_IDS),
        ("roman_anchor", 50000, lambda r: in_med_geo(r) and (ce := ce_of(r)) is not None and -200.0 <= ce <= -140.0 and r[2] in ROMAN_ANCHOR_IDS),
        ("ref_bg_cand", 100000, lambda r: r[16] in BG_COUNTRIES and (ce := ce_of(r)) is not None and -2500.0 <= ce <= -1200.0),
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
                if g_drop != "ref_bg_cand":
                    excluded.append(dict(
                        genetic_id=r_drop[0], master_id=r_drop[2], group=g_drop, site=r_drop[15],
                        date=clean_str(r_drop[12]), markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay",
                    ))
                continue
            kept[m] = (matched_group, r)
            continue

        if matched_group in ("focal", "med_anchor", "roman_anchor"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
            ))

    # Select balanced 40-genome Bronze Age Mediterranean background (up to 8 per country, top SNP coverage, unannotated family preferred)
    bg_cands = [
        (m, r) for m, (g, r) in kept.items() if g == "ref_bg_cand"
    ]
    by_ctry: dict[str, list[tuple[str, list[str]]]] = {}
    for m, r in bg_cands:
        by_ctry.setdefault(r[16], []).append((m, r))
    chosen_bg: set[str] = set()
    for ctry in sorted(by_ctry):
        by_ctry[ctry].sort(key=lambda mr: (mr[1][31].strip() not in ("", "..", "n/a", "None"), -int(mr[1][26]), mr[0]))
        for m, _r in by_ctry[ctry][:6]:
            chosen_bg.add(m)
    if len(chosen_bg) < 40:
        rest = [(m, r) for m, r in bg_cands if m not in chosen_bg]
        rest.sort(key=lambda mr: (mr[1][31].strip() not in ("", "..", "n/a", "None"), -int(mr[1][26]), mr[0]))
        for m, _r in rest[: 40 - len(chosen_bg)]:
            chosen_bg.add(m)

    final_kept: dict[str, tuple[str, list[str]]] = {}
    for m, (g, r) in kept.items():
        if g == "ref_bg_cand":
            if m in chosen_bg:
                final_kept[m] = ("ref_bg", r)
        else:
            final_kept[m] = (g, r)

    people: dict[str, dict] = {}
    for m in sorted(final_kept):
        glabel, r = final_kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        ce = round(1950.0 - bp, 1)
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            in_core_window=str(int(-950.0 <= ce < -200.0)),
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
        sorted(excluded, key=lambda x: (x["group"] not in ("focal", "med_anchor", "roman_anchor"), x["master_id"], x["genetic_id"])),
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
    core_rels = [r for r in rels if r["group_a"] in ("focal", "med_anchor", "roman_anchor") and r["group_b"] in ("focal", "med_anchor", "roman_anchor")]
    print(f"Punic-Greek Med cohort frozen: groups={dict(gcnt)} (total={len(people)}) | focal_rels={len(f_rels)} (core_rels={len(core_rels)}, total_rels={len(rels)}) | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
