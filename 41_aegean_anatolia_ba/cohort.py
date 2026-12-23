#!/usr/bin/env python3
"""Freeze public Bronze Age Aegean, Anatolia, and Eastern Mediterranean cohort (AADR v66.p1,
3000-951 BCE, >=50k SNPs), med_anchor and punic_anchor splits for registry disjointness,
Chalcolithic/Neolithic Eastern Mediterranean background references, archive positive controls,
and provenance manifest for Study 41 (41_aegean_anatolia_ba/).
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
    "Greece", "Turkey", "Cyprus", "Israel", "Lebanon", "Jordan",
    "Syria", "Egypt", "Palestine",
}
BG_COUNTRIES = {"Greece", "Turkey", "Israel", "Jordan", "Lebanon", "Cyprus"}

# Already owned by the live `mediterranean` regional panel (scored in full, excluded from panel.jsonl)
MED_ANCHOR_IDS = {
    "3DT26", "ASH008", "ASH029", "ASH033", "ASH034", "ASH067", "ASH068", "ASH087",
    "ASH135", "ASH2-3", "ERS1790729", "ERS1790730", "ERS1790731", "ETM001", "ETM004",
    "ETM005", "ETM006", "ETM014", "ETM016", "ETM026", "I10092", "I10093", "I10097",
    "I10099", "I10100", "I10101", "I10104", "I10106", "I10263", "I10264", "I10266",
    "I10268", "I10270", "I10359", "I10768", "I10769", "I10770", "I10771", "I14820",
    "I14844", "I2062", "I2189", "I2198", "I2200", "I2201", "I26709", "I26753",
    "I35325", "I3703", "I3705", "I3706", "I3707", "I3832", "I3965", "I3966",
    "I3985", "I3986", "I3987", "I4517", "I4518", "I4519", "I4525", "I6459",
    "I6460", "I6461", "I6462", "I6464", "I6564", "I6565", "I6566", "I6567",
    "I6569", "I6570", "I6571", "I6572", "I6923", "I7003", "I7182", "I7221",
    "I8188", "NEV021", "QED-2", "QED-7", "R68", "VEN015",
}

# Early Iron Age Aegean seam burial already owned by `punic_greek_med` (-901 BCE Tiryns)
PUNIC_ANCHOR_IDS = {"TIR008"}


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
        ("med_anchor", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -3000.0 <= ce < -950.0 and r[2] in MED_ANCHOR_IDS),
        ("focal", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -3000.0 <= ce < -950.0 and r[2] not in MED_ANCHOR_IDS),
        ("punic_anchor", 50000, lambda r: r[16] in CORE_COUNTRIES and (ce := ce_of(r)) is not None and -950.0 <= ce <= -850.0 and r[2] in PUNIC_ANCHOR_IDS),
        ("ref_bg_cand", 100000, lambda r: r[16] in BG_COUNTRIES and (ce := ce_of(r)) is not None and -6500.0 <= ce < -3000.0 and r[2] not in MED_ANCHOR_IDS),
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

        if matched_group in ("focal", "med_anchor", "punic_anchor"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
            ))

    # Select balanced 40-genome Chalcolithic/Neolithic Eastern Mediterranean background (up to 14 per country)
    bg_cands = [(m, r) for m, (g, r) in kept.items() if g == "ref_bg_cand"]
    by_ctry: dict[str, list[tuple[str, list[str]]]] = {}
    for m, r in bg_cands:
        by_ctry.setdefault(r[16], []).append((m, r))
    chosen_bg: set[str] = set()
    for ctry in sorted(by_ctry):
        by_ctry[ctry].sort(key=lambda mr: (mr[1][31].strip() not in ("", "..", "n/a", "None", "n/a (no relatives detected)"), -int(mr[1][26]), mr[0]))
        for m, _r in by_ctry[ctry][:14]:
            chosen_bg.add(m)
    if len(chosen_bg) < 40:
        rest = [(m, r) for m, r in bg_cands if m not in chosen_bg]
        rest.sort(key=lambda mr: (mr[1][31].strip() not in ("", "..", "n/a", "None", "n/a (no relatives detected)"), -int(mr[1][26]), mr[0]))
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
            in_core_window=str(int(-3000.0 <= ce < -950.0)),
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
        sorted(excluded, key=lambda x: (x["group"] not in ("focal", "med_anchor", "punic_anchor"), x["master_id"], x["genetic_id"])),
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
    core_rels = [r for r in rels if r["group_a"] in ("focal", "med_anchor", "punic_anchor") and r["group_b"] in ("focal", "med_anchor", "punic_anchor")]
    print(f"Aegean-Anatolia-Levant BA cohort frozen: groups={dict(gcnt)} (total={len(people)}) | focal_rels={len(f_rels)} (core_rels={len(core_rels)}, total_rels={len(rels)}) | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
