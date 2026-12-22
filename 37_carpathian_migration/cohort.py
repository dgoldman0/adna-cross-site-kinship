#!/usr/bin/env python3
"""Freeze public Carpathian Basin, Danube, and Steppe-Frontier Migration Horizon cohort
(AADR v66.p1, 400-1200 CE, >=100k SNPs), existing-registry anchor tags, archive positive
controls, and provenance manifest for Study 37 (37_carpathian_migration/).
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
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

CARP_COUNTRIES = {
    "Hungary", "Austria", "Czechia", "Czech Republic", "Slovakia", "Poland",
    "Germany", "Croatia", "Serbia", "Romania", "Bulgaria", "Slovenia",
    "Ukraine", "Moldova", "Switzerland",
}
STEPPE_BRIDGE = {"Russia", "Kazakhstan"}


def in_study37_geo(r: list[str]) -> bool:
    ctry = r[16]
    if ctry in CARP_COUNTRIES:
        return True
    if ctry in STEPPE_BRIDGE:
        try:
            lon = float(r[18])
        except ValueError:
            return False
        return 10.0 <= lon <= 65.0
    return False


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory with AADR v66.p1 2M files")
    ap.add_argument("--registry-map", type=Path, default=None, help="Optional JSON of existing master_id -> networks")
    args = ap.parse_args()

    existing = json.loads(args.registry_map.read_text(encoding="utf-8")) if args.registry_map and args.registry_map.exists() else {}
    rows, ind = load_anno_and_ind(args.archive)

    kept: dict[str, list[str]] = {}
    excluded: list[dict] = []

    for r in rows:
        if not in_study37_geo(r):
            continue
        ce = ce_of(r)
        if ce is None or not (400.0 <= ce <= 1200.0):
            continue
        if r[0] not in ind:
            reason = "absent_from_ind"
        elif not is_pass(r):
            reason = "assessment"
        elif is_damage_restricted(r):
            reason = "damage_restricted"
        elif not r[26].isdigit() or int(r[26]) < 100000:
            reason = "coverage"
        else:
            m = r[2]
            if m in kept:
                prev_r = kept[m]
                if (-int(r[26]), r[0]) < (-int(prev_r[26]), prev_r[0]):
                    kept[m] = r
                    r_drop = prev_r
                else:
                    r_drop = r
                excluded.append(dict(
                    genetic_id=r_drop[0], master_id=r_drop[2], site=r_drop[15],
                    date=clean_str(r_drop[12]), markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay",
                ))
                continue
            kept[m] = r
            continue

        excluded.append(dict(
            genetic_id=r[0], master_id=r[2], site=r[15],
            date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
        ))

    people: dict[str, dict] = {}
    for m in sorted(kept):
        r = kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        ce = round(1950.0 - bp, 1)
        ex_nets = existing.get(m, {}).get("networks", [])
        if "roman_balkans" in ex_nets:
            glabel = "balkan_anchor"
        elif "mediterranean" in ex_nets:
            glabel = "med_anchor"
        elif m in ("I33809", "I33893"):
            glabel = "jewish_anchor"
        elif r[16] in STEPPE_BRIDGE:
            glabel = "steppe_bridge"
        else:
            glabel = "focal"
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            in_jewish_panel=str(int("jewish" in ex_nets)),
            existing_panels=",".join(ex_nets) if ex_nets else "-",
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
        sorted(excluded, key=lambda x: (x["reason"] != "coverage", x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "site", "date", "markers", "assessment", "reason"],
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
    xsite_r = sum(1 for x in rels if people[x["a"]]["site"] != people[x["b"]]["site"])
    xpub_r = sum(1 for x in rels if people[x["a"]]["publication"] != people[x["b"]]["publication"])
    print(f"Study 37 Carpathian cohort frozen: groups={dict(gcnt)} (total={len(people)}) | rels={len(rels)} (xsite={xsite_r}, xpub={xpub_r}) | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
