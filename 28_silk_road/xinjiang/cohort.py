#!/usr/bin/env python3
"""Freeze the full KumarFuScience2022 Xinjiang cohort (153 individuals, 38 sites) for Substudy 28C."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
ROOT = STUDY.parent
OUT = HERE / "outputs"

sys.path[:0] = [str(STUDY), str(ROOT / "03_adaptive_kinship")]
from cohort import (
    ANNO, IND, SNP, GENO, PILOT_FILE, PILOT_HASH,
    assign_families, extract_relationships, is_damage_restricted, is_pass,
    load_anno_and_ind, parse_bp, parse_dates, require,
)
from panels import digest, write


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    args = ap.parse_args()

    rows, ind = load_anno_and_ind(args.archive)
    kept = {}
    excluded = []
    for r in rows:
        if "KumarFuScience2022" not in r[6]:
            continue
        bp = parse_bp(r)
        if r[0] not in ind:
            reason = "absent_from_ind"
        elif not is_pass(r):
            reason = "assessment"
        elif is_damage_restricted(r):
            reason = "damage_restricted"
        elif not r[26].isdigit() or int(r[26]) < 10000:
            reason = "coverage"
        elif bp is None:
            reason = "missing_date"
        else:
            m = r[2]
            if m in kept:
                prev = kept[m]
                if (-int(r[26]), r[0]) < (-int(prev[26]), prev[0]):
                    kept[m] = r
                    drop_r = prev
                else:
                    drop_r = r
                excluded.append(dict(
                    genetic_id=drop_r[0], master_id=drop_r[2], site=drop_r[15],
                    date=drop_r[12], markers=drop_r[26], assessment=drop_r[47], reason="alternate_assay",
                ))
                continue
            kept[m] = r
            continue
        excluded.append(dict(
            genetic_id=r[0], master_id=r[2], site=r[15],
            date=r[12], markers=r[26], assessment=r[47], reason=reason,
        ))

    people = {}
    for m in sorted(kept):
        r = kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        # Note AADR v66.p1 date bug on C4265 (BP=950 while Full Date is 950-1050 BCE -> use parsed full date for era!)
        era = "bronze_age" if (bp > 2800 or hi < -850) else ("iron_age" if (bp >= 1800 or hi < 150) else "historical")
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            era=era,
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0],
            locality=r[15],
            lat=r[17],
            lon=r[18],
            date=r[12],
            early=str(lo),
            late=str(hi),
            mean_ce=str(round(1950.0 - bp, 1)),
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
            group=era,
        )

    rels = extract_relationships(people)
    assign_families(people, rels)

    write(OUT / "people.tsv", list(people.values()))
    write(
        OUT / "excluded.tsv",
        sorted(excluded, key=lambda x: (x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "site", "date", "markers", "assessment", "reason"],
    )
    write(OUT / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

    # Record inputs manifest
    inputs = []
    for fname, acc in (
        (ANNO, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
        (IND, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
        (SNP, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
        (GENO, "AADR v66.p1 doi:10.7910/DVN/FFIDCW"),
    ):
        p = args.archive / fname
        inputs.append(dict(input_id=fname, public_source_accession=acc, size_bytes=p.stat().st_size, sha256=digest(p)))
    require(digest(PILOT_FILE) == PILOT_HASH, "Pinned pilot hash mismatch")
    inputs.append(dict(input_id=PILOT_FILE.name, public_source_accession="01_viking_age_pilot", size_bytes=PILOT_FILE.stat().st_size, sha256=PILOT_HASH))
    write(OUT / "inputs.tsv", inputs)

    eras = Counter(p["era"] for p in people.values())
    sites = len({p["site"] for p in people.values()})
    print(f"Xinjiang roster: n={len(people)} across {sites} sites | eras={dict(eras)} | AADR controls={len(rels)} | excluded={len(excluded)}")


if __name__ == "__main__":
    main()
