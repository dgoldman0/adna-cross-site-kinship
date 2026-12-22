#!/usr/bin/env python3
"""
Freeze public AADR v66.p1 rosters, exclusions, positive controls, and provenance
for Study 15 (15_eurasian_steppe):
  - Substudy 15A: Xiongnu-period Mongolia (xiongnu_mongolia/)
  - Substudy 15B: Iron Age Kazakhstan (iron_age_kazakhstan/)
"""
import argparse
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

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

DISCOVERY_PIN = "9d142de045a9fb4df8bef35cddfc1eeae3bd425b"
REGISTRY_RELEASE = "dcf30796a3b723b9e0aa716a14a69ad2887b56ec6455d699bf11bcc13b4b2a11"


def parse_float(val):
    try:
        return float(val)
    except ValueError:
        return None


def build_substudy(sub_dir, rows, ind, group_specs, archive):
    kept = {}
    excluded = []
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
                rank_new = (matched_group != "focal", -int(r[26]), r[0])
                rank_old = (prev_g != "focal", -int(prev_r[26]), prev_r[0])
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
        if matched_group == "focal" or reason in ("assessment", "damage_restricted"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=r[12], markers=r[26], assessment=r[47], reason=reason,
            ))

    people = {}
    for m in sorted(kept):
        glabel, r = kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            in_core_window=str(int(2250 <= bp <= 2750)) if sub_dir.name == "iron_age_kazakhstan" else str(int(1750 <= bp <= 2200)),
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
        )

    rels = extract_relationships(people)
    assign_families(people, rels)

    out = sub_dir / "outputs"
    out.mkdir(parents=True, exist_ok=True)
    write(out / "people.tsv", list(people.values()))
    write(
        out / "excluded.tsv",
        sorted(excluded, key=lambda x: (x["group"] != "focal", x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(out / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

    inputs = []
    for fname in (ANNO, IND, SNP, GENO):
        p = archive / fname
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
    write(out / "inputs.tsv", inputs)

    gcnt = Counter(p["group"] for p in people.values())
    f_rels = [r for r in rels if r["group_a"] == "focal" and r["group_b"] == "focal"]
    print(f"{sub_dir.name}: groups={dict(gcnt)} | focal_rels={len(f_rels)} (total_rels={len(rels)}) | excluded={len(excluded)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    args = ap.parse_args()

    rows, ind = load_anno_and_ind(args.archive)

    # Substudy 15A: Xiongnu-period Mongolia
    def bp_in(r, lo, hi):
        v = parse_bp(r)
        return v is not None and lo <= v <= hi

    def is_ru_east_steppe(r):
        if r[16] != "Russia" or not bp_in(r, 1500, 2700):
            return False
        lat, lon = parse_float(r[17]), parse_float(r[18])
        return lat is not None and lon is not None and lat <= 60.0 and lon >= 80.0

    mongolia_specs = [
        ("focal", 10000, lambda r: r[16] == "Mongolia" and (bp_in(r, 1700, 2300) or "xiongnu" in r[14].lower())),
        ("wider_mongolia", 10000, lambda r: r[16] == "Mongolia" and bp_in(r, 1000, 2700)),
        ("external_altai", 150000, is_ru_east_steppe),
    ]
    build_substudy(HERE / "xiongnu_mongolia", rows, ind, mongolia_specs, args.archive)

    # Substudy 15B: Iron Age Kazakhstan (strictly separate from Mongolia!)
    def is_ext_west_steppe(r):
        if not bp_in(r, 1750, 2950):
            return False
        if r[16] in ("Kyrgyzstan", "Uzbekistan"):
            return True
        if r[16] == "Russia":
            lat, lon = parse_float(r[17]), parse_float(r[18])
            return lat is not None and lon is not None and lat < 58.0 and lon < 90.0
        return False

    kazakh_specs = [
        ("focal", 10000, lambda r: r[16] == "Kazakhstan" and bp_in(r, 1750, 2950)),
        ("external_steppe", 150000, is_ext_west_steppe),
    ]
    build_substudy(HERE / "iron_age_kazakhstan", rows, ind, kazakh_specs, args.archive)


if __name__ == "__main__":
    main()
