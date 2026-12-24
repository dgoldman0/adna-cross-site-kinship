#!/usr/bin/env python3
"""Freeze public Medieval and Early Modern Northwestern Europe cohort (AADR v66.p1,
400-1850 CE, >=50k SNPs across UK, Ireland, Belgium, Netherlands, France, Isle of Man,
Luxembourg, Switzerland), read-only seam anchors (Norwich jewish_anchor, 250-399 CE
iron_age_nw_europe ia_seam_anchor, and 400-1200 CE Germany carpathian_migration
carp_de_anchor), archive positive controls, and provenance manifest for Study 45
(45_medieval_nw_europe/).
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

CORE_COUNTRIES = {
    "United Kingdom", "Ireland", "Isle of Man",
    "Belgium", "Netherlands", "Luxembourg", "France", "Switzerland",
}
REGISTRY_RELEASE = "073ec56aba7e41b30f4d0c8e9205b6fba10ceae189a7aa36d4cde8ab5125864b"


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def load_registry_ownership(registry_dir: Path, study44_panel: Path | None):
    merged_path = registry_dir / "merged.jsonl"
    require(merged_path.exists(), f"Missing merged.jsonl at {merged_path}")
    regional_masters: set[str] = set()
    ia_nweu_masters: set[str] = set()
    carp_masters: set[str] = set()
    jewish_only_masters: set[str] = set()
    for line in merged_path.read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") != "person":
            continue
        mid = row["master_id"]
        nets = set(row.get("networks", []))
        if nets == {"jewish"}:
            jewish_only_masters.add(mid)
            continue
        regional_masters.add(mid)
        if "iron_age_nw_europe" in nets:
            ia_nweu_masters.add(mid)
        if "carpathian_migration" in nets:
            carp_masters.add(mid)

    if study44_panel is not None and study44_panel.exists():
        for line in study44_panel.read_text(encoding="utf-8").splitlines():
            row = json.loads(line)
            if row.get("kind") == "person":
                regional_masters.add(row["master_id"])

    # Identify jewish profiles carrying active links, arms, or roots so we never claim them
    jewish_busy_gids: set[str] = set()
    jewish_review_by_gid: dict[str, str] = {}
    for line in (registry_dir / "jewish.jsonl").read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") == "link":
            jewish_busy_gids.update((row["a"], row["b"]))
        elif row.get("kind") == "person":
            jewish_review_by_gid[row["id"]] = row.get("review", "none")
            if row.get("root"):
                jewish_busy_gids.add(row["id"])
    for line in (registry_dir / "context/jewish/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") == "arm":
            jewish_busy_gids.update((row["a"], row["b"]))
    return regional_masters, ia_nweu_masters, carp_masters, jewish_only_masters, jewish_busy_gids, jewish_review_by_gid


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory with AADR v66.p1 2M files")
    ap.add_argument(
        "--registry",
        type=Path,
        default=ROOT.parent / "genetic-networks" / "releases" / REGISTRY_RELEASE,
        help="Pinned genetic-networks release directory",
    )
    ap.add_argument(
        "--study44-panel",
        type=Path,
        default=ROOT / "44_medieval_mediterranean" / "outputs" / "panel.jsonl",
        help="Optional Study 44 panel.jsonl to guarantee mutual disjointness",
    )
    args = ap.parse_args()

    regional_masters, ia_nweu_masters, carp_masters, jewish_only_masters, jewish_busy_gids, jewish_review_by_gid = (
        load_registry_ownership(args.registry, args.study44_panel)
    )
    rows, ind = load_anno_and_ind(args.archive)

    def is_norwich_jewish(r: list[str]) -> bool:
        return r[6] == "BraceBarnesCurrBiol2022" or "Chapelfield Shopping Center" in r[15]

    group_specs = [
        (
            "jewish_anchor",
            50000,
            lambda r: r[16] in CORE_COUNTRIES
            and (ce := ce_of(r)) is not None
            and 400.0 <= ce <= 1850.0
            and (r[0] in jewish_busy_gids or is_norwich_jewish(r)),
        ),
        (
            "focal",
            50000,
            lambda r: r[16] in CORE_COUNTRIES
            and (ce := ce_of(r)) is not None
            and 400.0 <= ce <= 1850.0
            and r[2] not in regional_masters
            and r[0] not in jewish_busy_gids
            and not is_norwich_jewish(r),
        ),
        (
            "ia_seam_anchor",
            50000,
            lambda r: r[16] in CORE_COUNTRIES
            and (ce := ce_of(r)) is not None
            and 250.0 <= ce < 400.0
            and r[2] in ia_nweu_masters,
        ),
        (
            "carp_de_anchor",
            50000,
            lambda r: r[16] == "Germany"
            and (ce := ce_of(r)) is not None
            and 400.0 <= ce <= 1200.0
            and r[2] in carp_masters,
        ),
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
                rank_new = (group_priority[matched_group], r[47] != "Pass", -int(r[26]), r[0])
                rank_old = (group_priority[prev_g], prev_r[47] != "Pass", -int(prev_r[26]), prev_r[0])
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
    for m, (grp, r) in sorted(kept.items()):
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        ce = round(1950.0 - bp, 1)
        is_minus = "minus" in r[44].lower()
        in_jew = int(r[0] in jewish_review_by_gid and grp == "focal")
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=grp,
            in_core_window=str(int(400.0 <= ce <= 1850.0)),
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0].strip() or r[15],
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
            ds_minus=str(int(is_minus)),
            assessment=r[47],
            warnings=r[48],
            publication=r[6],
            doi=r[7],
            accession=r[8],
            family_labels=r[31],
            family="",
            representative="1",
            jewish_arm_free=str(in_jew),
            jewish_review=jewish_review_by_gid.get(r[0], "") if in_jew else "",
        )

    rels = extract_relationships(people)
    assign_families(people, rels)

    plist = sorted(people.values(), key=lambda r: (group_priority[r["group"]], r["country"], r["site"], r["master_id"]))
    write(OUT / "people.tsv", plist)
    write(
        OUT / "excluded.tsv",
        excluded,
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )

    rel_rows = [
        dict(
            a=rel["a"],
            b=rel["b"],
            group_a=people[rel["a"]]["group"],
            group_b=people[rel["b"]]["group"],
            country_a=people[rel["a"]]["country"],
            country_b=people[rel["b"]]["country"],
            site_a=people[rel["a"]]["site"],
            site_b=people[rel["b"]]["site"],
            pub_a=people[rel["a"]]["publication"],
            pub_b=people[rel["b"]]["publication"],
            cross_pub=int(people[rel["a"]]["publication"] != people[rel["b"]]["publication"]),
            archive_relation=rel["archive_relation"],
        )
        for rel in rels
    ]
    write(
        OUT / "relationships.tsv",
        rel_rows,
        ["a", "b", "group_a", "group_b", "country_a", "country_b", "site_a", "site_b",
         "pub_a", "pub_b", "cross_pub", "archive_relation"],
    )

    inputs = []
    for name in (ANNO, IND, SNP, GENO):
        p = args.archive / name
        inputs.append(dict(
            input_id=name,
            public_source_accession="AADR v66.p1 doi:10.7910/DVN/FFIDCW",
            size_bytes=p.stat().st_size,
            sha256=digest(p),
        ))
    require(digest(PILOT_FILE) == PILOT_HASH, "Pilot file hash mismatch")
    inputs.append(dict(
        input_id=PILOT_FILE.name,
        public_source_accession="01_viking_age_pilot",
        size_bytes=PILOT_FILE.stat().st_size,
        sha256=PILOT_HASH,
    ))
    write(OUT / "inputs.tsv", inputs)

    g_cnt = Counter(p["group"] for p in plist)
    focal_p = [p for p in plist if p["group"] == "focal"]
    c_cnt = Counter(p["country"] for p in focal_p)
    ds_cnt = sum(int(p["ds_minus"]) for p in focal_p)
    jew_af = sum(int(p["jewish_arm_free"]) for p in focal_p)
    rel_roles = Counter(tuple(sorted((r["group_a"], r["group_b"]))) for r in rel_rows)
    print(f"Cohort frozen: {len(plist)} total | groups={dict(g_cnt)} | excluded={len(excluded)}")
    print(f"  Focal ({len(focal_p)}): countries={dict(c_cnt.most_common())}")
    print(f"  Focal untreated minus={ds_cnt}, arm-free jewish={jew_af}, unique_sites={len({p['site'] for p in focal_p})}")
    print(f"  Archive controls ({len(rel_rows)}): by_role={dict(rel_roles)}")


if __name__ == "__main__":
    main()
