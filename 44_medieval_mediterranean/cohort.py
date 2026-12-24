#!/usr/bin/env python3
"""Freeze public High and Late Medieval Mediterranean cohort (AADR v66.p1, 1001-1850 CE,
>=50k SNPs, excluding Canary Islands and modern reference cohorts), read-only seam anchors
from existing panels (750-1000 CE Mediterranean + 14 already-owned 1001-1850 CE burials),
balanced earlier Roman Mediterranean background references, archive positive controls, and
provenance manifest for Study 44 (44_medieval_mediterranean/).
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
    "Italy", "Spain", "Portugal", "Turkey", "Greece", "Cyprus",
    "Lebanon", "Israel", "Jordan", "Syria", "Egypt", "Tunisia",
    "Algeria", "Morocco", "Malta", "Albania", "Croatia", "Serbia",
    "Montenegro", "Bosnia and Herzegovina", "North Macedonia", "Bulgaria",
}
BG_COUNTRIES = {"Italy", "Spain", "Turkey", "Croatia", "Serbia", "Greece", "Lebanon"}
SEAM_PANELS = {"roman_iberia", "roman_italy", "roman_balkans", "roman_anatolia", "mediterranean", "carpathian_migration"}
SEAM_750_PANELS = {"roman_iberia", "roman_italy", "roman_balkans", "roman_anatolia", "mediterranean"}
REGISTRY_RELEASE = "073ec56aba7e41b30f4d0c8e9205b6fba10ceae189a7aa36d4cde8ab5125864b"


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def load_registry_ownership(registry_dir: Path):
    merged_path = registry_dir / "merged.jsonl"
    require(merged_path.exists(), f"Missing merged.jsonl at {merged_path}")
    regional_masters: set[str] = set()
    seam_750_masters: set[str] = set()
    seam_post1000_masters: set[str] = set()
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
        if nets & SEAM_750_PANELS:
            seam_750_masters.add(mid)
        if nets & SEAM_PANELS:
            seam_post1000_masters.add(mid)
    # Identify jewish profiles carrying active links, arms, or roots so we never claim them
    jewish_busy_gids: set[str] = set()
    for line in (registry_dir / "jewish.jsonl").read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") == "link":
            jewish_busy_gids.update((row["a"], row["b"]))
        elif row.get("kind") == "person" and row.get("root"):
            jewish_busy_gids.add(row["id"])
    for line in (registry_dir / "context/jewish/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") == "arm":
            jewish_busy_gids.update((row["a"], row["b"]))
    return regional_masters, seam_750_masters, seam_post1000_masters, jewish_only_masters, jewish_busy_gids


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory with AADR v66.p1 2M files")
    ap.add_argument(
        "--registry",
        type=Path,
        default=ROOT.parent / "genetic-networks" / "releases" / REGISTRY_RELEASE,
        help="Pinned genetic-networks release directory",
    )
    args = ap.parse_args()

    regional_masters, seam_750_masters, seam_post1000_masters, jewish_only_masters, jewish_busy_gids = (
        load_registry_ownership(args.registry)
    )
    rows, ind = load_anno_and_ind(args.archive)

    def in_med(r: list[str]) -> bool:
        return r[16] in CORE_COUNTRIES and "Canary Islands" not in r[15]

    group_specs = [
        (
            "focal",
            50000,
            lambda r: in_med(r)
            and (ce := ce_of(r)) is not None
            and 1000.0 < ce <= 1850.0
            and r[2] not in regional_masters
            and r[0] not in jewish_busy_gids,
        ),
        (
            "seam_anchor",
            50000,
            lambda r: in_med(r)
            and (ce := ce_of(r)) is not None
            and (
                (1000.0 < ce <= 1850.0 and r[2] in seam_post1000_masters)
                or (750.0 <= ce <= 1000.0 and r[2] in seam_750_masters)
            ),
        ),
        (
            "ref_bg_cand",
            100000,
            lambda r: r[16] in BG_COUNTRIES
            and "Canary Islands" not in r[15]
            and (ce := ce_of(r)) is not None
            and 1.0 <= ce < 750.0
            and "minus" not in r[44],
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
                # Prefer group priority, then Pass over PROVISIONAL_PASS, then highest SNP count
                rank_new = (group_priority[matched_group], r[47] != "Pass", -int(r[26]), r[0])
                rank_old = (group_priority[prev_g], prev_r[47] != "Pass", -int(prev_r[26]), prev_r[0])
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

        if matched_group in ("focal", "seam_anchor"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
            ))

    # Select balanced 40-genome Roman/Late Antique Mediterranean background (up to 10 per country, Pass, unannotated)
    bg_cands = [(m, r) for m, (g, r) in kept.items() if g == "ref_bg_cand" and r[47] == "Pass"]
    by_ctry: dict[str, list[tuple[str, list[str]]]] = {}
    for m, r in bg_cands:
        by_ctry.setdefault(r[16], []).append((m, r))
    chosen_bg: set[str] = set()
    for ctry in sorted(by_ctry):
        by_ctry[ctry].sort(key=lambda mr: (
            mr[1][31].strip() not in ("", "..", "n/a", "None", "n/a (no relatives detected)"),
            -int(mr[1][26]),
            mr[0],
        ))
        for m, _r in by_ctry[ctry][:10]:
            chosen_bg.add(m)
    if len(chosen_bg) < 40:
        rest = [(m, r) for m, r in bg_cands if m not in chosen_bg]
        rest.sort(key=lambda mr: (
            mr[1][31].strip() not in ("", "..", "n/a", "None", "n/a (no relatives detected)"),
            -int(mr[1][26]),
            mr[0],
        ))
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
        is_ds_minus = "minus" in r[44].lower()
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            in_core_window=str(int(1000.0 < ce <= 1850.0)),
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
            ds_minus=str(int(is_ds_minus)),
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
        sorted(excluded, key=lambda x: (x["group"] not in ("focal", "seam_anchor"), x["master_id"], x["genetic_id"])),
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
    seam_rels = [r for r in rels if {r["group_a"], r["group_b"]} == {"focal", "seam_anchor"}]
    ds_m = sum(int(p["ds_minus"]) for p in people.values() if p["group"] == "focal")
    print(
        f"Medieval Mediterranean cohort frozen: groups={dict(gcnt)} (total={len(people)}) | "
        f"focal_ds_minus={ds_m} | focal_rels={len(f_rels)}, focal_x_seam_rels={len(seam_rels)}, total_rels={len(rels)} | "
        f"excluded={len(excluded)}"
    )
    for r in rels:
        if "focal" in (r["group_a"], r["group_b"]):
            print(f"  REL: {r['a']} ({r['group_a']}) x {r['b']} ({r['group_b']}) -> {r['archive_relation']}")


if __name__ == "__main__":
    main()
