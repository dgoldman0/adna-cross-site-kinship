#!/usr/bin/env python3
"""Freeze public Iron Age & Early Migration Eurasian Steppe, Altai & Tian Shan cohort
(AADR v66.p1, 1200 BCE - 600 CE, >=20k SNPs) for Study 48 (48_steppe_altai/):
  - focal: Unowned Russia Steppe/Urals/West Siberia/Altai/Tuva/Khakassia/Baikal
    (48 <= lon <= 145), Kyrgyzstan, Uzbekistan, Tajikistan, Turkmenistan, plus unowned
    Kazakhstan, Mongolia, and Xinjiang burials.
  - steppe_seam_anchor (read-only): All owned profiles from iron_age_kazakhstan,
    xiongnu_mongolia, and xinjiang in genetic-networks release cd1cc150... so cross-panel
    Steppe bridges (including Study 46's Tasmola x Eminhuojierte and Chaganguole x
    Tsagaan-Uul discoveries) are screened directly inside one unified Steppe hierarchy.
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
    assign_families, extract_relationships, is_damage_restricted,
    load_anno_and_ind, parse_bp, parse_dates, require,
)
from panels import digest, write

REGISTRY_RELEASE = "cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a"
STEPPE_SEAM_PANELS = {"iron_age_kazakhstan", "xiongnu_mongolia", "xinjiang"}
CORE_CA_COUNTRIES = {"Kyrgyzstan", "Uzbekistan", "Tajikistan", "Turkmenistan", "Kazakhstan", "Mongolia"}


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def lon_of(r: list[str]) -> float | None:
    try:
        return float(r[18])
    except ValueError:
        return None


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def is_steppe_pass(r: list[str]) -> bool:
    return r[47].strip() in ("Pass", "PROVISIONAL_PASS", "MERGE_PASS")


def in_steppe_geo(r: list[str]) -> bool:
    c = r[16]
    if c in CORE_CA_COUNTRIES:
        return True
    if c == "Russia":
        ln = lon_of(r)
        return ln is not None and 48.0 <= ln <= 145.0
    if c == "China":
        return ("xinjiang" in r[15].lower()) or ("KumarFuScience2022" in r[6]) or ("NingCuiCurrBiol2019" in r[6])
    return False


def load_registry_ownership(registry_dir: Path):
    merged_path = registry_dir / "merged.jsonl"
    require(merged_path.exists(), f"Missing merged.jsonl at {merged_path}")
    regional_masters: set[str] = set()
    steppe_seam_masters: set[str] = set()
    jewish_only_review: dict[str, str] = {}
    for line in merged_path.read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") != "person":
            continue
        mid = row["master_id"]
        nets = set(row.get("networks", []))
        if nets == {"jewish"}:
            jewish_only_review[mid] = row.get("review") or "none"
        else:
            regional_masters.add(mid)
            if nets & STEPPE_SEAM_PANELS:
                steppe_seam_masters.add(mid)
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
    return regional_masters, steppe_seam_masters, jewish_only_review, jewish_busy_gids


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks release directory")
    args = ap.parse_args()

    regional_masters, steppe_seam_masters, jewish_only_review, jewish_busy_gids = load_registry_ownership(args.registry)
    rows, ind = load_anno_and_ind(args.archive)

    group_specs = [
        (
            "focal",
            20000,
            lambda r: in_steppe_geo(r)
            and (ce := ce_of(r)) is not None
            and -1200.0 <= ce <= 600.0
            and r[2] not in regional_masters
            and r[0] not in jewish_busy_gids,
        ),
        (
            "steppe_seam_anchor",
            10000,
            lambda r: r[2] in steppe_seam_masters,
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
        elif not is_steppe_pass(r):
            reason = "assessment"
        elif is_damage_restricted(r):
            reason = "damage_restricted"
        elif not r[26].isdigit() or int(r[26]) < matched_min:
            reason = "coverage"
        elif bp is None or bp <= 50.0:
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
    for m in sorted(kept):
        glabel, r = kept[m]
        bp = parse_bp(r)
        lo, hi = parse_dates(r[12], bp)
        ce = round(1950.0 - bp, 1)
        is_ds_minus = "minus" in r[44].lower()
        is_j_af = (m in jewish_only_review and r[0] not in jewish_busy_gids)
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            aadr_group=r[14],
            country=r[16],
            site=r[15].split(" (")[0] if r[15] not in ("", "..") else "Unknown",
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
            jewish_arm_free=str(int(is_j_af)),
            jewish_review=jewish_only_review.get(m, "") if is_j_af else "",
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
    fcnt = Counter(p["country"] for p in people.values() if p["group"] == "focal")
    f_rels = [r for r in rels if r["group_a"] == "focal" and r["group_b"] == "focal"]
    seam_rels = [r for r in rels if {r["group_a"], r["group_b"]} == {"focal", "steppe_seam_anchor"}]
    ds_m = sum(int(p["ds_minus"]) for p in people.values() if p["group"] == "focal")
    print(
        f"[48_steppe_altai] groups={dict(gcnt)} (total={len(people)}) | focal_countries={dict(fcnt)} | "
        f"focal_ds_minus={ds_m} | focal_rels={len(f_rels)}, focal_x_seam_rels={len(seam_rels)}, total_rels={len(rels)} | excluded={len(excluded)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
