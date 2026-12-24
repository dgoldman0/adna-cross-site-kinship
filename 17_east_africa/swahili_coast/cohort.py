#!/usr/bin/env python3
"""Freeze the public Swahili Coast & post-0 CE East Africa cohort for Study 17
(17_east_africa/swahili_coast/):
  - focal: Unowned Pass / PROVISIONAL_PASS post-0 CE (<= 1950 BP, > 50 BP) Kenya +
    Tanzania burials >= 10,000 autosomal 1240K SNPs, non-damage-restricted primary assay
    per Individual ID, disjoint from all 26 existing genetic-networks panels.
  - indian_ocean_anchor: Owned high-coverage middle_east (Soqotra Yemen + Iran) and
    nubia_kulubnarti (Sudan) burials.
  - ref_bg: Unrelated UDG-treated Pass pre-0 CE East Africa (Kenya/Tanzania/Ethiopia)
    plus ancient Iran/Pakistan references spanning both halves of Swahili coastal ancestry.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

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

REGISTRY_RELEASE = "d149e9c352d16064bcd1be39a5c7b49091a1bb405d7d447d692cfa22ad037003"
FOCAL_COUNTRIES = {"Kenya", "Tanzania"}
EA_PRE_COUNTRIES = {"Kenya", "Tanzania", "Ethiopia"}
WEST_SOUTH_ASIA_BG = {"Iran", "Pakistan"}


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def load_registry_ownership(registry_dir: Path):
    merged_path = registry_dir / "merged.jsonl"
    require(merged_path.exists(), f"Missing merged.jsonl at {merged_path}")
    regional_masters: set[str] = set()
    panel_by_master: dict[str, set[str]] = {}
    jewish_only_review: dict[str, str] = {}
    for line in merged_path.read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("kind") != "person":
            continue
        mid = row["master_id"]
        nets = set(row.get("networks", []))
        panel_by_master.setdefault(mid, set()).update(nets)
        if nets == {"jewish"}:
            jewish_only_review[mid] = row.get("review") or "none"
        else:
            regional_masters.add(mid)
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
    return regional_masters, panel_by_master, jewish_only_review, jewish_busy_gids


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks release directory")
    args = ap.parse_args()

    out_dir = HERE / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)

    regional_masters, panel_by_master, jewish_only_review, jewish_busy_gids = load_registry_ownership(args.registry)
    rows, ind = load_anno_and_ind(args.archive)

    group_specs = [
        (
            "focal",
            10000,
            lambda r: r[16] in FOCAL_COUNTRIES
            and (bp := parse_bp(r)) is not None and 50.0 < bp <= 1950.0
            and r[2] not in regional_masters
            and r[0] not in jewish_busy_gids,
        ),
        (
            "indian_ocean_anchor_me",
            100000,
            lambda r: r[2] in regional_masters
            and "middle_east" in panel_by_master.get(r[2], set())
            and r[16] in ("Yemen", "Iran", "Oman")
            and "minus" not in r[44].lower(),
        ),
        (
            "indian_ocean_anchor_nb",
            200000,
            lambda r: r[2] in regional_masters
            and "nubia_kulubnarti" in panel_by_master.get(r[2], set())
            and "minus" not in r[44].lower(),
        ),
        (
            "ref_bg_ea",
            50000,
            lambda r: r[16] in EA_PRE_COUNTRIES
            and (bp := parse_bp(r)) is not None and bp > 1950.0
            and "minus" not in r[44].lower()
            and r[47] == "Pass"
            and r[31].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)"),
        ),
        (
            "ref_bg_wsa",
            200000,
            lambda r: r[16] in WEST_SOUTH_ASIA_BG
            and (bp := parse_bp(r)) is not None and 200.0 <= bp <= 5000.0
            and "minus" not in r[44].lower()
            and r[47] == "Pass"
            and r[31].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)"),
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
        elif bp is None or bp <= 50.0:
            reason = "missing_or_modern_date"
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
                if g_drop == "focal":
                    excluded.append(dict(
                        genetic_id=r_drop[0], master_id=r_drop[2], group=g_drop, site=r_drop[15],
                        date=clean_str(r_drop[12]), markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay",
                    ))
                continue
            kept[m] = (matched_group, r)
            continue

        if matched_group == "focal":
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
            ))

    # Select balanced anchor & background sets
    anc_me = sorted([(m, r) for m, (g, r) in kept.items() if g == "indian_ocean_anchor_me"],
                    key=lambda x: (x[1][16] != "Yemen", -int(x[1][26]), x[0]))[:20]
    anc_nb = sorted([(m, r) for m, (g, r) in kept.items() if g == "indian_ocean_anchor_nb"],
                    key=lambda x: (-int(x[1][26]), x[0]))[:15]
    bg_ea = sorted([(m, r) for m, (g, r) in kept.items() if g == "ref_bg_ea"],
                   key=lambda x: (-int(x[1][26]), x[0]))[:35]
    bg_wsa = sorted([(m, r) for m, (g, r) in kept.items() if g == "ref_bg_wsa"],
                    key=lambda x: (x[1][16] != "Pakistan", -int(x[1][26]), x[0]))
    # Take up to 10 Iran + 10 Pakistan for balanced Persian + South Asian ancestry axes
    bg_ir = [x for x in bg_wsa if x[1][16] == "Iran"][:10]
    bg_pk = [x for x in bg_wsa if x[1][16] == "Pakistan"][:10]
    chosen_anc = {m for m, _ in anc_me + anc_nb}
    chosen_bg = {m for m, _ in bg_ea + bg_ir + bg_pk}

    final_kept: dict[str, tuple[str, list[str]]] = {}
    for m, (g, r) in kept.items():
        if g == "focal":
            final_kept[m] = ("focal", r)
        elif g.startswith("indian_ocean_anchor") and m in chosen_anc:
            final_kept[m] = ("indian_ocean_anchor", r)
        elif g.startswith("ref_bg") and m in chosen_bg:
            final_kept[m] = ("ref_bg", r)

    people: dict[str, dict] = {}
    for m in sorted(final_kept):
        glabel, r = final_kept[m]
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
            site=r[15].split(" (")[0].strip('"') if r[15] not in ("", "..") else "Unknown",
            locality=r[15].strip('"') if r[15] not in ("", "..") else "Unknown",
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

    write(out_dir / "people.tsv", list(people.values()))
    write(
        out_dir / "excluded.tsv",
        sorted(excluded, key=lambda x: (x["reason"], x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(out_dir / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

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
    write(out_dir / "inputs.tsv", inputs)

    gcnt = Counter(p["group"] for p in people.values())
    fcnt = Counter(p["country"] for p in people.values() if p["group"] == "focal")
    scnt = Counter(p["site"] for p in people.values() if p["group"] == "focal")
    f_rels = [r for r in rels if r["group_a"] == "focal" and r["group_b"] == "focal"]
    ds_m = sum(int(p["ds_minus"]) for p in people.values() if p["group"] == "focal")
    print(
        f"[swahili_coast] groups={dict(gcnt)} (total={len(people)}) | focal_countries={dict(fcnt)} | "
        f"top_sites={scnt.most_common(8)} | focal_ds_minus={ds_m} | focal_rels={len(f_rels)}, total_rels={len(rels)} | excluded={len(excluded)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
