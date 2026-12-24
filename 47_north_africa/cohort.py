#!/usr/bin/env python3
"""Freeze public North Africa cohorts for Study 47 (47_north_africa/):
  - Substudy 47A (maghreb_canaries/): Prehistoric Morocco (18) + Lipson 2025 prehistoric
    Tunisia/Algeria (<=950 BCE, 9) + unowned pre-Hispanic Canary Islands Amazigh (21,
    Serrano 2023 PROVISIONAL_PASS + Rodriguez-Varela 2017), plus read-only owned Punic/Roman
    Maghreb seam anchors and 30 UDG-treated West Mediterranean background references.
  - Substudy 47B (nubia_kulubnarti/): Medieval Christian Nubia Kulubnarti, Sudan (65 Pass,
    711-960 CE, Sirak 2021, 22 archive controls), plus read-only Egyptian anchors and 40
    UDG-treated East African (20) + Levantine/Near Eastern (20) background references.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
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

REGISTRY_RELEASE = "cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a"
WEST_MED_BG = {"Spain", "Portugal", "Italy"}
EAST_AFR_BG = {"Kenya", "Tanzania", "Ethiopia"}
NEAR_EAST_BG = {"Lebanon", "Israel", "Jordan", "Iran", "Syria"}


def ce_of(r: list[str]) -> float | None:
    bp = parse_bp(r)
    return None if bp is None else (1950.0 - bp)


def clean_str(s: str) -> str:
    return " ".join(s.replace("\u202f", " ").replace("\u00a0", " ").split())


def is_canary(r: list[str]) -> bool:
    loc = r[15].lower()
    return (
        r[16] == "Canary Islands"
        or "SerranoFregelNatCommun2023" in r[6]
        or "canary" in loc
        or "canarias" in loc
    )


def load_registry_ownership(registry_dir: Path):
    merged_path = registry_dir / "merged.jsonl"
    require(merged_path.exists(), f"Missing merged.jsonl at {merged_path}")
    regional_masters: set[str] = set()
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
    return regional_masters, jewish_only_review, jewish_busy_gids


def freeze_substudy(
    sub_name: str,
    rows: list[list[str]],
    ind: dict[str, int],
    archive: Path,
    group_specs: list[tuple[str, int, object]],
    bg_selector,
    jewish_only_review: dict[str, str],
    jewish_busy_gids: set[str],
) -> None:
    out_dir = HERE / sub_name / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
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
                if not g_drop.startswith("ref_bg"):
                    excluded.append(dict(
                        genetic_id=r_drop[0], master_id=r_drop[2], group=g_drop, site=r_drop[15],
                        date=clean_str(r_drop[12]), markers=r_drop[26], assessment=r_drop[47], reason="alternate_assay",
                    ))
                continue
            kept[m] = (matched_group, r)
            continue

        if not matched_group.startswith("ref_bg"):
            excluded.append(dict(
                genetic_id=r[0], master_id=r[2], group=matched_group, site=r[15],
                date=clean_str(r[12]), markers=r[26], assessment=r[47], reason=reason,
            ))

    chosen_bg = bg_selector(kept)
    final_kept: dict[str, tuple[str, list[str]]] = {}
    for m, (g, r) in kept.items():
        if g.startswith("ref_bg"):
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
        ctry = "Canary Islands" if (sub_name == "maghreb_canaries" and is_canary(r)) else r[16]
        is_j_af = (m in jewish_only_review and r[0] not in jewish_busy_gids)
        people[m] = dict(
            master_id=m,
            genetic_id=r[0],
            source_row=str(ind[r[0]]),
            role="PRIMARY",
            group=glabel,
            aadr_group=r[14],
            country=ctry,
            site=r[15].split(" (")[0] if r[15] not in ("", "..") else "Unknown",
            locality=r[15] if r[15] not in ("", "..") else "Canary Islands (Unknown)",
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
        sorted(excluded, key=lambda x: (x["group"] != "focal", x["master_id"], x["genetic_id"])),
        ["genetic_id", "master_id", "group", "site", "date", "markers", "assessment", "reason"],
    )
    write(out_dir / "relationships.tsv", rels, ["a", "b", "group_a", "group_b", "archive_relation"])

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
    write(out_dir / "inputs.tsv", inputs)

    gcnt = Counter(p["group"] for p in people.values())
    fcnt = Counter(p["country"] for p in people.values() if p["group"] == "focal")
    f_rels = [r for r in rels if r["group_a"] == "focal" and r["group_b"] == "focal"]
    ds_m = sum(int(p["ds_minus"]) for p in people.values() if p["group"] == "focal")
    print(
        f"[{sub_name}] groups={dict(gcnt)} (total={len(people)}) | focal_countries={dict(fcnt)} | "
        f"focal_ds_minus={ds_m} | focal_rels={len(f_rels)}, total_rels={len(rels)} | excluded={len(excluded)}",
        flush=True,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True, help="Path to genetic-networks release directory")
    args = ap.parse_args()

    regional_masters, jewish_only_review, jewish_busy_gids = load_registry_ownership(args.registry)
    rows, ind = load_anno_and_ind(args.archive)

    # 47A: Maghreb Prehistory & Canary Islands Amazigh
    specs_47a = [
        (
            "focal",
            10000,
            lambda r: (
                r[16] == "Morocco"
                or is_canary(r)
                or (r[16] in ("Tunisia", "Algeria") and (ce := ce_of(r)) is not None and ce <= -950.0)
            )
            and r[2] not in regional_masters
            and r[0] not in jewish_busy_gids,
        ),
        (
            "maghreb_seam_anchor",
            50000,
            lambda r: r[16] in ("Tunisia", "Algeria") and r[2] in regional_masters,
        ),
        (
            "ref_bg_cand",
            300000,
            lambda r: r[16] in WEST_MED_BG
            and not is_canary(r)
            and "minus" not in r[44].lower()
            and r[47] == "Pass"
            and r[31].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)")
            and (ce := ce_of(r)) is not None
            and -5500.0 <= ce <= 1000.0,
        ),
    ]

    def sel_bg_47a(kept):
        by_ctry: dict[str, list[tuple[str, list[str]]]] = {}
        for m, (g, r) in kept.items():
            if g == "ref_bg_cand":
                by_ctry.setdefault(r[16], []).append((m, r))
        chosen: set[str] = set()
        for ctry in sorted(by_ctry):
            # Take 5 prehistoric (<= -2000 CE) + 5 classical/medieval (> -2000 CE) per country
            pre = sorted([x for x in by_ctry[ctry] if (ce_of(x[1]) or 0) <= -2000.0], key=lambda x: (-int(x[1][26]), x[0]))
            cls = sorted([x for x in by_ctry[ctry] if (ce_of(x[1]) or 0) > -2000.0], key=lambda x: (-int(x[1][26]), x[0]))
            for m, _ in pre[:5] + cls[:5]:
                chosen.add(m)
        return chosen

    freeze_substudy("maghreb_canaries", rows, ind, args.archive, specs_47a, sel_bg_47a, jewish_only_review, jewish_busy_gids)

    # 47B: Medieval Christian Nubia (Kulubnarti, Sudan)
    specs_47b = [
        (
            "focal",
            10000,
            lambda r: r[16] == "Sudan"
            and r[2] not in regional_masters
            and r[0] not in jewish_busy_gids,
        ),
        (
            "nile_anchor",
            10000,
            lambda r: r[16] == "Egypt" and r[2] in regional_masters,
        ),
        (
            "ref_bg_ea",
            100000,
            lambda r: r[16] in EAST_AFR_BG
            and "minus" not in r[44].lower()
            and r[47] == "Pass"
            and r[31].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)"),
        ),
        (
            "ref_bg_ne",
            300000,
            lambda r: r[16] in NEAR_EAST_BG
            and "minus" not in r[44].lower()
            and r[47] == "Pass"
            and r[31].strip() in ("", "..", "n/a", "None", "n/a (no relatives detected)")
            and (ce := ce_of(r)) is not None
            and -3000.0 <= ce <= 1200.0,
        ),
    ]

    def sel_bg_47b(kept):
        ea = sorted([(m, r) for m, (g, r) in kept.items() if g == "ref_bg_ea"], key=lambda x: (-int(x[1][26]), x[0]))
        ne = sorted([(m, r) for m, (g, r) in kept.items() if g == "ref_bg_ne"], key=lambda x: (-int(x[1][26]), x[0]))
        return {m for m, _ in ea[:20] + ne[:20]}

    freeze_substudy("nubia_kulubnarti", rows, ind, args.archive, specs_47b, sel_bg_47b, jewish_only_review, jewish_busy_gids)


if __name__ == "__main__":
    main()
