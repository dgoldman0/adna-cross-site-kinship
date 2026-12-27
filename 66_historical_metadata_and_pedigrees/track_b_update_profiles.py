#!/usr/bin/env python3
"""Extend Study 66's `outputs/unified_historical_profiles.tsv` (13,713 -> 13,955 rows)
and `outputs/profile_field_coverage.tsv` (41 -> 43 panels) with the two Track B panels
(`late_medieval_early_modern_europe` [158] and `balkans_adriatic_ia` [84]) plus
Track B Stage-2 measured-link flags.

Preserves all 13,713 Track A rows bit-for-bit (except updating `has_measured_link` for
any existing profile gaining a Track B Stage-2 measured link) and reads public
`AADR v66.p1` `.anno` strictly via `--aadr-anno`.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from run_metadata_audit import parse_age_at_death, write_tsv

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

NAMED_TIERS: dict[str, str] = {
    "BPDOM01.AG": "tier1_named_historical_figure",
    "win001.SG": "tier1_named_historical_figure",
    "win002.SG": "tier2_documented_relative_of_named_figure",
}

NAMED_AGES: dict[str, tuple[str, str, str, str]] = {
    "BPDOM01.AG": ("young adult male (~23-24 yrs; historical death 1272 CE)", "young_adult", "23.0", "24.0"),
    "win001.SG": ("older adult male (74 yrs; Bishop Peder Winstrup, 1605-1679 CE)", "older_adult", "74.0", "74.0"),
    "win002.SG": ("fetus (~5-6 months gestation; maternal grandson of Peder Winstrup)", "infant", "0.0", "0.0"),
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True, help="Path to public v66.p1_1240K.aadr.PUB.anno")
    ap.add_argument("--profiles", type=Path, default=OUT / "unified_historical_profiles.tsv")
    ap.add_argument("--coverage", type=Path, default=OUT / "profile_field_coverage.tsv")
    ap.add_argument("--stage2-evidence", type=Path, default=OUT / "track_b_stage2" / "evidence_layer.jsonl")
    ap.add_argument(
        "--panel-dir",
        type=Path,
        action="append",
        default=[
            HERE / "track_b_late_medieval_europe" / "outputs",
            HERE / "track_b_balkans_adriatic_ia" / "outputs",
        ],
    )
    args = ap.parse_args()

    existing = read_tsv(args.profiles)
    fields = list(existing[0].keys())

    # Remove any prior Track B rows so reruns are idempotent
    track_b_panels = {"late_medieval_early_modern_europe", "balkans_adriatic_ia"}
    base_rows = [r for r in existing if r["primary_panel"] not in track_b_panels]
    base_ids = {r["genetic_id"] for r in base_rows}

    # Collect all Track B measured-link endpoints (surface panels + Stage-2 evidence layer)
    linked_ids: set[str] = set()
    if args.stage2_evidence.is_file():
        for line in args.stage2_evidence.open(encoding="utf-8"):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("kind") == "link":
                linked_ids.add(r["a"])
                linked_ids.add(r["b"])

    # Load Track B panel metadata & births
    tb_people: list[tuple[str, dict[str, str], dict[str, dict]]] = []
    wanted_aadr: set[str] = set()
    for pdir in args.panel_dir:
        births: dict[str, dict] = {}
        for line in (pdir / "evidence.jsonl").open(encoding="utf-8"):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("kind") == "birth":
                births[r["person"]] = r
        for line in (pdir / "panel.jsonl").open(encoding="utf-8"):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("kind") == "link":
                linked_ids.add(r["a"])
                linked_ids.add(r["b"])
        for pr in read_tsv(pdir / "people.tsv"):
            if pr.get("group") != "focal":
                continue
            gid = pr["genetic_id"]
            assert gid not in base_ids, f"Track B ID collides with existing profile: {gid}"
            tb_people.append((pr["panel"], pr, births))
            if pr.get("source_dataset") == "AADR_v66.p1":
                wanted_aadr.add(gid)

    # Read AADR v66.p1 .anno for Track B AADR profiles
    aadr_by_gid: dict[str, list[str]] = {}
    with args.aadr_anno.open(encoding="utf-8", newline="") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        next(rdr)
        for row in rdr:
            if row and row[0].strip() in wanted_aadr:
                aadr_by_gid[row[0].strip()] = row
    assert aadr_by_gid.keys() == wanted_aadr, (
        f"Missing AADR rows: {sorted(wanted_aadr - aadr_by_gid.keys())}"
    )

    # Update has_measured_link on existing base rows if newly linked in Track B Stage 2
    n_base_updated = 0
    for r in base_rows:
        if r["genetic_id"] in linked_ids and r["has_measured_link"] != "yes":
            r["has_measured_link"] = "yes"
            n_base_updated += 1

    # Construct Track B rows in identical schema
    new_rows: list[dict[str, str]] = []
    for pname, pr, births in tb_people:
        gid = pr["genetic_id"]
        ar = aadr_by_gid.get(gid)
        b_rec = births.get(gid, {})
        if ar is not None:
            in_aadr = "yes"
            date_method = ar[7].strip()
            direct_c14 = "yes" if date_method.lower().startswith("direct") else "no"
            age_raw = ar[11].strip() if len(ar) > 11 else ""
            if age_raw in ("..", "n/a"):
                age_raw = ""
            age_cls, age_min, age_max = parse_age_at_death(age_raw)
            skel_elem = ar[19].strip() if len(ar) > 19 else ""
            if skel_elem in ("..", "n/a"):
                skel_elem = ""
            fam_raw = ar[31].strip() if len(ar) > 31 else ""
            if fam_raw in ("..", "n/a"):
                fam_raw = ""
            sex_aadr = ar[30].strip()
        else:
            in_aadr = "no"
            date_method = "Historical: documented burial" if gid in NAMED_TIERS else pr.get("date_type", "")
            direct_c14 = "yes" if pr.get("direct") == "1" else "no"
            age_raw, age_cls, age_min, age_max = NAMED_AGES.get(gid, ("", "", "", ""))
            skel_elem = "petrous/bone" if gid == "BPDOM01.AG" else "mummified tooth/bone"
            fam_raw = pr.get("family_labels", "")
            if fam_raw in ("..", "n/a"):
                fam_raw = ""
            sex_aadr = pr.get("sex", "")

        y_br = pr.get("y", "")
        if y_br in ("..", "n/a", "n/a (female)", "NA"):
            y_br = ""
        mt_br = pr.get("mt", "")
        if mt_br in ("..", "n/a", "n/a (<2x)", "NA"):
            mt_br = ""

        tier = NAMED_TIERS.get(gid, "unnamed_burial")
        if tier == "unnamed_burial":
            blob = f"{pr.get('skeletal_code', '')} | {pr.get('aadr_group', '')} | {pr.get('locality', '')}".lower()
            if any(w in blob for w in ("erfurt", "cathedral", "monastery", "church", "abbey")):
                tier = "tier3_historical_cemetery"

        new_rows.append(dict(
            genetic_id=gid,
            master_id=pr["master_id"],
            primary_panel=pname,
            source_networks=pname,
            in_aadr=in_aadr,
            site=pr["locality"],
            locality=pr["locality"],
            country=pr["country"],
            lat=pr["lat"],
            lon=pr["lon"],
            date_raw=pr["date"],
            mean_ce=pr["mean_ce"],
            birth_early=str(b_rec.get("early", "")),
            birth_late=str(b_rec.get("late", "")),
            date_method=date_method,
            direct_c14=direct_c14,
            aadr_group=pr["aadr_group"],
            publication=pr["publication"],
            doi=pr["doi"],
            skeletal_code=pr["skeletal_code"],
            skeletal_element=skel_elem,
            age_at_death_raw=age_raw,
            age_class=age_cls,
            age_min_yr=age_min,
            age_max_yr=age_max,
            sex_pedigree=str(b_rec.get("sex", "")),
            sex_aadr=sex_aadr,
            y_branch=y_br,
            mt_branch=mt_br,
            family_raw=fam_raw,
            attribution_tier=tier,
            has_measured_link=("yes" if gid in linked_ids else "no"),
        ))

    all_rows = sorted(base_rows + new_rows, key=lambda r: r["genetic_id"])
    write_tsv(args.profiles, all_rows, fieldnames=fields)

    # Rebuild profile_field_coverage.tsv across all 43 panels
    panel_cov: dict[str, Counter] = defaultdict(Counter)
    for r in all_rows:
        pnl = r["primary_panel"]
        panel_cov[pnl]["total"] += 1
        if r["in_aadr"] == "yes":
            panel_cov[pnl]["in_aadr"] += 1
        for k_chk, col in (
            ("country", "country"),
            ("lat", "lat"),
            ("aadr_group", "aadr_group"),
            ("pub", "publication"),
            ("skel_code", "skeletal_code"),
            ("age_class", "age_class"),
            ("fam_raw", "family_raw"),
        ):
            if r.get(col, "") not in ("", "..", "n/a"):
                panel_cov[pnl][k_chk] += 1
        if r.get("sex_pedigree", "") not in ("", "?", "..", "n/a"):
            panel_cov[pnl]["sex_ped"] += 1

    cov_rows = []
    for pname in sorted(panel_cov):
        c = panel_cov[pname]
        n = c["total"]
        cov_rows.append(dict(
            panel=pname,
            n_people=n,
            in_aadr=c["in_aadr"],
            has_country=c["country"],
            has_lat=c["lat"],
            has_culture_group=c["aadr_group"],
            has_publication=c["pub"],
            has_skeletal_code=c["skel_code"],
            has_age_at_death=c["age_class"],
            has_family_raw=c["fam_raw"],
            has_pedigree_sex=c["sex_ped"],
            missing_pedigree_sex=n - c["sex_ped"],
        ))
    write_tsv(args.coverage, cov_rows)

    print(
        f"Updated {args.profiles} ({len(base_rows)} + {len(new_rows)} = {len(all_rows)} profiles; "
        f"{n_base_updated} existing profiles updated to has_measured_link=yes) and "
        f"{args.coverage} ({len(cov_rows)} panels)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
