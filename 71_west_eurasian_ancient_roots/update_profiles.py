#!/usr/bin/env python3
"""Extend unified_historical_profiles.tsv (13,955 -> 14,475 rows) with Study 71's two
West Eurasian ancient-root panels (`anatolia_levant_early_neolithic` [183] and
`europe_paleo_meso` [337]) and Stage-2 evidence layer (`west_eurasian_roots_evidence`).
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / "66_historical_metadata_and_pedigrees"))
from run_metadata_audit import parse_age_at_death, write_tsv  # noqa: E402


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--base-profiles", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=HERE / "outputs" / "unified_historical_profiles.tsv")
    args = ap.parse_args()

    existing = read_tsv(args.base_profiles)
    fields = list(existing[0].keys())
    s71_panels = {"anatolia_levant_early_neolithic", "europe_paleo_meso"}
    base_rows = [dict(r) for r in existing if r["primary_panel"] not in s71_panels]
    base_ids = {r["genetic_id"] for r in base_rows}

    linked_ids: set[str] = set()
    ev_path = HERE / "03_stage2_verification" / "outputs" / "evidence_layer.jsonl"
    for line in ev_path.open(encoding="utf-8"):
        if line.strip():
            obj = json.loads(line)
            if obj.get("kind") == "link":
                linked_ids.add(obj["a"])
                linked_ids.add(obj["b"])

    s71_people: list[tuple[str, dict[str, str], dict[str, dict]]] = []
    wanted_aadr: set[str] = set()
    for pdir in (
        HERE / "01_anatolia_levant_early_neolithic" / "outputs",
        HERE / "02_europe_paleo_meso" / "outputs",
    ):
        births: dict[str, dict] = {}
        for line in (pdir / "evidence.jsonl").open(encoding="utf-8"):
            if line.strip():
                obj = json.loads(line)
                if obj.get("kind") == "birth":
                    births[obj["person"]] = obj
        for line in (pdir / "panel.jsonl").open(encoding="utf-8"):
            if line.strip():
                obj = json.loads(line)
                if obj.get("kind") == "link":
                    linked_ids.add(obj["a"])
                    linked_ids.add(obj["b"])
        for pr in read_tsv(pdir / "people.tsv"):
            if pr.get("group") != "focal":
                continue
            gid = pr["genetic_id"]
            assert gid not in base_ids, f"Study 71 ID collides with existing profile: {gid}"
            s71_people.append((pr["panel"], pr, births))
            wanted_aadr.add(gid)

    aadr_by_gid: dict[str, list[str]] = {}
    with args.aadr_anno.open(encoding="utf-8", errors="replace", newline="") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        next(rdr)
        for row in rdr:
            if row and row[0].strip() in wanted_aadr:
                aadr_by_gid[row[0].strip()] = row
    assert aadr_by_gid.keys() == wanted_aadr, f"Missing AADR rows: {sorted(wanted_aadr - aadr_by_gid.keys())}"

    n_base_upd = 0
    for r in base_rows:
        if r["genetic_id"] in linked_ids and r["has_measured_link"] != "yes":
            r["has_measured_link"] = "yes"
            n_base_upd += 1

    new_rows: list[dict[str, str]] = []
    for pname, pr, births in s71_people:
        gid = pr["genetic_id"]
        ar = aadr_by_gid[gid]
        b_rec = births.get(gid, {})
        date_method = ar[9].strip()
        direct_c14 = "yes" if date_method.lower().startswith("direct") else "no"
        age_raw = ar[13].strip() if len(ar) > 13 else ""
        if age_raw in ("..", "n/a"):
            age_raw = ""
        age_cls, age_min, age_max = parse_age_at_death(age_raw)
        skel_elem = ar[4].strip() if len(ar) > 4 else ""
        if skel_elem in ("..", "n/a"):
            skel_elem = ""
        fam_raw = ar[31].strip() if len(ar) > 31 else ""
        if fam_raw in ("..", "n/a"):
            fam_raw = ""
        sex_aadr = ar[30].strip()
        y_br = pr.get("y", "")
        if y_br in ("..", "n/a", "n/a (female)", "n/a (sex unknown)", "NA"):
            y_br = ""
        mt_br = pr.get("mt", "")
        if mt_br in ("..", "n/a", "n/a (<2x)", "NA"):
            mt_br = ""
        new_rows.append(dict(
            genetic_id=gid,
            master_id=pr["master_id"],
            primary_panel=pname,
            source_networks=pname,
            in_aadr="yes",
            site=pr["site"],
            locality=pr["locality"],
            country=pr["country"],
            lat=pr["lat"],
            lon=pr["lon"],
            date_raw=pr["date"],
            mean_ce=str(pr["mean_ce"]),
            birth_early=str(b_rec.get("early", int(pr["early"]) - 100)),
            birth_late=str(b_rec.get("late", pr["late"])),
            date_method=date_method,
            direct_c14=direct_c14,
            aadr_group=pr["aadr_group"],
            publication=pr["publication"],
            doi=pr["doi"],
            skeletal_code=pr["skeletal_code"],
            skeletal_element=skel_elem,
            age_at_death_raw=age_raw,
            age_class=age_cls,
            age_min_yr=str(age_min),
            age_max_yr=str(age_max),
            sex_pedigree=b_rec.get("sex", "?"),
            sex_aadr=sex_aadr,
            y_branch=y_br,
            mt_branch=mt_br,
            family_raw=fam_raw,
            attribution_tier="tier4_anonymous_archaeological",
            has_measured_link="yes" if gid in linked_ids else "no",
        ))

    all_rows = base_rows + new_rows
    all_rows.sort(key=lambda r: (r["primary_panel"], r["genetic_id"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out, all_rows, fields)
    print(f"Wrote {args.out}: {len(base_rows)} + {len(new_rows)} = {len(all_rows)} profiles (base has_measured_link updated: {n_base_upd})")


if __name__ == "__main__":
    main()
