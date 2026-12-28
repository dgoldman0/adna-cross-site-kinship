#!/usr/bin/env python3
"""Assemble Study 71 Stage-2 verification target list and pool assignments.

Includes:
  1. All 34 parked distant_leads from anatolia_levant_early_neolithic
  2. All 70 parked distant_leads from europe_paleo_meso
  3. Explicit iconic Paleolithic controls/pedigrees (full Zlaty kun x Ranis matrix,
     Krems-Wachtberg I2483 x I1577, Sunghir2 x Sunghir4)
  4. Top cross-panel seams (Deriivka ukr102_d/ukr108_d x I5876/I5885, Ganj Dareh
     I1951 x I7526, Hotu/Belt Cave I1293 x I2312_d, plus any near-site <=150 km &
     date_gap <=200 yr & z_tv >=4.0 cross-panel seam leads)
  5. Exclude-pairs TSV containing all surface-promoted links + duplicate holds so
     known relatives never enter peer null pools.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
P1_OUT = ROOT / "01_anatolia_levant_early_neolithic" / "outputs"
P2_OUT = ROOT / "02_europe_paleo_meso" / "outputs"
S2_WORK = ROOT / "03_stage2_verification" / "work"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    p1_people = {r["genetic_id"]: r for r in read_tsv(P1_OUT / "people.tsv") if r["group"] == "focal"}
    p2_people = {r["genetic_id"]: r for r in read_tsv(P2_OUT / "people.tsv") if r["group"] == "focal"}
    focal = {**p1_people, **p2_people}

    targets: dict[tuple[str, str], dict] = {}

    def add_target(a: str, b: str, group: str, pool: str, note: str) -> None:
        pk = (a, b) if a < b else (b, a)
        if pk not in targets:
            targets[pk] = dict(a=pk[0], b=pk[1], target_group=group, local_pool=pool, note=note)
        else:
            if group not in targets[pk]["target_group"]:
                targets[pk]["target_group"] += ";" + group
            if note and note not in targets[pk]["note"]:
                targets[pk]["note"] += ";" + note

    # 1. Panel 1 parked leads
    for r in read_tsv(P1_OUT / "distant_leads.tsv"):
        a, b = r["a"], r["b"]
        pa, pb = p1_people[a], p1_people[b]
        is_natuf = (pa["site"] == "Raqefet Cave" or pb["site"] == "Raqefet Cave")
        pool = "local_anatolia_levant_all" if is_natuf else "local_anatolia_levant_nm"
        grp = "P1_cross_site" if r["geo"] == "cross_site" else "P1_within_site_parked"
        add_target(a, b, grp, pool, r["queue_reason"])

    # 2. Panel 2 parked leads
    balkan_ee_countries = {"Serbia", "Romania", "Bulgaria", "Greece", "Croatia", "Albania", "North Macedonia", "Latvia", "Lithuania", "Estonia", "Ukraine", "Sweden", "Norway", "Poland"}
    for r in read_tsv(P2_OUT / "distant_leads.tsv"):
        a, b = r["a"], r["b"]
        pa, pb = p2_people[a], p2_people[b]
        min_ce = min(int(pa["mean_ce"]), int(pb["mean_ce"]))
        if min_ce < -10050:
            pool = "local_eurasian_up"
            grp = "P2_paleo_gt12ka_cs" if r["geo"] == "cross_site" else "P2_paleo_gt12ka_ws"
        elif pa["country"] in balkan_ee_countries or pb["country"] in balkan_ee_countries:
            pool = "local_balkan_e_europe"
            grp = "P2_holocene_cs" if r["geo"] == "cross_site" else "P2_holocene_ws"
        else:
            pool = "local_whg_w_europe"
            grp = "P2_holocene_cs" if r["geo"] == "cross_site" else "P2_holocene_ws"
        add_target(a, b, grp, pool, r["queue_reason"])

    # 3. Explicit Paleolithic controls/pedigrees
    for rni in ("RNI004.AG", "RNI006.AG", "RNI010.AG", "RNI080.AG", "RNI081.AG", "RNI085.AG", "RNI087.AG"):
        if rni in p2_people and "ZKU002.SG" in p2_people:
            add_target("ZKU002.SG", rni, "P2_paleo_explicit_zku_ranis", "local_eurasian_up", "explicit_zlaty_kun_ranis_matrix")
    if "I2483.TW" in p2_people and "I1577.AG" in p2_people:
        add_target("I2483.TW", "I1577.AG", "P2_paleo_explicit_krems", "local_eurasian_up", "explicit_krems_wachtberg")
    if "Sunghir2.SG" in p2_people and "Sunghir4.SG" in p2_people:
        add_target("Sunghir2.SG", "Sunghir4.SG", "P2_paleo_explicit_sunghir", "local_eurasian_up", "explicit_sunghir_matrix")

    # 4. Cross-panel seam leads
    add_target("I1951.AG", "I7526.AG.TW", "P1_cross_panel_same_site", "local_anatolia_levant_nm", "ganj_dareh_reunion")
    add_target("I1293.AG", "I2312_d.AG", "P1_cross_panel_id_audit", "local_anatolia_levant_all", "hotu_belt_cave_identity_audit")
    add_target("ukr102_d.SG", "I5876.AG", "P2_cross_panel_same_site", "local_balkan_e_europe", "deriivka_reunion_r076")
    add_target("ukr108_d.SG", "I5885.SG", "P2_cross_panel_same_site", "local_balkan_e_europe", "deriivka_reunion_r093")
    add_target("ukr102_d.SG", "I5885.SG", "P2_cross_panel_same_site", "local_balkan_e_europe", "deriivka_reunion_r096")

    # Also add any near-site (<=150 km) contemporaneous (gap<=200) strong (z_tv>=4.0) cross-panel seam leads
    near_seams = []
    for sl_path, def_pool in ((P1_OUT / "seam_leads.tsv", "local_anatolia_levant_nm"), (P2_OUT / "seam_leads.tsv", "local_whg_w_europe")):
        for r in read_tsv(sl_path):
            try:
                km = float(r["km"])
            except ValueError:
                km = 99999.0
            gap = int(r["date_gap_yr"])
            zt = float(r["z_tv"])
            ra = float(r["r_all"])
            if km <= 150.0 and gap <= 200 and zt >= 4.0 and r["identity_hold"] != "1":
                near_seams.append((ra, r, def_pool))
    near_seams.sort(key=lambda x: x[0])
    for ra, r, def_pool in near_seams[:20]:
        fc = r["focal_country"]
        pool = "local_balkan_e_europe" if (def_pool == "local_whg_w_europe" and fc in balkan_ee_countries) else def_pool
        add_target(r["focal_id"], r["partner_id"], "cross_panel_near_seam", pool, f"km={r['km']};gap={r['date_gap_yr']};r={r['r_all']}")

    rows = sorted(targets.values(), key=lambda x: (x["local_pool"], x["target_group"], x["a"], x["b"]))
    write_tsv(S2_WORK / "stage2_targets.tsv", rows, ["a", "b", "target_group", "local_pool", "note"])

    # Also write per-pool target TSVs
    by_pool: dict[str, list[dict]] = {}
    for r in rows:
        by_pool.setdefault(r["local_pool"], []).append(r)
    for pool, pr in by_pool.items():
        write_tsv(S2_WORK / f"targets_{pool}.tsv", pr, ["a", "b", "target_group", "local_pool", "note"])

    # Build exclude-pairs TSV (surface links + AADR family edges + duplicate holds from both panels + registry)
    excl: set[tuple[str, str]] = set()
    for p_out in (P1_OUT, P2_OUT):
        for line in (p_out / "panel.jsonl").open():
            obj = json.loads(line)
            if obj["kind"] == "link":
                excl.add(tuple(sorted((obj["a"], obj["b"]))))
        for r in read_tsv(p_out / "aadr_family_edges.tsv"):
            excl.add(tuple(sorted((r["a"], r["b"]))))
        for r in read_tsv(p_out / "identity.tsv"):
            if "duplicate" in r.get("note", "").lower() or r.get("status") == "hold":
                excl.add(tuple(sorted((r["a"], r["b"]))))
    # Also include all target pairs themselves in peer exclusion? No, stage2_validate excludes target endpoints automatically,
    # and excluding known relatives keeps relatives of a or b out of their 30-peer pool.
    write_tsv(S2_WORK / "exclude_pairs.tsv", [dict(a=a, b=b) for a, b in sorted(excl)], ["a", "b"])

    print(f"Built {len(rows)} total Stage-2 targets ({len(excl)} exclude-pairs):")
    for pool, pr in sorted(by_pool.items()):
        print(f"  {pool:28s}: {len(pr)} targets")


if __name__ == "__main__":
    main()
