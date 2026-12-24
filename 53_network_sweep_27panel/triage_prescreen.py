#!/usr/bin/env python3
"""Part B2 of Study 53 (53_network_sweep_27panel):
Triage prescreen_global.py outputs across the 8,173-profile 27-panel bundle:
  1. Check all cross-panel duplicate-skeleton holds/reviews (cross_panel_identity.tsv).
  2. Calibrate built-in within-panel merged.jsonl link recovery (control_calibration.tsv).
  3. Classify all cross-panel triggers into Tiers 1-4 (cross_panel_triggers.tsv)
     and emit work/stage2_targets.tsv for tools/experimental/stage2_validate.py.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import re
import statistics
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

RELEASE = "7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e"
NEW_PANELS = {"oceania_isea", "americas", "sarmatian_wielbark", "kazakh_elite_nomads", "swahili_coast"}

BENCHMARK_PAIRS = {
    tuple(sorted(("BSB002.AG", "MJ-56.SG"))): "Study48_49_Sarmatian_KZ_RU_2nd",
    tuple(sorted(("BRE024.AG", "I0562.AG"))): "Study48_49_Berel_Pazyryk_2nd",
    tuple(sorted(("BRE025.AG", "I0563.AG"))): "Study48_49_Berel_Pazyryk_3rd",
    tuple(sorted(("BRE027", "I0562.AG"))): "Study51_Berel_Pazyryk_3rd4th",
    tuple(sorted(("C2042.AG", "I6263.AG"))): "Study46_49_Altai_XJ_MN_4th",
    tuple(sorted(("AKB001.AG", "C4255.AG.SG"))): "Study46_49_Tasmola_XJ_4th",
    tuple(sorted(("CGG_2_021922.SG", "KDS-138_MNT"))): "Study51_Sarmatian_Patrilineal_4th",
    tuple(sorted(("I19121.AG", "I33844.TW"))): "Study49_Uralic_Sargatka_Uelgi_600yr",
}


def haversine_km(lat1: float | None, lon1: float | None, lat2: float | None, lon2: float | None) -> float | None:
    if None in (lat1, lon1, lat2, lon2):
        return None
    r = 6371.0088
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(min(1.0, math.sqrt(a)))


def parse_float(val: str | None) -> float | None:
    if val in (None, "", "..", "NA", "nan", "NaN"):
        return None
    try:
        v = float(val)
        return None if math.isnan(v) else v
    except ValueError:
        return None


def parse_fallback_date(date_str: str, mean_ce: str | None) -> tuple[int, int] | None:
    s = (date_str or "").strip()
    m = re.search(r"(\d+)\s*(?:cal)?BCE\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (-int(m.group(1)) - 100, int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?BCE", s)
    if m:
        return (-int(m.group(1)) - 100, -int(m.group(2)))
    m = re.search(r"(\d+)\s*[-–]\s*(\d+)\s*(?:cal)?CE", s)
    if m:
        return (int(m.group(1)) - 100, int(m.group(2)))
    if mean_ce not in (None, "", "..", "NA"):
        try:
            mid = int(round(float(mean_ce)))
            return (mid - 250, mid + 150)
        except ValueError:
            pass
    return None


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--builder", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    args = ap.parse_args()

    sys.path.insert(0, str(args.builder.resolve()))
    from genetic_network.model import Panel

    work = args.work.resolve()
    rel_dir = args.registry / "releases" / RELEASE
    merged = Panel.read(rel_dir / "merged.jsonl")

    # Load coordinates, skeletal codes, publications from AADR + context people.tsv
    coords: dict[str, tuple[float | None, float | None]] = {}
    skel: dict[str, str] = {}
    pub: dict[str, str] = {}
    with args.aadr_anno.open(encoding="utf-8") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        next(rdr)
        for row in rdr:
            if not row:
                continue
            gid = row[0].strip()
            if gid not in merged.people:
                continue
            coords[gid] = (parse_float(row[15]) if len(row) > 15 else None,
                           parse_float(row[16]) if len(row) > 16 else None)
            skel[gid] = row[3].strip() if len(row) > 3 else ".."
            pub[gid] = row[6].strip() if len(row) > 6 else ".."

    for pfile in sorted((rel_dir / "context").glob("*/people.tsv")):
        pname = pfile.parent.name
        id_col = {"jewish": "id", "pacific": "person"}.get(pname, "genetic_id")
        with pfile.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid = row.get(id_col, "").strip()
                if gid not in merged.people:
                    continue
                if gid not in coords or coords[gid][0] is None:
                    la, lo = parse_float(row.get("lat")), parse_float(row.get("lon"))
                    if la is not None and lo is not None:
                        coords[gid] = (la, lo)
                if gid not in skel or skel[gid] in ("", ".."):
                    skel[gid] = row.get("skeletal_code", "..")
                if gid not in pub or pub[gid] in ("", ".."):
                    pub[gid] = row.get("publication") or row.get("source_dataset") or ".."

    births: dict[str, tuple[int, int]] = {}
    for line in (rel_dir / "context/merged/pedigrees.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r["kind"] == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
    for pid, prof in merged.people.items():
        if pid not in births:
            fb = parse_fallback_date(prof.get("date", ""), prof.get("mean_ce"))
            if fb is not None:
                births[pid] = fb

    def birth_gap(a: str, b: str) -> int | None:
        ba, bb = births.get(a), births.get(b)
        if not ba or not bb:
            return None
        return max(0, max(ba[0], bb[0]) - min(ba[1], bb[1]))

    bundle_rows = {
        r["genetic_id"]: r
        for r in csv.DictReader((work / "merged_bundle/panel.tsv").open(encoding="utf-8"), delimiter="\t")
    }
    in_bundle = set(bundle_rows)

    def pair_nets(gid: str) -> set[str]:
        return set(merged.people[gid]["networks"])

    def is_cross_panel(a: str, b: str) -> bool:
        return pair_nets(a).isdisjoint(pair_nets(b))

    # 1. Audit identity_audit.tsv for cross-panel holds / reviews
    id_rows = list(csv.DictReader((work / "prescreen/identity_audit.tsv").open(encoding="utf-8"), delimiter="\t"))
    x_id = []
    for r in id_rows:
        a, b = r["a"], r["b"]
        if not is_cross_panel(a, b):
            continue
        ca, cb = coords.get(a, (None, None)), coords.get(b, (None, None))
        km = haversine_km(ca[0], ca[1], cb[0], cb[1])
        x_id.append(dict(
            a=a, b=b,
            panels_a=",".join(sorted(pair_nets(a))),
            panels_b=",".join(sorted(pair_nets(b))),
            bundle_a=bundle_rows[a]["source_bundle"],
            bundle_b=bundle_rows[b]["source_bundle"],
            site_a=bundle_rows[a]["site"], site_b=bundle_rows[b]["site"],
            country_a=bundle_rows[a]["country"], country_b=bundle_rows[b]["country"],
            km="" if km is None else f"{km:.2f}",
            skel_a=skel.get(a, ".."), skel_b=skel.get(b, ".."),
            pub_a=pub.get(a, ".."), pub_b=pub.get(b, ".."),
            status=r["status"],
            observed_chroms=r["observed_chroms"],
            n_le65=r["n_le65"],
            min_ratio=r["min_ratio"],
            median_ratio=r["median_ratio"],
            max_ratio=r["max_ratio"],
        ))
    write_tsv(
        OUT / "cross_panel_identity.tsv",
        x_id,
        ["a", "b", "panels_a", "panels_b", "bundle_a", "bundle_b", "site_a", "site_b",
         "country_a", "country_b", "km", "skel_a", "skel_b", "pub_a", "pub_b",
         "status", "observed_chroms", "n_le65", "min_ratio", "median_ratio", "max_ratio"],
    )

    # 2. Load prescreen_leads.tsv & compute built-in within-panel control calibration
    merged_link_pairs = {tuple(sorted((lk.a, lk.b))) for lk in merged.links}
    scorable_links = {p for p in merged_link_pairs if p[0] in in_bundle and p[1] in in_bundle}

    leads_by_pair: dict[tuple[str, str], dict] = {}
    with (work / "prescreen/prescreen_leads.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pk = tuple(sorted((r["a"], r["b"])))
            leads_by_pair[pk] = r

    ctrl_prim, ctrl_rel, ctrl_zs = 0, 0, []
    for pk in scorable_links:
        r = leads_by_pair.get(pk)
        if not r:
            continue
        ratio = float(r["r_all"])
        za = float(r["z_all"])
        zt = float(r["z_tv"])
        ctrl_zs.append(za)
        if ratio <= 0.96 and za >= 5.0 and zt >= 2.5:
            ctrl_prim += 1
        if ratio <= 0.97 and za >= 4.0 and zt >= 2.0:
            ctrl_rel += 1

    cal_rows = {r["mode"]: r for r in csv.DictReader((work / "prescreen/calibration.tsv").open(encoding="utf-8"), delimiter="\t")}
    man_rows = {r["key"]: r["value"] for r in csv.DictReader((work / "prescreen/prescreen_manifest.tsv").open(encoding="utf-8"), delimiter="\t")}
    write_tsv(OUT / "control_calibration.tsv", [dict(
        release=RELEASE,
        bundle_profiles=len(in_bundle),
        total_pairs=len(in_bundle) * (len(in_bundle) - 1) // 2,
        uniform_autosomal_snps=man_rows.get("duplicate_guard_markers", ""),
        svd_autosomal_snps=man_rows.get("autosomal_markers", ""),
        identity_total_rows=len(id_rows),
        cross_panel_identity_holds=sum(1 for r in x_id if r["status"] == "hold"),
        cross_panel_identity_reviews=sum(1 for r in x_id if r["status"] != "hold"),
        all_med_z=cal_rows["all"]["med_z"],
        all_mad_scale=cal_rows["all"]["mad_scale"],
        tv_med_z=cal_rows["tv"]["med_z"],
        tv_mad_scale=cal_rows["tv"]["mad_scale"],
        scorable_merged_links=len(scorable_links),
        recovered_primary=ctrl_prim,
        recovered_relaxed=ctrl_rel,
        control_median_z=f"{statistics.median(ctrl_zs):.2f}" if ctrl_zs else "NA",
    )])

    # Load prior audited pairs from Study 46 and Study 49 so we tag what is genuinely new
    prior_audited: dict[tuple[str, str], str] = {}
    for study, p in [
        ("Study46", ROOT / "46_network_sweep/outputs/cross_panel_validated.tsv"),
        ("Study49", ROOT / "49_network_sweep_22panel/outputs/cross_panel_validated.tsv"),
    ]:
        if p.exists():
            with p.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    prior_audited[tuple(sorted((r["a"], r["b"])))] = study

    # Load Part A lineage exact matches for cross-annotation
    exact_lin: dict[tuple[str, str], list[str]] = {}
    dual_exact_pairs: set[tuple[str, str]] = set()
    cw_exact_pairs: list[dict] = []
    lin_path = OUT / "lineage_exact_180yr.tsv"
    if lin_path.exists():
        with lin_path.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pk = tuple(sorted((r["a"], r["b"])))
                exact_lin.setdefault(pk, []).append(f"{r['system']}:{r['branch']}({r['via_a']}/{r['via_b']})")
                if r["dual_exact_y_mt"] == "1":
                    dual_exact_pairs.add(pk)
                if r["has_crosswalk"] == "1" and r["system"] == "Y":
                    cw_exact_pairs.append(r)

    # 3. Classify all cross-panel triggers
    triggers = []
    stage2_targets: dict[tuple[str, str], str] = {}

    for pk, r in leads_by_pair.items():
        a, b = pk
        if not is_cross_panel(a, b):
            continue
        ratio = float(r["r_all"])
        za = float(r["z_all"])
        zt = float(r["z_tv"])
        na, nb = pair_nets(a), pair_nets(b)
        inv_new = int(bool((na | nb) & NEW_PANELS))
        inv_nonaadr = int(bundle_rows[a]["source_bundle"] not in ("aadr_base", "aadr_new")
                          or bundle_rows[b]["source_bundle"] not in ("aadr_base", "aadr_new"))
        ca, cb = coords.get(a, (None, None)), coords.get(b, (None, None))
        km = haversine_km(ca[0], ca[1], cb[0], cb[1])
        gap = birth_gap(a, b)
        same_site = (km is not None and km <= 10.0) or (
            bundle_rows[a]["site"] != ".." and bundle_rows[a]["site"].lower() == bundle_rows[b]["site"].lower()
        )
        prior = prior_audited.get(pk, "")

        # Keep primary (r<=0.96, z>=5, z_tv>=2.5) OR relaxed for new panels/archives (r<=0.97, z>=4.5, z_tv>=2.5) OR benchmark
        is_primary = (ratio <= 0.96 and za >= 5.0 and zt >= 2.5)
        is_relaxed_new = (inv_new or inv_nonaadr) and (ratio <= 0.97 and za >= 4.5 and zt >= 2.5)
        is_swahili = "swahili_coast" in (na | nb)
        is_bench = pk in BENCHMARK_PAIRS
        if not (is_primary or is_relaxed_new or is_swahili or is_bench):
            continue

        if is_bench:
            tier = "tier3_benchmark"
            stage2_targets[pk] = BENCHMARK_PAIRS[pk]
        elif same_site and not inv_new and not inv_nonaadr:
            tier = "tier1_cemetery_seam"
        elif same_site and ({"carpathian_migration", "jewish"} == (na | nb)):
            tier = "tier1_cemetery_seam"
        elif inv_new or inv_nonaadr:
            tier = "tier2_new_panel_or_archive"
            stage2_targets[pk] = f"new_trigger({','.join(sorted(na))} x {','.join(sorted(nb))})"
        elif prior:
            tier = "tier2b_prior_audited"
        else:
            tier = "tier2b_new_legacy_trigger"
            stage2_targets[pk] = f"legacy_trigger({','.join(sorted(na))} x {','.join(sorted(nb))})"

        triggers.append(dict(
            a=a, b=b,
            panels_a=",".join(sorted(na)), panels_b=",".join(sorted(nb)),
            bundle_a=bundle_rows[a]["source_bundle"], bundle_b=bundle_rows[b]["source_bundle"],
            site_a=bundle_rows[a]["site"], site_b=bundle_rows[b]["site"],
            country_a=bundle_rows[a]["country"], country_b=bundle_rows[b]["country"],
            km="" if km is None else f"{km:.2f}",
            min_birth_gap_yr="" if gap is None else str(gap),
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            ratio_all=r["r_all"], r_tv=r["r_tv"], z_all=r["z_all"], z_tv=r["z_tv"],
            involves_new_panel=inv_new, involves_non_aadr=inv_nonaadr,
            lineage_exact_180yr=";".join(exact_lin.get(pk, [])) or "none",
            prior_study=prior or "none",
            tier=tier,
        ))

    # Add Tier 3 benchmarks even if below threshold (e.g. I19121 x I33844 at r=0.9766)
    for pk, reason in BENCHMARK_PAIRS.items():
        if pk[0] in in_bundle and pk[1] in in_bundle:
            stage2_targets.setdefault(pk, reason)

    # Add Tier 4: new dual-exact (Y+mt <= 180 yr) pairs (incl. Bot17 x I10968)
    for pk in sorted(dual_exact_pairs):
        if pk[0] in in_bundle and pk[1] in in_bundle:
            na, nb = pair_nets(pk[0]), pair_nets(pk[1])
            if (na | nb) & NEW_PANELS or pk not in prior_audited:
                if not ({"carpathian_migration", "jewish"} == (na | nb) and bundle_rows[pk[0]]["site"] == bundle_rows[pk[1]]["site"]):
                    stage2_targets.setdefault(pk, "tier4_dual_exact_y_mt")

    # Add Tier 4b: any crosswalked-Y exact match that also showed up anywhere in prescreen_leads.tsv
    for cr in cw_exact_pairs:
        pk = tuple(sorted((cr["a"], cr["b"])))
        if pk in leads_by_pair and pk[0] in in_bundle and pk[1] in in_bundle:
            stage2_targets.setdefault(pk, f"tier4_crosswalk_y({cr['branch']})")

    triggers.sort(key=lambda r: (r["tier"], -float(r["z_all"]), r["a"], r["b"]))
    write_tsv(OUT / "cross_panel_triggers.tsv", triggers)

    target_rows = [dict(a=a, b=b, reason=reason) for (a, b), reason in sorted(stage2_targets.items())]
    write_tsv(work / "stage2_targets.tsv", target_rows, ["a", "b", "reason"])

    from collections import Counter
    tc = Counter(r["tier"] for r in triggers)
    print(
        f"Triage complete: xpanel_identity={len(x_id)} (holds={sum(1 for r in x_id if r['status']=='hold')}), "
        f"controls={ctrl_prim}/{len(scorable_links)} primary ({ctrl_rel} relaxed, med_z={statistics.median(ctrl_zs):.2f}), "
        f"triggers={len(triggers)} {dict(tc)}, stage2_targets={len(target_rows)}"
    )


if __name__ == "__main__":
    main()
