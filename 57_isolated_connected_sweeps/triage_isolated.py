#!/usr/bin/env python3
"""Triage Phase 1 (isolated-only) duplicate-guard, OOF-SVD, and uniparental lineage outputs.

Cross-joins prescreen_global.py outputs (identity_audit.tsv, prescreen_leads.tsv,
embedding.npz) with the standalone isolated graph (panel.jsonl, pedigrees.jsonl),
the <=180 yr exact lineage sweep (matches.tsv, dual.tsv), and optional AADR v66.p1
metadata (Family relations, locality, coordinates, UDG, dates) to separate prior
holds/arms, annotated relatives, damage/diachronic background, and novel candidates.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import re

import numpy as np

MISSING_TOKENS = frozenset({"", "..", "na", "n/a", "none", "null", "-"})


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def _to_float(val: object) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in MISSING_TOKENS:
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def haversine_km(lat1: float | None, lon1: float | None, lat2: float | None, lon2: float | None) -> float | None:
    if None in (lat1, lon1, lat2, lon2):
        return None
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * r * math.asin(min(1.0, math.sqrt(a)))


def birth_gap_years(b1: tuple[int, int] | None, b2: tuple[int, int] | None) -> int | None:
    if b1 is None or b2 is None:
        return None
    lo1, hi1 = b1
    lo2, hi2 = b2
    if hi1 < lo2:
        return lo2 - hi1
    if hi2 < lo1:
        return lo1 - hi2
    return 0


def _norm_site(s: str) -> str:
    return re.sub(r"\s+", " ", (s or "").strip().lower())


def load_aadr_meta(path: Path | None, wanted: set[str]) -> dict[str, dict[str, str]]:
    if path is None or not path.is_file():
        return {}
    out: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if not rd.fieldnames:
            return out
        # Map flexible column names in AADR v66.p1 .anno
        cols = rd.fieldnames
        c_gid = next((c for c in cols if c.startswith("Genetic ID")), cols[0])
        c_mid = next((c for c in cols if c.startswith("Master ID")), "")
        c_loc = next((c for c in cols if c.startswith("Locality")), "")
        c_cty = next((c for c in cols if c.startswith("Political Entity")), "")
        c_lat = next((c for c in cols if c.startswith("Lat.")), "")
        c_lon = next((c for c in cols if c.startswith("Long.")), "")
        c_fam = next((c for c in cols if "Family relations" in c), "")
        c_udg = next((c for c in cols if "UDG" in c), "")
        c_pub = next((c for c in cols if "Publication" in c and "Abbreviation" not in c), "")
        c_date = next((c for c in cols if "Date mean in BP" in c), "")
        c_snps = next((c for c in cols if "SNPs hit on autosomal targets" in c and "1240k" in c), "")
        c_skel = next((c for c in cols if "Skeletal code" in c), "")
        for r in rd:
            gid = (r.get(c_gid) or "").strip()
            if gid not in wanted:
                continue
            out[gid] = dict(
                master_id=(r.get(c_mid) or "").strip(),
                locality=(r.get(c_loc) or "").strip(),
                country=(r.get(c_cty) or "").strip(),
                lat=(r.get(c_lat) or "").strip(),
                lon=(r.get(c_lon) or "").strip(),
                family_relations=(r.get(c_fam) or "").strip(),
                udg=(r.get(c_udg) or "").strip(),
                publication=(r.get(c_pub) or "").strip(),
                date_bp=(r.get(c_date) or "").strip(),
                snps_1240k=(r.get(c_snps) or "").strip(),
                skeletal_code=(r.get(c_skel) or "").strip(),
            )
    return out


def aadr_mentions_pair(meta_a: dict[str, str], meta_b: dict[str, str], id_a: str, id_b: str) -> str:
    """Check whether AADR Family relations on either individual references the other's ID/Master ID."""
    toks_a = {id_a, id_a.split(".")[0]}
    if meta_a.get("master_id"):
        toks_a.add(meta_a["master_id"])
    toks_b = {id_b, id_b.split(".")[0]}
    if meta_b.get("master_id"):
        toks_b.add(meta_b["master_id"])

    hits = []
    fa = meta_a.get("family_relations", "")
    fb = meta_b.get("family_relations", "")
    if fa and fa not in MISSING_TOKENS:
        for t in toks_b:
            if t and re.search(rf"(?<![A-Za-z0-9_]){re.escape(t)}(?![A-Za-z0-9_])", fa):
                hits.append(f"A->B:{fa[:80]}")
                break
    if fb and fb not in MISSING_TOKENS:
        for t in toks_a:
            if t and re.search(rf"(?<![A-Za-z0-9_]){re.escape(t)}(?![A-Za-z0-9_])", fb):
                hits.append(f"B->A:{fb[:80]}")
                break
    return " | ".join(hits)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--lineage-dir", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, help="Optional public AADR v66.p1 .anno file for metadata & Family relations check")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    # Load roster & graph metadata
    roster_rows = _read_tsv(args.cohort_dir / "panel.tsv")
    roster = {r["genetic_id"]: r for r in roster_rows}
    wanted_ids = set(roster)

    people_graph: dict[str, dict] = {}
    with (args.cohort_dir / "panel.jsonl").open(encoding="utf-8") as f:
        for ln in f:
            r = json.loads(ln)
            if r.get("kind") == "person":
                people_graph[r["id"]] = r

    births: dict[str, tuple[int, int]] = {}
    prior_arms: dict[tuple[str, str], list[str]] = defaultdict(list)
    prior_holds: set[tuple[str, str]] = set()
    with (args.cohort_dir / "pedigrees.jsonl").open(encoding="utf-8") as f:
        for ln in f:
            r = json.loads(ln)
            k = r.get("kind")
            if k == "birth":
                births[r["person"]] = (int(r["early"]), int(r["late"]))
            elif k == "arm":
                pk = tuple(sorted((r["a"], r["b"])))
                ev = r.get("evidence", "")
                if ev == "hold":
                    prior_holds.add(pk)
                prior_arms[pk].append(ev)

    aadr = load_aadr_meta(args.aadr_anno, wanted_ids)

    # Load exact lineage matches
    lin_by_pair: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    for r in _read_tsv(args.lineage_dir / "matches.tsv"):
        pk = tuple(sorted((r["a"], r["b"])))
        lin_by_pair[pk][r["system"]] = r.get("shared", "")
    dual_rows = _read_tsv(args.lineage_dir / "dual.tsv")

    # Helper to enrich any individual
    def person_info(gid: str) -> dict:
        rr = roster.get(gid, {})
        am = aadr.get(gid, {})
        pg = people_graph.get(gid, {})
        nets = pg.get("source_networks") or ([rr["owning_panel"]] if rr.get("owning_panel") else [])
        panel = ",".join(sorted(set(nets))) if nets else rr.get("owning_panel", "")
        country = rr.get("country") or am.get("country") or ""
        site = rr.get("site") or am.get("locality") or ""
        lat = _to_float(rr.get("lat"))
        if lat is None:
            lat = _to_float(am.get("lat"))
        lon = _to_float(rr.get("lon"))
        if lon is None:
            lon = _to_float(am.get("lon"))
        udg = rr.get("udg") or am.get("udg") or ""
        tv_guard = (rr.get("tv_only_guard") == "1") or (udg.lower() in ("minus", "ss.minus"))
        is_dmg = ("_d." in gid) or gid.endswith("_d") or (rr.get("master_id", "").endswith("_pmd"))
        b = births.get(gid)
        mean_ce = pg.get("mean_year")
        if mean_ce is None and b is not None:
            mean_ce = int(round(0.5 * (b[0] + b[1])))
        return dict(
            panel=panel, panels=set(nets), country=country, site=site,
            lat=lat, lon=lon, udg=udg, tv_guard=tv_guard, is_dmg=is_dmg,
            birth=b, mean_ce=mean_ce, source_bundle=rr.get("source_bundle", ""),
            master_id=rr.get("master_id", ""),
        )

    pinfo = {gid: person_info(gid) for gid in wanted_ids}

    # 1. Audit identity_audit.tsv
    id_rows = _read_tsv(args.prescreen_dir / "identity_audit.tsv")
    id_out = []
    for r in id_rows:
        a, b = r["a"], r["b"]
        pk = (a, b) if a < b else (b, a)
        pa, pb = pinfo[a], pinfo[b]
        km = haversine_km(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        gap = birth_gap_years(pa["birth"], pb["birth"])
        cross_panel = int(pa["panels"].isdisjoint(pb["panels"]))
        aadr_note = aadr_mentions_pair(aadr.get(a, {}), aadr.get(b, {}), a, b)
        id_out.append(dict(
            **r,
            prior_hold=int(pk in prior_holds),
            prior_arms=",".join(sorted(set(prior_arms.get(pk, ())))),
            cross_panel=cross_panel,
            panel_a=pa["panel"], panel_b=pb["panel"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km="" if km is None else round(km, 1),
            gap_years="" if gap is None else gap,
            aadr_family_hit=aadr_note,
            dmg_flag=int(pa["is_dmg"] or pb["is_dmg"]),
            tv_guard=int(pa["tv_guard"] or pb["tv_guard"]),
        ))
    _write_tsv(
        args.out_dir / "isolated_identity_audit.tsv", id_out,
        ["a", "b", "status", "observed_chroms", "n_le65", "min_ratio", "median_ratio", "max_ratio",
         "prior_hold", "prior_arms", "cross_panel", "panel_a", "panel_b", "country_a", "country_b",
         "site_a", "site_b", "km", "gap_years", "dmg_flag", "tv_guard", "aadr_family_hit"],
    )

    # 2. Triage prescreen_leads.tsv
    dup_status = {(r["a"], r["b"]): r["status"] for r in id_rows}
    leads = _read_tsv(args.prescreen_dir / "prescreen_leads.tsv")
    triaged = []
    counts = Counter()
    for r in leads:
        a, b = r["a"], r["b"]
        pk = (a, b) if a < b else (b, a)
        pa, pb = pinfo[a], pinfo[b]
        r_all = float(r["r_all"])
        r_tv = float(r["r_tv"])
        z_all = float(r["z_all"])
        z_tv = float(r["z_tv"])
        tier = "primary" if (r_all <= 0.975 and z_all >= 4.5 and z_tv >= 2.5) else "relaxed"
        cross_panel = int(pa["panels"].isdisjoint(pb["panels"]))
        km = haversine_km(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        same_site = int(
            (_norm_site(pa["site"]) != "" and _norm_site(pa["site"]) == _norm_site(pb["site"]))
            or (km is not None and km <= 5.0)
        )
        gap = birth_gap_years(pa["birth"], pb["birth"])
        aadr_note = aadr_mentions_pair(aadr.get(a, {}), aadr.get(b, {}), a, b)
        lin = lin_by_pair.get(pk, {})
        dstat = dup_status.get(pk, "")
        dmg_any = int(pa["is_dmg"] or pb["is_dmg"])
        tv_any = int(pa["tv_guard"] or pb["tv_guard"])
        p_arms = sorted(set(prior_arms.get(pk, ())))

        # Classification bucket
        if pk in prior_holds or dstat in ("hold", "sparse_hold"):
            bucket = "prior_hold" if pk in prior_holds else "new_dup_hold"
        elif dstat == "review":
            bucket = "dup_review"
        elif dmg_any:
            bucket = "damage_restricted"
        elif p_arms:
            bucket = "prior_pedigree_arm"
        elif gap is not None and gap > 500:
            bucket = "diachronic_gt500yr"
        elif aadr_note:
            bucket = "aadr_annotated_unlinked"
        elif cross_panel:
            bucket = "novel_cross_panel"
        elif same_site:
            bucket = "novel_within_panel_same_site"
        else:
            bucket = "novel_within_panel_diff_site"

        counts[(tier, bucket)] += 1
        triaged.append(dict(
            a=a, b=b, tier=tier, bucket=bucket,
            cross_panel=cross_panel, same_site=same_site,
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            r_all=r["r_all"], r_tv=r["r_tv"], z_all=r["z_all"], z_tv=r["z_tv"],
            dup_status=dstat, prior_hold=int(pk in prior_holds),
            prior_arms=",".join(p_arms),
            panel_a=pa["panel"], panel_b=pb["panel"],
            bundle_a=pa["source_bundle"], bundle_b=pb["source_bundle"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km="" if km is None else round(km, 1),
            mean_ce_a="" if pa["mean_ce"] is None else pa["mean_ce"],
            mean_ce_b="" if pb["mean_ce"] is None else pb["mean_ce"],
            gap_years="" if gap is None else gap,
            exact_y=lin.get("Y", ""), exact_mt=lin.get("mt", ""),
            dmg_flag=dmg_any, tv_guard=tv_any,
            aadr_family_hit=aadr_note,
        ))

    triaged.sort(key=lambda x: (x["tier"] != "primary", x["bucket"], -float(x["z_tv"]), -float(x["z_all"])))
    _write_tsv(
        args.out_dir / "isolated_leads_triaged.tsv", triaged,
        ["a", "b", "tier", "bucket", "cross_panel", "same_site",
         "ov_all", "ov_tv", "r_all", "r_tv", "z_all", "z_tv",
         "dup_status", "prior_hold", "prior_arms",
         "panel_a", "panel_b", "bundle_a", "bundle_b",
         "country_a", "country_b", "site_a", "site_b", "km",
         "mean_ce_a", "mean_ce_b", "gap_years",
         "exact_y", "exact_mt", "dmg_flag", "tv_guard", "aadr_family_hit"],
    )

    # 3. Cross-join dual-exact lineage matches with embedding.npz r_all
    with np.load(args.prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        emb_gids = [str(x) for x in z["genetic_id"]]
        gid_i = {g: i for i, g in enumerate(emb_gids)}
        r_mat = z["r_all"] if "r_all" in z else None
        n_called = z["n_called"]

    dual_out = []
    for r in dual_rows:
        a, b = r["a"], r["b"]
        pa, pb = pinfo[a], pinfo[b]
        rv = ""
        if r_mat is not None and a in gid_i and b in gid_i:
            val = float(r_mat[gid_i[a], gid_i[b]])
            if math.isfinite(val):
                rv = round(val, 5)
        km = haversine_km(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        dual_out.append(dict(
            a=a, b=b,
            cross_panel=int(pa["panels"].isdisjoint(pb["panels"])),
            panel_a=pa["panel"], panel_b=pb["panel"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km="" if km is None else round(km, 1),
            gap_years=r.get("gap_years", ""),
            y_shared=r.get("y_shared", ""), mt_shared=r.get("mt_shared", ""),
            r_all=rv,
            snps_a=int(n_called[gid_i[a]]) if a in gid_i else "",
            snps_b=int(n_called[gid_i[b]]) if b in gid_i else "",
        ))
    dual_out.sort(key=lambda x: (x["r_all"] == "", float(x["r_all"]) if x["r_all"] != "" else 9.0))
    _write_tsv(
        args.out_dir / "isolated_dual_lineages_autosomal.tsv", dual_out,
        ["a", "b", "cross_panel", "panel_a", "panel_b", "country_a", "country_b",
         "site_a", "site_b", "km", "gap_years", "y_shared", "mt_shared", "r_all", "snps_a", "snps_b"],
    )

    # Print crisp summary
    print("=== IDENTITY AUDIT SUMMARY ===")
    id_counts = Counter((r["status"], r["prior_hold"], r["cross_panel"]) for r in id_out)
    for k, v in sorted(id_counts.items()):
        print(f"  status={k[0]:11s} prior_hold={k[1]} cross_panel={k[2]} : {v}")
    new_id = [r for r in id_out if r["prior_hold"] == 0]
    if new_id:
        print(f"  NEW identity flags ({len(new_id)}):")
        for r in new_id[:25]:
            print(f"    {r['a']} x {r['b']} | {r['status']} med={r['median_ratio']} chrs={r['n_le65']}/{r['observed_chroms']} "
                  f"| xpanel={r['cross_panel']} {r['panel_a']}/{r['site_a']} x {r['panel_b']}/{r['site_b']} km={r['km']} aadr={r['aadr_family_hit'][:40]}")

    print("\n=== LEADS TRIAGE SUMMARY ===")
    for (tier, bucket), cnt in sorted(counts.items()):
        print(f"  {tier:8s} {bucket:30s}: {cnt}")

    print("\n=== DUAL-EXACT LINEAGE PAIRS WITH r_all <= 0.985 ===")
    low_dual = [r for r in dual_out if r["r_all"] != "" and float(r["r_all"]) <= 0.985]
    print(f"  Total dual-exact={len(dual_out)}, with r_all<=0.985: {len(low_dual)}")
    for r in low_dual[:25]:
        print(f"    {r['a']} x {r['b']} | r={r['r_all']} | Y={r['y_shared']} mt={r['mt_shared']} "
              f"| xpanel={r['cross_panel']} {r['panel_a']}/{r['site_a']} x {r['panel_b']}/{r['site_b']} km={r['km']} gap={r['gap_years']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
