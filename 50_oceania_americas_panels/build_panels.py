#!/usr/bin/env python3
"""Build standalone portable genetic-networks panels for:
  1. oceania_isea (182 unowned primary Study 2 Pacific/ISEA profiles: 61 Feldman + 121 AADR)
  2. americas (1,223 primary Study 5 continental Americas profiles: 212 Sirak + 1,011 AADR)

Uses already-cached matrices and public archive inputs on disk (zero network downloads).
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from io import TextIOWrapper
import json
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from time import monotonic
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OC_OUT = HERE / "oceania_isea" / "outputs"
AM_OUT = HERE / "americas" / "outputs"
TOP_OUT = HERE / "outputs"

sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "02_pacific"),
    str(ROOT / "03_adaptive_kinship"),
]

from adaptive import apply_quality, cross_fit
from panels import digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from schedule_replay import check_schedule, reproducible
from stability import execute
from score import window_audit

DISCOVERY_PIN = "0637720"
SEX_MAP = {"U": "?", "F": "F", "M": "M"}
PILOT_FILE = ROOT / "01_viking_age_pilot" / "stage2_cross_site_p0_and_phmm_screen.py"
AADR_ACC = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
ANNO_NAME = "v66.p1_1240K.aadr.PUB.anno"
SNP_NAME = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
IND_NAME = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
GENO_NAME = "2M.geno.zst"

# Documented Chincha Valley cross-assay disagreement from Study 5 (05_americas/sweep/outputs/chincha.tsv).
AMERICAS_MANUAL_HOLDS = {
    ("UC12_25", "UC8_8173"): "Unresolved Chincha Valley cross-assay disagreement (Study 5 chincha.tsv)",
}
# Two AADR records whose lo/hi were NA in Study 5 continent/outputs/people.tsv despite calibrated bounds in full_date.
AMERICAS_DATE_PATCH = {
    "I5456.AG": (-5479, -5419),
    "19651.SG": (-3984, -3368),
}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def km_dist(pa, pb):
    for r in (pa, pb):
        if str(r.get("lat", "")) in ("", "..", "NA") or str(r.get("lon", "")) in ("", "..", "NA"):
            return None
    x1, y1 = math.radians(float(pa["lat"])), math.radians(float(pa["lon"]))
    x2, y2 = math.radians(float(pb["lat"])), math.radians(float(pb["lon"]))
    h = math.sin((x1 - x2) / 2) ** 2 + math.cos(x1) * math.cos(x2) * math.sin((y1 - y2) / 2) ** 2
    return round(12742.0 * math.asin(min(1.0, math.sqrt(h))), 2)


def date_gap(pa, pb):
    return max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))


def parse_aadr_date_range(full_date: str, bp_mean_str: str, bp_sd_str: str) -> tuple[int, int]:
    """Parse calendar [early, late] CE bounds from AADR Date field, falling back to mean ± 2*SD."""
    s = full_date.strip()
    # Explicit calBCE - calCE or BCE - CE crossing 0
    m = re.match(r"^(-?\d+)\s*(?:cal)?BCE\s*[-–]\s*(-?\d+)\s*(?:cal)?CE\b", s)
    if m:
        return -int(m.group(1)), int(m.group(2))
    m = re.match(r"^(-?\d+)\s*[-–]\s*(-?\d+)\s*(?:cal)?BCE\b", s)
    if m:
        a, b = -int(m.group(1)), -int(m.group(2))
        return min(a, b), max(a, b)
    m = re.match(r"^(-?\d+)\s*[-–]\s*(-?\d+)\s*(?:cal)?CE\b", s)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        return min(a, b), max(a, b)
    # Fallback from BP mean and SD
    mean_ce = round(1950.0 - float(bp_mean_str))
    try:
        sd = int(round(float(bp_sd_str)))
    except Exception:
        sd = 100
    half = max(sd * 2, 50)
    return mean_ce - half, mean_ce + half


def load_aadr_anno(path: Path) -> dict[str, list[str]]:
    rows = {}
    with path.open("r", encoding="utf-8", errors="replace") as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for row in rd:
            if len(row) >= 49:
                rows[row[0].strip()] = [c.strip() for c in row]
    return rows


def parse_aadr_family_pairs(rows_by_mid: dict[str, dict]) -> dict[tuple[str, str], str]:
    """Extract mutual/annotated AADR family pairs among rows_by_mid."""
    rel_map: dict[tuple[str, str], str] = {}
    for mid, r in rows_by_mid.items():
        raw = r.get("aadr_family_rel", "..")
        if raw in ("", "..", "n/a", "NA"):
            continue
        for token in raw.split(","):
            token = token.strip()
            if not token:
                continue
            parts = token.split(":")
            if len(parts) < 2:
                continue
            deg = parts[0].strip()
            # Match any other master_id present in the token parts
            others = [p.strip() for p in parts[1:] if p.strip() in rows_by_mid and p.strip() != mid]
            for o in others:
                pk = tuple(sorted((mid, o)))
                rel_map.setdefault(pk, deg)
    return rel_map


def read_feldman_s1a_dates(xlsx_path: Path) -> dict[str, tuple[int, int, str]]:
    """Return master_id -> (early_ce, late_ce, date_str) from Feldman Table S1A."""
    with ZipFile(xlsx_path) as z:
        strings = ["".join(t.text or "" for t in item.findall(".//{*}t"))
                   for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        doc = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        out = {}
        for row in doc.find("{*}sheetData"):
            if int(row.get("r")) <= 2:
                continue
            data = {}
            for cell in row:
                v = cell.findtext("{*}v")
                if v:
                    key = cell.get("r").rstrip("0123456789")
                    data[key] = (strings[int(v)] if cell.get("t") == "s" else v).strip()
            if "A" in data and "J" in data and "excluded" not in data["A"]:
                mid = data["A"]
                low = int(round(1950.0 - float(data["K"])))
                high = int(round(1950.0 - float(data["L"])))
                lo, hi = min(low, high), max(low, high)
                out[mid] = (lo, hi, f"{lo}-{hi} CE ({data.get('M', 'S1A')}, S1A)")
    return out


def identity_audit(panel, pdict, out_dir, manual_holds=None):
    """Exact 22-autosome duplicate-skeleton audit matching Studies 44-48."""
    manual_holds = manual_holds or {}
    keys = [r["master_id"] for r in panel.rows]
    n = len(keys)
    fam = np.array([pdict[k]["family"] for k in keys])
    ii, jj = np.triu_indices(n, 1)
    different = fam[ii] != fam[jj]

    ratios, centers = [], []
    for c, lo, hi in panel.slices:
        d = np.zeros((n, n), dtype=np.float64)
        ov = np.zeros((n, n), dtype=np.float64)
        for start in range(lo, hi, 16384):
            stop = min(start + 16384, hi)
            x = panel.g[:, start:stop]
            m = (x != 3).astype(np.float32)
            g = np.where(x != 3, x * 0.5, 0.0).astype(np.float32)
            ov += m @ m.T
            d += (g @ m.T) + (m @ g.T) - 2.0 * (g @ g.T)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(ov[ii, jj] > 0, d[ii, jj] / ov[ii, jj], np.nan)
        center = float(np.nanmedian(rate[different]))
        centers.append(dict(chrom=c, markers=int(hi - lo), median=round(center, 6)))
        ratios.append((rate / center).astype(np.float32))

    stack = np.stack(ratios)
    observed = np.isfinite(stack).sum(axis=0)
    low = np.full(len(ii), np.nan, dtype=np.float32)
    med = np.full(len(ii), np.nan, dtype=np.float32)
    high = np.full(len(ii), np.nan, dtype=np.float32)
    n_le65 = np.zeros(len(ii), dtype=np.int16)
    has_any = observed > 0
    if has_any.any():
        low[has_any] = np.nanmin(stack[:, has_any], axis=0)
        med[has_any] = np.nanmedian(stack[:, has_any], axis=0)
        high[has_any] = np.nanmax(stack[:, has_any], axis=0)
        n_le65[has_any] = np.nansum(stack[:, has_any] <= 0.65, axis=0)
    dup_hold = (high <= 0.65) | ((observed == 22) & (med <= 0.58) & (n_le65 >= 20))
    n_lt22 = int((observed < 22).sum())
    log(f"  identity_audit ({out_dir.parent.name}): n={n}, pairs={len(ii)}, lt22={n_lt22}, dup_hold={int(dup_hold.sum())}")

    manual_idx = set()
    key_to_idx = {k: idx for idx, k in enumerate(keys)}
    for (ma, mb) in manual_holds:
        if ma in key_to_idx and mb in key_to_idx:
            ia, ib = sorted((key_to_idx[ma], key_to_idx[mb]))
            flat = ia * n - (ia * (ia + 1)) // 2 + (ib - ia - 1)
            manual_idx.add(flat)

    hold_mask = dup_hold
    close_mask = np.isfinite(high) & (high <= 0.68)
    cand_idxs = sorted(set(np.flatnonzero(hold_mask | close_mask).tolist()) | manual_idx)

    rows, held_pairs = [], set()
    for idx_p in cand_idxs:
        a_i, b_i = int(ii[idx_p]), int(jj[idx_p])
        a, b = sorted((keys[a_i], keys[b_i]))
        is_manual = (a, b) in manual_holds
        flag = bool(hold_mask[idx_p]) or is_manual
        if flag:
            held_pairs.add((a, b))
        pa, pb = pdict[a], pdict[b]
        dist = km_dist(pa, pb)
        rows.append(dict(
            a=a, b=b, group_a=pa["group"], group_b=pb["group"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km=dist if dist is not None else "NA",
            pub_a=pa["publication"], pub_b=pb["publication"],
            cross_pub=int(pa["publication"] != pb["publication"]),
            skel_a=pa["skeletal_code"], skel_b=pb["skeletal_code"],
            sex_a=pa["sex"], sex_b=pb["sex"],
            mt_a=pa["mt"], mt_b=pb["mt"], y_a=pa["y"], y_b=pb["y"],
            autosomes=int(observed[idx_p]),
            minimum=round(float(low[idx_p]), 6) if np.isfinite(low[idx_p]) else "NA",
            median=round(float(med[idx_p]), 6) if np.isfinite(med[idx_p]) else "NA",
            maximum=round(float(high[idx_p]), 6) if np.isfinite(high[idx_p]) else "NA",
            n_le65=int(n_le65[idx_p]),
            status="hold" if flag else "close_usable",
            note=manual_holds.get((a, b), "22-autosome duplicate hold" if flag else "close_usable"),
        ))
    rows.sort(key=lambda r: (r["status"] != "hold", -r["cross_pub"], r["a"], r["b"]))
    write(
        out_dir / "identity.tsv", rows,
        ["a", "b", "group_a", "group_b", "country_a", "country_b", "site_a", "site_b", "km",
         "pub_a", "pub_b", "cross_pub", "skel_a", "skel_b", "sex_a", "sex_b", "mt_a", "mt_b",
         "y_a", "y_b", "autosomes", "minimum", "median", "maximum", "n_le65", "status", "note"],
    )
    write(out_dir / "identity_centers.tsv", centers)
    return held_pairs


def build_clusters(prefix, focal_dict, link_pairs, rel_map, out_dir):
    adj = defaultdict(set)
    edge_src = defaultdict(set)
    for a, b in link_pairs:
        if a in focal_dict and b in focal_dict:
            adj[a].add(b); adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("panel_12cm")
    for (a, b) in rel_map:
        if a in focal_dict and b in focal_dict:
            adj[a].add(b); adj[b].add(a)
            edge_src[tuple(sorted((a, b)))].add("archive")
    visited, comps = set(), []
    for u in sorted(adj):
        if u in visited:
            continue
        stack, comp = [u], []
        visited.add(u)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in visited:
                    visited.add(nb); stack.append(nb)
        comp.sort()
        comps.append(comp)
    comps.sort(key=lambda c: (-len(c), focal_dict[c[0]]["country"], focal_dict[c[0]]["site"], c[0]))
    cl_rows = []
    for idx_c, comp in enumerate(comps, 1):
        sites = sorted({focal_dict[m]["site"] for m in comp})
        ctrys = sorted({focal_dict[m]["country"] for m in comp})
        pubs = sorted({focal_dict[m]["publication"] for m in comp})
        edges = [tuple(sorted((a, b))) for i_a, a in enumerate(comp) for b in comp[i_a + 1:] if tuple(sorted((a, b))) in edge_src]
        cl_rows.append(dict(
            cluster_id=f"{prefix}_C{idx_c:03d}", size=len(comp),
            countries=";".join(ctrys), sites=";".join(sites),
            cross_site=int(len(sites) > 1), cross_pub=int(len(pubs) > 1),
            n_edges=len(edges),
            n_panel_links=sum(1 for e in edges if "panel_12cm" in edge_src[e]),
            n_archive=sum(1 for e in edges if "archive" in edge_src[e]),
            members=",".join(comp),
        ))
    write(
        out_dir / "clusters.tsv", cl_rows,
        ["cluster_id", "size", "countries", "sites", "cross_site", "cross_pub",
         "n_edges", "n_panel_links", "n_archive", "members"],
    )
    return cl_rows


def export_panel_and_evidence(
    panel_name: str,
    protocol: str,
    focal_dict: dict[str, dict],
    lead_rows: list[dict],
    win_rows: list[dict],
    held_pairs: set[tuple[str, str]],
    rel_map: dict[tuple[str, str], str],
    manual_holds: dict[tuple[str, str], str],
    builder: Path,
    out_dir: Path,
    require_rev_repro: bool,
    screen_label: str,
    require_regional_stable: bool = False,
):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel

    win_by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in win_rows if r["a"] in focal_dict and r["b"] in focal_dict}
    held_focal = {(a, b) for (a, b) in held_pairs if a in focal_dict and b in focal_dict}
    held_people = {u for pair in held_focal for u in pair}

    rows = [dict(
        kind="panel", schema=1, name=panel_name,
        min_cm="4", build="GRCh37", toolkit=DISCOVERY_PIN,
        inputs=digest(out_dir / "inputs.tsv"), measurements=digest(out_dir / "main_leads.tsv"),
        protocol=protocol,
    )]
    for m, p in sorted(focal_dict.items()):
        review = [] if p["assessment"] in ("Pass", "S1A included", "S1 yes") else [p["assessment"]]
        if p["warnings"] not in ("", ".."):
            review.append("archive warning")
        if m in held_people:
            review.append("identity hold on pairwise check")
        review_str = ", ".join(review) or "none"
        rows.append(dict(
            kind="person", id=p["genetic_id"], master_id=m, date=p["date"], mean_ce=p["mean_ce"],
            site=p["locality"], assay=p["assay"], archive_assessment=p["assessment"],
            review=review_str, root=True, reserved=False,
        ))

    links, link_master_pairs = [], []
    for r in lead_rows:
        if r["a"] not in focal_dict or r["b"] not in focal_dict:
            continue
        pk = tuple(sorted((r["a"], r["b"])))
        if pk in held_focal or pk not in win_by_pair:
            continue
        w = win_by_pair[pk]
        pv_f = r["priority_votes_fwd"]
        votes_ok = (reproducible(r) if require_rev_repro else (str(pv_f) not in ("NA", "", "-") and int(pv_f) >= 11))
        reg_ok = (not require_regional_stable) or (r.get("regional_result") == "stable")
        if (
            int(r["trigger"]) == 1 and int(r["joint"]) == 1 and votes_ok and reg_ok
            and float(w["all_observed"]) < float(w["all_expected"])
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(w["both_alleles_excess"]) == 1
            and int(r["date_gap_yr"]) <= 100
        ):
            c, x, y = w["window"].split(":")
            links.append(dict(
                kind="link",
                a=focal_dict[w["a"]]["genetic_id"],
                b=focal_dict[w["b"]]["genetic_id"],
                ref=f"main_windows.tsv/{w['a']}/{w['b']}",
                span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
            ))
            link_master_pairs.append(pk)

    # Sort links deterministically by (a, b, ref)
    links.sort(key=lambda lk: (lk["a"], lk["b"], lk["ref"]))
    rows.extend(links)
    panel = Panel(rows)
    panel_path = out_dir / "panel.jsonl"
    panel_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in rows) + "\n", encoding="utf-8")
    reloaded = Panel.read(panel_path)
    require(reloaded.digest == panel.digest and len(reloaded.people) == len(focal_dict), f"{panel_name} Panel.read check")

    ev_rows = []
    for _m, p in sorted(focal_dict.items()):
        src_str = (
            "AADR v66.p1 burial range with age 0 to 100" if p["source_dataset"] == "AADR_v66p1"
            else ("Feldman et al. Cell 2026 Table S1A burial range with age 0 to 100" if p["source_dataset"] == "FeldmanCell2026"
                  else "Sirak et al. Cell 2026 Table S1 burial range with age 0 to 100")
        )
        ev_rows.append(dict(
            kind="birth", release=panel.digest, person=p["genetic_id"],
            early=int(p["early"]) - 100, late=int(p["late"]),
            sex=SEX_MAP.get(p["sex"], "?"),
            source=src_str,
        ))

    lead_by_gids = {
        tuple(sorted((focal_dict[r["a"]]["genetic_id"], focal_dict[r["b"]]["genetic_id"]))): r
        for r in lead_rows if r["a"] in focal_dict and r["b"] in focal_dict
    }
    seen_arms = set()
    for lk in links:
        pk_g = tuple(sorted((lk["a"], lk["b"])))
        lr = lead_by_gids[pk_g]
        seen_arms.add(pk_g)
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=lk["a"], b=lk["b"],
            evidence="recorded" if lr["recorded"] != "-" else "screen_segment",
            parent="unknown", copy="unknown", detection=None,
            markers=int(lr["overlap"]),
            source=(lr["recorded_source"] if lr["recorded"] != "-" else screen_label),
        ))
    for (a, b), deg in sorted(rel_map.items()):
        if a not in focal_dict or b not in focal_dict:
            continue
        ga, gb = focal_dict[a]["genetic_id"], focal_dict[b]["genetic_id"]
        pk_g = tuple(sorted((ga, gb)))
        if pk_g in seen_arms:
            continue
        seen_arms.add(pk_g)
        lr = lead_by_gids.get(pk_g)
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=min(ga, gb), b=max(ga, gb),
            evidence="hold" if (a, b) in held_focal else "recorded",
            parent="unknown", copy="unknown", detection=None,
            markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
            source=(manual_holds.get((a, b), "Identity hold on 22-autosome duplicate check") if (a, b) in held_focal else deg),
        ))
    for a, b in sorted(held_focal):
        ga, gb = focal_dict[a]["genetic_id"], focal_dict[b]["genetic_id"]
        pk_g = tuple(sorted((ga, gb)))
        if pk_g in seen_arms:
            continue
        seen_arms.add(pk_g)
        lr = lead_by_gids.get(pk_g)
        ev_rows.append(dict(
            kind="arm", release=panel.digest, a=min(ga, gb), b=max(ga, gb),
            evidence="hold", parent="unknown", copy="unknown", detection=None,
            markers=int(lr["overlap"]) if lr and str(lr["overlap"]).isdigit() else 0,
            source=manual_holds.get((a, b), "Identity hold on 22-autosome duplicate check"),
        ))

    ev_path = out_dir / "evidence.jsonl"
    ev_path.write_text("\n".join(json.dumps(x, sort_keys=True) for x in ev_rows) + "\n", encoding="utf-8")
    return panel.digest, link_master_pairs, len(ev_rows) - len(focal_dict), len(held_focal)


def build_oceania_isea(archive_dir: Path, pacific_work: Path, adaptive_work: Path, builder: Path, workers: int):
    log("=== Building oceania_isea (182 unowned Study 2 Pacific/ISEA profiles) ===")
    OC_OUT.mkdir(parents=True, exist_ok=True)
    aadr = load_aadr_anno(archive_dir / ANNO_NAME)
    feld_dates = read_feldman_s1a_dates(pacific_work / "FeldmanS1.xlsx")

    pac_owned = {r["person"] for r in read(ROOT / "02_pacific" / "network" / "outputs" / "people.tsv")}
    pac_roster = [r for r in read(ROOT / "02_pacific" / "outputs" / "roster.tsv") if r["role"] == "PRIMARY"]
    require(len(pac_roster) == 302, f"Expected 302 primary Pacific rows, got {len(pac_roster)}")

    # Build canonical people.tsv (182 focal + 120 pacific_anchor)
    people_rows = []
    for r in pac_roster:
        gid = r["genetic_id"]
        mid = r["master_id"]
        grp = "pacific_anchor" if gid in pac_owned else "focal"
        if r["source"] == "AADR":
            ar = aadr[gid]
            early, late = parse_aadr_date_range(ar[12], ar[10], ar[11])
            mean_ce = f"{1950.0 - float(ar[10]):.1f}"
            people_rows.append(dict(
                master_id=mid, genetic_id=gid, group=grp, source_dataset="AADR_v66p1",
                country=ar[16], locality=ar[15], site=ar[15], lat=ar[17], lon=ar[18],
                date=ar[12], mean_ce=mean_ce, early=early, late=late,
                publication=ar[6], skeletal_code=ar[3], sex=ar[30],
                assay=ar[21], library_type=ar[44], snps_1240k=ar[26],
                y=ar[34], mt=ar[38], assessment=ar[47], warnings=ar[48],
                aadr_family_rel=ar[31], family=mid,
            ))
        else:
            lo, hi, _ = feld_dates[mid]
            mean_ce = f"{float(r['date_ce']):.1f}"
            people_rows.append(dict(
                master_id=mid, genetic_id=gid, group=grp, source_dataset="FeldmanCell2026",
                country=r["country"], locality=r["locality"], site=r["locality"],
                lat=r["lat"], lon=r["lon"], date=r["full_date"], mean_ce=mean_ce,
                early=lo, late=hi, publication="FeldmanCell2026",
                skeletal_code=r["skeletal_code"], sex=r["sex"],
                assay=r["data_type"], library_type=r["udg"], snps_1240k=r["snps_1240k"],
                y=r["y_haplo"], mt=r["mt_haplo"], assessment=r["assessment"], warnings="..",
                aadr_family_rel="..", family=mid,
            ))
    people_rows.sort(key=lambda x: (x["group"] != "focal", x["master_id"]))
    pdict = {r["master_id"]: r for r in people_rows}
    focal_dict = {r["master_id"]: r for r in people_rows if r["group"] == "focal"}
    require(len(focal_dict) == 182, f"Expected 182 focal oceania_isea, got {len(focal_dict)}")

    # Build relationships.tsv (AADR family relations + Feldman S1Q published controls)
    rel_map_all = parse_aadr_family_pairs(pdict)
    rel_src_map = {pk: f"AADR v66.p1 {deg}" for pk, deg in rel_map_all.items()}
    for r in read(ROOT / "02_pacific" / "outputs" / "published_controls.tsv"):
        a, b = sorted((r["master1"], r["master2"]))
        if a in pdict and b in pdict:
            rel_map_all[(a, b)] = r["relation"]
            rel_src_map[(a, b)] = f"Feldman et al. Cell 2026 Table S1Q {r['relation']}"

    # Assign connected family IDs for background masking in identity_audit
    adj = defaultdict(set)
    for (a, b) in rel_map_all:
        adj[a].add(b); adj[b].add(a)
    vis = set()
    for u in sorted(pdict):
        if u in vis:
            continue
        st, comp = [u], []
        vis.add(u)
        while st:
            cur = st.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in vis:
                    vis.add(nb); st.append(nb)
        fam_label = min(comp)
        for m in comp:
            pdict[m]["family"] = fam_label

    write(OC_OUT / "people.tsv", people_rows)
    rel_rows = []
    for (a, b), deg in sorted(rel_map_all.items()):
        pa, pb = pdict[a], pdict[b]
        rel_rows.append(dict(
            a=a, b=b, group_a=pa["group"], group_b=pb["group"],
            relation=deg, source=rel_src_map[(a, b)],
            site_a=pa["site"], site_b=pb["site"], km=km_dist(pa, pb) if km_dist(pa, pb) is not None else "NA",
        ))
    write(OC_OUT / "relationships.tsv", rel_rows)

    # Write inputs.tsv
    snp_path = archive_dir / SNP_NAME
    inputs_rows = [
        dict(input_id=ANNO_NAME, public_source_accession=AADR_ACC,
             size_bytes=(archive_dir / ANNO_NAME).stat().st_size, sha256=digest(archive_dir / ANNO_NAME)),
        dict(input_id=SNP_NAME, public_source_accession=AADR_ACC,
             size_bytes=snp_path.stat().st_size, sha256=digest(snp_path)),
        dict(input_id="FeldmanS1.xlsx", public_source_accession="Feldman et al. doi:10.1016/j.cell.2026.07.044 mmc4 Tables S1A and S1Q",
             size_bytes=(pacific_work / "FeldmanS1.xlsx").stat().st_size, sha256=digest(pacific_work / "FeldmanS1.xlsx")),
        dict(input_id="feldman.zip", public_source_accession="Poseidon community archive 2026_Feldman_Oceania 1.0.0 PRJEB102472",
             size_bytes=(pacific_work / "feldman.zip").stat().st_size, sha256=digest(pacific_work / "feldman.zip")),
        dict(input_id="pacific.npz", public_source_accession="Study 3 cached pooled Pacific 2-bit genotype bundle (03_adaptive_kinship)",
             size_bytes=(adaptive_work / "pacific.npz").stat().st_size, sha256=digest(adaptive_work / "pacific.npz")),
    ]
    write(OC_OUT / "inputs.tsv", inputs_rows)

    # Load cached pacific.npz and slice to the 302 primary rows in people_rows order
    npz = np.load(adaptive_work / "pacific.npz")
    npz_gids = npz["genetic_id"].tolist()
    gid_to_idx = {g: idx for idx, g in enumerate(npz_gids)}
    keep_idx = [gid_to_idx[r["genetic_id"]] for r in people_rows]
    packed_sub = npz["packed_mat"][keep_idx]
    snp_sha = str(npz["snp_sha256"])

    with TemporaryDirectory() as tmp_s:
        tmp = Path(tmp_s)
        roster_tsv = tmp / "oceania_roster.tsv"
        write(roster_tsv, people_rows)
        sub_npz = tmp / "oceania_302.npz"
        np.savez(
            sub_npz,
            packed_mat=packed_sub,
            genetic_id=np.array([r["genetic_id"] for r in people_rows]),
            snp_sha256=snp_sha,
        )
        p = load_panel(roster_tsv, sub_npz, snp_path)
        held_pairs = identity_audit(p, pdict, OC_OUT)
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)
        data, _ = regional_fit(p, sums, fit, compiler(tmp))

        N = len(p.rows)
        offsets = {r["master_id"]: idx for idx, r in enumerate(p.rows)}
        pair_code = data["i"].astype(np.int64) * N + data["j"].astype(np.int64)
        z_all, z_tv = data["z"][0], data["z"][1]
        r_all, r_tv = data["ratio"][0], data["ratio"][1]
        is_trig = (r_all <= 0.95) & (z_all >= 4.43) & (z_tv >= 2.0)

        # Select all focal triggers + all focal controls
        sel_k = set()
        for k in np.flatnonzero(is_trig):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            if p.rows[ia]["group"] == "focal" and p.rows[ib]["group"] == "focal":
                sel_k.add(int(k))
        ctrl_codes = {
            min(offsets[a], offsets[b]) * N + max(offsets[a], offsets[b])
            for (a, b) in rel_map_all if a in focal_dict and b in focal_dict
        }
        if ctrl_codes:
            for k in np.flatnonzero(np.isin(pair_code, np.array(sorted(ctrl_codes), dtype=np.int64))):
                sel_k.add(int(k))
        selected = sorted(sel_k)
        log(f"  oceania_isea: running 20-seed fwd/rev stability on {len(selected)} focal pairs...")
        first_b = execute("oceania50_fwd", p, fit, data, selected, PILOT_FILE, workers, reverse=False)
        replay_b = execute("oceania50_rev", p, fit, data, selected, PILOT_FILE, workers, reverse=True)

        def as_int_or_na(v):
            return "NA" if str(v) in ("NA", "", "-") else int(v)

        lead_rows, win_rows = [], []
        for k, (rf, _, _, _), (rr, _, _, _) in zip(selected, first_b, replay_b, strict=True):
            check_schedule(rf, rr)
            i, j = int(data["i"][k]), int(data["j"][k])
            a, b = sorted((p.rows[i]["master_id"], p.rows[j]["master_id"]))
            pa, pb = pdict[a], pdict[b]
            dist = km_dist(pa, pb)
            geo = "cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown")
            pv_f, pv_r = as_int_or_na(rf["priority_votes"]), as_int_or_na(rr["priority_votes"])
            lead_rows.append(dict(
                a=a, b=b, group_a=pa["group"], group_b=pb["group"],
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                km=dist if dist is not None else "NA", geography=geo,
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=date_gap(pa, pb),
                recorded=rel_map_all.get((a, b), "-"),
                recorded_source=rel_src_map.get((a, b), "-"),
                overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
                ratio=round(float(r_all[k]), 6), ratio_tv=round(float(r_tv[k]), 6),
                z=round(float(z_all[k]), 4), z_tv=round(float(z_tv[k]), 4),
                trigger=int(rf["trigger"]), original=rf["original"], joint=int(rf["joint"]),
                baseline=rf["baseline"],
                priority_votes_fwd=pv_f, priority_window_fwd=rf["priority_window"],
                density_votes_fwd=as_int_or_na(rf["density_votes"]),
                priority_votes_rev=pv_r, priority_window_rev=rr["priority_window"],
                evidence=rf["evidence"],
            ))
            pwin = rf["priority_window"]
            if pwin not in ("-", "NA", "", "none") and isinstance(pv_f, int) and pv_f >= 11:
                wrec = window_audit(p, fit, data, k, pwin)
                wrec["a"], wrec["b"] = a, b
                wrec["geography"] = geo
                wrec["cross_pub"] = int(pa["publication"] != pb["publication"])
                wrec["recorded"] = rel_map_all.get((a, b), "-")
                wrec["priority_votes_fwd"] = pv_f
                wrec["priority_votes_rev"] = pv_r
                win_rows.append(wrec)

        lead_rows.sort(key=lambda r: (r["recorded"] != "-", r["geography"] != "cross_site", -int(r["trigger"]), -r["z"]))
        write(OC_OUT / "main_leads.tsv", lead_rows)
        write(
            OC_OUT / "main_windows.tsv", win_rows,
            ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
             "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
             "geography", "cross_pub", "recorded", "priority_votes_fwd", "priority_votes_rev"],
        )

        p_dig, link_pairs, n_arms, n_holds = export_panel_and_evidence(
            panel_name="Remote Oceania, Micronesia, Papua New Guinea, and Island Southeast Asia",
            protocol="study50-oceania-isea-22-autosomes-12cm-v1",
            focal_dict=focal_dict,
            lead_rows=lead_rows,
            win_rows=win_rows,
            held_pairs=held_pairs,
            rel_map={k: v for k, v in rel_src_map.items() if k[0] in focal_dict and k[1] in focal_dict},
            manual_holds={},
            builder=builder,
            out_dir=OC_OUT,
            require_rev_repro=True,
            screen_label="Study 50 Oceania/ISEA adaptive + 20-seed stability",
        )
        build_clusters("OC", focal_dict, link_pairs, rel_map_all, OC_OUT)
        log(f"  oceania_isea DONE: people={len(focal_dict)}, links={len(link_pairs)}, arms={n_arms}, holds={n_holds}, digest={p_dig[:12]}")
        return dict(
            panel="oceania_isea", people=len(focal_dict), aadr_people=sum(r["source_dataset"] == "AADR_v66p1" for r in focal_dict.values()),
            poseidon_people=sum(r["source_dataset"] == "FeldmanCell2026" for r in focal_dict.values()),
            controls=sum(1 for (a, b) in rel_map_all if a in focal_dict and b in focal_dict),
            identity_holds=n_holds, panel_links=len(link_pairs), evidence_arms=n_arms, panel_digest=p_dig,
        )


def build_americas(archive_dir: Path, am_unique_work: Path, am_sweep_work: Path, builder: Path):
    log("=== Building americas (1,223 Study 5 continental Americas profiles) ===")
    AM_OUT.mkdir(parents=True, exist_ok=True)
    aadr = load_aadr_anno(archive_dir / ANNO_NAME)
    am_src_people = read(ROOT / "05_americas" / "continent" / "outputs" / "people.tsv")
    require(len(am_src_people) == 1223, f"Expected 1223 Americas rows, got {len(am_src_people)}")

    people_rows = []
    for r in am_src_people:
        gid = r["genetic_id"]
        mid = r["master_id"]
        if gid in AMERICAS_DATE_PATCH:
            early, late = AMERICAS_DATE_PATCH[gid]
        else:
            early, late = int(r["lo"]), int(r["hi"])
        if r["source"] == "AADR":
            ar = aadr[gid]
            mean_ce = f"{1950.0 - float(ar[10]):.1f}"
            people_rows.append(dict(
                master_id=mid, genetic_id=gid, group="focal", source_dataset="AADR_v66p1",
                country=ar[16], locality=ar[15], site=ar[15], lat=ar[17], lon=ar[18],
                date=ar[12], mean_ce=mean_ce, early=early, late=late,
                publication=ar[6], skeletal_code=ar[3], sex=ar[30],
                assay=ar[21], library_type=ar[44], snps_1240k=ar[26],
                y=ar[34], mt=ar[38], assessment=ar[47], warnings=ar[48],
                aadr_family_rel=ar[31], family=mid,
            ))
        else:
            mean_ce = f"{float(r['year']):.1f}"
            people_rows.append(dict(
                master_id=mid, genetic_id=gid, group="focal", source_dataset="SirakCell2026",
                country=r["country"], locality=r["locality"], site=r["locality"],
                lat=r["lat"], lon=r["lon"], date=r["full_date"], mean_ce=mean_ce,
                early=early, late=late, publication="SirakCell2026",
                skeletal_code=r["skeletal_code"], sex=r["sex"],
                assay=r["assay"], library_type="half", snps_1240k=r["snps"],
                y=r["y"], mt=r["mt"], assessment=r["assessment"], warnings=r["warning"],
                aadr_family_rel=r["source_family"], family=mid,
            ))
    people_rows.sort(key=lambda x: x["master_id"])
    pdict = {r["master_id"]: r for r in people_rows}

    # Load all 196 controls from Study 5 continent/outputs/controls.tsv
    rel_map_all, rel_src_map = {}, {}
    for r in read(ROOT / "05_americas" / "continent" / "outputs" / "controls.tsv"):
        a, b = sorted((r["a"], r["b"]))
        require(a in pdict and b in pdict, f"Control missing from roster: {a}, {b}")
        deg = r["labels"]
        rel_map_all[(a, b)] = deg
        src_tag = (
            "Sirak et al. Cell 2026 Table S1"
            if (pdict[a]["source_dataset"] == "SirakCell2026" and pdict[b]["source_dataset"] == "SirakCell2026")
            else "AADR v66.p1"
        )
        rel_src_map[(a, b)] = f"{src_tag} {deg}"

    # Assign connected family IDs
    adj = defaultdict(set)
    for (a, b) in rel_map_all:
        adj[a].add(b); adj[b].add(a)
    vis = set()
    for u in sorted(pdict):
        if u in vis:
            continue
        st, comp = [u], []
        vis.add(u)
        while st:
            cur = st.pop()
            comp.append(cur)
            for nb in sorted(adj[cur]):
                if nb not in vis:
                    vis.add(nb); st.append(nb)
        fam_label = min(comp)
        for m in comp:
            pdict[m]["family"] = fam_label

    write(AM_OUT / "people.tsv", people_rows)
    rel_rows = []
    for (a, b), deg in sorted(rel_map_all.items()):
        pa, pb = pdict[a], pdict[b]
        rel_rows.append(dict(
            a=a, b=b, group_a="focal", group_b="focal",
            relation=deg, source=rel_src_map[(a, b)],
            site_a=pa["site"], site_b=pb["site"], km=km_dist(pa, pb) if km_dist(pa, pb) is not None else "NA",
        ))
    write(AM_OUT / "relationships.tsv", rel_rows)

    snp_path = archive_dir / SNP_NAME
    col_zip = am_sweep_work / "colombia.zip"
    all_npz_path = am_unique_work / "all.npz"
    inputs_rows = [
        dict(input_id=ANNO_NAME, public_source_accession=AADR_ACC,
             size_bytes=(archive_dir / ANNO_NAME).stat().st_size, sha256=digest(archive_dir / ANNO_NAME)),
        dict(input_id=SNP_NAME, public_source_accession=AADR_ACC,
             size_bytes=snp_path.stat().st_size, sha256=digest(snp_path)),
        dict(input_id="colombia.zip", public_source_accession="Poseidon 2026_Sirak_Colombia 1.0.0 PRJEB110479",
             size_bytes=col_zip.stat().st_size, sha256=digest(col_zip)),
        dict(input_id="all.npz", public_source_accession="Study 5 cached unique continental Americas 2-bit bundle (05_americas/continent)",
             size_bytes=all_npz_path.stat().st_size, sha256=digest(all_npz_path)),
        dict(input_id="evidence.tsv", public_source_accession="Study 5 continental Americas adaptive + 20-seed stability table",
             size_bytes=(ROOT / "05_americas/continent/outputs/evidence.tsv").stat().st_size,
             sha256=digest(ROOT / "05_americas/continent/outputs/evidence.tsv")),
    ]
    write(AM_OUT / "inputs.tsv", inputs_rows)

    # Load cached unique/all.npz in its exact order so cached moments.npz matches!
    npz = np.load(all_npz_path)
    npz_gids = npz["genetic_id"].tolist()
    gid_to_row = {r["genetic_id"]: r for r in people_rows}
    require(set(npz_gids) == set(gid_to_row), "unique/all.npz ID mismatch with people.tsv")
    ordered_people = [gid_to_row[g] for g in npz_gids]

    with TemporaryDirectory() as tmp_s:
        tmp = Path(tmp_s)
        roster_tsv = tmp / "americas_roster.tsv"
        write(roster_tsv, ordered_people)
        p = load_panel(roster_tsv, all_npz_path, snp_path)
        held_pairs = identity_audit(p, pdict, AM_OUT, manual_holds=AMERICAS_MANUAL_HOLDS)
        # Load cached moments if available, else compute
        cached_moms = list((am_unique_work / "all").glob("*.moments.npz"))
        if cached_moms:
            log(f"  americas: loading cached moments {cached_moms[0].name}...")
            sums = np.load(cached_moms[0])["moments"]
        else:
            sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)
        data, _ = regional_fit(p, sums, fit, compiler(tmp))

        N = len(p.rows)
        offsets = {r["master_id"]: idx for idx, r in enumerate(p.rows)}
        pair_code = data["i"].astype(np.int64) * N + data["j"].astype(np.int64)
        code_to_k = {int(c): int(k) for k, c in enumerate(pair_code)}

        r_all, r_tv = data["ratio"][0], data["ratio"][1]
        z_all, z_tv = data["z"][0], data["z"][1]

        # Carry forward all panel == "all" rows from Study 5 continent/outputs/evidence.tsv
        # joined with regional_result/regional_trigger from Study 5 pairs.tsv
        s5_pairs = {
            tuple(sorted((r["a"], r["b"]))): r
            for r in read(ROOT / "05_americas" / "continent" / "outputs" / "pairs.tsv")
        }
        ev_all = [r for r in read(ROOT / "05_americas" / "continent" / "outputs" / "evidence.tsv") if r["panel"] == "all"]
        lead_rows, win_rows = [], []
        max_ratio_diff = 0.0
        for ev in ev_all:
            a, b = sorted((ev["a"], ev["b"]))
            pa, pb = pdict[a], pdict[b]
            ia, ib = sorted((offsets[a], offsets[b]))
            k = code_to_k.get(ia * N + ib)
            dist = km_dist(pa, pb)
            geo = "cross_site" if (dist is not None and dist >= 10.0) else ("within_site" if dist is not None else "unknown")
            gap_yr = date_gap(pa, pb)
            pv = ev["votes"]
            pwin = ev["window"]
            dv = ev["density_votes"]
            r5 = s5_pairs.get((a, b), {})
            if k is not None and ev["ratio"] not in ("NA", ""):
                max_ratio_diff = max(max_ratio_diff, abs(float(r_all[k]) - float(ev["ratio"])))
            ov_v = int(ev["overlap"]) if ev["overlap"] not in ("NA", "") else (int(fit.overlap[0, ia, ib]) if k is not None else 0)
            tv_v = int(ev["tv"]) if ev["tv"] not in ("NA", "") else (int(fit.overlap[1, ia, ib]) if k is not None else 0)
            lead_rows.append(dict(
                a=a, b=b, group_a="focal", group_b="focal",
                country_a=pa["country"], country_b=pb["country"],
                site_a=pa["site"], site_b=pb["site"],
                pub_a=pa["publication"], pub_b=pb["publication"],
                cross_pub=int(pa["publication"] != pb["publication"]),
                km=dist if dist is not None else "NA", geography=geo,
                date_a=pa["date"], date_b=pb["date"], date_gap_yr=gap_yr,
                recorded=rel_map_all.get((a, b), "-"),
                recorded_source=rel_src_map.get((a, b), "-"),
                overlap=ov_v, tv=tv_v,
                ratio=round(float(r_all[k]), 6) if k is not None else ev["ratio"],
                ratio_tv=round(float(r_tv[k]), 6) if k is not None else "NA",
                z=round(float(z_all[k]), 4) if k is not None else ev["z"],
                z_tv=round(float(z_tv[k]), 4) if k is not None else ev["z_tv"],
                trigger=int(ev["trigger"]) if ev["trigger"] not in ("NA", "") else 0,
                original=ev["original"],
                joint=int(ev["joint"]) if ev["joint"] not in ("NA", "") else 0,
                baseline=ev["intervals"],
                priority_votes_fwd=int(pv) if pv not in ("NA", "", "-") else "NA",
                priority_window_fwd=pwin if pwin not in ("NA", "", "none") else "-",
                density_votes_fwd=int(dv) if dv not in ("NA", "", "-") else "NA",
                regional_result=r5.get("regional_result", "NA"),
                regional_trigger=r5.get("regional_trigger", "NA"),
                automatic=int(ev["automatic"]) if ev["automatic"] not in ("NA", "") else 0,
                evidence="stable" if (pv not in ("NA", "", "-") and int(pv) >= 11) else "unstable",
            ))
            if k is not None and pwin not in ("-", "NA", "", "none") and pv not in ("NA", "", "-") and int(pv) >= 11:
                wrec = window_audit(p, fit, data, k, pwin)
                wrec["a"], wrec["b"] = a, b
                wrec["geography"] = geo
                wrec["cross_pub"] = int(pa["publication"] != pb["publication"])
                wrec["recorded"] = rel_map_all.get((a, b), "-")
                wrec["priority_votes_fwd"] = int(pv)
                wrec["density_votes_fwd"] = int(dv) if dv not in ("NA", "", "-") else "NA"
                win_rows.append(wrec)

        log(f"  americas: max ratio diff vs Study 5 evidence.tsv = {max_ratio_diff:.8f}; window_audit rows = {len(win_rows)}")
        require(max_ratio_diff < 1e-4, f"Unexpected drift vs Study 5 fit: {max_ratio_diff}")

        lead_rows.sort(key=lambda r: (r["recorded"] != "-", r["geography"] != "cross_site", -int(r["trigger"]), -(float(r["z"]) if r["z"] not in ("NA", "") else -999.0)))
        write(AM_OUT / "main_leads.tsv", lead_rows)
        write(
            AM_OUT / "main_windows.tsv", win_rows,
            ["a", "b", "window", "start_bp", "end_bp", "all_sites", "all_observed", "all_expected", "all_ratio",
             "tv_sites", "tv_observed", "tv_expected", "tv_ratio", "r00_excess", "r11_excess", "both_alleles_excess",
             "geography", "cross_pub", "recorded", "priority_votes_fwd", "density_votes_fwd"],
        )

        p_dig, link_pairs, n_arms, n_holds = export_panel_and_evidence(
            panel_name="Americas before and around European contact",
            protocol="study50-americas-22-autosomes-12cm-v1",
            focal_dict=pdict,
            lead_rows=lead_rows,
            win_rows=win_rows,
            held_pairs=held_pairs,
            rel_map=rel_src_map,
            manual_holds=AMERICAS_MANUAL_HOLDS,
            builder=builder,
            out_dir=AM_OUT,
            require_rev_repro=False,
            screen_label="Study 50 Americas adaptive + 20-seed stability (continental + regional)",
            require_regional_stable=True,
        )
        build_clusters("AM", pdict, link_pairs, rel_map_all, AM_OUT)
        log(f"  americas DONE: people={len(pdict)}, links={len(link_pairs)}, arms={n_arms}, holds={n_holds}, digest={p_dig[:12]}")
        return dict(
            panel="americas", people=len(pdict), aadr_people=sum(r["source_dataset"] == "AADR_v66p1" for r in pdict.values()),
            poseidon_people=sum(r["source_dataset"] == "SirakCell2026" for r in pdict.values()),
            controls=len(rel_map_all), identity_holds=n_holds, panel_links=len(link_pairs),
            evidence_arms=n_arms, panel_digest=p_dig,
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory holding AADR v66.p1 files")
    ap.add_argument("--pacific-work", type=Path, default=ROOT / "02_pacific" / "work")
    ap.add_argument("--adaptive-work", type=Path, default=ROOT / "03_adaptive_kinship" / "work")
    ap.add_argument("--americas-unique", type=Path, default=ROOT / "05_americas" / "continent" / "work" / "unique")
    ap.add_argument("--americas-sweep", type=Path, default=ROOT / "05_americas" / "sweep" / "work")
    ap.add_argument("--builder", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    TOP_OUT.mkdir(parents=True, exist_ok=True)
    s1 = build_oceania_isea(args.archive, args.pacific_work, args.adaptive_work, args.builder, args.workers)
    s2 = build_americas(args.archive, args.americas_unique, args.americas_sweep, args.builder)
    write(TOP_OUT / "summary.tsv", [s1, s2])
    log("ALL DONE.")


if __name__ == "__main__":
    main()
