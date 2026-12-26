#!/usr/bin/env python3
"""Three-topology global triage for Study 64 Wave 5 (10_unified_deep_sweep).

Cross-joins the single-pass 13,706-profile unified prescreen_global.py outputs
(identity_audit.tsv, prescreen_leads.tsv, embedding.npz, calibration.tsv) with:
  - synchronized 41-panel partitioned cohort graph (panel.jsonl, pedigrees.jsonl, panel.tsv),
  - all-pairs <=180 yr exact lineage sweep (matches.tsv) + Part A cross-panel dual-exact table,
  - Study 64 parked surface-pass queues (01..09/outputs/{distant_leads,seam_leads}.tsv),
  - public AADR v66.p1 .anno metadata (Family relations, coordinates, locality, UDG, publication),
  - prior Stage-2 validation audit ledgers from Studies 53, 57, 58, 59, 60, and 61.

Outputs clean summary, parked-lead reconciliation, and ranked candidate tables across all
three topologies (isolated x isolated, isolated x connected, connected x connected) so the
Stage-2 local-peer target list can be inspected before Heavy Step B.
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
STUDY64_PANELS = frozenset({
    "mainland_se_asia",
    "oceania_australia_ext",
    "sub_saharan_africa",
    "south_caucasus",
    "east_asia_tibet_sw",
    "east_asia_plains_ne_jp_kr",
    "south_asia_himalayas",
    "siberia_far_east",
    "central_asia_bmac_steppe",
})
KNOWN_AUDITED_NONDUPS = frozenset({
    ("GFW001.AG", "GFW007.AG"),   # Study 59 audited M x F WHG 1st-degree pair
    ("RDT002.SG", "RISE349.SG"),  # Study 60 audited sparse_hold (931 SNPs, p0_tv ~0.82x)
    ("Falkenstein_alt.AG", "WEZ74.SG"),  # Study 61 audited opposite-sex sparse_hold (5,642 yr)
})


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def to_float(val: object) -> float | None:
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


def load_aadr_meta(anno_path: Path | None, wanted: set[str]) -> dict[str, dict[str, str]]:
    if not anno_path or not anno_path.exists():
        return {}
    out: dict[str, dict[str, str]] = {}
    with anno_path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        idx = {}
        for i, col in enumerate(header):
            c = col.strip()
            if i == 0:
                idx["gid"] = i
            elif c == "Persistent Genetic ID":
                idx["master_id"] = i
            elif c == "Skeletal code":
                idx["skeletal_code"] = i
            elif c == "Locality":
                idx["locality"] = i
            elif c == "Political Entity":
                idx["country"] = i
            elif c == "Latitude":
                idx["lat"] = i
            elif c == "Longitude":
                idx["lon"] = i
            elif c == "Family relations":
                idx["family"] = i
            elif c == "Molecular Sex":
                idx["sex"] = i
            elif c.startswith("Y haplogroup") and "ISOGG" not in c and "y" not in idx:
                idx["y"] = i
            elif c.startswith("mtDNA haplogroup") and "mt" not in idx:
                idx["mt"] = i
            elif ("Library type" in c or "UDG" in c) and "udg" not in idx:
                idx["udg"] = i
            elif c.startswith("Publication abbreviation") and "pub" not in idx:
                idx["pub"] = i
            elif c.startswith("Date mean in BP") and "bp" not in idx:
                idx["bp"] = i
            elif c.startswith("Full Date One of two") and "full_date" not in idx:
                idx["full_date"] = i
        for row in reader:
            if not row:
                continue
            gid = row[0].strip()
            if gid not in wanted:
                continue
            def g(k: str) -> str:
                j = idx.get(k)
                return row[j].strip() if j is not None and j < len(row) else ""
            out[gid] = dict(
                master_id=g("master_id"),
                skeletal_code=g("skeletal_code"),
                locality=g("locality"),
                country=g("country"),
                lat=g("lat"),
                lon=g("lon"),
                family=g("family"),
                sex=g("sex"),
                y=g("y"),
                mt=g("mt"),
                udg=g("udg"),
                pub=g("pub"),
                bp=g("bp"),
                full_date=g("full_date"),
            )
    return out


def aadr_mentions_other(fam_a: str, fam_b: str, a: str, b: str, ma: str, mb: str) -> str:
    hits = []
    toks_b = {t for t in (b, mb, b.split(".")[0]) if t and len(t) >= 3}
    toks_a = {t for t in (a, ma, a.split(".")[0]) if t and len(t) >= 3}
    for tok in sorted(toks_b):
        if fam_a and re.search(rf"(?<![A-Za-z0-9_]){re.escape(tok)}(?![A-Za-z0-9_])", fam_a):
            hits.append(f"a->{tok}")
            break
    for tok in sorted(toks_a):
        if fam_b and re.search(rf"(?<![A-Za-z0-9_]){re.escape(tok)}(?![A-Za-z0-9_])", fam_b):
            hits.append(f"b->{tok}")
            break
    return ";".join(hits)


def load_graph_and_pedigrees(panel_jsonl: Path, ped_jsonl: Path):
    people: dict[str, dict] = {}
    link_pairs: set[tuple[str, str]] = set()
    for line in panel_jsonl.read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        k = r.get("kind")
        if k == "person":
            people[r["id"]] = r
        elif k == "link":
            link_pairs.add(tuple(sorted((r["a"], r["b"]))))

    births: dict[str, tuple[int, int]] = {}
    holds: set[tuple[str, str]] = set()
    arms_by_pair: dict[tuple[str, str], set[str]] = defaultdict(set)
    arm_sources: dict[tuple[str, str], list[str]] = defaultdict(list)
    fam_edges: set[tuple[str, str]] = set(link_pairs)
    for line in ped_jsonl.read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        k = r.get("kind")
        if k == "birth":
            births[r["person"]] = (int(r["early"]), int(r["late"]))
        elif k == "arm":
            pk = tuple(sorted((r["a"], r["b"])))
            ev = r["evidence"]
            arms_by_pair[pk].add(ev)
            arm_sources[pk].append(r.get("source", ""))
            if ev == "hold":
                holds.add(pk)
            elif ev in ("recorded", "parent_child"):
                fam_edges.add(pk)

    fam_edges -= holds
    link_pairs -= holds

    adj: dict[str, set[str]] = defaultdict(set)
    for a, b in fam_edges:
        if a in people and b in people:
            adj[a].add(b)
            adj[b].add(a)

    comp_id_of: dict[str, str] = {}
    comp_members: dict[str, list[str]] = {}
    seen: set[str] = set()
    for pid in sorted(people):
        if pid in seen:
            continue
        if pid not in adj:
            seen.add(pid)
            comp_id_of[pid] = f"ISO:{pid}"
            comp_members[f"ISO:{pid}"] = [pid]
            continue
        q = [pid]
        seen.add(pid)
        members = []
        while q:
            u = q.pop()
            members.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        members.sort()
        cid = f"C:{members[0]}[{len(members)}]"
        comp_members[cid] = members
        for u in members:
            comp_id_of[u] = cid

    return people, link_pairs, births, holds, arms_by_pair, arm_sources, comp_id_of, comp_members


def load_prior_stage2(paths: list[Path]) -> dict[tuple[str, str], dict[str, str]]:
    out: dict[tuple[str, str], dict[str, str]] = {}
    for p in paths:
        if not p.exists():
            continue
        label = p.parts[-3] if len(p.parts) >= 3 and p.parts[-2] in ("outputs", "phase1_isolated", "phase2_bipartite", "phase3_connected", "deep_dive", "within_site_audit", "stage2", "local_sensitivity") else p.parent.name
        tag = f"{label}/{p.stem}"
        for r in read_tsv(p):
            a = (r.get("a") or "").strip()
            b = (r.get("b") or "").strip()
            if not a or not b:
                continue
            pk = (a, b) if a < b else (b, a)
            cm_val = ""
            for col in ("local_4way_cm", "local_ce_4way_cm", "local_ce_neo_4way_cm", "local_pv_4way_cm", "global_4way_cm", "total_4way_cm", "ibd_4way_cm"):
                if r.get(col, "").strip() != "":
                    cm_val = r[col].strip()
                    break
            verdict = (r.get("verdict") or r.get("classification") or "").strip()
            prev = out.get(pk)
            if prev is None:
                out[pk] = dict(sources=tag, cm=cm_val, verdict=verdict)
            else:
                if tag not in prev["sources"]:
                    prev["sources"] += ";" + tag
                if verdict and not prev["verdict"]:
                    prev["verdict"] = verdict
                if cm_val and not prev["cm"]:
                    prev["cm"] = cm_val
    return out


def load_study64_parked(s64_dir: Path | None) -> tuple[dict[tuple[str, str], dict], dict[tuple[str, str], dict]]:
    parked_distant: dict[tuple[str, str], dict] = {}
    parked_seam: dict[tuple[str, str], dict] = {}
    if not s64_dir or not s64_dir.exists():
        return parked_distant, parked_seam
    for sub in sorted(p for p in s64_dir.iterdir() if p.is_dir() and p.name[:2].isdigit() and not p.name.startswith("10_")):
        pname = sub.name[3:]
        for r in read_tsv(sub / "outputs/distant_leads.tsv"):
            pk = tuple(sorted((r["a"], r["b"])))
            parked_distant[pk] = dict(r, panel=pname)
        for r in read_tsv(sub / "outputs/seam_leads.tsv"):
            pk = tuple(sorted((r["a"], r["b"])))
            parked_seam[pk] = dict(r, panel=pname)
    return parked_distant, parked_seam


def birth_gap(ba: tuple[int, int] | None, bb: tuple[int, int] | None) -> int | None:
    if not ba or not bb:
        return None
    return max(0, max(ba[0], bb[0]) - min(ba[1], bb[1]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--lineage-dir", type=Path, required=True)
    ap.add_argument("--dual-xpanel-tsv", type=Path, help="Part A lineage_dual_exact_180yr.tsv")
    ap.add_argument("--study64-dir", type=Path, help="Path to 64_global_coverage_expansion/")
    ap.add_argument("--aadr-anno", type=Path, help="Public AADR v66.p1 .anno file")
    ap.add_argument("--prior-stage2", type=Path, action="append", default=[], help="Prior Stage-2 audit TSVs")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    roster_rows = read_tsv(args.cohort_dir / "panel.tsv")
    roster = {r["genetic_id"]: r for r in roster_rows}
    gids_all = set(roster.keys())

    people, link_pairs, births, holds, arms_by_pair, arm_sources, comp_id_of, comp_members = load_graph_and_pedigrees(
        args.cohort_dir / "panel.jsonl", args.cohort_dir / "pedigrees.jsonl",
    )
    aadr = load_aadr_meta(args.aadr_anno, gids_all)
    prior_s2 = load_prior_stage2(args.prior_stage2)
    s64_distant, s64_seam = load_study64_parked(args.study64_dir)

    with np.load(args.prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        emb_gids = [str(x) for x in z["genetic_id"]]
        gid_idx = {g: i for i, g in enumerate(emb_gids)}
        r_all_mat = np.asarray(z["r_all"], dtype=np.float32)

    lin_by_pair: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    lin_path = args.lineage_dir / "matches.tsv"
    if lin_path.exists():
        for r in read_tsv(lin_path):
            a, b = r["a"], r["b"]
            pk = (a, b) if a < b else (b, a)
            lin_by_pair[pk][r["system"]] = r.get("shared") or r.get("branch") or "exact"

    def pmeta(gid: str) -> dict:
        rr = roster.get(gid, {})
        am = aadr.get(gid, {})
        pg = people.get(gid, {})
        nets = sorted(set(pg.get("source_networks") or ([rr["owning_panel"]] if rr.get("owning_panel") else [])))
        site = rr.get("site") or am.get("locality") or pg.get("site") or ""
        country = rr.get("country") or am.get("country") or ""
        lat = to_float(rr.get("lat"))
        if lat is None:
            lat = to_float(am.get("lat"))
        lon = to_float(rr.get("lon"))
        if lon is None:
            lon = to_float(am.get("lon"))
        udg = rr.get("udg") or am.get("udg") or ""
        tv_guard = int((rr.get("tv_only_guard") == "1") or ("minus" in udg.lower()))
        is_dmg = int(("_d." in gid) or gid.endswith("_d") or (rr.get("master_id", "").endswith("_pmd")))
        mid = rr.get("master_id") or am.get("master_id") or pg.get("master_id") or ""
        return dict(
            role=rr.get("cohort_role", ""),
            panels=frozenset(nets),
            panels_str=",".join(nets),
            site=site,
            country=country,
            lat=lat,
            lon=lon,
            udg=udg,
            tv_guard=tv_guard,
            is_dmg=is_dmg,
            master_id=mid,
            skeletal_code=am.get("skeletal_code") or rr.get("skeletal_code") or "",
            sex=am.get("sex") or rr.get("sex") or "",
            y=am.get("y") or rr.get("y") or "",
            mt=am.get("mt") or rr.get("mt") or "",
            family=am.get("family", ""),
            pub=am.get("pub") or rr.get("publication") or "",
            date=pg.get("date") or am.get("full_date") or "",
            birth=births.get(gid),
            comp_id=comp_id_of.get(gid, f"ISO:{gid}"),
            comp_size=len(comp_members.get(comp_id_of.get(gid, f"ISO:{gid}"), [gid])),
        )

    meta = {g: pmeta(g) for g in gids_all}

    # 1. Duplicate-skeleton guard audit (population-adjusted check via r_all_mat)
    id_rows = []
    id_counts = Counter()
    for r in read_tsv(args.prescreen_dir / "identity_audit.tsv"):
        a, b = (r["a"], r["b"]) if r["a"] < r["b"] else (r["b"], r["a"])
        pk = (a, b)
        ma, mb = meta[a], meta[b]
        xpanel = int(not bool(ma["panels"] & mb["panels"]))
        in_holds = int(pk in holds)
        in_links = int(pk in link_pairs)
        known_nondup = int(pk in KNOWN_AUDITED_NONDUPS)
        r_svd = float(r_all_mat[gid_idx[a], gid_idx[b]]) if (a in gid_idx and b in gid_idx) else math.nan
        km = haversine_km(ma["lat"], ma["lon"], mb["lat"], mb["lon"])
        gap = birth_gap(ma["birth"], mb["birth"])
        fam_hit = aadr_mentions_other(ma["family"], mb["family"], a, b, ma["master_id"], mb["master_id"])
        if in_holds:
            disp = "existing_hold"
        elif known_nondup:
            disp = "known_audited_nondup"
        elif in_links:
            disp = "existing_link_close_kin"
        elif math.isfinite(r_svd) and r_svd > 0.72 and float(r["median_ratio"]) > 0.35:
            disp = "population_drift_nondup"
        elif xpanel:
            disp = "UNANNOTATED_XPANEL_FLAG"
        else:
            disp = "UNANNOTATED_WITHIN_PANEL_FLAG"
        id_counts[(r["status"], xpanel, disp)] += 1
        id_rows.append(dict(
            a=a, b=b, status=r["status"],
            observed_chroms=r["observed_chroms"], n_le65=r["n_le65"],
            min_ratio=r["min_ratio"], median_ratio=r["median_ratio"], max_ratio=r["max_ratio"],
            svd_r_all=f"{r_svd:.4f}" if math.isfinite(r_svd) else "",
            xpanel=xpanel, panels_a=ma["panels_str"], panels_b=mb["panels_str"],
            role_a=ma["role"], role_b=mb["role"],
            site_a=ma["site"], site_b=mb["site"],
            km="" if km is None else f"{km:.1f}",
            gap="" if gap is None else str(gap),
            sex_a=ma["sex"], sex_b=mb["sex"],
            mt_a=ma["mt"], mt_b=mb["mt"],
            y_a=ma["y"], y_b=mb["y"],
            aadr_rel=fam_hit,
            disposition=disp,
        ))
    id_rows.sort(key=lambda r: (r["disposition"] not in ("UNANNOTATED_XPANEL_FLAG", "UNANNOTATED_WITHIN_PANEL_FLAG"), -r["xpanel"], float(r["median_ratio"])))
    write_tsv(args.out_dir / "identity_triage.tsv", id_rows)

    # 2. Load prescreen_leads.tsv & measure built-in link recovery
    lead_by_pair: dict[tuple[str, str], dict[str, str]] = {}
    raw_leads = read_tsv(args.prescreen_dir / "prescreen_leads.tsv")
    for r in raw_leads:
        a, b = (r["a"], r["b"]) if r["a"] < r["b"] else (r["b"], r["a"])
        lead_by_pair[(a, b)] = r

    def size_bin(sz: int) -> str:
        if sz <= 2:
            return "2"
        if sz <= 5:
            return "3-5"
        if sz <= 15:
            return "6-15"
        if sz <= 50:
            return "16-50"
        return "51+"

    cal_bins: dict[str, list[dict]] = defaultdict(list)
    for a, b in sorted(link_pairs):
        if a not in gid_idx or b not in gid_idx:
            continue
        ia, ib = gid_idx[a], gid_idx[b]
        rval = float(r_all_mat[ia, ib])
        ld = lead_by_pair.get((a, b))
        rec_rel = int(ld is not None)
        rec_pri = int(
            ld is not None
            and float(ld["r_all"]) <= 0.975
            and float(ld["z_all"]) >= 4.5
            and float(ld["z_tv"]) >= 2.5
        )
        csz = max(meta[a]["comp_size"], meta[b]["comp_size"])
        rec = dict(r_all=rval, rec_rel=rec_rel, rec_pri=rec_pri, z_all=float(ld["z_all"]) if ld else math.nan)
        cal_bins[size_bin(csz)].append(rec)
        cal_bins["ALL"].append(rec)
        if meta[a]["panels"] & STUDY64_PANELS or meta[b]["panels"] & STUDY64_PANELS:
            cal_bins["STUDY64_9"].append(rec)

    cal_summary = []
    for bk in ("2", "3-5", "6-15", "16-50", "51+", "STUDY64_9", "ALL"):
        items = cal_bins.get(bk, [])
        if not items:
            continue
        rvals = [x["r_all"] for x in items if math.isfinite(x["r_all"])]
        zvals = [x["z_all"] for x in items if math.isfinite(x["z_all"])]
        cal_summary.append(dict(
            group=bk,
            n_links=len(items),
            median_r_all=f"{float(np.median(rvals)):.4f}" if rvals else "",
            median_z_all=f"{float(np.median(zvals)):.2f}" if zvals else "",
            pct_r_le_095=f"{100.0 * sum(1 for v in rvals if v <= 0.95) / len(rvals):.1f}" if rvals else "",
            pct_r_le_0975=f"{100.0 * sum(1 for v in rvals if v <= 0.975) / len(rvals):.1f}" if rvals else "",
            recovered_primary=sum(x["rec_pri"] for x in items),
            pct_primary=f"{100.0 * sum(x['rec_pri'] for x in items) / len(items):.1f}",
            recovered_relaxed=sum(x["rec_rel"] for x in items),
            pct_relaxed=f"{100.0 * sum(x['rec_rel'] for x in items) / len(items):.1f}",
        ))
    write_tsv(args.out_dir / "control_calibration.tsv", cal_summary)

    # 3. Classify all prescreen leads across all 3 topologies
    classified = []
    bucket_counts = Counter()
    topo_counts = Counter()
    comp_bridge_agg: dict[tuple[str, str], list[dict]] = defaultdict(list)

    for r in raw_leads:
        a, b = (r["a"], r["b"]) if r["a"] < r["b"] else (r["b"], r["a"])
        pk = (a, b)
        ma, mb = meta[a], meta[b]
        roles = tuple(sorted((ma["role"], mb["role"])))
        topo = "iso_iso" if roles == ("isolated", "isolated") else ("iso_conn" if roles == ("connected", "isolated") else "conn_conn")
        topo_counts[topo] += 1

        same_comp = int(ma["comp_id"] == mb["comp_id"])
        in_links = int(pk in link_pairs)
        in_holds = int(pk in holds)
        arms = sorted(arms_by_pair.get(pk, set()))
        arms_str = ",".join(arms)
        is_s64_parked_lead = int(pk in s64_distant)
        is_s64_parked_seam = int(pk in s64_seam)
        xpanel = int(not bool(ma["panels"] & mb["panels"]))
        in_s64 = int(bool((ma["panels"] | mb["panels"]) & STUDY64_PANELS))
        both_s64 = int(bool(ma["panels"] & STUDY64_PANELS) and bool(mb["panels"] & STUDY64_PANELS))
        km = haversine_km(ma["lat"], ma["lon"], mb["lat"], mb["lon"])
        gap = birth_gap(ma["birth"], mb["birth"])
        same_site = int(
            (km is not None and km < 1.0)
            or (ma["site"] and mb["site"] and ma["site"].strip().lower() == mb["site"].strip().lower())
        )
        r_all = float(r["r_all"])
        r_tv = float(r["r_tv"])
        z_all = float(r["z_all"])
        z_tv = float(r["z_tv"])
        is_primary = int(r_all <= 0.975 and z_all >= 4.5 and z_tv >= 2.5)
        lin = lin_by_pair.get(pk, {})
        lin_str = ",".join(f"{k}:{v}" for k, v in sorted(lin.items()))
        fam_hit = aadr_mentions_other(ma["family"], mb["family"], a, b, ma["master_id"], mb["master_id"])
        ps2 = prior_s2.get(pk, {})
        any_tv_guard = int(ma["tv_guard"] or mb["tv_guard"])
        any_dmg = int(ma["is_dmg"] or mb["is_dmg"])

        # Notice: Study 64 parked `lead` arms stay ACTIONABLE (not hidden in 03_existing_pedigree_arm)!
        only_s64_lead_arm = (arms == ["lead"] and all(any(src.startswith(p + "/") for p in STUDY64_PANELS) for src in arm_sources.get(pk, [])))

        if in_holds or (int(r["identity_hold"]) == 1 and r_all <= 0.72):
            bucket = "00_identity_hold"
        elif in_links:
            bucket = "01_existing_link"
        elif same_comp:
            bucket = "02_same_family_component"
        elif arms and not only_s64_lead_arm:
            bucket = "03_existing_pedigree_arm"
        elif ps2:
            bucket = "04_prior_stage2_audited"
        elif xpanel:
            if gap is not None and gap > 1000:
                bucket = "05c_xpanel_diachronic_gt1000yr"
            elif in_s64:
                bucket = "05a_xpanel_unaudited_study64"
            else:
                bucket = "05b_xpanel_unaudited_older32"
        elif not same_site:
            if gap is not None and gap > 1000:
                bucket = "06c_xsite_diachronic_gt1000yr"
            elif in_s64:
                bucket = "06a_xsite_unaudited_study64"
            else:
                bucket = "06b_xsite_unaudited_older32"
        else:
            if gap is not None and gap > 1000:
                bucket = "07c_withinsite_diachronic_gt1000yr"
            elif in_s64:
                bucket = "07a_withinsite_unaudited_study64"
            else:
                bucket = "07b_withinsite_unaudited_older32"

        bucket_counts[(bucket, is_primary)] += 1

        row = dict(
            bucket=bucket,
            topology=topo,
            is_primary=is_primary,
            xpanel=xpanel,
            involves_study64=in_s64,
            both_study64=both_s64,
            s64_parked_distant=is_s64_parked_lead,
            s64_parked_seam=is_s64_parked_seam,
            s64_queue_reason=s64_distant[pk]["queue_reason"] if pk in s64_distant else "",
            a=a, b=b,
            panels_a=ma["panels_str"], panels_b=mb["panels_str"],
            comp_a=ma["comp_id"], comp_b=mb["comp_id"],
            country_a=ma["country"], country_b=mb["country"],
            site_a=ma["site"], site_b=mb["site"],
            km="" if km is None else f"{km:.1f}",
            gap_yr="" if gap is None else str(gap),
            date_a=ma["date"], date_b=mb["date"],
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            r_all=r["r_all"], r_tv=r["r_tv"],
            z_all=r["z_all"], z_tv=r["z_tv"],
            any_tv_guard=any_tv_guard, any_dmg=any_dmg,
            lineage_180yr=lin_str,
            aadr_rel=fam_hit,
            existing_arms=arms_str,
            prior_s2_sources=ps2.get("sources", ""),
            prior_s2_cm=ps2.get("cm", ""),
            prior_s2_verdict=ps2.get("verdict", ""),
            pub_a=ma["pub"], pub_b=mb["pub"],
        )
        classified.append(row)

        if topo in ("iso_conn", "conn_conn") and bucket not in ("00_identity_hold", "01_existing_link", "02_same_family_component", "03_existing_pedigree_arm"):
            ck = tuple(sorted((ma["comp_id"], mb["comp_id"])))
            comp_bridge_agg[ck].append(row)

    def sort_key(x: dict):
        return (-x["is_primary"], -x["involves_study64"], -float(x["z_tv"]), -float(x["z_all"]), x["a"], x["b"])

    xpanel_s64 = sorted([x for x in classified if x["bucket"] == "05a_xpanel_unaudited_study64"], key=sort_key)
    xpanel_old = sorted([x for x in classified if x["bucket"] == "05b_xpanel_unaudited_older32"], key=sort_key)
    xsite_s64 = sorted([x for x in classified if x["bucket"] == "06a_xsite_unaudited_study64"], key=sort_key)
    xsite_old = sorted([x for x in classified if x["bucket"] == "06b_xsite_unaudited_older32"], key=sort_key)
    wsite_s64 = sorted([x for x in classified if x["bucket"] == "07a_withinsite_unaudited_study64"], key=sort_key)
    wsite_old = sorted([x for x in classified if x["bucket"] == "07b_withinsite_unaudited_older32"], key=sort_key)
    diachronic = sorted([x for x in classified if x["bucket"] in ("05c_xpanel_diachronic_gt1000yr", "06c_xsite_diachronic_gt1000yr")], key=sort_key)

    write_tsv(args.out_dir / "xpanel_unaudited_study64.tsv", xpanel_s64)
    write_tsv(args.out_dir / "xpanel_unaudited_older32.tsv", xpanel_old)
    write_tsv(args.out_dir / "xsite_unaudited_study64.tsv", xsite_s64)
    write_tsv(args.out_dir / "xsite_unaudited_older32.tsv", xsite_old)
    write_tsv(args.out_dir / "withinsite_unaudited_study64.tsv", wsite_s64)
    write_tsv(args.out_dir / "withinsite_unaudited_older32.tsv", wsite_old)
    write_tsv(args.out_dir / "diachronic_background.tsv", diachronic[:500])

    # 4. Reconcile all 415 parked Study 64 distant_leads.tsv rows on the global 13,706-profile manifold
    reconcile_rows = []
    for pk, dr in sorted(s64_distant.items()):
        a, b = pk
        in_grid = int(a in gid_idx and b in gid_idx)
        r_svd = float(r_all_mat[gid_idx[a], gid_idx[b]]) if in_grid else math.nan
        ld = lead_by_pair.get(pk)
        reconcile_rows.append(dict(
            panel=dr["panel"],
            a=a, b=b,
            geo=dr["geo"],
            country_a=dr["country_a"], site_a=dr["site_a"],
            country_b=dr["country_b"], site_b=dr["site_b"],
            km=dr["km"], date_gap_yr=dr["date_gap_yr"],
            aadr_relation=dr["aadr_relation"],
            queue_reason=dr["queue_reason"],
            reg_main_r=dr["main_r"], reg_main_ztv=dr["main_ztv"],
            reg_tv_r=dr["tv_r"], reg_tv_z=dr["tv_z"],
            global_r_all=f"{r_svd:.5f}" if math.isfinite(r_svd) else "",
            global_in_leads=int(ld is not None),
            global_ov_all=ld["ov_all"] if ld else "",
            global_ov_tv=ld["ov_tv"] if ld else "",
            global_r_tv=ld["r_tv"] if ld else "",
            global_z_all=ld["z_all"] if ld else "",
            global_z_tv=ld["z_tv"] if ld else "",
            global_primary=int(ld is not None and float(ld["r_all"]) <= 0.975 and float(ld["z_all"]) >= 4.5 and float(ld["z_tv"]) >= 2.5),
            lineage_180yr=",".join(f"{k}:{v}" for k, v in sorted(lin_by_pair.get(pk, {}).items())),
        ))
    reconcile_rows.sort(key=lambda r: (r["geo"] == "within_site", -r["global_primary"], -r["global_in_leads"], float(r["global_r_all"] or 1.0)))
    write_tsv(args.out_dir / "s64_parked_reconciliation.tsv", reconcile_rows)

    # 5. Component-bridge collective summary
    bridge_rows = []
    for (c1, c2), items in comp_bridge_agg.items():
        items_sorted = sorted(items, key=lambda x: (-float(x["z_tv"]), -float(x["z_all"])))
        top = items_sorted[0]
        n_pri = sum(x["is_primary"] for x in items)
        n_new = sum(1 for x in items if x["bucket"] not in ("04_prior_stage2_audited", "05c_xpanel_diachronic_gt1000yr", "06c_xsite_diachronic_gt1000yr", "07c_withinsite_diachronic_gt1000yr"))
        if n_new == 0 or (len(items) < 2 and n_pri == 0):
            continue
        bridge_rows.append(dict(
            comp_1=c1, comp_2=c2,
            topology=top["topology"],
            xpanel=top["xpanel"],
            involves_study64=max(x["involves_study64"] for x in items),
            n_leads=len(items),
            n_primary=n_pri,
            n_unaudited=n_new,
            best_a=top["a"], best_b=top["b"],
            best_bucket=top["bucket"],
            best_r_all=top["r_all"], best_z_all=top["z_all"], best_z_tv=top["z_tv"],
            km=top["km"], gap_yr=top["gap_yr"],
            panels_a=top["panels_a"], panels_b=top["panels_b"],
            site_a=top["site_a"], site_b=top["site_b"],
            any_lineage=int(any(x["lineage_180yr"] for x in items)),
            any_aadr_rel=int(any(x["aadr_rel"] for x in items)),
        ))
    bridge_rows.sort(key=lambda x: (-x["xpanel"], -x["involves_study64"], -x["n_primary"], -x["n_leads"], -float(x["best_z_tv"])))
    write_tsv(args.out_dir / "component_bridges.tsv", bridge_rows)

    # 6. Cross-panel dual-exact (Y + mt <= 180 yr) autosomal lookup on embedding.npz
    dual_out = []
    if args.dual_xpanel_tsv and args.dual_xpanel_tsv.exists():
        for r in read_tsv(args.dual_xpanel_tsv):
            a, b = (r["a"], r["b"]) if r["a"] < r["b"] else (r["b"], r["a"])
            pk = (a, b)
            in_grid = int(a in gid_idx and b in gid_idx)
            rval = float(r_all_mat[gid_idx[a], gid_idx[b]]) if in_grid else math.nan
            ld = lead_by_pair.get(pk)
            ps2 = prior_s2.get(pk, {})
            dual_out.append(dict(
                a=a, b=b,
                panels_a=r["panels_a"], panels_b=r["panels_b"],
                site_a=r["site_a"], site_b=r["site_b"],
                min_birth_gap_yr=r["min_birth_gap_yr"],
                y_branch=r["y_branch"], mt_branch=r["mt_branch"],
                involves_study64=r.get("involves_study64", ""),
                in_grid=in_grid,
                r_all=f"{rval:.5f}" if math.isfinite(rval) else "",
                in_prescreen_leads=int(ld is not None),
                z_all=ld["z_all"] if ld else "",
                z_tv=ld["z_tv"] if ld else "",
                in_links=int(pk in link_pairs),
                existing_arms=",".join(sorted(arms_by_pair.get(pk, set()))),
                prior_s2_sources=ps2.get("sources", ""),
                prior_s2_cm=ps2.get("cm", ""),
            ))
    write_tsv(args.out_dir / "dual_exact_autosomal.tsv", dual_out)

    print("=== IDENTITY AUDIT SUMMARY ===")
    for k, v in sorted(id_counts.items()):
        print(f"  status={k[0]} xpanel={k[1]} disp={k[2]}: {v}")
    print("\n=== BUILT-IN LINK RECOVERY CALIBRATION ===")
    for row in cal_summary:
        print(f"  {row['group']:10s} n={row['n_links']:4d} med_r={row['median_r_all']} med_z={row['median_z_all']:6s} r<=0.95={row['pct_r_le_095']}% pri={row['pct_primary']}% rel={row['pct_relaxed']}%")
    print("\n=== PRESCREEN LEADS BY TOPOLOGY ===")
    for k, v in sorted(topo_counts.items()):
        print(f"  {k}: {v}")
    print("\n=== PRESCREEN LEADS BY BUCKET (primary / total) ===")
    for b in sorted({b for b, _ in bucket_counts}):
        n1 = bucket_counts[(b, 1)]
        n0 = bucket_counts[(b, 0)]
        print(f"  {b:36s}: primary={n1:5d}  relaxed_only={n0:5d}  total={n1+n0:5d}")
    print(f"\n=== STUDY 64 PARKED DISTANT LEADS RECONCILIATION ({len(reconcile_rows)}) ===")
    print(f"  cross_site total={sum(r['geo']=='cross_site' for r in reconcile_rows)}, global_leads={sum(r['geo']=='cross_site' and r['global_in_leads'] for r in reconcile_rows)}, global_primary={sum(r['geo']=='cross_site' and r['global_primary'] for r in reconcile_rows)}")
    print(f"  within_site total={sum(r['geo']=='within_site' for r in reconcile_rows)}, global_leads={sum(r['geo']=='within_site' and r['global_in_leads'] for r in reconcile_rows)}, global_primary={sum(r['geo']=='within_site' and r['global_primary'] for r in reconcile_rows)}")
    print(f"\nActionable tables: xpanel_s64={len(xpanel_s64)} (pri={sum(x['is_primary'] for x in xpanel_s64)}), "
          f"xpanel_old={len(xpanel_old)} (pri={sum(x['is_primary'] for x in xpanel_old)}), "
          f"xsite_s64={len(xsite_s64)} (pri={sum(x['is_primary'] for x in xsite_s64)}), "
          f"xsite_old={len(xsite_old)} (pri={sum(x['is_primary'] for x in xsite_old)}), "
          f"wsite_s64={len(wsite_s64)} (pri={sum(x['is_primary'] for x in wsite_s64)}), "
          f"wsite_old={len(wsite_old)} (pri={sum(x['is_primary'] for x in wsite_old)}), "
          f"component_bridges={len(bridge_rows)}, dual_exact_xpanel={len(dual_out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
