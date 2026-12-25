#!/usr/bin/env python3
"""Triage Phase 3 (connected x connected cross-component pedigree-to-pedigree bridges)
and compare kin-free reference-basis Nystrom OOF-SVD against naive connected-only SVD.

Reads:
  - partitioned_cohort/ (panel.tsv, panel.jsonl, pedigrees.jsonl)
  - bipartite_prescreen/embedding.npz (kin-free reference-projected r_all & embedding)
  - connected_naive_prescreen/ (embedding.npz, calibration.tsv, identity_audit.tsv)
  - partitioned_lineage_sweep/ (matches.tsv, dual.tsv)
  - optional public AADR v66.p1 .anno file
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict, deque
import csv
import json
import math
from pathlib import Path
import re

import numpy as np

MISSING_TOKENS = frozenset({"", "..", "na", "n/a", "none", "null", "-", "n/a (no relatives detected)"})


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
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    h = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * 6371.0 * math.asin(min(1.0, math.sqrt(h)))


def birth_gap_years(b1: tuple[int, int] | None, b2: tuple[int, int] | None) -> int | None:
    if b1 is None or b2 is None:
        return None
    if b1[1] < b2[0]:
        return b2[0] - b1[1]
    if b2[1] < b1[0]:
        return b1[0] - b2[1]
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
        cols = rd.fieldnames
        c_gid, c_mid = cols[0], cols[1]
        c_loc = next((c for c in cols if c == "Locality"), "")
        c_cty = next((c for c in cols if c == "Political Entity"), "")
        c_lat = next((c for c in cols if c == "Latitude"), "")
        c_lon = next((c for c in cols if c == "Longitude"), "")
        c_fam = next((c for c in cols if c == "Family relations"), "")
        c_udg = next((c for c in cols if "Library type" in c or "UDG" in c), "")
        c_pub = next((c for c in cols if c.startswith("Publication abbreviation")), "")
        for r in rd:
            gid = (r.get(c_gid) or "").strip()
            if gid not in wanted:
                continue
            out[gid] = dict(
                master_id=(r.get(c_mid) or "").strip(),
                locality=(r.get(c_loc) or "").strip() if c_loc else "",
                country=(r.get(c_cty) or "").strip() if c_cty else "",
                lat=(r.get(c_lat) or "").strip() if c_lat else "",
                lon=(r.get(c_lon) or "").strip() if c_lon else "",
                family_relations=(r.get(c_fam) or "").strip() if c_fam else "",
                udg=(r.get(c_udg) or "").strip() if c_udg else "",
                publication=(r.get(c_pub) or "").strip() if c_pub else "",
            )
    return out


def aadr_mentions_pair(ma: dict[str, str], mb: dict[str, str], ida: str, idb: str) -> str:
    toks_a = {ida, ida.split(".")[0]}
    if ma.get("master_id"):
        toks_a.add(ma["master_id"])
    toks_b = {idb, idb.split(".")[0]}
    if mb.get("master_id"):
        toks_b.add(mb["master_id"])
    hits = []
    fa, fb = ma.get("family_relations", ""), mb.get("family_relations", "")
    if fa and fa.lower() not in MISSING_TOKENS:
        for t in toks_b:
            if t and re.search(rf"(?<![A-Za-z0-9_]){re.escape(t)}(?![A-Za-z0-9_])", fa):
                hits.append(f"A->B:{fa[:60]}")
                break
    if fb and fb.lower() not in MISSING_TOKENS:
        for t in toks_a:
            if t and re.search(rf"(?<![A-Za-z0-9_]){re.escape(t)}(?![A-Za-z0-9_])", fb):
                hits.append(f"B->A:{fb[:60]}")
                break
    return " | ".join(hits)


def build_family_graph(panel_jsonl: Path, pedigrees_jsonl: Path):
    people: dict[str, dict] = {}
    link_pairs: set[tuple[str, str]] = set()
    with panel_jsonl.open(encoding="utf-8") as f:
        for ln in f:
            r = json.loads(ln)
            if r.get("kind") == "person":
                people[r["id"]] = r
            elif r.get("kind") == "link":
                link_pairs.add(tuple(sorted((r["a"], r["b"]))))

    births: dict[str, tuple[int, int]] = {}
    prior_arms: dict[tuple[str, str], list[str]] = defaultdict(list)
    holds: set[tuple[str, str]] = set()
    fam_adj: dict[str, set[str]] = {pid: set() for pid in people}

    with pedigrees_jsonl.open(encoding="utf-8") as f:
        for ln in f:
            r = json.loads(ln)
            k = r.get("kind")
            if k == "birth":
                births[r["person"]] = (int(r["early"]), int(r["late"]))
            elif k == "arm":
                a, b = r["a"], r["b"]
                pk = (a, b) if a < b else (b, a)
                ev = r.get("evidence", "")
                if ev == "hold":
                    holds.add(pk)
                prior_arms[pk].append(ev)
                if ev in ("recorded", "parent_child") and a in people and b in people:
                    fam_adj[a].add(b)
                    fam_adj[b].add(a)

    for a, b in link_pairs:
        if a in people and b in people and (a, b) not in holds:
            fam_adj[a].add(b)
            fam_adj[b].add(a)
    for a, b in holds:
        fam_adj.get(a, set()).discard(b)
        fam_adj.get(b, set()).discard(a)

    comp_id_of: dict[str, str] = {}
    comp_members: dict[str, list[str]] = {}
    seen: set[str] = set()
    for pid in sorted(people):
        if pid in seen:
            continue
        q = deque([pid])
        seen.add(pid)
        members = []
        while q:
            u = q.popleft()
            members.append(u)
            for v in fam_adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        members.sort()
        cid = members[0]
        comp_members[cid] = members
        for m in members:
            comp_id_of[m] = cid
    return comp_id_of, comp_members, link_pairs, births, prior_arms, holds, people


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--ref-prescreen-dir", type=Path, required=True)
    ap.add_argument("--naive-prescreen-dir", type=Path, required=True)
    ap.add_argument("--lineage-dir", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    roster_rows = _read_tsv(args.cohort_dir / "panel.tsv")
    roster = {r["genetic_id"]: r for r in roster_rows}
    role_of = {r["genetic_id"]: r.get("cohort_role", "") for r in roster_rows}
    comp_id_of, comp_members, link_pairs, births, prior_arms, prior_holds, people_graph = build_family_graph(
        args.cohort_dir / "panel.jsonl", args.cohort_dir / "pedigrees.jsonl",
    )
    conn_ids = {g for g, rl in role_of.items() if rl == "connected"}
    aadr = load_aadr_meta(args.aadr_anno, conn_ids)

    # Lineage index among connected x connected cross-component pairs
    lin_by_pair: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    lin_comp_pair_y: dict[tuple[str, str], int] = Counter()
    lin_comp_pair_mt: dict[tuple[str, str], int] = Counter()
    for r in _read_tsv(args.lineage_dir / "matches.tsv"):
        a, b = r["a"], r["b"]
        if a not in conn_ids or b not in conn_ids:
            continue
        ca, cb = comp_id_of[a], comp_id_of[b]
        if ca == cb:
            continue
        pk = (a, b) if a < b else (b, a)
        ck = (ca, cb) if ca < cb else (cb, ca)
        lin_by_pair[pk][r["system"]] = r.get("shared", "")
        if r["system"] == "Y":
            lin_comp_pair_y[ck] += 1
        elif r["system"] == "mt":
            lin_comp_pair_mt[ck] += 1

    def pinfo_of(gid: str) -> dict:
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
        tv_guard = (rr.get("tv_only_guard") == "1") or ("minus" in udg.lower())
        is_dmg = ("_d." in gid) or gid.endswith("_d") or (rr.get("master_id", "").endswith("_pmd"))
        return dict(
            panel=panel, panels=set(nets), country=country, site=site,
            lat=lat, lon=lon, udg=udg, tv_guard=tv_guard, is_dmg=is_dmg,
            birth=births.get(gid), comp_id=comp_id_of[gid],
            comp_size=len(comp_members[comp_id_of[gid]]),
            pub=am.get("publication", ""),
        )

    pinfo = {g: pinfo_of(g) for g in conn_ids}

    # Load reference-projected embedding.npz (all 9,240 profiles)
    with np.load(args.ref_prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        ref_gids = [str(x) for x in z["genetic_id"]]
        ref_i = {g: i for i, g in enumerate(ref_gids)}
        ref_emb = np.asarray(z["embedding"], dtype=np.float32)
        ref_r = np.asarray(z["r_all"], dtype=np.float32)
        ref_nc = np.asarray(z["n_called"], dtype=np.int32)

    # Load naive connected-only embedding.npz (2,338 connected profiles)
    with np.load(args.naive_prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        nv_gids = [str(x) for x in z["genetic_id"]]
        nv_i = {g: i for i, g in enumerate(nv_gids)}
        nv_r = np.asarray(z["r_all"], dtype=np.float32)

    # 1. Ablation: compare reference-projected r_all vs naive connected-only r_all on ALL known measured links
    ablation_buckets: dict[str, list[tuple[float, float]]] = defaultdict(list)
    link_ablation_rows = []
    for a, b in sorted(link_pairs):
        if a not in ref_i or b not in ref_i or a not in nv_i or b not in nv_i:
            continue
        rr_val = float(ref_r[ref_i[a], ref_i[b]])
        nv_val = float(nv_r[nv_i[a], nv_i[b]])
        if not (math.isfinite(rr_val) and math.isfinite(nv_val)):
            continue
        csz = pinfo[a]["comp_size"] if a in pinfo else 2
        if csz == 2:
            bkt = "size_2"
        elif csz <= 5:
            bkt = "size_3_5"
        elif csz <= 15:
            bkt = "size_6_15"
        elif csz <= 50:
            bkt = "size_16_50"
        else:
            bkt = "size_51_plus"
        ablation_buckets[bkt].append((rr_val, nv_val))
        ablation_buckets["ALL"].append((rr_val, nv_val))
        link_ablation_rows.append(dict(
            a=a, b=b, comp_id=comp_id_of[a], comp_size=csz,
            panel=pinfo[a]["panel"] if a in pinfo else "",
            r_ref=round(rr_val, 5), r_naive=round(nv_val, 5),
            delta_naive_minus_ref=round(nv_val - rr_val, 5),
        ))

    ablation_summary = []
    for bkt in ("size_2", "size_3_5", "size_6_15", "size_16_50", "size_51_plus", "ALL"):
        vals = ablation_buckets.get(bkt, [])
        if not vals:
            continue
        arr_r = np.array([x[0] for x in vals])
        arr_n = np.array([x[1] for x in vals])
        ablation_summary.append(dict(
            comp_size_bin=bkt,
            n_links=len(vals),
            med_r_ref=round(float(np.median(arr_r)), 5),
            med_r_naive=round(float(np.median(arr_n)), 5),
            med_shift=round(float(np.median(arr_n - arr_r)), 5),
            pct_ref_le_095=round(100.0 * float((arr_r <= 0.95).mean()), 2),
            pct_naive_le_095=round(100.0 * float((arr_n <= 0.95).mean()), 2),
            pct_ref_le_0975=round(100.0 * float((arr_r <= 0.975).mean()), 2),
            pct_naive_le_0975=round(100.0 * float((arr_n <= 0.975).mean()), 2),
        ))
    _write_tsv(
        args.out_dir / "connected_ablation_summary.tsv", ablation_summary,
        ["comp_size_bin", "n_links", "med_r_ref", "med_r_naive", "med_shift",
         "pct_ref_le_095", "pct_naive_le_095", "pct_ref_le_0975", "pct_naive_le_0975"],
    )

    # 2. Compute nearest-30 isolated peer baseline for every connected individual (cancels regional drift!)
    iso_idx = np.array([i for i, g in enumerate(ref_gids) if role_of.get(g) == "isolated"], dtype=np.int64)
    conn_idx = np.array([i for i, g in enumerate(ref_gids) if role_of.get(g) == "connected"], dtype=np.int64)
    emb_iso = ref_emb[iso_idx]
    emb_conn = ref_emb[conn_idx]
    iso_n2 = np.sum(emb_iso * emb_iso, axis=1)
    conn_n2 = np.sum(emb_conn * emb_conn, axis=1)
    conn_base = np.ones(len(conn_idx), dtype=np.float32)
    for s in range(0, len(conn_idx), 256):
        e = min(s + 256, len(conn_idx))
        d2 = conn_n2[s:e, None] + iso_n2[None, :] - 2.0 * (emb_conn[s:e] @ emb_iso.T)
        for loc in range(e - s):
            nn = np.argpartition(d2[loc], 30)[:30]
            rv = ref_r[conn_idx[s + loc], iso_idx[nn]]
            ok = np.isfinite(rv) & (rv > 0.70)
            if ok.any():
                conn_base[s + loc] = float(np.median(rv[ok]))
    base_by_conn = {ref_gids[conn_idx[k]]: float(conn_base[k]) for k in range(len(conn_idx))}

    # 3. Scan ALL connected x connected cross-component pairs on reference-projected r_all
    sub_r = ref_r[np.ix_(conn_idx, conn_idx)]
    sub_nc = ref_nc[conn_idx]
    sub_gids = [ref_gids[i] for i in conn_idx.tolist()]
    sub_cids = [comp_id_of[g] for g in sub_gids]
    sub_base = np.array([base_by_conn[g] for g in sub_gids], dtype=np.float32)
    pair_base = np.sqrt(np.maximum(sub_base[:, None] * sub_base[None, :], 0.50))
    sub_rel = sub_r / pair_base

    # Extract all cross-component pairs with ref r_all <= 0.975 (or r_rel <= 0.968) and both n_called >= 20k
    nc_ok = (sub_nc[:, None] >= 20_000) & (sub_nc[None, :] >= 20_000)
    cand = np.triu(nc_ok & np.isfinite(sub_r) & ((sub_r <= 0.975) | (sub_rel <= 0.968)), k=1)
    ii, jj = np.where(cand)

    xcomp_pairs = []
    comp_pair_groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    counts = Counter()
    for a_pos, b_pos in zip(ii.tolist(), jj.tolist()):
        ca, cb = sub_cids[a_pos], sub_cids[b_pos]
        if ca == cb:
            continue
        ga, gb = sub_gids[a_pos], sub_gids[b_pos]
        if ga > gb:
            ga, gb = gb, ga
            ca, cb = cb, ca
            a_pos, b_pos = b_pos, a_pos
        pk = (ga, gb)
        ck = (ca, cb) if ca < cb else (cb, ca)
        pa, pb = pinfo[ga], pinfo[gb]
        rr_val = float(sub_r[a_pos, b_pos])
        rel_val = float(sub_rel[a_pos, b_pos])
        nv_val = float(nv_r[nv_i[ga], nv_i[gb]]) if (ga in nv_i and gb in nv_i) else float("nan")
        km = haversine_km(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        gap = birth_gap_years(pa["birth"], pb["birth"])
        cross_panel = int(pa["panels"].isdisjoint(pb["panels"]))
        same_site = int(
            (_norm_site(pa["site"]) != "" and _norm_site(pa["site"]) == _norm_site(pb["site"]))
            or (km is not None and km <= 5.0)
        )
        p_arms = sorted(set(prior_arms.get(pk, ())))
        aadr_note = aadr_mentions_pair(aadr.get(ga, {}), aadr.get(gb, {}), ga, gb)
        lin = lin_by_pair.get(pk, {})
        dmg_any = int(pa["is_dmg"] or pb["is_dmg"])
        tv_any = int(pa["tv_guard"] or pb["tv_guard"])

        if pk in prior_holds:
            bucket = "prior_hold"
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

        counts[bucket] += 1
        rec = dict(
            a=ga, b=gb, comp_a=ca, size_a=pa["comp_size"], comp_b=cb, size_b=pb["comp_size"],
            bucket=bucket, cross_panel=cross_panel, same_site=same_site,
            r_ref=round(rr_val, 5), r_rel=round(rel_val, 5),
            r_naive="" if not math.isfinite(nv_val) else round(nv_val, 5),
            naive_shift="" if not math.isfinite(nv_val) else round(nv_val - rr_val, 5),
            snps_a=int(sub_nc[a_pos]), snps_b=int(sub_nc[b_pos]),
            prior_arms=",".join(p_arms),
            panel_a=pa["panel"], panel_b=pb["panel"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km="" if km is None else round(km, 1),
            gap_years="" if gap is None else gap,
            exact_y=lin.get("Y", ""), exact_mt=lin.get("mt", ""),
            tv_guard=tv_any, aadr_family_hit=aadr_note,
            pub_a=pa["pub"], pub_b=pb["pub"],
        )
        xcomp_pairs.append(rec)
        comp_pair_groups[ck].append(rec)

    # Component-pair summary table
    comp_bridges = []
    for ck, grp in comp_pair_groups.items():
        grp.sort(key=lambda x: (x["r_rel"], x["r_ref"]))
        best = grp[0]
        comp_bridges.append(dict(
            comp_1=ck[0], size_1=len(comp_members[ck[0]]),
            comp_2=ck[1], size_2=len(comp_members[ck[1]]),
            n_pair_hits=len(grp),
            best_a=best["a"], best_b=best["b"],
            bucket=best["bucket"], cross_panel=best["cross_panel"], same_site=best["same_site"],
            best_r_ref=best["r_ref"], best_r_rel=best["r_rel"], best_r_naive=best["r_naive"],
            best_naive_shift=best["naive_shift"],
            panel_a=best["panel_a"], panel_b=best["panel_b"],
            site_a=best["site_a"], site_b=best["site_b"],
            km=best["km"], gap_years=best["gap_years"],
            comp_exact_y=lin_comp_pair_y.get(ck, 0),
            comp_exact_mt=lin_comp_pair_mt.get(ck, 0),
            any_prior_arm=int(any(g["prior_arms"] for g in grp)),
            aadr_family_hit=best["aadr_family_hit"],
        ))

    comp_bridges.sort(key=lambda x: (x["best_r_rel"], x["best_r_ref"]))
    _write_tsv(
        args.out_dir / "connected_xcomp_pairs.tsv", xcomp_pairs,
        ["a", "b", "comp_a", "size_a", "comp_b", "size_b", "bucket", "cross_panel", "same_site",
         "r_ref", "r_rel", "r_naive", "naive_shift", "snps_a", "snps_b", "prior_arms",
         "panel_a", "panel_b", "country_a", "country_b", "site_a", "site_b", "km", "gap_years",
         "exact_y", "exact_mt", "tv_guard", "aadr_family_hit", "pub_a", "pub_b"],
    )
    _write_tsv(
        args.out_dir / "connected_comp_bridges.tsv", comp_bridges,
        ["comp_1", "size_1", "comp_2", "size_2", "n_pair_hits", "best_a", "best_b",
         "bucket", "cross_panel", "same_site", "best_r_ref", "best_r_rel", "best_r_naive",
         "best_naive_shift", "panel_a", "panel_b", "site_a", "site_b", "km", "gap_years",
         "comp_exact_y", "comp_exact_mt", "any_prior_arm", "aadr_family_hit"],
    )

    print("=== ABLATION: REFERENCE-PROJECTION vs NAIVE CONNECTED-ONLY ON KNOWN LINKS ===")
    for row in ablation_summary:
        print(f"  {row['comp_size_bin']:12s} (n={row['n_links']:4d}) | med r_ref={row['med_r_ref']:.4f} vs r_naive={row['med_r_naive']:.4f} (shift={row['med_shift']:+.4f}) | <=0.95: {row['pct_ref_le_095']:5.1f}% vs {row['pct_naive_le_095']:5.1f}% | <=0.975: {row['pct_ref_le_0975']:5.1f}% vs {row['pct_naive_le_0975']:5.1f}%")

    print("\n=== CROSS-COMPONENT PAIR BUCKETS ===")
    for b, c in counts.most_common():
        print(f"  {b:32s}: {c}")
    print(f"Total unique component pairs triggered: {len(comp_bridges)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
