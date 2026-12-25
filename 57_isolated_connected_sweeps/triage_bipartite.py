#!/usr/bin/env python3
"""Triage Phase 2 (isolated x connected) bipartite OOF-SVD, duplicate guard,
uniparental lineage attachment, and orphan-to-component collective matching.

Reads:
  - partitioned_cohort/ (panel.tsv, panel.jsonl, pedigrees.jsonl)
  - bipartite_prescreen/ (identity_audit.tsv, prescreen_leads.tsv, embedding.npz)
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
        c_gid = cols[0]
        c_mid = cols[1] if len(cols) > 1 else cols[0]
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


def build_family_components(panel_jsonl: Path, pedigrees_jsonl: Path) -> tuple[dict[str, str], dict[str, list[str]], dict[str, tuple[int, int]], dict[tuple[str, str], list[str]], set[tuple[str, str]], dict[str, dict]]:
    people: dict[str, dict] = {}
    links: list[dict] = []
    with panel_jsonl.open(encoding="utf-8") as f:
        for ln in f:
            r = json.loads(ln)
            if r.get("kind") == "person":
                people[r["id"]] = r
            elif r.get("kind") == "link":
                links.append(r)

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

    for lk in links:
        a, b = lk["a"], lk["b"]
        pk = (a, b) if a < b else (b, a)
        if a in people and b in people and pk not in holds:
            fam_adj[a].add(b)
            fam_adj[b].add(a)

    # Remove held edges if any were added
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
    return comp_id_of, comp_members, births, prior_arms, holds, people


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--lineage-dir", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    roster_rows = _read_tsv(args.cohort_dir / "panel.tsv")
    roster = {r["genetic_id"]: r for r in roster_rows}
    role_of = {r["genetic_id"]: r.get("cohort_role", "") for r in roster_rows}
    wanted_ids = set(roster)

    comp_id_of, comp_members, births, prior_arms, prior_holds, people_graph = build_family_components(
        args.cohort_dir / "panel.jsonl", args.cohort_dir / "pedigrees.jsonl",
    )
    aadr = load_aadr_meta(args.aadr_anno, wanted_ids)

    # Lineage index
    lin_by_pair: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    for r in _read_tsv(args.lineage_dir / "matches.tsv"):
        pk = tuple(sorted((r["a"], r["b"])))
        lin_by_pair[pk][r["system"]] = r.get("shared", "")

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
        tv_guard = (rr.get("tv_only_guard") == "1") or ("minus" in udg.lower())
        is_dmg = ("_d." in gid) or gid.endswith("_d") or (rr.get("master_id", "").endswith("_pmd"))
        b = births.get(gid)
        return dict(
            panel=panel, panels=set(nets), country=country, site=site,
            lat=lat, lon=lon, udg=udg, tv_guard=tv_guard, is_dmg=is_dmg,
            birth=b, role=role_of.get(gid, ""), comp_id=comp_id_of[gid],
            comp_size=len(comp_members[comp_id_of[gid]]),
            pub=am.get("publication", ""),
        )

    pinfo = {gid: person_info(gid) for gid in wanted_ids}

    # 1. Bipartite identity audit (isolated x connected duplicate flags)
    id_rows = _read_tsv(args.prescreen_dir / "identity_audit.tsv")
    bip_dups = []
    for r in id_rows:
        a, b = r["a"], r["b"]
        if role_of.get(a) == role_of.get(b):
            continue
        iso_id, conn_id = (a, b) if role_of.get(a) == "isolated" else (b, a)
        pk = (a, b) if a < b else (b, a)
        pi, pc = pinfo[iso_id], pinfo[conn_id]
        km = haversine_km(pi["lat"], pi["lon"], pc["lat"], pc["lon"])
        gap = birth_gap_years(pi["birth"], pc["birth"])
        bip_dups.append(dict(
            **r, iso_id=iso_id, conn_id=conn_id, comp_id=pc["comp_id"], comp_size=pc["comp_size"],
            prior_hold=int(pk in prior_holds),
            cross_panel=int(pi["panels"].isdisjoint(pc["panels"])),
            panel_iso=pi["panel"], panel_conn=pc["panel"],
            site_iso=pi["site"], site_conn=pc["site"],
            km="" if km is None else round(km, 1),
            gap_years="" if gap is None else gap,
            aadr_family_hit=aadr_mentions_pair(aadr.get(iso_id, {}), aadr.get(conn_id, {}), iso_id, conn_id),
        ))
    _write_tsv(
        args.out_dir / "bipartite_identity_audit.tsv", bip_dups,
        ["iso_id", "conn_id", "comp_id", "comp_size", "status", "observed_chroms", "n_le65",
         "min_ratio", "median_ratio", "max_ratio", "prior_hold", "cross_panel",
         "panel_iso", "panel_conn", "site_iso", "site_conn", "km", "gap_years", "aadr_family_hit"],
    )

    # 2. Pairwise bipartite prescreen leads + orphan-to-component grouping
    dup_status = {(r["a"], r["b"]): r["status"] for r in id_rows}
    leads = _read_tsv(args.prescreen_dir / "prescreen_leads.tsv")
    triaged = []
    orphan_comp_leads: dict[tuple[str, str], list[dict]] = defaultdict(list)
    counts = Counter()

    for r in leads:
        a, b = r["a"], r["b"]
        if role_of.get(a) == role_of.get(b):
            continue
        iso_id, conn_id = (a, b) if role_of.get(a) == "isolated" else (b, a)
        pk = (a, b) if a < b else (b, a)
        pi, pc = pinfo[iso_id], pinfo[conn_id]
        r_all, r_tv = float(r["r_all"]), float(r["r_tv"])
        z_all, z_tv = float(r["z_all"]), float(r["z_tv"])
        tier = "primary" if (r_all <= 0.975 and z_all >= 4.5 and z_tv >= 2.5) else "relaxed"
        cross_panel = int(pi["panels"].isdisjoint(pc["panels"]))
        km = haversine_km(pi["lat"], pi["lon"], pc["lat"], pc["lon"])
        same_site = int(
            (_norm_site(pi["site"]) != "" and _norm_site(pi["site"]) == _norm_site(pc["site"]))
            or (km is not None and km <= 5.0)
        )
        gap = birth_gap_years(pi["birth"], pc["birth"])
        aadr_note = aadr_mentions_pair(aadr.get(iso_id, {}), aadr.get(conn_id, {}), iso_id, conn_id)
        lin = lin_by_pair.get(pk, {})
        dstat = dup_status.get(pk, "")
        dmg_any = int(pi["is_dmg"] or pc["is_dmg"])
        tv_any = int(pi["tv_guard"] or pc["tv_guard"])
        p_arms = sorted(set(prior_arms.get(pk, ())))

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
        rec = dict(
            iso_id=iso_id, conn_id=conn_id, comp_id=pc["comp_id"], comp_size=pc["comp_size"],
            tier=tier, bucket=bucket, cross_panel=cross_panel, same_site=same_site,
            ov_all=r["ov_all"], ov_tv=r["ov_tv"],
            r_all=r["r_all"], r_tv=r["r_tv"], z_all=r["z_all"], z_tv=r["z_tv"],
            dup_status=dstat, prior_hold=int(pk in prior_holds), prior_arms=",".join(p_arms),
            panel_iso=pi["panel"], panel_conn=pc["panel"],
            country_iso=pi["country"], country_conn=pc["country"],
            site_iso=pi["site"], site_conn=pc["site"],
            km="" if km is None else round(km, 1),
            gap_years="" if gap is None else gap,
            exact_y=lin.get("Y", ""), exact_mt=lin.get("mt", ""),
            dmg_flag=dmg_any, tv_guard=tv_any, aadr_family_hit=aadr_note,
            pub_iso=pi["pub"], pub_conn=pc["pub"],
        )
        triaged.append(rec)
        orphan_comp_leads[(iso_id, pc["comp_id"])].append(rec)

    # Annotate pairwise leads with multi-member component hit counts
    for rec in triaged:
        grp = orphan_comp_leads[(rec["iso_id"], rec["comp_id"])]
        rec["comp_hits_total"] = len(grp)
        rec["comp_hits_primary"] = sum(1 for g in grp if g["tier"] == "primary")

    triaged.sort(key=lambda x: (x["tier"] != "primary", x["bucket"], -x["comp_hits_primary"], float(x["r_all"])))
    _write_tsv(
        args.out_dir / "bipartite_leads_triaged.tsv", triaged,
        ["iso_id", "conn_id", "comp_id", "comp_size", "comp_hits_primary", "comp_hits_total",
         "tier", "bucket", "cross_panel", "same_site",
         "ov_all", "ov_tv", "r_all", "r_tv", "z_all", "z_tv",
         "dup_status", "prior_hold", "prior_arms",
         "panel_iso", "panel_conn", "country_iso", "country_conn",
         "site_iso", "site_conn", "km", "gap_years",
         "exact_y", "exact_mt", "dmg_flag", "tv_guard", "aadr_family_hit", "pub_iso", "pub_conn"],
    )

    # 3. Peer-normalized orphan-to-component collective attachment scan from embedding.npz
    with np.load(args.prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        gids = [str(x) for x in z["genetic_id"]]
        gid_i = {g: i for i, g in enumerate(gids)}
        emb = np.asarray(z["embedding"], dtype=np.float32)
        r_mat = np.asarray(z["r_all"], dtype=np.float32)
        n_called = np.asarray(z["n_called"], dtype=np.int32)

    iso_indices = np.array([i for i, g in enumerate(gids) if role_of.get(g) == "isolated"], dtype=np.int64)
    emb_iso = emb[iso_indices]
    # Compute nearest-30 isolated peer baseline median r_all for every isolated individual (chunked BLAS)
    iso_base = np.ones(len(iso_indices), dtype=np.float32)
    iso_norm2 = np.sum(emb_iso * emb_iso, axis=1)
    chunk = 512
    for s in range(0, len(iso_indices), chunk):
        e = min(s + chunk, len(iso_indices))
        d2 = iso_norm2[s:e, None] + iso_norm2[None, :] - 2.0 * (emb_iso[s:e] @ emb_iso.T)
        for loc in range(e - s):
            gi = s + loc
            d2[loc, gi] = np.inf
            nn = np.argpartition(d2[loc], 30)[:30]
            rv = r_mat[iso_indices[gi], iso_indices[nn]]
            ok = np.isfinite(rv) & (rv > 0.70)
            if ok.any():
                iso_base[gi] = float(np.median(rv[ok]))
    base_by_iso = {gids[iso_indices[k]]: float(iso_base[k]) for k in range(len(iso_indices))}

    # Pre-index non-singleton components (size >= 2)
    multi_comps = {cid: [m for m in ms if m in gid_i] for cid, ms in comp_members.items() if len(ms) >= 2}
    comp_idx_arrays = {cid: np.array([gid_i[m] for m in ms], dtype=np.int64) for cid, ms in multi_comps.items() if len(ms) >= 2}

    # Build lineage count per (iso, comp)
    lin_comp_y: dict[tuple[str, str], set[str]] = defaultdict(set)
    lin_comp_mt: dict[tuple[str, str], set[str]] = defaultdict(set)
    for (a, b), syms in lin_by_pair.items():
        if role_of.get(a) == role_of.get(b):
            continue
        iso_id, conn_id = (a, b) if role_of.get(a) == "isolated" else (b, a)
        cid = comp_id_of[conn_id]
        if "Y" in syms:
            lin_comp_y[(iso_id, cid)].add(conn_id)
        if "mt" in syms:
            lin_comp_mt[(iso_id, cid)].add(conn_id)

    # Scan all (iso, comp) where >= 2 members have r_rel <= 0.982 OR best_r_rel <= 0.965
    collective_rows = []
    for k, i_idx in enumerate(iso_indices.tolist()):
        iso_id = gids[i_idx]
        if n_called[i_idx] < 40_000:
            continue
        pi = pinfo[iso_id]
        if pi["is_dmg"]:
            continue
        bx = base_by_iso[iso_id]
        row_r = r_mat[i_idx]
        for cid, c_idx in comp_idx_arrays.items():
            rv = row_r[c_idx]
            ok = np.isfinite(rv) & (n_called[c_idx] >= 40_000)
            if int(ok.sum()) < 2:
                continue
            r_ok = rv[ok]
            rel_ok = r_ok / max(bx, 0.70)
            order = np.argsort(rel_ok)
            best_rel = float(rel_ok[order[0]])
            sec_rel = float(rel_ok[order[1]])
            n_le975 = int((rel_ok <= 0.975).sum())
            n_le982 = int((rel_ok <= 0.982).sum())
            if not (n_le982 >= 2 or best_rel <= 0.960):
                continue
            # Require at least one plausible date overlap (gap <= 300 yr) with best member
            ok_pos = np.flatnonzero(ok)
            best_member = gids[int(c_idx[ok_pos[order[0]]])]
            sec_member = gids[int(c_idx[ok_pos[order[1]]])]
            p_best = pinfo[best_member]
            gap = birth_gap_years(pi["birth"], p_best["birth"])
            if gap is not None and gap > 300:
                continue
            km = haversine_km(pi["lat"], pi["lon"], p_best["lat"], p_best["lon"])
            top3 = rel_ok[order[: min(3, len(order))]]
            mean_top3_def = float(np.mean(np.maximum(0.0, 1.0 - top3)))
            grp = orphan_comp_leads.get((iso_id, cid), [])
            n_prim = sum(1 for g in grp if g["tier"] == "primary")
            n_rel_ld = len(grp)
            any_prior_arm = any(g["prior_arms"] for g in grp) or any(
                tuple(sorted((iso_id, gids[int(c_idx[m])]))) in prior_arms for m in ok_pos
            )
            cross_panel = int(pi["panels"].isdisjoint(p_best["panels"]))
            same_site = int(
                (_norm_site(pi["site"]) != "" and _norm_site(pi["site"]) == _norm_site(p_best["site"]))
                or (km is not None and km <= 5.0)
            )
            collective_rows.append(dict(
                iso_id=iso_id, comp_id=cid, comp_size=len(comp_members[cid]),
                best_member=best_member, second_member=sec_member,
                iso_peer_base=round(bx, 4),
                best_r=round(float(r_ok[order[0]]), 5), best_r_rel=round(best_rel, 5),
                second_r=round(float(r_ok[order[1]]), 5), second_r_rel=round(sec_rel, 5),
                n_rel_le975=n_le975, n_rel_le982=n_le982,
                mean_top3_deficit=round(mean_top3_def, 5),
                n_primary_leads=n_prim, n_prescreen_leads=n_rel_ld,
                subthreshold_collective=int(n_prim == 0 and n_le982 >= 2),
                any_prior_arm=int(any_prior_arm),
                cross_panel=cross_panel, same_site=same_site,
                panel_iso=pi["panel"], panel_comp=p_best["panel"],
                country_iso=pi["country"], country_comp=p_best["country"],
                site_iso=pi["site"], site_comp=p_best["site"],
                km="" if km is None else round(km, 1),
                gap_years="" if gap is None else gap,
                n_exact_y_comp=len(lin_comp_y.get((iso_id, cid), ())),
                n_exact_mt_comp=len(lin_comp_mt.get((iso_id, cid), ())),
                tv_guard=int(pi["tv_guard"] or p_best["tv_guard"]),
            ))

    collective_rows.sort(key=lambda x: (-x["mean_top3_deficit"], x["best_r_rel"]))
    _write_tsv(
        args.out_dir / "bipartite_collective_attachments.tsv", collective_rows,
        ["iso_id", "comp_id", "comp_size", "best_member", "second_member",
         "iso_peer_base", "best_r", "best_r_rel", "second_r", "second_r_rel",
         "n_rel_le975", "n_rel_le982", "mean_top3_deficit",
         "n_primary_leads", "n_prescreen_leads", "subthreshold_collective", "any_prior_arm",
         "cross_panel", "same_site", "panel_iso", "panel_comp",
         "country_iso", "country_comp", "site_iso", "site_comp", "km", "gap_years",
         "n_exact_y_comp", "n_exact_mt_comp", "tv_guard"],
    )

    print("=== BIPARTITE IDENTITY AUDIT ===")
    print(f"  Total isolated x connected dup flags: {len(bip_dups)} (prior_hold={sum(r['prior_hold'] for r in bip_dups)}, cross_panel={sum(r['cross_panel'] for r in bip_dups)})")
    for r in bip_dups[:20]:
        print(f"    {r['iso_id']} x {r['conn_id']} (comp={r['comp_id']}[{r['comp_size']}]) | {r['status']} med={r['median_ratio']} chrs={r['n_le65']}/{r['observed_chroms']} xpanel={r['cross_panel']} {r['panel_iso']}/{r['site_iso'][:18]} x {r['panel_conn']}/{r['site_conn'][:18]}")

    print("\n=== BIPARTITE PAIRWISE LEADS SUMMARY ===")
    for (tier, bucket), cnt in sorted(counts.items()):
        print(f"  {tier:8s} {bucket:30s}: {cnt}")

    print(f"\n=== COLLECTIVE ORPHAN-TO-COMPONENT ATTACHMENTS: {len(collective_rows)} total ===")
    sub_coll = [r for r in collective_rows if r["subthreshold_collective"] == 1 and r["any_prior_arm"] == 0]
    print(f"  Sub-threshold collective (0 primary leads, >=2 members r_rel<=0.982, no prior arm): {len(sub_coll)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
