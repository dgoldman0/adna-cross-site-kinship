#!/usr/bin/env python3
"""Exact uniform-mask overlap, calibrated all-SNP Z, and local-peer transversion
scoring for Phase 3 (connected x connected cross-component bridges).

Reads the packed partitioned cohort bundle, the reference-projected embedding.npz
and calibration.tsv from prescreen_global.py, the naive connected-only embedding.npz,
and the partitioned lineage sweep, and writes:
  - connected_xcomp_exact.tsv
  - connected_comp_bridges_exact.tsv

Requires genetic-network-discovery/tools/experimental on PYTHONPATH for
prescreen_global's packed-bundle loader and GEMM mismatch accumulator.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import math
from pathlib import Path

import numpy as np

import prescreen_global as pg
import triage_connected as tc


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--ref-prescreen-dir", type=Path, required=True)
    ap.add_argument("--naive-prescreen-dir", type=Path, required=True)
    ap.add_argument("--lineage-dir", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--min-ov-all", type=int, default=20_000)
    ap.add_argument("--min-ov-tv", type=int, default=4_000)
    ap.add_argument("--max-r-ref", type=float, default=0.985)
    ap.add_argument("--min-z-all", type=float, default=4.5)
    ap.add_argument("--min-z-lineage", type=float, default=3.5)
    args = ap.parse_args()

    rows, smap, G, _, _ = pg.load_packed_bundle(
        args.cohort_dir, het_policy="pseudo-haploid", seed=2042,
        exclude_regions=True, primary_only=True,
    )
    gids = [r["genetic_id"] for r in rows]

    bundles = sorted({r["source_bundle"] for r in rows})
    uniform_mask = np.ones(G.shape[1], dtype=bool)
    for bname in bundles:
        b_idx = [i for i, r in enumerate(rows) if r["source_bundle"] == bname]
        uniform_mask &= (G[b_idx] != 2).any(axis=0)
    G_u = G[:, uniform_mask]
    tv_u = smap.tv[uniform_mask]

    conn_idx = np.array([i for i, r in enumerate(rows) if r["cohort_role"] == "connected"], dtype=np.int64)
    iso_idx = np.array([i for i, r in enumerate(rows) if r["cohort_role"] == "isolated"], dtype=np.int64)
    conn_gids = [gids[i] for i in conn_idx.tolist()]
    n_c = len(conn_gids)
    c_pos = {g: k for k, g in enumerate(conn_gids)}

    G_c = G_u[conn_idx]
    ov_all, d_all = pg._accumulate_gemm_block(G_c, G_c, chunk=16384)
    tv_cols = np.flatnonzero(tv_u)
    ov_tv, d_tv = pg._accumulate_gemm_block(G_c[:, tv_cols], G_c[:, tv_cols], chunk=16384)

    with np.load(args.ref_prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        ref_gids = [str(x) for x in z["genetic_id"]]
        if ref_gids != gids:
            raise ValueError("Reference embedding.npz genetic_id order does not match cohort bundle")
        ref_r_all = np.asarray(z["r_all"], dtype=np.float32)
        ref_emb = np.asarray(z["embedding"], dtype=np.float32)

    with np.load(args.naive_prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        nv_gids = [str(x) for x in z["genetic_id"]]
        nv_pos = {g: i for i, g in enumerate(nv_gids)}
        nv_r_all = np.asarray(z["r_all"], dtype=np.float32)

    cal: dict[str, tuple[float, float]] = {}
    with (args.ref_prescreen_dir / "calibration.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cal[r["mode"]] = (float(r["med_z"]), float(r["mad_scale"]))
    med_all, mad_all = cal["all"]

    r_ref = ref_r_all[np.ix_(conn_idx, conn_idx)]
    with np.errstate(divide="ignore", invalid="ignore"):
        tot_e = np.where((r_ref > 0) & np.isfinite(r_ref), d_all / r_ref, np.nan)
        p_exp = np.where(ov_all > 0, np.clip(tot_e / ov_all, 0.01, 0.499), 0.25)
        sd_bin = np.sqrt(np.maximum(tot_e * (1.0 - p_exp), 1.0))
        z_raw = (tot_e - d_all) / sd_bin
        z_all = ((z_raw - med_all) / max(mad_all, 1.0)).astype(np.float32)

    comp_id_of, comp_members, _, births, prior_arms, prior_holds, people_graph = tc.build_family_graph(
        args.cohort_dir / "panel.jsonl", args.cohort_dir / "pedigrees.jsonl",
    )
    aadr = tc.load_aadr_meta(args.aadr_anno, set(conn_gids))

    emb_iso = ref_emb[iso_idx]
    emb_conn = ref_emb[conn_idx]
    iso_n2 = np.sum(emb_iso * emb_iso, axis=1)
    conn_n2 = np.sum(emb_conn * emb_conn, axis=1)
    conn_nn_iso = np.zeros((n_c, 30), dtype=np.int64)
    conn_base_all = np.ones(n_c, dtype=np.float32)
    for s in range(0, n_c, 256):
        e = min(s + 256, n_c)
        d2 = conn_n2[s:e, None] + iso_n2[None, :] - 2.0 * (emb_conn[s:e] @ emb_iso.T)
        for loc in range(e - s):
            nn = np.argpartition(d2[loc], 30)[:30]
            conn_nn_iso[s + loc] = iso_idx[nn]
            rv = ref_r_all[conn_idx[s + loc], iso_idx[nn]]
            ok = np.isfinite(rv) & (rv > 0.70)
            if ok.any():
                conn_base_all[s + loc] = float(np.median(rv[ok]))

    G_iso_tv = G_u[iso_idx][:, tv_cols]
    G_c_tv = G_c[:, tv_cols]
    iso_pos_map = {int(orig): pos for pos, orig in enumerate(iso_idx.tolist())}

    lin_by_pair: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    lin_comp_y: Counter[tuple[str, str]] = Counter()
    lin_comp_mt: Counter[tuple[str, str]] = Counter()
    with (args.lineage_dir / "matches.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a, b = r["a"], r["b"]
            if a in c_pos and b in c_pos and comp_id_of[a] != comp_id_of[b]:
                pk = (a, b) if a < b else (b, a)
                ck = tuple(sorted((comp_id_of[a], comp_id_of[b])))
                lin_by_pair[pk][r["system"]] = r.get("shared", "")
                if r["system"] == "Y":
                    lin_comp_y[ck] += 1
                elif r["system"] == "mt":
                    lin_comp_mt[ck] += 1

    roster = {r["genetic_id"]: r for r in rows}

    def pinfo_of(gid: str) -> dict:
        rr = roster[gid]
        am = aadr.get(gid, {})
        pg_row = people_graph.get(gid, {})
        nets = pg_row.get("source_networks") or ([rr["owning_panel"]] if rr.get("owning_panel") else [])
        panel = ",".join(sorted(set(nets))) if nets else rr.get("owning_panel", "")
        country = rr.get("country") or am.get("country") or ""
        site = rr.get("site") or am.get("locality") or ""
        lat = tc._to_float(rr.get("lat"))
        if lat is None:
            lat = tc._to_float(am.get("lat"))
        lon = tc._to_float(rr.get("lon"))
        if lon is None:
            lon = tc._to_float(am.get("lon"))
        udg = rr.get("udg") or am.get("udg") or ""
        tv_guard = (rr.get("tv_only_guard") == "1") or ("minus" in udg.lower())
        is_dmg = ("_d." in gid) or gid.endswith("_d") or (rr.get("master_id", "").endswith("_pmd"))
        return dict(
            panel=panel, panels=set(nets), country=country, site=site, lat=lat, lon=lon,
            udg=udg, tv_guard=tv_guard, is_dmg=is_dmg, birth=births.get(gid),
            comp_id=comp_id_of[gid], comp_size=len(comp_members[comp_id_of[gid]]),
            pub=am.get("publication", ""),
        )

    pinfo = {g: pinfo_of(g) for g in conn_gids}
    cids_arr = np.array([comp_id_of[g] for g in conn_gids])
    triu = np.triu(cids_arr[:, None] != cids_arr[None, :], k=1)

    pair_base = np.sqrt(np.maximum(conn_base_all[:, None] * conn_base_all[None, :], 0.50))
    r_rel = r_ref / pair_base

    mask_a = (
        triu
        & (ov_all >= args.min_ov_all)
        & (ov_tv >= args.min_ov_tv)
        & (r_ref <= args.max_r_ref)
        & (z_all >= args.min_z_all)
    )
    ia, ja = np.where(mask_a)
    cand_set = set(zip(ia.tolist(), ja.tolist()))
    for (a, b) in lin_by_pair:
        i, j = c_pos[a], c_pos[b]
        if i > j:
            i, j = j, i
        if ov_all[i, j] >= args.min_ov_all and ov_tv[i, j] >= args.min_ov_tv and z_all[i, j] >= args.min_z_lineage:
            cand_set.add((i, j))

    cand_inds = sorted({i for i, _ in cand_set} | {j for _, j in cand_set})
    tv_peer_med: dict[int, float] = {}
    for ci in cand_inds:
        g_row = G_c_tv[ci]
        nns = [iso_pos_map[int(x)] for x in conn_nn_iso[ci]]
        sub = G_iso_tv[nns]
        ok = (g_row[None, :] != 2) & (sub != 2)
        ov_n = ok.sum(axis=1)
        mm_n = (ok & (g_row[None, :] != sub)).sum(axis=1)
        good = ov_n >= 1000
        tv_peer_med[ci] = float(np.median(mm_n[good] / ov_n[good])) if good.any() else 0.25

    rows_out = []
    comp_groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for i, j in sorted(cand_set):
        ga, gb = conn_gids[i], conn_gids[j]
        if ga > gb:
            ga, gb = gb, ga
            i, j = j, i
        pk = (ga, gb)
        pa, pb = pinfo[ga], pinfo[gb]
        ck = tuple(sorted((pa["comp_id"], pb["comp_id"])))
        rr = float(r_ref[i, j])
        rl = float(r_rel[i, j])
        za = float(z_all[i, j])
        ova = int(ov_all[i, j])
        ovt = int(ov_tv[i, j])
        p0_tv = float(d_tv[i, j]) / max(ovt, 1)
        exp_tv = 0.5 * (tv_peer_med[i] + tv_peer_med[j])
        r_tv_loc = p0_tv / max(exp_tv, 1e-6)
        sd_tv = math.sqrt(max(exp_tv * (1.0 - exp_tv) / max(ovt, 1), 1e-12))
        z_tv_loc = (exp_tv - p0_tv) / sd_tv

        nv = float(nv_r_all[nv_pos[ga], nv_pos[gb]]) if (ga in nv_pos and gb in nv_pos) else float("nan")
        km = tc.haversine_km(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        gap = tc.birth_gap_years(pa["birth"], pb["birth"])
        xpan = int(pa["panels"].isdisjoint(pb["panels"]))
        same_site = int(
            (tc._norm_site(pa["site"]) != "" and tc._norm_site(pa["site"]) == tc._norm_site(pb["site"]))
            or (km is not None and km <= 5.0)
        )
        p_arms = sorted(set(prior_arms.get(pk, ())))
        aadr_note = tc.aadr_mentions_pair(aadr.get(ga, {}), aadr.get(gb, {}), ga, gb)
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
        elif xpan:
            bucket = "novel_cross_panel"
        elif same_site:
            bucket = "novel_within_panel_same_site"
        else:
            bucket = "novel_within_panel_diff_site"

        rec = dict(
            a=ga, b=gb, comp_a=pa["comp_id"], size_a=pa["comp_size"], comp_b=pb["comp_id"], size_b=pb["comp_size"],
            bucket=bucket, cross_panel=xpan, same_site=same_site,
            ov_all=ova, ov_tv=ovt, r_ref=round(rr, 5), r_rel=round(rl, 5), z_all=round(za, 2),
            r_tv_loc=round(r_tv_loc, 5), z_tv_loc=round(z_tv_loc, 2),
            r_naive="" if not math.isfinite(nv) else round(nv, 5),
            naive_shift="" if not math.isfinite(nv) else round(nv - rr, 5),
            prior_arms=",".join(p_arms), panel_a=pa["panel"], panel_b=pb["panel"],
            country_a=pa["country"], country_b=pb["country"], site_a=pa["site"], site_b=pb["site"],
            km="" if km is None else round(km, 1), gap_years="" if gap is None else gap,
            exact_y=lin.get("Y", ""), exact_mt=lin.get("mt", ""),
            tv_guard=tv_any, aadr_family_hit=aadr_note, pub_a=pa["pub"], pub_b=pb["pub"],
        )
        rows_out.append(rec)
        comp_groups[ck].append(rec)

    pair_fields = [
        "a", "b", "comp_a", "size_a", "comp_b", "size_b", "bucket", "cross_panel", "same_site",
        "ov_all", "ov_tv", "r_ref", "r_rel", "z_all", "r_tv_loc", "z_tv_loc", "r_naive", "naive_shift",
        "prior_arms", "panel_a", "panel_b", "country_a", "country_b", "site_a", "site_b", "km", "gap_years",
        "exact_y", "exact_mt", "tv_guard", "aadr_family_hit", "pub_a", "pub_b",
    ]
    tc._write_tsv(args.out_dir / "connected_xcomp_exact.tsv", rows_out, pair_fields)

    cb_rows = []
    for ck, grp in comp_groups.items():
        act = [g for g in grp if g["bucket"] not in ("prior_hold", "damage_restricted", "prior_pedigree_arm", "diachronic_gt500yr")]
        if not act:
            continue
        act.sort(key=lambda x: (-x["z_all"], x["r_ref"]))
        best = act[0]
        cb_rows.append(dict(
            comp_1=ck[0], size_1=len(comp_members[ck[0]]), comp_2=ck[1], size_2=len(comp_members[ck[1]]),
            n_pairs=len(act), n_tv25=sum(1 for g in act if g["z_tv_loc"] >= 2.5),
            best_a=best["a"], best_b=best["b"], bucket=best["bucket"],
            cross_panel=best["cross_panel"], same_site=best["same_site"],
            ov_all=best["ov_all"], ov_tv=best["ov_tv"],
            r_ref=best["r_ref"], r_rel=best["r_rel"], z_all=best["z_all"],
            r_tv_loc=best["r_tv_loc"], z_tv_loc=best["z_tv_loc"],
            r_naive=best["r_naive"], naive_shift=best["naive_shift"],
            panel_a=best["panel_a"], panel_b=best["panel_b"],
            site_a=best["site_a"], site_b=best["site_b"],
            km=best["km"], gap_years=best["gap_years"],
            exact_y=best["exact_y"], exact_mt=best["exact_mt"],
            comp_y=lin_comp_y.get(ck, 0), comp_mt=lin_comp_mt.get(ck, 0),
            tv_guard=best["tv_guard"], aadr_hit=best["aadr_family_hit"],
        ))

    cb_rows.sort(key=lambda x: (-x["z_all"], x["r_ref"]))
    cb_fields = [
        "comp_1", "size_1", "comp_2", "size_2", "n_pairs", "n_tv25", "best_a", "best_b", "bucket",
        "cross_panel", "same_site", "ov_all", "ov_tv", "r_ref", "r_rel", "z_all", "r_tv_loc", "z_tv_loc",
        "r_naive", "naive_shift", "panel_a", "panel_b", "site_a", "site_b", "km", "gap_years",
        "exact_y", "exact_mt", "comp_y", "comp_mt", "tv_guard", "aadr_hit",
    ]
    tc._write_tsv(args.out_dir / "connected_comp_bridges_exact.tsv", cb_rows, cb_fields)
    print(f"Wrote {len(rows_out)} pairs and {len(cb_rows)} actionable component bridges to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
