#!/usr/bin/env python3
"""Study 56 (56_viking_scandinavia): Regional Adaptive Kinship screen (all-SNP + strict TV-only)
on the deduplicated Viking-Age & Early Medieval Nordic-Baltic cohort (575 unique >=20k individuals,
collapsed from 579 unowned PRIMARY >=20k profiles across 4 confirmed 22-autosome duplicate clusters)
plus UDG-treated Northern/Central European anchors and forced cross-panel seam partners.

Runs:
  1. Complete 579-profile duplicate-cluster resolution (4 Margaryan 2020 x McColl 2025 Danish
     re-sequenced skeletons) & uniparental concordance audit.
  2. Regional Adaptive Kinship 'main' screen (uniform autosomal markers observed in >=1 focal
     profile): cross_fit + regional_fit + within-site baseline audit + 20-seed forward/reverse
     stability + window_audit.
  3. Independent strict 'tv_only' Adaptive Kinship screen (masking out all C/T and A/G transition
     markers so 568/579 UDG=minus/unrecorded libraries are evaluated on pure transversions).
  4. Summary reporting of all cross-site, cross-panel, and reproducible within-site leads.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [
    str(ROOT / "28_silk_road"),
    str(ROOT / "03_adaptive_kinship"),
    str(ROOT / "46_network_sweep"),
]

from adaptive import PILOT_FILE, PILOT_HASH, apply_quality, cross_fit  # noqa: E402
from panels import digest, load_panel, moments, write  # noqa: E402
from regional import compiler, regional_fit  # noqa: E402
from schedule_replay import check_schedule, reproducible  # noqa: E402
from score import window_audit  # noqa: E402
from stability import execute  # noqa: E402


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def km_dist(lat1, lon1, lat2, lon2) -> float | None:
    try:
        la1, lo1, la2, lo2 = float(lat1), float(lon1), float(lat2), float(lon2)
    except (TypeError, ValueError):
        return None
    if not all(math.isfinite(x) for x in (la1, lo1, la2, lo2)):
        return None
    r = 6371.0088
    p1, p2 = math.radians(la1), math.radians(la2)
    dp = math.radians(la2 - la1)
    dl = math.radians(lo2 - lo1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(min(1.0, math.sqrt(a)))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build_dedup_audit(
    cand_rows: list[dict[str, str]],
    id_audit_rows: list[dict[str, str]],
    out_dir: Path,
) -> tuple[list[dict], dict[str, dict], list[dict], list[dict]]:
    """Resolve within-cohort 22-autosome duplicate clusters and audit mt/Y concordance."""
    cby = {r["genetic_id"]: r for r in cand_rows}

    adj: dict[str, set[str]] = defaultdict(set)
    audit_map: dict[tuple[str, str], dict[str, str]] = {}
    cross_panel_dups: list[dict[str, str]] = []
    for r in id_audit_rows:
        a, b = sorted((r["a"], r["b"]))
        if a in cby and b in cby:
            adj[a].add(b)
            adj[b].add(a)
            audit_map[(a, b)] = r
        elif a in cby or b in cby:
            cross_panel_dups.append(r)

    if cross_panel_dups:
        raise RuntimeError(f"Unexpected cross-panel duplicate holds: {cross_panel_dups}")

    seen: set[str] = set()
    clusters: list[list[str]] = []
    for node in sorted(adj):
        if node in seen:
            continue
        comp = []
        q = [node]
        seen.add(node)
        while q:
            u = q.pop()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        comp.sort(key=lambda g: (-int(cby[g]["snps_1240k"]), g))
        clusters.append(comp)

    rep_of: dict[str, str] = {}
    dup_cluster_id: dict[str, str] = {}
    mt_discordant_reps: dict[str, str] = {}
    cluster_rows: list[dict] = []

    for idx_c, comp in enumerate(clusters, 1):
        cid = f"DUP{idx_c:02d}"
        rep = comp[0]
        mts = sorted({
            cby[g]["mt"] for g in comp
            if cby[g].get("mt", "..") not in ("", "..", "n/a", "NA", "-")
        })
        mt_disc = False
        for i_m in range(len(mts)):
            for j_m in range(i_m + 1, len(mts)):
                m1, m2 = mts[i_m], mts[j_m]
                if not (m1.startswith(m2) or m2.startswith(m1)):
                    mt_disc = True
        if mt_disc:
            mt_discordant_reps[rep] = ";".join(f"{g}:{cby[g].get('mt', '..')}" for g in comp)
        for g in comp:
            rep_of[g] = rep
            dup_cluster_id[g] = cid
        cluster_rows.append(dict(
            cluster_id=cid,
            size=len(comp),
            representative=rep,
            dropped=",".join(comp[1:]),
            site=cby[rep]["site"],
            country=cby[rep]["country"],
            sex=cby[rep]["sex"],
            skeletal_codes=";".join(f"{g}:{cby[g]['skeletal_code']}" for g in comp),
            snps_by_member=";".join(f"{g}:{cby[g]['snps_1240k']}" for g in comp),
            mt_by_member=";".join(f"{g}:{cby[g]['mt']}" for g in comp),
            y_by_member=";".join(f"{g}:{cby[g]['y']}" for g in comp),
            mt_discordant=int(mt_disc),
        ))

    id_out_rows: list[dict] = []
    for (a, b), r in sorted(audit_map.items()):
        ra, rb = cby[a], cby[b]
        dist = km_dist(ra["lat"], ra["lon"], rb["lat"], rb["lon"])
        id_out_rows.append(dict(
            a=a, b=b, cluster_id=dup_cluster_id[a],
            representative=rep_of[a],
            site_a=ra["site"], site_b=rb["site"],
            country_a=ra["country"], country_b=rb["country"],
            km=round(dist, 2) if dist is not None else "NA",
            snps_a=ra["snps_1240k"], snps_b=rb["snps_1240k"],
            sex_a=ra["sex"], sex_b=rb["sex"],
            skeletal_a=ra["skeletal_code"], skeletal_b=rb["skeletal_code"],
            mt_a=ra["mt"], mt_b=rb["mt"],
            y_a=ra["y"], y_b=rb["y"],
            pub_a=ra["publication"], pub_b=rb["publication"],
            observed_chroms=r["observed_chroms"], n_le65=r["n_le65"],
            min_ratio=r["min_ratio"], median_ratio=r["median_ratio"], max_ratio=r["max_ratio"],
            status=r["status"],
            note="cross_study_resequenced_skeleton_hold",
        ))

    write(out_dir / "duplicate_clusters.tsv", cluster_rows)
    write(out_dir / "identity.tsv", id_out_rows)

    dedup_focal: list[dict] = []
    people_meta: dict[str, dict] = {}
    for r in cand_rows:
        gid = r["genetic_id"]
        is_dup_drop = gid in rep_of and rep_of[gid] != gid
        qc_notes = [r["qc_flags"]] if r.get("qc_flags") else []
        if gid in mt_discordant_reps:
            qc_notes.append(f"mt_discordant_across_replicates({mt_discordant_reps[gid]})")
        rec = dict(
            genetic_id=gid,
            master_id=r["master_id"],
            group="duplicate_within_pkg" if is_dup_drop else "focal",
            primary_rep=rep_of.get(gid, gid),
            dup_cluster=dup_cluster_id.get(gid, ""),
            panel="viking_scandinavia",
            aadr_group=r["aadr_group"],
            country=r["country"],
            site=r["site"],
            locality=r["locality"],
            lat=r["lat"],
            lon=r["lon"],
            date_type="direct" if r["direct"] == "1" else "contextual",
            date=r["date"],
            early=int(r["early"]),
            late=int(r["late"]),
            mean_ce=int(r["mean_ce"]),
            direct=int(r["direct"]),
            sex=r["sex"],
            skeletal_code=r["skeletal_code"],
            assay=r["assay"],
            udg=r["udg"],
            tv_only_guard=int(r["tv_only_guard"]),
            snps_1240k=int(r["snps_1240k"]),
            y=r["y"],
            y_isogg=r["y_isogg"],
            mt=r["mt"],
            damage=r["damage"],
            assessment=r["assessment"],
            warnings=r["warnings"],
            family_labels=r["family_labels"],
            qc_flags=";".join(qc_notes) if qc_notes else "none",
            publication=r["publication"],
            doi=r["doi"],
            accession=r["accession"],
        )
        people_meta[gid] = rec
        if not is_dup_drop:
            dedup_focal.append(rec)

    log(
        f"Deduplicated Viking >=20k: {len(cand_rows)} -> {len(dedup_focal)} unique individuals "
        f"({len(cand_rows) - len(dedup_focal)} duplicate replicates across {len(clusters)} clusters; "
        f"{len(mt_discordant_reps)} mt-discordant clusters)"
    )
    return dedup_focal, people_meta, id_out_rows, cluster_rows


def select_european_anchors(
    merged_rows: list[dict[str, str]],
    merged_packed: np.ndarray,
    registry_dir: Path,
    forced_gids: set[str],
) -> list[dict]:
    """Select ~180 UDG-treated Northern/Central European anchors + forced cross-panel seam partners."""
    births: dict[str, tuple[int, int]] = {}
    ped_p = registry_dir / "context/merged/pedigrees.jsonl"
    if ped_p.is_file():
        for line in ped_p.read_text(encoding="utf-8").splitlines():
            o = json.loads(line)
            if o.get("kind") == "birth":
                births[o["person"]] = (int(o["early"]), int(o["late"]))

    panel_meta: dict[str, dict] = {}
    m_jsonl = registry_dir / "merged.jsonl"
    if m_jsonl.is_file():
        for line in m_jsonl.read_text(encoding="utf-8").splitlines():
            o = json.loads(line)
            if o.get("kind") == "person":
                panel_meta[o["id"]] = o

    nonmiss_lut = np.zeros(256, dtype=np.uint8)
    for b in range(256):
        c = 0
        for sh in (6, 4, 2, 0):
            if ((b >> sh) & 3) != 3:
                c += 1
        nonmiss_lut[b] = c

    quotas = [
        ("medieval_nw_europe", {"United Kingdom", "Germany", "Ireland", "Netherlands", "Belgium", "Denmark", "Norway", "Sweden"}, 70),
        ("iron_age_nw_europe", {"United Kingdom", "Germany", "Denmark", "Sweden", "Norway", "Poland", "Latvia", "Estonia", "Czechia"}, 55),
        ("carpathian_migration", {"Poland", "Russia", "Germany", "Hungary", "Austria", "Czechia", "Slovakia"}, 45),
        ("sarmatian_wielbark", {"Poland", "Ukraine", "Hungary"}, 20),
    ]

    cand_by_stratum: dict[int, list[tuple[int, int, str]]] = defaultdict(list)
    row_by_gid: dict[str, tuple[int, dict[str, str]]] = {}
    for idx, r in enumerate(merged_rows):
        if r.get("source_bundle") == "viking_new":
            continue
        gid = r["genetic_id"]
        row_by_gid[gid] = (idx, r)
        if r.get("tv_only_guard", "1") != "0":
            continue
        if "_d." in gid:
            continue
        p = r.get("owning_panel", "")
        ctry = r.get("country", "")
        for s_i, (q_panel, q_ctrys, _) in enumerate(quotas):
            if p == q_panel and ctry in q_ctrys:
                n_called = int(nonmiss_lut[merged_packed[idx]].sum())
                if n_called >= 200_000:
                    cand_by_stratum[s_i].append((n_called, idx, gid))
                break

    chosen_gids: list[str] = []
    chosen_set: set[str] = set()
    for fg in sorted(forced_gids):
        if fg in row_by_gid and fg not in chosen_set:
            chosen_gids.append(fg)
            chosen_set.add(fg)

    for s_i, (q_panel, _, q_lim) in enumerate(quotas):
        cands = sorted(cand_by_stratum[s_i], key=lambda x: (-x[0], x[2]))
        by_c: dict[str, list[str]] = defaultdict(list)
        for _, idx, gid in cands:
            if gid not in chosen_set:
                by_c[merged_rows[idx]["country"]].append(gid)
        picked = 0
        ctry_keys = sorted(by_c.keys())
        pos = {c: 0 for c in ctry_keys}
        while picked < q_lim:
            progressed = False
            for c in ctry_keys:
                if pos[c] < len(by_c[c]) and picked < q_lim:
                    g = by_c[c][pos[c]]
                    pos[c] += 1
                    chosen_gids.append(g)
                    chosen_set.add(g)
                    picked += 1
                    progressed = True
            if not progressed:
                break
        log(f"  Anchor stratum {q_panel:22s}: picked {picked}/{q_lim} (pool={len(cands)})")

    anchors: list[dict] = []
    for gid in chosen_gids:
        idx, r = row_by_gid[gid]
        pm = panel_meta.get(gid, {})
        if gid in births:
            e_y, l_y = births[gid][0] + 100, births[gid][1]
        else:
            try:
                e_y = int(float(r.get("early") or 600))
                l_y = int(float(r.get("late") or 1200))
            except ValueError:
                e_y, l_y = 600, 1200
        mean_val = pm.get("mean_ce") or r.get("mean_ce") or str((e_y + l_y) // 2)
        anchors.append(dict(
            genetic_id=gid,
            master_id=r.get("master_id") or gid,
            group="anchor",
            panel=r.get("owning_panel") or r.get("source_bundle") or "existing28",
            country=r.get("country", ""),
            site=pm.get("site") or r.get("site", ""),
            lat=r.get("lat", ""), lon=r.get("lon", ""),
            date=pm.get("date", f"{e_y}-{l_y} CE"),
            early=e_y, late=l_y,
            mean_ce=int(round(float(mean_val))),
            sex=r.get("sex", ""),
            udg="treated" if r.get("tv_only_guard") == "0" else "minus",
            tv_only_guard=int(r.get("tv_only_guard", "0") or 0),
            y=r.get("y", ""),
            mt=r.get("mt", ""),
            merged_idx=idx,
        ))
    log(f"Selected {len(anchors)} Northern/Central European anchors (incl. {len(forced_gids & chosen_set)} forced seam partners)")
    return anchors


def audit_within_site_baselines(
    tag: str,
    keys: list[str],
    pdict: dict[str, dict],
    data: dict,
    out_path: Path,
) -> None:
    """Tabulate per-site median adjusted ratios for sites with >=5 focal individuals (pooling guardrail)."""
    by_site_all: dict[tuple[str, str], list[float]] = defaultdict(list)
    by_site_tv: dict[tuple[str, str], list[float]] = defaultdict(list)
    site_counts: dict[tuple[str, str], int] = defaultdict(int)
    for gid, p in pdict.items():
        if p["group"] == "focal":
            site_counts[(p["country"], p["site"])] += 1

    for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True)):
        a, b = keys[int(i)], keys[int(j)]
        pa, pb = pdict[a], pdict[b]
        if pa["group"] == "focal" and pb["group"] == "focal" and pa["country"] == pb["country"] and pa["site"] == pb["site"]:
            sk = (pa["country"], pa["site"])
            r_all = float(data["ratio"][0, k])
            r_tv = float(data["ratio"][1, k])
            if math.isfinite(r_all):
                by_site_all[sk].append(r_all)
            if math.isfinite(r_tv):
                by_site_tv[sk].append(r_tv)

    rows = []
    for (ctry, site), n_ind in sorted(site_counts.items(), key=lambda x: (-x[1], x[0])):
        if n_ind < 5:
            continue
        vals_a = by_site_all.get((ctry, site), [])
        vals_t = by_site_tv.get((ctry, site), [])
        med_a = float(np.median(vals_a)) if vals_a else float("nan")
        med_t = float(np.median(vals_t)) if vals_t else float("nan")
        rows.append(dict(
            pass_tag=tag,
            country=ctry,
            site=site,
            n_focal=n_ind,
            n_scored_pairs=len(vals_a),
            median_ratio_all=round(med_a, 5) if math.isfinite(med_a) else "NA",
            median_ratio_tv=round(med_t, 5) if math.isfinite(med_t) else "NA",
            compressed_lt_099=int(math.isfinite(med_a) and med_a < 0.990),
        ))
    if rows:
        write(out_path, rows)
        n_comp = sum(r["compressed_lt_099"] for r in rows)
        log(f"  [{tag}] Within-site baseline audit: {len(rows)} sites (>=5 focal), compressed (<0.990)={n_comp}")
        for r in rows:
            if r["compressed_lt_099"]:
                log(f"    WARNING compressed site: {r['country']}:{r['site']} (n={r['n_focal']}, pairs={r['n_scored_pairs']}, med_all={r['median_ratio_all']}, med_tv={r['median_ratio_tv']})")


def run_ak_pass(
    tag: str,
    focal_rows: list[dict],
    anchor_rows: list[dict],
    packed_rows: np.ndarray,
    snp_lines: list[str],
    keep_idx: np.ndarray,
    work_dir: Path,
    out_dir: Path,
    workers: int,
    extra_selected_pairs: set[tuple[str, str]] | None = None,
) -> tuple[list[dict], list[dict]]:
    """Run Adaptive Kinship moments + cross_fit + regional_fit + 20-seed stability + window_audit."""
    wdir = work_dir / f"ak_{tag}"
    wdir.mkdir(parents=True, exist_ok=True)
    all_rows = focal_rows + anchor_rows
    N = len(all_rows)
    n_sub = len(keep_idx)
    log(f"=== Adaptive Kinship [{tag}]: {len(focal_rows)} focal + {len(anchor_rows)} anchors = {N} profiles, {n_sub} markers ===")

    sub_snp_path = wdir / "markers.snp"
    sub_snp_path.write_bytes("".join(snp_lines[int(i)] for i in keep_idx).encode("utf-8"))
    sub_snp_sha = digest(sub_snp_path)

    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    lut = ((np.arange(256)[:, None] >> shifts) & 3).astype(np.uint8)
    n_snp = len(snp_lines)
    sub_bytes = (n_sub + 3) // 4
    sub_mat = np.full((N, sub_bytes), 0xFF, dtype=np.uint8)
    pad = (-n_sub) % 4
    for i in range(N):
        arr = lut[packed_rows[i]].ravel()[:n_snp][keep_idx]
        if pad:
            arr = np.concatenate([arr, np.full(pad, 3, dtype=np.uint8)])
        a4 = arr.reshape(-1, 4)
        sub_mat[i] = (a4[:, 0] << 6) | (a4[:, 1] << 4) | (a4[:, 2] << 2) | a4[:, 3]

    panel_tsv = wdir / "panel.tsv"
    roster_ak = [
        dict(
            genetic_id=r["genetic_id"],
            master_id=r["genetic_id"],
            orig_master_id=r["master_id"],
            role="PRIMARY",
            group=r["group"],
            family=r["genetic_id"],
            country=r["country"],
            site=r["site"],
        )
        for r in all_rows
    ]
    write(panel_tsv, roster_ak)
    npz_path = wdir / "panel.npz"
    np.savez(
        npz_path,
        genetic_id=np.array([r["genetic_id"] for r in all_rows], dtype="U"),
        packed_mat=sub_mat,
        snp_sha256=sub_snp_sha,
    )
    del sub_mat

    panel = load_panel(panel_tsv, npz_path, sub_snp_path)
    pdict = {r["genetic_id"]: r for r in all_rows}
    keys = [r["genetic_id"] for r in panel.rows]
    log(f"  [{tag}] Loaded panel: people={len(panel.rows)}, sites={len(panel.hs)}, tv={int(panel.tv.sum())}, floor={panel.floor}")

    sums = moments(panel)
    fit = cross_fit(sums)
    apply_quality(fit, panel.rows)
    write(
        out_dir / f"{tag}_fit.tsv",
        [dict(fit=tag, people=len(panel.rows), floor=panel.floor, sites=len(panel.hs), tv=int(panel.tv.sum()), **q) for q in fit.quality],
    )

    with TemporaryDirectory(prefix=f"ak_{tag}_") as tmp:
        data, _ = regional_fit(panel, sums, fit, compiler(Path(tmp)))

    # Within-site baseline compression audit (AGENTS.md guardrail)
    audit_within_site_baselines(tag, keys, pdict, data, out_dir / f"{tag}_within_site_baselines.tsv")

    focal_set = {r["genetic_id"] for r in focal_rows}
    forced_pairs = extra_selected_pairs or set()
    selected_ks: list[int] = []
    n_trig = 0
    for k, (i, j) in enumerate(zip(data["i"], data["j"], strict=True)):
        i, j = int(i), int(j)
        a, b = keys[i], keys[j]
        if not (a in focal_set or b in focal_set):
            continue
        pk = (a, b) if a < b else (b, a)
        ov_a = int(fit.overlap[0, i, j])
        ov_t = int(fit.overlap[1, i, j])
        r_a = float(data["ratio"][0, k])
        z_a = float(data["z"][0, k])
        z_t = float(data["z"][1, k])
        is_tr = bool(data["trigger"][k])
        if is_tr:
            n_trig += 1
        pa, pb = pdict[a], pdict[b]
        same_site = (pa["group"] == "focal" and pb["group"] == "focal" and pa["site"] == pb["site"])
        if tag == "tv_only":
            is_rel = (ov_a >= 3000 and r_a <= 0.965 and z_a >= 3.2) if not same_site else False
        else:
            is_rel = (ov_a >= 15000 and ov_t >= 3000 and r_a <= 0.982 and z_a >= 3.5 and z_t >= 2.2) if not same_site else False
        if is_tr or is_rel or pk in forced_pairs:
            selected_ks.append(k)

    log(f"  [{tag}] Selected {len(selected_ks)} focal-involved pairs (strict triggers={n_trig}, total scored={len(data['i'])})")

    fwd_batch, rev_batch = [], []
    if selected_ks:
        log(f"  [{tag}] Running 20-seed forward + reverse stability ({workers} workers)...")
        fwd_batch = execute(f"{tag}_fwd", panel, fit, data, selected_ks, PILOT_FILE, workers, reverse=False)
        rev_batch = execute(f"{tag}_rev", panel, fit, data, selected_ks, PILOT_FILE, workers, reverse=True)

    lead_rows: list[dict] = []
    win_rows: list[dict] = []
    for k, (rf, _, _, _), (rr, _, _, _) in zip(selected_ks, fwd_batch, rev_batch, strict=True):
        check_schedule(rf, rr)
        i, j = int(data["i"][k]), int(data["j"][k])
        if (rf["id1"], rf["id2"]) != (keys[i], keys[j]):
            raise RuntimeError("Stability order mismatch")
        a, b = sorted((keys[i], keys[j]))
        pa, pb = pdict[a], pdict[b]
        dist = km_dist(pa["lat"], pa["lon"], pb["lat"], pb["lon"])
        gap = max(0, max(int(pa["early"]), int(pb["early"])) - min(int(pa["late"]), int(pb["late"])))
        scope = "within_cohort" if (pa["group"] == "focal" and pb["group"] == "focal") else "cross_panel"
        if scope == "cross_panel":
            geo = "cross_panel"
        elif pa["site"] == pb["site"]:
            geo = "within_site"
        else:
            geo = "cross_site"
        row = dict(
            a=a, b=b,
            scope=scope, geo=geo,
            panel_a=pa["panel"], panel_b=pb["panel"],
            country_a=pa["country"], country_b=pb["country"],
            site_a=pa["site"], site_b=pb["site"],
            km=round(dist, 2) if dist is not None else -1.0,
            date_a=pa["date"], date_b=pb["date"], date_gap_yr=gap,
            sex_a=pa["sex"], sex_b=pb["sex"],
            udg_a=pa["udg"], udg_b=pb["udg"],
            y_a=pa["y"], y_b=pb["y"], mt_a=pa["mt"], mt_b=pb["mt"],
            overlap=int(fit.overlap[0, i, j]), tv=int(fit.overlap[1, i, j]),
            ratio=round(float(data["ratio"][0, k]), 5),
            ratio_tv=round(float(data["ratio"][1, k]), 5),
            z=round(float(data["z"][0, k]), 3),
            z_tv=round(float(data["z"][1, k]), 3),
            trigger=int(rf["trigger"]),
            original=rf["original"],
            joint=int(rf["joint"]),
            baseline=rf["baseline"],
            priority_passes_fwd=rf["priority_passes"],
            priority_votes_fwd=rf["priority_votes"],
            priority_window_fwd=rf["priority_window"],
            priority_passes_rev=rr["priority_passes"],
            priority_votes_rev=rr["priority_votes"],
            priority_window_rev=rr["priority_window"],
            density_votes=rf["density_votes"],
            evidence=rf["evidence"],
        )
        row["reproducible"] = int(reproducible(row))
        lead_rows.append(row)

        vf = rf["priority_votes"]
        wf = rf["priority_window"]
        if wf not in ("", "NA", "-") and vf not in ("", "NA", "-") and (int(vf) >= 11 or (int(vf) >= 6 and geo != "within_site")):
            au = window_audit(panel, fit, data, k, wf)
            au["scope"] = scope
            au["geography"] = geo
            au["priority_votes"] = int(vf)
            win_rows.append(au)

    lead_rows.sort(key=lambda r: (
        r["geo"] == "within_site",
        -r["reproducible"],
        -r["trigger"],
        -r["z_tv"],
        -r["z"],
    ))
    if lead_rows:
        write(out_dir / f"{tag}_leads.tsv", lead_rows)
    if win_rows:
        write(out_dir / f"{tag}_windows.tsv", win_rows)

    n_repro = sum(r["reproducible"] for r in lead_rows)
    n_cs = sum(1 for r in lead_rows if r["geo"] == "cross_site")
    n_cp = sum(1 for r in lead_rows if r["geo"] == "cross_panel")
    log(f"  [{tag}] Done: leads={len(lead_rows)} (repro={n_repro}, cross_site={n_cs}, cross_panel={n_cp}, wins={len(win_rows)})")

    print(f"\n=== [{tag}] TOP CROSS-SITE & CROSS-PANEL LEADS ===", flush=True)
    for r in [x for x in lead_rows if x["geo"] != "within_site"][:50]:
        print(
            f"  [{r['geo']:11s}] {r['a']:18s} ({r['site_a'][:14]:14s}|{r['sex_a']}|{r['mt_a'][:7]:7s}) x "
            f"{r['b']:18s} ({r['site_b'][:14]:14s}|{r['sex_b']}|{r['mt_b'][:7]:7s}) km={r['km']:6.1f} gap={r['date_gap_yr']:3d} "
            f"ov={r['overlap']:6d}/{r['tv']:5d} r={r['ratio']:.4f}/{r['ratio_tv']:.4f} z={r['z']:5.2f}/{r['z_tv']:5.2f} "
            f"tr={r['trigger']} j={r['joint']} v={r['priority_votes_fwd']}/{r['priority_votes_rev']} repro={r['reproducible']} win={r['priority_window_fwd']}"
        )
    return lead_rows, win_rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True, help="Study 56 work directory on compute host")
    ap.add_argument("--registry", type=Path, required=True, help="genetic-networks current release directory")
    ap.add_argument("--out", type=Path, required=True, help="Output directory for regional TSVs")
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    t0 = monotonic()
    if digest(PILOT_FILE) != PILOT_HASH:
        raise RuntimeError("Pinned pilot hash mismatch")
    args.out.mkdir(parents=True, exist_ok=True)

    cand_rows = read_tsv(args.work / "candidates_579.tsv")
    id_audit_rows = read_tsv(args.work / "prescreen_global/identity_audit.tsv")
    focal_rows, people_meta, _, _ = build_dedup_audit(cand_rows, id_audit_rows, args.out)
    write(args.out / "people_all579.tsv", [people_meta[r["genetic_id"]] for r in cand_rows])

    mb_dir = args.work / "merged_28_plus_viking"
    merged_rows = read_tsv(mb_dir / "panel.tsv")
    snp_lines = (mb_dir / "markers.snp").read_text(encoding="utf-8").splitlines(keepends=True)
    n_snp = len(snp_lines)
    with np.load(mb_dir / "panel.npz", allow_pickle=False) as z:
        merged_gids = [str(x) for x in z["genetic_id"]]
        merged_packed = np.array(z["packed_mat"], dtype=np.uint8)
    gid_to_m = {g: i for i, g in enumerate(merged_gids)}
    log(f"Loaded merged_28_plus_viking: {len(merged_gids)} profiles x {n_snp} SNPs")

    # Forced cross-panel seam partners from Study 1 + prescreen_global.py (non-_d)
    forced_seam_pairs = {
        tuple(sorted(("VK279.SG", "VK144.SG"))),
        tuple(sorted(("wes056.SG", "VK20.SG"))),
        tuple(sorted(("VK153.SG", "VK156.SG"))),
        tuple(sorted(("VK153.SG", "VK154.SG"))),
        tuple(sorted(("VK161.SG", "VK160.SG"))),
        tuple(sorted(("I14540.AG", "I14541.AG"))),
        tuple(sorted(("I14540.AG", "I14534.AG"))),
        tuple(sorted(("cambridgeshire942.SG", "cambridgeshire952.SG"))),
        tuple(sorted(("cambridgeshire934.SG", "cambridgeshire952.SG"))),
        tuple(sorted(("I11568.AG", "I20637.AG"))),
        tuple(sorted(("I11580.AG", "I11569.AG"))),
        tuple(sorted(("I11578.AG", "I11576.AG"))),
        tuple(sorted(("SHE002.AG", "SHE006.AG"))),
        tuple(sorted(("PCA0186.SG", "PCA0203.SG"))),
        tuple(sorted(("PCA0247.SG", "PCA0246.SG"))),
        tuple(sorted(("PCA0155.SG", "PCA0156.SG"))),
        tuple(sorted(("VK555.SG", "VK482.SG"))),
        tuple(sorted(("PCA0386.SG", "PCA0333.SG"))),
        tuple(sorted(("PCA0238.SG", "PCA0244.SG"))),
        tuple(sorted(("PCA0238.SG", "PCA0246.SG"))),
        tuple(sorted(("SRS002.AG", "SRS001.AG"))),
        tuple(sorted(("SRS002.AG", "SRS003.AG"))),
        tuple(sorted(("VK34.SG", "GRO019.TW"))),
        tuple(sorted(("VK334.SG", "VK273.SG"))),
        tuple(sorted(("VK51.SG", "GRK015"))),
        tuple(sorted(("VK53.SG", "VK223.SG"))),
        tuple(sorted(("VK95.SG", "SB676.SG"))),
        # Also force key within-Viking cross-site pairs from Study 1 / prescreen
        tuple(sorted(("VK342.SG", "VK527.SG"))),
        tuple(sorted(("VK342.SG", "VK517.SG"))),
        tuple(sorted(("VK108.SG", "VK84.SG"))),
        tuple(sorted(("CGG_2_017694.SG", "VK475.SG"))),
        tuple(sorted(("VDP-A5.SG", "VK127.SG"))),
    }
    focal_set = {r["genetic_id"] for r in focal_rows}
    forced_anchors = {x for pair in forced_seam_pairs for x in pair if x not in focal_set}

    anchor_rows = select_european_anchors(merged_rows, merged_packed, args.registry, forced_anchors)

    all_rows = focal_rows + anchor_rows
    sel_indices = [gid_to_m[r["genetic_id"]] for r in all_rows]
    packed_sub = merged_packed[sel_indices]
    del merged_packed

    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    lut = ((np.arange(256)[:, None] >> shifts) & 3).astype(np.uint8)
    has_focal = np.zeros(n_snp, dtype=bool)
    for i in range(len(focal_rows)):
        dec = lut[packed_sub[i]].ravel()[:n_snp]
        has_focal |= (dec != 3)

    is_tv = np.zeros(n_snp, dtype=bool)
    for i_s, line in enumerate(snp_lines):
        parts = line.split()
        if len(parts) >= 6:
            pair = (parts[4] + parts[5]).upper()
            is_tv[i_s] = pair not in ("AG", "GA", "CT", "TC")

    keep_all = np.flatnonzero(has_focal)
    keep_tv = np.flatnonzero(has_focal & is_tv)
    log(f"Uniform masks: keep_all={len(keep_all)} markers, keep_tv={len(keep_tv)} transversions")

    main_leads, _ = run_ak_pass(
        "main", focal_rows, anchor_rows, packed_sub, snp_lines, keep_all,
        args.work, args.out, args.workers, extra_selected_pairs=forced_seam_pairs,
    )

    tv_forced = set(forced_seam_pairs) | {tuple(sorted((r["a"], r["b"]))) for r in main_leads}
    run_ak_pass(
        "tv_only", focal_rows, anchor_rows, packed_sub, snp_lines, keep_tv,
        args.work, args.out, args.workers, extra_selected_pairs=tv_forced,
    )

    log(f"Study 56 regional screens (main + tv_only) complete in {monotonic() - t0:.1f}s!")


if __name__ == "__main__":
    main()
