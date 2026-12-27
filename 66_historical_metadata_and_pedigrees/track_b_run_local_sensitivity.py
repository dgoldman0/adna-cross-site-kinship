#!/usr/bin/env python3
"""Regional ancestry-matched local-peer sensitivity audit and unordered 152-history
joint Genetic Kinship trio checks for Study 66 Track B Stage-2 positive hits.

Builds sliced regional bundles directly from the merged 43-panel bundle and precomputed
OOF-SVD embedding (`--prescreen-dir/embedding.npz`), preserving `cohort_role=connected`
from the existing 41-panel registry while also marking all individuals connected in the
two new Track B surface panels (`--panel-jsonl`) and all residents of focal target sites
as `cohort_role=connected` so no same-site or pedigree relatives enter the 30-peer pool.

Evaluates five complementary regional pools:
  1. `local_pontic_yamnaya_nm`     (non-minus Pontic-Volga / Central Europe Steppe BA / Altai)
  2. `local_pontic_yamnaya_tight`  (all-UDG Pontic-Volga Steppe BA only)
  3. `local_nordic_nw_eur_nm`      (non-minus NW/Northern Europe IA/Medieval/Early Modern)
  4. `local_nordic_alludg`         (all-UDG Viking Scandinavia + NW/Early Modern Europe)
  5. `local_balkans_hallstatt_nm`  (non-minus Balkans/Adriatic IA + Hallstatt/NW IA + Roman/Med)
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np


TRIO_SPECS: list[tuple[str, str, tuple[str, str, str]]] = [
    ("Chograyskiy_32872_32996_6703_nm", "local_pontic_yamnaya_nm", ("I32872.TW", "I32996.TW", "I6703.SG")),
    ("Chograyskiy_32872_32996_6703_tight", "local_pontic_yamnaya_tight", ("I32872.TW", "I32996.TW", "I6703.SG")),
    ("Chograyskiy_32872_32996_29573_nm", "local_pontic_yamnaya_nm", ("I32872.TW", "I32996.TW", "I29573.TW")),
    ("Chograyskiy_32872_32996_29573_tight", "local_pontic_yamnaya_tight", ("I32872.TW", "I32996.TW", "I29573.TW")),
    ("Chograyskiy_32872_6703_29573_nm", "local_pontic_yamnaya_nm", ("I32872.TW", "I6703.SG", "I29573.TW")),
    ("Chograyskiy_32872_6703_29573_tight", "local_pontic_yamnaya_tight", ("I32872.TW", "I6703.SG", "I29573.TW")),
    ("Faroe_VK237_VK244_VK241_alludg", "local_nordic_alludg", ("VK237.SG", "VK244.SG", "VK241.SG")),
    ("Faroe_VK237_VK244_VK239_alludg", "local_nordic_alludg", ("VK237.SG", "VK244.SG", "VK239.SG")),
    ("Faroe_VK237_VK244_VK241_nm", "local_nordic_nw_eur_nm", ("VK237.SG", "VK244.SG", "VK241.SG")),
    ("DolgeNjive_5684_5685_5687", "local_balkans_hallstatt_nm", ("I5684.AG", "I5685.AG", "I5687.SG")),
    ("DolgeNjive_5685_5686_5687", "local_balkans_hallstatt_nm", ("I5685.AG", "I5686.AG", "I5687.SG")),
    ("DolgeNjive_22935_5685_5687", "local_balkans_hallstatt_nm", ("I22935.AG", "I5685.AG", "I5687.SG")),
    ("DolgeNjive_22934_5685_5686", "local_balkans_hallstatt_nm", ("I22934.AG", "I5685.AG", "I5686.AG")),
    ("DolgeNjive_23971_5684_5686", "local_balkans_hallstatt_nm", ("I23971.AG", "I5684.AG", "I5686.AG")),
    ("DolgeNjive_23971_5684_5687", "local_balkans_hallstatt_nm", ("I23971.AG", "I5684.AG", "I5687.SG")),
]

POOL_DEFS: list[dict] = [
    dict(
        name="local_pontic_yamnaya_nm",
        target_groups=["T5_chograyskiy_yamnaya_date_audit"],
        panels=["pontic_volga_steppe_ba", "central_europe_steppe_ba", "steppe_altai"],
        focal_sites=["Chograyskiy", "Chograi-2", "Peschany-5", "Peschany-4", "Lysogorskaya-6"],
        peer_min_ratio=0.94,
        exclude_tv_guard=True,
    ),
    dict(
        name="local_pontic_yamnaya_tight",
        target_groups=["T5_chograyskiy_yamnaya_date_audit"],
        panels=["pontic_volga_steppe_ba"],
        focal_sites=["Chograyskiy", "Chograi-2", "Peschany-5", "Peschany-4", "Lysogorskaya-6"],
        peer_min_ratio=0.90,
        exclude_tv_guard=False,
    ),
    dict(
        name="local_nordic_nw_eur_nm",
        target_groups=["T0_track_b2_control", "T1_lmeu_parked_wsite"],
        panels=["medieval_nw_europe", "iron_age_nw_europe", "viking_scandinavia", "late_medieval_early_modern_europe"],
        focal_sites=["Lund-Cathedral", "Church 2"],
        peer_min_ratio=0.94,
        exclude_tv_guard=True,
    ),
    dict(
        name="local_nordic_alludg",
        target_groups=["T0_track_b2_control", "T1_lmeu_parked_wsite"],
        panels=["viking_scandinavia", "medieval_nw_europe", "late_medieval_early_modern_europe"],
        focal_sites=["Lund-Cathedral", "Church 2"],
        peer_min_ratio=0.92,
        exclude_tv_guard=False,
    ),
    dict(
        name="local_balkans_hallstatt_nm",
        target_groups=["T2_bkia_parked_wsite"],
        panels=[
            "balkans_adriatic_ia",
            "iron_age_nw_europe",
            "roman_balkans",
            "punic_greek_med",
            "aegean_anatolia_ba",
            "roman_italy",
        ],
        focal_sites=["Dolge njive", "Kapitan Andreevo", "Bezdanjača Cave", "Potočani"],
        peer_min_ratio=0.94,
        exclude_tv_guard=True,
    ),
]


def read_tsv(path: Path) -> list[dict[str, str]]:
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


def collect_surface_connected(panel_jsonls: list[Path]) -> set[str]:
    connected: set[str] = set()
    for p in panel_jsonls:
        with p.open(encoding="utf-8") as fh:
            for line in fh:
                r = json.loads(line)
                if r.get("kind") in ("link", "arm"):
                    connected.add(r["a"])
                    connected.add(r["b"])
    return connected


def run_one_pool(
    pool: dict,
    pairs: list[tuple[str, str]],
    extra_ids: set[str],
    surface_connected: set[str],
    cohort_dir: Path,
    prescreen_dir: Path,
    exclude_holds: Path | None,
    tools_dir: Path,
    out_dir: Path,
) -> tuple[str, int, int, float, list[dict], list[dict], list[dict]]:
    t0 = time.time()
    pname = pool["name"]
    pdir = out_dir / pname
    pdir.mkdir(parents=True, exist_ok=True)

    full_rows = read_tsv(cohort_dir / "panel.tsv")
    fields = list(full_rows[0].keys())
    gid_to_idx = {r["genetic_id"]: i for i, r in enumerate(full_rows)}
    roster = {r["genetic_id"]: r for r in full_rows}

    pnl_set = set(pool["panels"])
    focal_sites = set(pool["focal_sites"])
    target_ids = {g for pair in pairs for g in pair} | extra_ids

    keep_indices: list[int] = []
    sub_rows: list[dict[str, str]] = []
    for idx, r in enumerate(full_rows):
        gid = r["genetic_id"]
        if gid in target_ids or r.get("owning_panel", "") in pnl_set:
            keep_indices.append(idx)
            rc = dict(r)
            if (
                gid in surface_connected
                or gid in target_ids
                or rc.get("site", "") in focal_sites
            ):
                rc["cohort_role"] = "connected"
            elif not rc.get("cohort_role"):
                rc["cohort_role"] = "isolated"
            sub_rows.append(rc)

    keep_arr = np.asarray(keep_indices, dtype=np.int64)
    sub_gids = [r["genetic_id"] for r in sub_rows]

    bdir = pdir / "bundle"
    bdir.mkdir(parents=True, exist_ok=True)
    if not (bdir / "panel.npz").exists():
        with np.load(cohort_dir / "panel.npz", allow_pickle=False) as z:
            np.savez(
                bdir / "panel.npz",
                genetic_id=np.asarray(sub_gids, dtype=z["genetic_id"].dtype),
                packed_mat=z["packed_mat"][keep_arr],
                snp_sha256=z["snp_sha256"],
            )
    write_tsv(bdir / "panel.tsv", sub_rows, fields=fields)
    m_dst = bdir / "markers.snp"
    if not m_dst.exists():
        m_dst.symlink_to((cohort_dir / "markers.snp").resolve())

    sub_emb_path = pdir / "embedding_sub.npz"
    if not sub_emb_path.exists():
        with np.load(prescreen_dir / "embedding.npz", allow_pickle=False) as z:
            emb_gids = [str(x) for x in z["genetic_id"]]
            emb_pos = {g: i for i, g in enumerate(emb_gids)}
            sub_idx = np.asarray([emb_pos[g] for g in sub_gids], dtype=np.int64)
            payload = dict(
                genetic_id=np.asarray(sub_gids, dtype=str),
                snp_sha256=z["snp_sha256"],
                embedding=z["embedding"][sub_idx],
                n_called=z["n_called"][sub_idx],
                n_called_tv=z["n_called_tv"][sub_idx],
                rank=z["rank"],
                seed=z["seed"],
                basis_profiles=z["basis_profiles"],
            )
            if "r_all" in z.files:
                payload["r_all"] = z["r_all"][np.ix_(sub_idx, sub_idx)]
        np.savez_compressed(sub_emb_path, **payload)

    pairs_path = pdir / "pairs.tsv"
    with pairs_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["a", "b"])
        for a, b in pairs:
            w.writerow(sorted((a, b)))

    env = dict(os.environ)
    env["PYTHONPATH"] = str(tools_dir.parent.parent)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    s2dir = pdir / "stage2"
    if not (s2dir / "validation_summary.tsv").exists():
        cmd = [
            sys.executable, str(tools_dir / "stage2_validate.py"),
            "--bundle", str(bdir),
            "--embedding", str(sub_emb_path),
            "--pairs-tsv", str(pairs_path),
            "--peer-exclude-col", "cohort_role=connected",
            "--peer-min-ratio", str(pool["peer_min_ratio"]),
            "--null-peers", "15",
            "--with-pedigree-model", "--with-genetic-kinship", "--loco",
            "--out", str(s2dir),
        ]
        if exclude_holds is not None and exclude_holds.exists():
            cmd.extend(["--exclude-pairs", str(exclude_holds)])
        if pool["exclude_tv_guard"]:
            cmd.extend(["--peer-exclude-col", "tv_only_guard=1"])
        subprocess.run(cmd, check=True, env=env, stdout=subprocess.DEVNULL)

    pool_mode = "non_minus" if pool["exclude_tv_guard"] else "all_udg"
    p_pnl: dict[tuple[str, str], Counter] = defaultdict(Counter)
    p_cty: dict[tuple[str, str], Counter] = defaultdict(Counter)
    prows: list[dict] = []
    for pr in read_tsv(s2dir / "peers.tsv"):
        pk = tuple(sorted((pr["a"], pr["b"])))
        pid = pr.get("peer") or pr.get("peer_id") or ""
        rr = roster.get(pid, {})
        pnl = rr.get("owning_panel", "unknown")
        cty = rr.get("country", "unknown")
        p_pnl[pk][pnl] += 1
        p_cty[pk][cty] += 1
        prow = dict(local_pool=pname, pool_mode=pool_mode, peer_panel=pnl, peer_country=cty)
        prow.update(pr)
        prows.append(prow)

    srows: list[dict] = []
    for r in read_tsv(s2dir / "validation_summary.tsv"):
        pk = tuple(sorted((r["a"], r["b"])))
        top3_p = ",".join(f"{k}:{v}" for k, v in p_pnl[pk].most_common(3))
        top3_c = ",".join(f"{k}:{v}" for k, v in p_cty[pk].most_common(3))
        row = dict(
            local_pool=pname,
            pool_mode=pool_mode,
            peers_top3_panels=top3_p,
            peers_top3_countries=top3_c,
        )
        row.update(r)
        srows.append(row)

    trows: list[dict] = []
    for tr in read_tsv(s2dir / "tracts.tsv"):
        trow = dict(local_pool=pname, pool_mode=pool_mode)
        trow.update(tr)
        trows.append(trow)

    elapsed = time.time() - t0
    return pname, len(sub_gids), len(pairs), elapsed, srows, trows, prows


def select_trio_peers(
    rows: list[dict[str, str]],
    emb: np.ndarray,
    r_all: np.ndarray | None,
    n_called: np.ndarray,
    trio_idxs: list[int],
    k: int = 30,
    min_snps: int = 200_000,
    min_ratio: float = 0.91,
    exclude_tv: bool = True,
) -> list[int]:
    tset = set(trio_idxs)
    centroid = emb[trio_idxs].mean(axis=0)
    d2 = np.sum((emb - centroid[None, :]) ** 2, axis=1)
    order = np.argsort(d2)
    selected: list[int] = []
    for idx in order.tolist():
        if idx in tset:
            continue
        if int(n_called[idx]) < min_snps:
            continue
        rr = rows[idx]
        if rr.get("cohort_role") == "connected":
            continue
        if exclude_tv and rr.get("tv_only_guard") == "1":
            continue
        if r_all is not None:
            ok = True
            for ti in trio_idxs:
                rv = float(r_all[idx, ti])
                if not np.isfinite(rv) or rv < min_ratio:
                    ok = False
                    break
            if not ok:
                continue
            for pi in selected:
                rv = float(r_all[idx, pi])
                if not np.isfinite(rv) or rv < min_ratio:
                    ok = False
                    break
            if not ok:
                continue
        selected.append(idx)
        if len(selected) >= k:
            break
    return selected


def summarize_trio_rows(trio_rows: list[dict], members: tuple[str, str, str], label: str, pool: str, n_refs: int) -> list[dict]:
    out = []
    for mode in ("all", "tv"):
        mrows = [r for r in trio_rows if r["markers"] == mode and r["log_ratio"] != "NA"]
        if not mrows:
            continue
        mrows.sort(key=lambda r: float(r["loss"]))
        peak = float(mrows[0]["log_ratio"])
        within2 = [r for r in mrows if float(r["loss"]) <= 2.0]
        single_pair_max = max(
            (float(r["log_ratio"]) for r in mrows if r["template"].startswith(("only", "unrelated"))),
            default=0.0,
        )
        gain = round(peak - single_pair_max, 2)
        centres = sorted({r["b"] for r in within2 if int(r["centered"]) == 1})
        top_names = []
        for r in within2[:4]:
            if int(r["centered"]) == 1:
                top_names.append(f"{r['b']}:{r['template']}")
            else:
                top_names.append(f"{r['template']}")
        out.append(dict(
            label=label,
            local_pool=pool,
            members=",".join(members),
            markers=mode,
            sites_n=mrows[0]["sites"],
            refs=n_refs,
            peak_ll=round(peak, 2),
            top_templates=",".join(top_names),
            n_within_2ll=len(within2),
            centres_within_2ll=",".join(centres) if centres else "none",
            gain_over_single_pair=gain,
        ))
    return out


def run_trios(out_dir: Path, tools_dir: Path) -> list[dict]:
    sys.path.insert(0, str(tools_dir))
    sys.path.insert(0, str(tools_dir.parent.parent))
    import prescreen_global as pg
    from genetic_kinship import fit_unordered_trio

    pool_cache: dict[str, tuple] = {}
    trio_summary: list[dict] = []
    pool_meta = {p["name"]: p for p in POOL_DEFS}

    for label, pool, members in TRIO_SPECS:
        if pool not in pool_cache:
            bpath = out_dir / pool / "bundle"
            epath = out_dir / pool / "embedding_sub.npz"
            rows_p, smap_p, G_p, _, _ = pg.load_packed_bundle(
                bpath, het_policy="pseudo-haploid", seed=42, exclude_regions=True, primary_only=True,
            )
            gid_map = {r["genetic_id"]: i for i, r in enumerate(rows_p)}
            with np.load(epath, allow_pickle=False) as z:
                emb_p = np.asarray(z["embedding"], dtype=np.float32)
                r_all_p = np.asarray(z["r_all"], dtype=np.float32) if "r_all" in z.files else None
                nc_p = np.asarray(z["n_called"], dtype=np.int32)
            pool_cache[pool] = (rows_p, smap_p, G_p, gid_map, emb_p, r_all_p, nc_p)

        rows_p, smap_p, G_p, gid_map, emb_p, r_all_p, nc_p = pool_cache[pool]
        if not all(m in gid_map for m in members):
            missing = [m for m in members if m not in gid_map]
            print(f"[SKIP trio {label}] missing member in {pool}: {missing}", flush=True)
            continue
        tidxs = [gid_map[m] for m in members]
        excl_tv = bool(pool_meta[pool]["exclude_tv_guard"])
        min_r = float(pool_meta[pool]["peer_min_ratio"])
        pidxs = select_trio_peers(rows_p, emb_p, r_all_p, nc_p, tidxs, k=30, min_snps=200_000, min_ratio=min_r, exclude_tv=excl_tv)
        ones = (G_p[pidxs] == 1).sum(axis=0).astype(np.int32)
        zeros = (G_p[pidxs] == 0).sum(axis=0).astype(np.int32)
        calls = np.column_stack([G_p[tidxs[0]], G_p[tidxs[1]], G_p[tidxs[2]]])
        data = dict(chrom=smap_p.chrom, cm=smap_p.cm, bp=smap_p.bp, ones=ones, zeros=zeros, calls=calls, tv=smap_p.tv)
        trows, _ = fit_unordered_trio(data, list(members))
        srows = summarize_trio_rows(trows, members, label, pool, len(pidxs))
        trio_summary.extend(srows)
        for sr in srows:
            if sr["markers"] == "tv":
                print(
                    f"[TRIO {label:36s}] refs={sr['refs']:2d} tv_sites={str(sr['sites_n']):>6s} peak={sr['peak_ll']:7.2f} "
                    f"gain={sr['gain_over_single_pair']:+7.2f} centres={sr['centres_within_2ll']} "
                    f"top={sr['top_templates'][:54]} (n<=2LL={sr['n_within_2ll']})",
                    flush=True,
                )
    return trio_summary


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage2-summary", type=Path, required=True)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--panel-jsonl", type=Path, action="append", default=[])
    ap.add_argument("--exclude-holds", type=Path, default=None)
    ap.add_argument("--tools-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()

    t0 = time.time()
    g_rows = read_tsv(args.stage2_summary)
    surface_connected = collect_surface_connected(args.panel_jsonl)
    print(f"Loaded {len(g_rows)} global Stage-2 rows; {len(surface_connected)} Track B surface-connected IDs", flush=True)

    trio_extra: dict[str, set[str]] = defaultdict(set)
    for _, pool, members in TRIO_SPECS:
        trio_extra[pool].update(members)

    pool_jobs: list[tuple[dict, list[tuple[str, str]]]] = []
    for pd in POOL_DEFS:
        tgs = set(pd["target_groups"])
        pairs = sorted({tuple(sorted((r["a"], r["b"]))) for r in g_rows if r.get("target_group") in tgs})
        if not pairs:
            continue
        pool_jobs.append((pd, pairs))
        mode = "non-minus" if pd["exclude_tv_guard"] else "all-UDG"
        print(f"  {pd['name']:28s} ({mode:9s}, r>={pd['peer_min_ratio']:.2f}): {len(pairs):2d} pairs", flush=True)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    results_by_pool: dict[str, tuple[list[dict], list[dict], list[dict]]] = {}

    with ProcessPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {
            ex.submit(
                run_one_pool, pd, pairs, trio_extra.get(pd["name"], set()),
                surface_connected, args.cohort_dir, args.prescreen_dir,
                args.exclude_holds, args.tools_dir, args.out_dir,
            ): pd["name"]
            for pd, pairs in pool_jobs
        }
        for fut in as_completed(futs):
            pname, pool_n, n_pairs, elapsed, srows, trows, prows = fut.result()
            results_by_pool[pname] = (srows, trows, prows)
            pos_n = sum(1 for r in srows if float(r["total_4way_12cm"] or 0) >= 12.0)
            print(f"[DONE {pname:28s}] pool_n={pool_n:4d} pairs={n_pairs:2d} pos12={pos_n:2d} ({elapsed:5.1f}s)", flush=True)

    all_summary: list[dict] = []
    all_tracts: list[dict] = []
    all_peers: list[dict] = []
    for pd, _ in pool_jobs:
        srows, trows, prows = results_by_pool[pd["name"]]
        all_summary.extend(srows)
        all_tracts.extend(trows)
        all_peers.extend(prows)

    write_tsv(args.out_dir / "local_sensitivity_summary.tsv", all_summary)
    write_tsv(args.out_dir / "local_sensitivity_tracts.tsv", all_tracts)
    write_tsv(args.out_dir / "local_sensitivity_peers.tsv", all_peers)

    trio_summary = run_trios(args.out_dir, args.tools_dir)
    write_tsv(args.out_dir / "local_sensitivity_trios.tsv", trio_summary)

    print(
        f"Completed 5 local pools + {len(TRIO_SPECS)} trios in {time.time()-t0:.1f}s: "
        f"{len(all_summary)} summary rows, {len(all_tracts)} tract rows, {len(trio_summary)} trio rows",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
