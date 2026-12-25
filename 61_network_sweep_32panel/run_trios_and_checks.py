#!/usr/bin/env python3
"""Run strict Central European WHG peer check on OST003 x TGM009, Brandýsek/Maykop follow-ups,
and 23 unordered 152-history joint Genetic Kinship trios on regional non-minus local-peer bundles.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


TRIOS: list[tuple[str, str, tuple[str, str, str]]] = [
    ("Jura_023691_678_698", "local_nw_eu", ("CGG_2_023678.SG", "CGG_2_023691.SG", "CGG_2_023698.SG")),
    ("Jura_023691_678_700", "local_nw_eu", ("CGG_2_023678.SG", "CGG_2_023691.SG", "CGG_2_023700.SG")),
    ("Jura_023691_698_700", "local_nw_eu", ("CGG_2_023691.SG", "CGG_2_023698.SG", "CGG_2_023700.SG")),
    ("Jura_Parancot_676_707_700", "local_nw_eu", ("CGG_2_023676.SG", "CGG_2_023700.SG", "CGG_2_023707.SG")),
    ("Kowalewko_31_51_59", "local_nw_eu", ("PCA0031.SG", "PCA0051.SG", "PCA0059.SG")),
    ("Arkus_17_29_36", "local_central_eu_med", ("ARK-17.SG", "ARK-29.SG", "ARK-36.SG")),
    ("Arkus_17_36_50", "local_central_eu_med", ("ARK-17.SG", "ARK-36.SG", "ARK-50.SG")),
    ("Rakoczifalva_022_044_150", "local_central_eu_med", ("RKC022.AG", "RKC044.AG", "RKF150.AG")),
    ("Csokorgasse_022_035_039", "local_central_eu_med", ("CSK022.AG", "CSK035.AG", "CSK039.AG")),
    ("Brandysek_7249_7271_7278", "local_ce_ba_neo", ("I7249.SG", "I7271.AG", "I7278.SG")),
    ("Aesch_1_12_24", "local_ce_ba_neo", ("Aes1.AG", "Aes12.AG", "Aes24.AG")),
    ("Aesch_10_12_23", "local_pure_presteppe_neo", ("Aes10.AG", "Aes12.AG", "Aes23.AG")),
    ("Aesch_4_13_18", "local_ce_ba_neo", ("Aes4.AG", "Aes13.AG", "Aes18.AG")),
    ("Polgar_Ferencihat_11929_11933_21843", "local_pure_presteppe_neo", ("I11929.AG", "I11933.AG", "I21843.AG")),
    ("Polgar_Basatanya_10010_5107_8795", "local_pure_presteppe_neo", ("I10010.AG", "I5107.SG", "I8795.AG")),
    ("Polgar_Basatanya_21896_5107_8795", "local_pure_presteppe_neo", ("I21896.AG", "I5107.SG", "I8795.AG")),
    ("Evdyk1_32851_32868_32871", "local_pv_steppe", ("I32851.TW", "I32868.TW", "I32871.TW")),
    ("Murzikha2_11030_8448_8450", "local_pv_steppe", ("I11030.AG", "I8448.AG", "I8450.AG")),
    ("Murzikha2_8448_8450_8455", "local_pv_steppe", ("I8448.AG", "I8450.AG", "I8455.AG")),
    ("Sakhtysh2_12962_8437_NEO193", "local_pv_steppe", ("I12962.AG", "I8437.AG", "NEO193.AG.TW")),
    ("Maykop_MK5001_VIN001_VS5001", "local_caucasus_maykop", ("MK5001.AG", "VIN001.AG", "VS5001.AG")),
    ("Maykop_ESY005_MK5001_VS5001", "local_caucasus_maykop", ("ESY005.AG", "MK5001.AG", "VS5001.AG")),
    ("Ostorf_TGM_ce_neo", "local_ce_ba_neo", ("OST002.AG", "OST003.AG", "TGM009.AG")),
    ("Ostorf_TGM_pure_whg", "local_pure_whg", ("OST002.AG", "OST003.AG", "TGM009.AG")),
    ("Uralic_19117_25535_32779", "local_steppe_east", ("I19117.AG", "I25535.AG", "I32779.TW")),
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


def select_trio_peers(
    rows: list[dict[str, str]],
    emb: np.ndarray,
    r_all: np.ndarray | None,
    n_called: np.ndarray,
    trio_idxs: list[int],
    k: int = 30,
    min_snps: int = 200_000,
    min_ratio: float = 0.93,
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
        # Single-pair models have templates starting with onlyAB_, onlyAC_, onlyBC_, siblingsAB/AC/BC, unrelated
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--local-dir", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--exclude-holds", type=Path, required=True)
    ap.add_argument("--tools-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    sys.path.insert(0, str(args.tools_dir))
    sys.path.insert(0, str(args.tools_dir.parent.parent))
    import prescreen_global as pg
    from genetic_kinship import fit_unordered_trio

    env = dict(os.environ)
    env["PYTHONPATH"] = str(args.tools_dir.parent.parent)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Extra targeted Stage-2 checks:
    #    (a) Strict Central-European-only WHG peer pool (ZERO pontic_volga EHG!) for OST003 x TGM009
    #    (b) Brandýsek I7249.SG x I7271.SG on local_ce_ba_neo
    #    (c) Maykop MK5001 x VS5001 & MK5001 x VIN001 on local_pv_steppe all-UDG (incl ss.minus peers)
    roster = {r["genetic_id"]: r for r in read_tsv(args.cohort_dir / "panel.tsv")}
    mean_ce: dict[str, float] = {}
    for line in (args.cohort_dir / "panel.jsonl").read_text(encoding="utf-8").splitlines():
        d = json.loads(line)
        if d.get("kind") == "person" and d.get("mean_ce") not in (None, "", ".."):
            try:
                mean_ce[d["id"]] = float(d["mean_ce"])
            except ValueError:
                pass

    with np.load(args.prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        emb_gids = [str(x) for x in z["genetic_id"]]
        emb_pos = {g: i for i, g in enumerate(emb_gids)}
        emb_full = {k: z[k] for k in z.files}

    # Build strict CE-WHG pool (all central_europe_neolithic_ca profiles with mean_ce <= -4500 or Ostorf/Blätterhöhle/Tangermünde/WHG sites)
    ce_whg_sites = ("Fredenwalde", "Urdhöhle", "Dürrenberg", "Drigge", "Criewen", "Tiszaszőlős", "Brześć", "Ostorf", "Blätterhöhle", "Tangermünde", "Spiekeroog", "Bockstein", "Falkenstein", "Baltrum")
    ce_whg_ids = {"OST003.AG", "OST002.AG", "TGM009.AG"}
    for gid, rr in roster.items():
        if rr.get("owning_panel") != "central_europe_neolithic_ca":
            continue
        mc = mean_ce.get(gid)
        site = rr.get("site", "")
        if (mc is not None and mc <= -5500) or any(s in site for s in ce_whg_sites):
            ce_whg_ids.add(gid)

    extra_rows = []
    # (a) Strict CE-WHG check on OST003 x TGM009
    wdir = args.out_dir / "strict_ce_whg"
    wdir.mkdir(parents=True, exist_ok=True)
    (wdir / "pool_ids.txt").write_text("\n".join(sorted(ce_whg_ids)) + "\n", encoding="utf-8")
    spec = {
        "cohort_schema": 1,
        "name": "study61_strict_ce_whg",
        "roles": [
            {"role": "isolated", "where": {"ids_file": "pool_ids.txt", "family_singletons_only": True}},
            {"role": "connected", "where": {"ids_file": "pool_ids.txt", "not": {"family_singletons_only": True}}},
        ],
        "exclude": {"reserved": True},
    }
    (wdir / "spec.json").write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
    subprocess.run([
        sys.executable, str(args.tools_dir / "select_cohort.py"), "bundle",
        "--bundle", str(args.cohort_dir), "--registry", str(args.registry),
        "--spec", str(wdir / "spec.json"), "--out", str(wdir / "bundle"),
    ], check=True, env=env)
    sub_gids = [r["genetic_id"] for r in read_tsv(wdir / "bundle/panel.tsv")]
    sub_idx = np.array([emb_pos[g] for g in sub_gids], dtype=np.int64)
    np.savez_compressed(
        wdir / "embedding_sub.npz",
        genetic_id=np.asarray(sub_gids, dtype=str),
        snp_sha256=emb_full["snp_sha256"],
        embedding=emb_full["embedding"][sub_idx],
        n_called=emb_full["n_called"][sub_idx],
        n_called_tv=emb_full["n_called_tv"][sub_idx],
        rank=emb_full["rank"], seed=emb_full["seed"], basis_profiles=emb_full["basis_profiles"],
        r_all=emb_full["r_all"][np.ix_(sub_idx, sub_idx)],
    )
    write_tsv(wdir / "pairs.tsv", [dict(a="OST003.AG", b="TGM009.AG"), dict(a="OST002.AG", b="TGM009.AG")])
    subprocess.run([
        sys.executable, str(args.tools_dir / "stage2_validate.py"),
        "--bundle", str(wdir / "bundle"), "--embedding", str(wdir / "embedding_sub.npz"),
        "--pairs-tsv", str(wdir / "pairs.tsv"), "--exclude-pairs", str(args.exclude_holds),
        "--peer-exclude-col", "cohort_role=connected", "--peer-min-ratio", "0.85",
        "--null-peers", "15", "--with-pedigree-model", "--with-genetic-kinship", "--loco",
        "--out", str(wdir / "stage2"),
    ], check=True, env=env)
    for r in read_tsv(wdir / "stage2/validation_summary.tsv"):
        extra_rows.append(dict(check="strict_ce_whg", **r))

    # (b) Brandýsek I7249 x I7271 on local_ce_ba_neo
    bdir = args.out_dir / "brandysek_check"
    bdir.mkdir(parents=True, exist_ok=True)
    write_tsv(bdir / "pairs.tsv", [dict(a="I7249.SG", b="I7271.AG")])
    subprocess.run([
        sys.executable, str(args.tools_dir / "stage2_validate.py"),
        "--bundle", str(args.local_dir / "local_ce_ba_neo/bundle"),
        "--embedding", str(args.local_dir / "local_ce_ba_neo/embedding_sub.npz"),
        "--pairs-tsv", str(bdir / "pairs.tsv"), "--exclude-pairs", str(args.exclude_holds),
        "--peer-exclude-col", "cohort_role=connected", "--peer-exclude-col", "tv_only_guard=1",
        "--peer-min-ratio", "0.93", "--null-peers", "15",
        "--with-pedigree-model", "--with-genetic-kinship", "--loco",
        "--out", str(bdir / "stage2"),
    ], check=True, env=env)
    for r in read_tsv(bdir / "stage2/validation_summary.tsv"):
        extra_rows.append(dict(check="brandysek_local_ce", **r))

    # (c) Maykop MK5001 x VS5001 & MK5001 x VIN001 on local_pv_steppe ALL-UDG (incl ss.minus Maykop peers)
    mdir = args.out_dir / "maykop_alludg"
    mdir.mkdir(parents=True, exist_ok=True)
    write_tsv(mdir / "pairs.tsv", [dict(a="MK5001.AG", b="VS5001.AG"), dict(a="MK5001.AG", b="VIN001.AG")])
    subprocess.run([
        sys.executable, str(args.tools_dir / "stage2_validate.py"),
        "--bundle", str(args.local_dir / "local_pv_steppe/bundle"),
        "--embedding", str(args.local_dir / "local_pv_steppe/embedding_sub.npz"),
        "--pairs-tsv", str(mdir / "pairs.tsv"), "--exclude-pairs", str(args.exclude_holds),
        "--peer-exclude-col", "cohort_role=connected", "--peer-min-ratio", "0.93",
        "--null-peers", "15", "--with-pedigree-model", "--with-genetic-kinship", "--loco",
        "--out", str(mdir / "stage2"),
    ], check=True, env=env)
    for r in read_tsv(mdir / "stage2/validation_summary.tsv"):
        extra_rows.append(dict(check="maykop_pv_alludg", **r))

    write_tsv(args.out_dir / "extra_checks_summary.tsv", extra_rows)
    print("=== EXTRA TARGETED CHECKS ===")
    for r in extra_rows:
        print(
            f"{r['check']:20s} {r['a']} x {r['b']} | peers={r['peers_selected']} | "
            f"4w={r['total_4way_cm']}cM (0null={r['zero_null_tracts_all']}/{r['zero_null_tracts_tv']}) "
            f"sub={r['genome_sub_median']} ({r['common_4way_sub_both6']}/6) "
            f"GK={r['gk_best_tv']}({r['gk_llr_all']}/{r['gk_llr_tv']}, LOCO={r['loco_tv']})"
        )

    # 2. Unordered 152-history joint Genetic Kinship trios grouped by regional bundle
    pool_cache: dict[str, tuple] = {}
    trio_summary: list[dict] = []
    for label, pool, members in TRIOS:
        if pool not in pool_cache:
            bpath = args.local_dir / pool / "bundle"
            epath = args.local_dir / pool / "embedding_sub.npz"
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
            print(f"[SKIP trio {label}] missing member in {pool}: {[m for m in members if m not in gid_map]}")
            continue
        tidxs = [gid_map[m] for m in members]
        excl_tv = (pool != "local_pure_whg")
        min_r = 0.85 if pool == "local_pure_whg" else 0.92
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
                    f"[TRIO {label:32s}] refs={sr['refs']} tv_sites={sr['sites_n']} peak={sr['peak_ll']} "
                    f"gain={sr['gain_over_single_pair']:+7.2f} centres={sr['centres_within_2ll']} "
                    f"top={sr['top_templates'][:55]} (n<=2LL={sr['n_within_2ll']})",
                    flush=True,
                )

    write_tsv(args.out_dir / "trios_summary.tsv", trio_summary)
    print(f"Wrote {len(trio_summary)} trio rows to {args.out_dir / 'trios_summary.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
