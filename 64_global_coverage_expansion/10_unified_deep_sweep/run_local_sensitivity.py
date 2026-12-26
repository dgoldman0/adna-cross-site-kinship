#!/usr/bin/env python3
"""Regional ancestry-matched local-peer sensitivity audit for all 123 positive global
4-way hits in Study 64 Wave 5 (plus 12 high-GK 0-cM cross-site / rescue leads).

Follows the global-kinship-screening guardrail: every regional bundle extracted with
select_cohort.py passes --registry and preserves both `isolated` and `connected` roles
so `--peer-exclude-col cohort_role=connected` stays intact.

Runs two complementary audit families:
  1. Primary regional non-minus peer pools (`exclude_tv_guard=True`) covering 100% of
     the 123 positive global hits and 12 high-GK 0-cM leads.
  2. Strict local all-UDG / sub-regional pocket pools (`exclude_tv_guard=False`,
     relying on the transversion channel) for groups where global non-minus filtering
     borrowed mismatched distant panels (Baikal/Far East/Devil's Gate/Kamchatka/Zhaodong,
     Jomon/Japan-Korea, Cape HG & Shum Laka Africa, Aboriginal Australia, Tarim EMBA,
     Mesolithic CHG Kotias Klde, Tibet/SW China, and South Caucasus ss.minus).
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


EXTRA_ZERO_CM_PAIRS: list[tuple[str, str]] = [
    ("YPN002.SG", "YPN032.SG"),
    ("THL002.SG", "YPN027.SG"),
    ("I11048.AG.TW", "I20549.AG"),
    ("I10998.AG", "I11048.AG.TW"),
    ("I15933.SG", "yak024.SG"),
    ("I11696.AG", "I14000.AG"),
    ("KPT004.AG", "ZPL001.AG"),
    ("DZN004_ss", "NDZ004_ss"),
    ("C050.AG", "CSP046.AG"),
    ("BQ4584.AG", "BQ4618.AG"),
    ("I10998.AG", "I20547.AG"),
    ("I20547.AG", "I20549.AG"),
]

# Sites in east_asia_tibet_sw routed to Tibet/Himalaya vs SE-Asia/SW-China
TIBET_HIMALAYA_SITES = {
    "Qulongsazha", "Zongri", "Gebusailu", "Kyang", "Mebrak Tomb", "Lubrak", "Udegram",
}

BAIKAL_FAREAST_SITES_SUBSTR = (
    "Shamanka", "Glazkovo", "Ust'-Ida", "Ust'-Belaya", "Pomazkino", "Kamenka-2",
    "Devil's-Gate", "Boismana", "Kamchatka", "Ol'skaia", "Zhigalovo", "Makrushyno",
    "Zhaodong", "BeiQian", "Marzyn-Khutul", "Kharuulyn-Gozgor", "Arbulag",
)

JOMON_IDS = {
    "I13886.AG", "JpKo13.SG", "I13883.AG", "NAG019.AG.SG",
    "I13884.AG", "JpKo2.SG", "JpHi01.SG", "TYJ001.AG.SG",
}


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


def build_pools(stage2_rows: list[dict[str, str]]) -> list[dict]:
    by_pair = {tuple(sorted((r["a"], r["b"]))): r for r in stage2_rows}
    active_keys: list[tuple[str, str]] = []
    for r in stage2_rows:
        if float(r["total_4way_cm"] or 0) > 0:
            active_keys.append(tuple(sorted((r["a"], r["b"]))))
    for a, b in EXTRA_ZERO_CM_PAIRS:
        pk = tuple(sorted((a, b)))
        if pk in by_pair and pk not in active_keys:
            active_keys.append(pk)

    buckets: dict[str, set[tuple[str, str]]] = defaultdict(set)

    for pk in active_keys:
        r = by_pair[pk]
        pa, pb = r["panels_a"], r["panels_b"]
        sa, sb = r["site_a"], r["site_b"]
        ps = {pa, pb}

        # 1. Primary regional non-minus routing (100% coverage)
        if "south_caucasus" in ps:
            buckets["local_caucasus_nm"].add(pk)
            buckets["local_caucasus_alludg"].add(pk)
            if "KK1.SG" in pk or "NEO281.SG" in pk:
                buckets["local_chg_meso"].add(pk)
        elif "sub_saharan_africa" in ps:
            buckets["local_africa_nm"].add(pk)
            buckets["local_africa_alludg"].add(pk)
        elif "oceania_australia_ext" in ps or "oceania_isea" in ps:
            buckets["local_oceania_nm"].add(pk)
            buckets["local_oceania_alludg"].add(pk)
        elif "mainland_se_asia" in ps:
            buckets["local_se_asia_sw_nm"].add(pk)
            buckets["local_tibet_sw_alludg"].add(pk)
        elif "south_asia_himalayas" in ps:
            buckets["local_tibet_himalaya_nm"].add(pk)
            if sa != "Udegram" and sb != "Udegram":
                buckets["local_tibet_sw_alludg"].add(pk)
        elif "east_asia_tibet_sw" in ps:
            if sa in TIBET_HIMALAYA_SITES or sb in TIBET_HIMALAYA_SITES:
                buckets["local_tibet_himalaya_nm"].add(pk)
            else:
                buckets["local_se_asia_sw_nm"].add(pk)
            buckets["local_tibet_sw_alludg"].add(pk)
        elif "east_asia_plains_ne_jp_kr" in ps:
            buckets["local_east_asia_plains_nm"].add(pk)
            if pk[0] in JOMON_IDS or pk[1] in JOMON_IDS:
                buckets["local_jomon_jp_kr"].add(pk)
            else:
                buckets["local_baikal_fareast_alludg"].add(pk)
        elif "siberia_far_east" in ps or "central_asia_bmac_steppe" in ps:
            buckets["local_siberia_steppe_nm"].add(pk)
            if any(sub in sa or sub in sb for sub in BAIKAL_FAREAST_SITES_SUBSTR):
                buckets["local_baikal_fareast_alludg"].add(pk)
            if "GMGM1.SG" in pk or "L5209.AG.SG" in pk:
                buckets["local_tarim_alludg"].add(pk)
        else:
            raise ValueError(f"Unrouted pair {pk} panels={ps}")

    pool_defs = [
        dict(
            name="local_caucasus_nm",
            panels=["south_caucasus", "lake_sevan", "middle_east", "roman_anatolia", "aegean_anatolia_ba", "jewish"],
            peer_min_ratio=0.92,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_caucasus_alludg",
            panels=["south_caucasus", "lake_sevan"],
            peer_min_ratio=0.92,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_chg_meso",
            panels=["south_caucasus", "lake_sevan", "middle_east", "pontic_volga_steppe_ba"],
            max_mean_ce=-4500.0,
            peer_min_ratio=0.85,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_se_asia_sw_nm",
            panels=["mainland_se_asia", "east_asia_tibet_sw", "east_asia_plains_ne_jp_kr"],
            peer_min_ratio=0.91,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_tibet_himalaya_nm",
            panels=["east_asia_tibet_sw", "south_asia_himalayas", "dulan", "east_asia_plains_ne_jp_kr", "central_asia_bmac_steppe"],
            peer_min_ratio=0.91,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_tibet_sw_alludg",
            panels=["east_asia_tibet_sw", "south_asia_himalayas", "dulan", "mainland_se_asia"],
            peer_min_ratio=0.90,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_east_asia_plains_nm",
            panels=["east_asia_plains_ne_jp_kr", "east_asia_tibet_sw", "siberia_far_east", "mainland_se_asia"],
            peer_min_ratio=0.91,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_jomon_jp_kr",
            panels=["east_asia_plains_ne_jp_kr"],
            countries=["Japan", "South Korea", "Korea"],
            peer_min_ratio=0.68,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_siberia_steppe_nm",
            panels=["siberia_far_east", "central_asia_bmac_steppe", "steppe_altai", "xiongnu_mongolia", "iron_age_kazakhstan", "pontic_volga_steppe_ba", "xinjiang"],
            peer_min_ratio=0.92,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_baikal_fareast_alludg",
            panels=["siberia_far_east", "east_asia_plains_ne_jp_kr", "central_asia_bmac_steppe", "xiongnu_mongolia"],
            peer_min_ratio=0.90,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_tarim_alludg",
            panels=["central_asia_bmac_steppe", "xinjiang"],
            countries=["China"],
            peer_min_ratio=0.85,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_africa_nm",
            panels=["sub_saharan_africa", "swahili_coast", "nubia_kulubnarti"],
            peer_min_ratio=0.85,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_africa_alludg",
            panels=["sub_saharan_africa"],
            peer_min_ratio=0.80,
            exclude_tv_guard=False,
        ),
        dict(
            name="local_oceania_nm",
            panels=["oceania_australia_ext", "oceania_isea"],
            peer_min_ratio=0.85,
            exclude_tv_guard=True,
        ),
        dict(
            name="local_oceania_alludg",
            panels=["oceania_australia_ext", "oceania_isea"],
            peer_min_ratio=0.80,
            exclude_tv_guard=False,
        ),
    ]

    pools = []
    for pd in pool_defs:
        pairs = sorted(buckets[pd["name"]])
        if not pairs:
            continue
        pd = dict(pd)
        pd["pairs"] = pairs
        pools.append(pd)
    return pools


def run_one_pool(
    pool: dict,
    cohort_dir: Path,
    prescreen_dir: Path,
    registry: Path,
    exclude_holds: Path,
    tools_dir: Path,
    out_dir: Path,
) -> tuple[str, int, int, float, list[dict], list[dict]]:
    t0 = time.time()
    pname = pool["name"]
    pdir = out_dir / pname
    pdir.mkdir(parents=True, exist_ok=True)

    roster = {r["genetic_id"]: r for r in read_tsv(cohort_dir / "panel.tsv")}
    mean_ce: dict[str, float] = {}
    if pool.get("max_mean_ce") is not None:
        for line in (cohort_dir / "panel.jsonl").read_text(encoding="utf-8").splitlines():
            d = json.loads(line)
            if d.get("kind") == "person" and d.get("mean_ce") not in (None, "", ".."):
                try:
                    mean_ce[d["id"]] = float(d["mean_ce"])
                except ValueError:
                    pass

    target_ids = sorted({g for pair in pool["pairs"] for g in pair})
    wanted_ids: set[str] = set(target_ids)
    pnl_set = set(pool["panels"])
    cty_set = set(pool["countries"]) if pool.get("countries") else None
    max_mc = pool.get("max_mean_ce")

    for gid, r in roster.items():
        if r.get("owning_panel", "") not in pnl_set:
            continue
        if cty_set is not None and r.get("country", "") not in cty_set:
            continue
        if max_mc is not None:
            mc = mean_ce.get(gid)
            if mc is None or mc > max_mc:
                continue
        wanted_ids.add(gid)

    ids_file = pdir / "pool_ids.txt"
    ids_file.write_text("\n".join(sorted(wanted_ids)) + "\n", encoding="utf-8")

    spec = {
        "cohort_schema": 1,
        "name": f"study64_{pname}",
        "roles": [
            {"role": "isolated", "where": {"ids_file": "pool_ids.txt", "family_singletons_only": True}},
            {"role": "connected", "where": {"ids_file": "pool_ids.txt", "not": {"family_singletons_only": True}}},
        ],
        "exclude": {"reserved": True},
    }
    spec_path = pdir / "spec.json"
    spec_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")

    env = dict(os.environ)
    env["PYTHONPATH"] = str(tools_dir.parent.parent)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    bdir = pdir / "bundle"
    if not (bdir / "panel.npz").exists():
        subprocess.run([
            sys.executable, str(tools_dir / "select_cohort.py"), "bundle",
            "--bundle", str(cohort_dir),
            "--registry", str(registry),
            "--spec", str(spec_path),
            "--out", str(bdir),
        ], check=True, env=env, stdout=subprocess.DEVNULL)

    sub_emb_path = pdir / "embedding_sub.npz"
    if not sub_emb_path.exists():
        with np.load(prescreen_dir / "embedding.npz", allow_pickle=False) as z:
            emb_gids = [str(x) for x in z["genetic_id"]]
            emb_pos = {g: i for i, g in enumerate(emb_gids)}
            sub_gids = [r["genetic_id"] for r in read_tsv(bdir / "panel.tsv")]
            sub_idx = np.array([emb_pos[g] for g in sub_gids], dtype=np.int64)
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
        for a, b in pool["pairs"]:
            w.writerow(sorted((a, b)))

    s2dir = pdir / "stage2"
    if not (s2dir / "validation_summary.tsv").exists():
        cmd = [
            sys.executable, str(tools_dir / "stage2_validate.py"),
            "--bundle", str(bdir),
            "--embedding", str(sub_emb_path),
            "--pairs-tsv", str(pairs_path),
            "--exclude-pairs", str(exclude_holds),
            "--peer-exclude-col", "cohort_role=connected",
            "--peer-min-ratio", str(pool["peer_min_ratio"]),
            "--null-peers", "15",
            "--with-pedigree-model", "--with-genetic-kinship", "--loco",
            "--out", str(s2dir),
        ]
        if pool["exclude_tv_guard"]:
            cmd.extend(["--peer-exclude-col", "tv_only_guard=1"])
        subprocess.run(cmd, check=True, env=env, stdout=subprocess.DEVNULL)

    p_pnl: dict[tuple[str, str], Counter] = defaultdict(Counter)
    p_cty: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for pr in read_tsv(s2dir / "peers.tsv"):
        pk = tuple(sorted((pr["a"], pr["b"])))
        pid = pr.get("peer") or pr.get("peer_id") or ""
        rr = roster.get(pid, {})
        p_pnl[pk][rr.get("owning_panel", "unknown")] += 1
        p_cty[pk][rr.get("country", "unknown")] += 1

    srows = []
    for r in read_tsv(s2dir / "validation_summary.tsv"):
        pk = tuple(sorted((r["a"], r["b"])))
        top3_p = ",".join(f"{k}:{v}" for k, v in p_pnl[pk].most_common(3))
        top3_c = ",".join(f"{k}:{v}" for k, v in p_cty[pk].most_common(3))
        row = dict(
            local_pool=pname,
            pool_mode="non_minus" if pool["exclude_tv_guard"] else "all_udg",
            peers_top3_panels=top3_p,
            peers_top3_countries=top3_c,
        )
        row.update(r)
        srows.append(row)

    trows = []
    for tr in read_tsv(s2dir / "tracts.tsv"):
        trow = dict(local_pool=pname, pool_mode="non_minus" if pool["exclude_tv_guard"] else "all_udg")
        trow.update(tr)
        trows.append(trow)

    elapsed = time.time() - t0
    return pname, len(wanted_ids), len(pool["pairs"]), elapsed, srows, trows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage2-summary", type=Path, required=True)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--exclude-holds", type=Path, required=True)
    ap.add_argument("--tools-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    stage2_rows = read_tsv(args.stage2_summary)
    pools = build_pools(stage2_rows)
    total_evals = sum(len(p["pairs"]) for p in pools)
    uniq_pairs = {pk for p in pools for pk in p["pairs"]}
    print(f"Built {len(pools)} regional pools covering {len(uniq_pairs)} unique pairs ({total_evals} pair-pool evaluations):", flush=True)
    for p in pools:
        mode = "non-minus" if p["exclude_tv_guard"] else "all-UDG"
        print(f"  {p['name']:28s} ({mode:9s}, r>={p['peer_min_ratio']:.2f}): {len(p['pairs']):3d} pairs", flush=True)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    results_by_pool: dict[str, tuple[list[dict], list[dict]]] = {}

    with ProcessPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {
            ex.submit(
                run_one_pool, p, args.cohort_dir, args.prescreen_dir,
                args.registry, args.exclude_holds, args.tools_dir, args.out_dir,
            ): p["name"]
            for p in pools
        }
        for fut in as_completed(futs):
            pname, pool_n, n_pairs, elapsed, srows, trows = fut.result()
            results_by_pool[pname] = (srows, trows)
            pos_n = sum(1 for r in srows if float(r["total_4way_12cm"] or 0) >= 12.0)
            print(f"[DONE {pname:28s}] pool_n={pool_n:4d} pairs={n_pairs:3d} pos12={pos_n:3d} ({elapsed:5.1f}s)", flush=True)

    all_summary: list[dict] = []
    all_tracts: list[dict] = []
    for p in pools:
        srows, trows = results_by_pool[p["name"]]
        all_summary.extend(srows)
        all_tracts.extend(trows)

    write_tsv(args.out_dir / "local_sensitivity_summary.tsv", all_summary)
    write_tsv(args.out_dir / "local_sensitivity_tracts.tsv", all_tracts)
    print(f"Wrote {len(all_summary)} summary rows and {len(all_tracts)} tract rows to {args.out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
