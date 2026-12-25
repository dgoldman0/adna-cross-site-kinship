#!/usr/bin/env python3
"""Regional local-peer sensitivity audit for all 37 positive global 4-way hits in Study 61
(plus pure-Neolithic / pure-WHG peer-drift tests and local Steppe checks on Berel/Akbeit).

Follows the global-kinship-screening guardrail: every regional bundle extracted with
select_cohort.py passes --registry and preserves both `isolated` and `connected` roles
so `--peer-exclude-col cohort_role=connected` stays intact.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

POOLS: list[dict] = [
    dict(
        name="local_steppe_east",
        panels=["steppe_altai", "xiongnu_mongolia", "iron_age_kazakhstan", "kazakh_elite_nomads", "xinjiang"],
        extra_countries_panels=[("carpathian_migration", ["Russia"])],
        peer_min_ratio=0.93,
        exclude_tv_guard=True,
        pairs=[
            ("ATS001.AG", "DA39.SG"),
            ("I19117.AG", "I32779.TW"),
            ("I19117.AG", "I25535.AG"),
            ("C3314.AG", "C3315.AG"),
            ("BRE012.AG", "BRE013.AG"),
            ("AKB001.AG", "AKB003"),
        ],
    ),
    dict(
        name="local_nw_eu",
        panels=["iron_age_nw_europe", "medieval_nw_europe", "viking_scandinavia", "sarmatian_wielbark"],
        peer_min_ratio=0.94,
        exclude_tv_guard=True,
        pairs=[
            ("CGG_2_023678.SG", "CGG_2_023691.SG"),
            ("CGG_2_023691.SG", "CGG_2_023700.SG"),
            ("CGG_2_023691.SG", "CGG_2_023698.SG"),
            ("CGG_2_023676.SG", "CGG_2_023707.SG"),
            ("CGG_2_022421.SG", "CGG_2_022461.SG"),
            ("PCA0051.SG", "PCA0059.SG"),
        ],
    ),
    dict(
        name="local_central_eu_med",
        panels=["carpathian_migration", "slavic_period", "roman_balkans", "medieval_mediterranean", "roman_italy"],
        peer_min_ratio=0.94,
        exclude_tv_guard=True,
        pairs=[
            ("ARK-17.SG", "ARK-36.SG"),
            ("ARK-17.SG", "ARK-29.SG"),
            ("RKC022.AG", "RKF150.AG"),
            ("CSK022.AG", "CSK035.AG"),
            ("RKF007.AG", "RKF047.AG"),
            ("BRC004_Brucken", "BRC025_Brucken"),
            ("I13833.AG.TW", "I13836.AG.TW"),
        ],
    ),
    dict(
        name="local_ce_ba_neo",
        panels=["central_europe_steppe_ba", "central_europe_neolithic_ca"],
        peer_min_ratio=0.93,
        exclude_tv_guard=True,
        pairs=[
            ("I7249.SG", "I7278.SG"),
            ("I7286.SG", "I7290.AG"),
            ("Aes1.AG", "Aes12.AG"),
            ("Aes18.AG", "Aes4.AG"),
            ("Aes10.AG", "Aes23.AG"),
            ("I11933.AG", "I21843.AG"),
            ("I10010.AG", "I8795.AG"),
            ("I21896.AG", "I5107.SG"),
            ("KH150189_KH150632_KH150636.SG", "KH150627.SG"),
            ("OST003.AG", "TGM009.AG"),
        ],
    ),
    dict(
        name="local_pure_presteppe_neo",
        panels=["central_europe_neolithic_ca"],
        peer_min_ratio=0.92,
        exclude_tv_guard=True,
        pairs=[
            ("Aes1.AG", "Aes12.AG"),
            ("Aes18.AG", "Aes4.AG"),
            ("Aes10.AG", "Aes23.AG"),
            ("I11933.AG", "I21843.AG"),
            ("I10010.AG", "I8795.AG"),
            ("I21896.AG", "I5107.SG"),
            ("KH150189_KH150632_KH150636.SG", "KH150627.SG"),
            ("OST003.AG", "TGM009.AG"),
        ],
    ),
    dict(
        name="local_pure_whg",
        panels=["central_europe_neolithic_ca", "pontic_volga_steppe_ba"],
        max_mean_ce=-4800,
        peer_min_ratio=0.85,
        exclude_tv_guard=False,
        pairs=[
            ("OST003.AG", "TGM009.AG"),
            ("OST002.AG", "TGM009.AG"),
        ],
    ),
    dict(
        name="local_pv_steppe",
        panels=["pontic_volga_steppe_ba"],
        peer_min_ratio=0.93,
        exclude_tv_guard=True,
        pairs=[
            ("MK5001.AG", "VS5001.AG"),
            ("I32851.TW", "I32868.TW"),
            ("I32851.TW", "I32871.TW"),
            ("I8282.TW", "I8286.TW"),
            ("I12962.AG", "I8437.AG"),
            ("I11030.AG", "I8448.AG"),
            ("I8448.AG", "I8450.AG"),
            ("I8450.AG", "I8455.AG"),
        ],
    ),
    dict(
        name="local_caucasus_maykop",
        panels=["lake_sevan", "pontic_volga_steppe_ba", "middle_east", "roman_anatolia"],
        peer_min_ratio=0.93,
        exclude_tv_guard=True,
        pairs=[
            ("MK5001.AG", "VS5001.AG"),
            ("I19323.AG", "R11536.SG"),
            ("I14618.AG", "I14620.AG"),
        ],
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--prescreen-dir", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--exclude-holds", type=Path, required=True)
    ap.add_argument("--tools-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    roster = {r["genetic_id"]: r for r in read_tsv(args.cohort_dir / "panel.tsv")}
    # Map people -> mean_ce from panel.jsonl for pure_whg date filtering
    mean_ce: dict[str, float] = {}
    for line in (args.cohort_dir / "panel.jsonl").read_text(encoding="utf-8").splitlines():
        d = json.loads(line)
        if d.get("kind") == "person":
            mc = d.get("mean_ce")
            if mc not in (None, "", ".."):
                try:
                    mean_ce[d["id"]] = float(mc)
                except ValueError:
                    pass

    env = dict(os.environ)
    env["PYTHONPATH"] = str(args.tools_dir.parent.parent)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    args.out_dir.mkdir(parents=True, exist_ok=True)
    with np.load(args.prescreen_dir / "embedding.npz", allow_pickle=False) as z:
        emb_gids = [str(x) for x in z["genetic_id"]]
        emb_pos = {g: i for i, g in enumerate(emb_gids)}
        emb_full = {k: z[k] for k in z.files}

    all_summary: list[dict] = []
    all_tracts: list[dict] = []

    for pool in POOLS:
        pname = pool["name"]
        pdir = args.out_dir / pname
        pdir.mkdir(parents=True, exist_ok=True)
        target_ids = sorted({g for pair in pool["pairs"] for g in pair})

        # Select matching IDs cleanly (preserving both isolated and connected roles!)
        wanted_ids: set[str] = set(target_ids)
        pnl_set = set(pool["panels"])
        extra_cp = pool.get("extra_countries_panels", [])
        max_mc = pool.get("max_mean_ce")
        for gid, r in roster.items():
            op = r.get("owning_panel", "")
            cty = r.get("country", "")
            in_pnl = op in pnl_set
            if not in_pnl:
                for ep, ectys in extra_cp:
                    if op == ep and cty in ectys:
                        in_pnl = True
                        break
            if not in_pnl:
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
            "name": f"study61_{pname}",
            "roles": [
                {"role": "isolated", "where": {"ids_file": "pool_ids.txt", "family_singletons_only": True}},
                {"role": "connected", "where": {"ids_file": "pool_ids.txt", "not": {"family_singletons_only": True}}},
            ],
            "exclude": {"reserved": True},
        }
        spec_path = pdir / "spec.json"
        spec_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")

        bdir = pdir / "bundle"
        if not (bdir / "panel.npz").exists():
            subprocess.run([
                sys.executable, str(args.tools_dir / "select_cohort.py"), "bundle",
                "--bundle", str(args.cohort_dir),
                "--registry", str(args.registry),
                "--spec", str(spec_path),
                "--out", str(bdir),
            ], check=True, env=env)

        # Slice global kin-free embedding.npz to exact regional bundle genetic_id order
        sub_gids = [r["genetic_id"] for r in read_tsv(bdir / "panel.tsv")]
        sub_idx = np.array([emb_pos[g] for g in sub_gids], dtype=np.int64)
        sub_emb_path = pdir / "embedding_sub.npz"
        payload = dict(
            genetic_id=np.asarray(sub_gids, dtype=str),
            snp_sha256=emb_full["snp_sha256"],
            embedding=emb_full["embedding"][sub_idx],
            n_called=emb_full["n_called"][sub_idx],
            n_called_tv=emb_full["n_called_tv"][sub_idx],
            rank=emb_full["rank"],
            seed=emb_full["seed"],
            basis_profiles=emb_full["basis_profiles"],
        )
        if "r_all" in emb_full:
            payload["r_all"] = emb_full["r_all"][np.ix_(sub_idx, sub_idx)]
        np.savez_compressed(sub_emb_path, **payload)

        pairs_path = pdir / "pairs.tsv"
        with pairs_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["a", "b"])
            for a, b in pool["pairs"]:
                w.writerow(sorted((a, b)))

        s2dir = pdir / "stage2"
        cmd = [
            sys.executable, str(args.tools_dir / "stage2_validate.py"),
            "--bundle", str(bdir),
            "--embedding", str(sub_emb_path),
            "--pairs-tsv", str(pairs_path),
            "--exclude-pairs", str(args.exclude_holds),
            "--peer-exclude-col", "cohort_role=connected",
            "--peer-min-ratio", str(pool["peer_min_ratio"]),
            "--null-peers", "15",
            "--with-pedigree-model", "--with-genetic-kinship", "--loco",
            "--out", str(s2dir),
        ]
        if pool["exclude_tv_guard"]:
            cmd.extend(["--peer-exclude-col", "tv_only_guard=1"])
        subprocess.run(cmd, check=True, env=env)

        # Summarize peer composition
        p_pnl: dict[tuple[str, str], Counter] = defaultdict(Counter)
        for pr in read_tsv(s2dir / "peers.tsv"):
            pk = tuple(sorted((pr["a"], pr["b"])))
            pid = pr.get("peer") or pr.get("peer_id") or ""
            p_pnl[pk][roster.get(pid, {}).get("owning_panel", "unknown")] += 1

        for r in read_tsv(s2dir / "validation_summary.tsv"):
            pk = tuple(sorted((r["a"], r["b"])))
            top3 = ",".join(f"{k}:{v}" for k, v in p_pnl[pk].most_common(3))
            row = dict(local_pool=pname, peers_top3=top3)
            row.update(r)
            all_summary.append(row)
        for tr in read_tsv(s2dir / "tracts.tsv"):
            trow = dict(local_pool=pname)
            trow.update(tr)
            all_tracts.append(trow)

        print(f"[{pname}] pool_n={len(wanted_ids)}, pairs={len(pool['pairs'])} complete.", flush=True)

    write_tsv(args.out_dir / "local_sensitivity_summary.tsv", all_summary)
    write_tsv(args.out_dir / "local_sensitivity_tracts.tsv", all_tracts)

    print("\n=== REGIONAL LOCAL-PEER SENSITIVITY SUMMARY ===")
    for r in all_summary:
        print(
            f"{r['local_pool']:24s} {r['a']} x {r['b']} | peers={r['peers_selected']:2s} [{r['peers_top3']}] | "
            f"4w={r['total_4way_cm']}/{r['total_4way_12cm']}cM (n={r['n_tracts_4way']}, 0null={r['zero_null_tracts_all']}/{r['zero_null_tracts_tv']}) "
            f"sub={r['genome_sub_median']} ({r['common_4way_sub_both6']}/6) "
            f"GK={r['gk_best_tv']}({r['gk_llr_all']}/{r['gk_llr_tv']}, LOCO={r['loco_tv']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
