#!/usr/bin/env python3
"""Run Study 71 Stage-2 global + 5-pool ancestry-matched local-peer validation on geekom.

Executes:
  1. Global 45-panel Stage-2 (`stage2_validate.py --workers 16`) on merged_45panel +
     prescreen_45panel/embedding.npz across all 121 targets.
  2. Carves 5 compact regional local-peer bundles from merged_45panel (marking Study 71
     surface-linked endpoints as cohort_role=connected so known relatives do not enter
     peer pools) and runs all 5 regional local-peer Stage-2 pools concurrently
     (3 workers per pool = 15 total threads, OPENBLAS_NUM_THREADS=1).
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic

import numpy as np


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def carve_bundle(
    merged_dir: Path,
    merged_rows: list[dict[str, str]],
    merged_fields: list[str],
    merged_gids: list[str],
    merged_mat: np.ndarray,
    snp_sha: str,
    keep_ids: set[str],
    out_dir: Path,
) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    idx = [i for i, g in enumerate(merged_gids) if g in keep_ids]
    sub_gids = [merged_gids[i] for i in idx]
    sub_set = set(sub_gids)
    sub_rows = [r for r in merged_rows if r["genetic_id"] in sub_set]
    row_map = {r["genetic_id"]: r for r in sub_rows}
    ordered_rows = [row_map[g] for g in sub_gids]
    write_tsv(out_dir / "panel.tsv", ordered_rows, merged_fields)
    sub_mat = merged_mat[idx]
    np.savez(
        out_dir / "panel.npz",
        genetic_id=np.array(sub_gids, dtype="U"),
        packed_mat=sub_mat,
        snp_sha256=np.array(snp_sha, dtype="U"),
    )
    dst_snp = out_dir / "markers.snp"
    if not dst_snp.exists():
        os.symlink(merged_dir / "markers.snp", dst_snp)
    return len(sub_gids)


def main() -> None:
    t0 = monotonic()
    root = Path(os.path.expanduser("~/adna-cross-site-kinship"))
    s71 = root / "71_west_eurasian_ancient_roots"
    gnd = Path(os.path.expanduser("~/genetic-network-discovery"))
    py = Path(os.path.expanduser("~/jewish-genetics/.venv_toolkit/bin/python"))
    s2_script = gnd / "tools" / "experimental" / "stage2_validate.py"
    merged_dir = s71 / "work" / "merged_45panel"
    emb_path = s71 / "work" / "prescreen_45panel" / "embedding.npz"
    work = s71 / "03_stage2_verification" / "work"

    # Load AADR dates/groups for accurate regional carving
    anno_meta: dict[str, dict[str, str]] = {}
    anno_path = root / "02_pacific" / "work" / "v66.p1_1240K.aadr.PUB.anno"
    with anno_path.open(encoding="utf-8", errors="replace", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for row in rd:
            if len(row) > 47:
                anno_meta[row[0].strip()] = dict(
                    bp=row[10].strip(), grp=row[14].strip(), ctry=row[16].strip(), udg=row[44].strip()
                )

    # Identify Study 71 surface-linked individuals so they are tagged cohort_role=connected
    s71_connected: set[str] = set()
    for pslug in ("01_anatolia_levant_early_neolithic", "02_europe_paleo_meso"):
        pjsonl = s71 / pslug / "outputs" / "panel.jsonl"
        if pjsonl.is_file():
            for line in pjsonl.open(encoding="utf-8"):
                obj = json.loads(line)
                if obj.get("kind") == "link":
                    s71_connected.add(obj["a"])
                    s71_connected.add(obj["b"])

    # Load merged_45panel and ensure cohort_role is populated cleanly for all rows
    with (merged_dir / "panel.tsv").open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        merged_fields = list(rd.fieldnames or [])
        merged_rows = list(rd)
    if "cohort_role" not in merged_fields:
        merged_fields.append("cohort_role")
    for r in merged_rows:
        if not r.get("cohort_role"):
            r["cohort_role"] = "connected" if r["genetic_id"] in s71_connected else "isolated"
        elif r["genetic_id"] in s71_connected:
            r["cohort_role"] = "connected"

    # Write clean updated panel.tsv copy in a lightweight wrapper dir for global Stage-2
    global_bundle = work / "bundle_global_45"
    global_bundle.mkdir(parents=True, exist_ok=True)
    write_tsv(global_bundle / "panel.tsv", merged_rows, merged_fields)
    for fn in ("panel.npz", "markers.snp"):
        dst = global_bundle / fn
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        os.symlink(merged_dir / fn, dst)

    env = os.environ.copy()
    env["PYTHONPATH"] = str(gnd)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    # 1. Run Global 45-panel Stage-2 with 16 shared-memory pair workers
    global_out = work / "stage2_global"
    if global_out.exists():
        shutil.rmtree(global_out)
    cmd_global = [
        "nice", "-n", "15", str(py), str(s2_script),
        "--bundle", str(global_bundle),
        "--embedding", str(emb_path),
        "--pairs-tsv", str(work / "stage2_targets.tsv"),
        "--exclude-pairs", str(work / "exclude_pairs.tsv"),
        "--out", str(global_out),
        "--workers", "16",
        "--het-policy", "reject",
        "--peer-exclude-col", "cohort_role=connected",
        "--peer-exclude-col", "tv_only_guard=1",
        "--peer-min-ratio", "0.94",
        "--null-peers", "15",
        "--with-pedigree-model",
        "--with-genetic-kinship",
        "--loco",
    ]
    print(f"[{monotonic()-t0:.1f}s] Running Global 45-panel Stage-2 (121 targets, 16 workers)...", flush=True)
    subprocess.run(cmd_global, env=env, check=True)
    print(f"[{monotonic()-t0:.1f}s] Global Stage-2 complete!", flush=True)

    # 2. Carve 5 regional ancestry-matched bundles from merged_45panel
    print(f"[{monotonic()-t0:.1f}s] Loading merged_45panel.npz to carve 5 regional local-peer bundles...", flush=True)
    with np.load(merged_dir / "panel.npz", allow_pickle=False) as z:
        merged_gids = [str(x) for x in z["genetic_id"]]
        merged_mat = np.array(z["packed_mat"], dtype=np.uint8)
        snp_sha = str(z["snp_sha256"])

    # Collect target endpoints per pool
    pool_targets: dict[str, set[str]] = {}
    for pool in ("local_anatolia_levant_nm", "local_anatolia_levant_all", "local_balkan_e_europe", "local_whg_w_europe", "local_eurasian_up"):
        tp = work / f"targets_{pool}.tsv"
        pts: set[str] = set()
        if tp.is_file():
            for r in read_tsv(tp):
                pts.add(r["a"])
                pts.add(r["b"])
        pool_targets[pool] = pts

    def row_bp(r: dict[str, str]) -> float:
        am = anno_meta.get(r["genetic_id"], {})
        try:
            return float(am.get("bp", -1))
        except ValueError:
            try:
                return 1950.0 - float(r.get("mean_ce", 1950))
            except ValueError:
                return -1.0

    def row_grp(r: dict[str, str]) -> str:
        return anno_meta.get(r["genetic_id"], {}).get("grp", "")

    anat_panels = {"anatolia_levant_early_neolithic", "middle_east", "aegean_anatolia_ba", "south_caucasus", "mediterranean"}
    balkan_panels = {"europe_paleo_meso", "pontic_volga_steppe_ba", "central_europe_neolithic_ca", "anatolia_levant_early_neolithic"}
    eu_whg_panels = {"europe_paleo_meso", "central_europe_neolithic_ca", "pontic_volga_steppe_ba"}
    up_panels = {"europe_paleo_meso", "anatolia_levant_early_neolithic", "siberia_far_east", "south_caucasus", "east_asia_plains_ne_jp_kr", "central_asia_bmac_steppe", "maghreb_canaries", "pontic_volga_steppe_ba", "central_europe_neolithic_ca"}

    sets: dict[str, set[str]] = {k: set(v) for k, v in pool_targets.items()}
    for r in merged_rows:
        gid = r["genetic_id"]
        op = r.get("owning_panel", "")
        bp = row_bp(r)
        grp = row_grp(r).lower()
        ctry = r.get("country", "") or anno_meta.get(gid, {}).get("ctry", "")

        # Pool 1 & 2: Anatolia/Levant/Near East + Aegean/Caucasus + Balkan EN (>=7500 BP)
        if op in anat_panels or (op == "europe_paleo_meso" and ctry in ("Greece", "Bulgaria", "Serbia", "Croatia", "Romania") and "_n" in grp):
            sets["local_anatolia_levant_nm"].add(gid)
            sets["local_anatolia_levant_all"].add(gid)

        # Pool 3: Balkan / Eastern Europe HG & Early Neolithic + Central Europe N + Pontic-Volga
        if op in balkan_panels and bp >= 5000:
            sets["local_balkan_e_europe"].add(gid)

        # Pool 4: Pure European WHG / Mesolithic (<16 ka) + German/Ukraine/Russia HG
        if op == "europe_paleo_meso" and bp < 16000:
            if not any(k in grp for k in ("_n", "_en", "_mn", "_ln", "neolithic")) or any(k in grp for k in ("meso", "_hg", "whg", "narva", "ertebolle", "swifterbant", "kunda")):
                sets["local_whg_w_europe"].add(gid)
        elif op in ("central_europe_neolithic_ca", "pontic_volga_steppe_ba") and bp >= 6800:
            if any(k in grp for k in ("meso", "_hg", "whg", "ehg", "shg", "hunter", "forager")) or bp >= 8000:
                sets["local_whg_w_europe"].add(gid)

        # Pool 5: Eurasian Upper Paleolithic & Epipaleolithic (>=10 ka) + European/Siberian/Caucasus Mesolithic (>=8 ka)
        if op in up_panels and bp >= 8000:
            sets["local_eurasian_up"].add(gid)

    pool_specs = [
        ("local_anatolia_levant_nm", 0.92, True),
        ("local_anatolia_levant_all", 0.85, False),
        ("local_balkan_e_europe", 0.92, True),
        ("local_whg_w_europe", 0.85, False),
        ("local_eurasian_up", 0.80, False),
    ]

    procs = []
    for pool, min_r, excl_tv in pool_specs:
        bdir = work / f"bundle_{pool}"
        n_prof = carve_bundle(merged_dir, merged_rows, merged_fields, merged_gids, merged_mat, snp_sha, sets[pool], bdir)
        odir = work / f"stage2_{pool}"
        if odir.exists():
            shutil.rmtree(odir)
        cmd = [
            "nice", "-n", "15", str(py), str(s2_script),
            "--bundle", str(bdir),
            "--pairs-tsv", str(work / f"targets_{pool}.tsv"),
            "--exclude-pairs", str(work / "exclude_pairs.tsv"),
            "--out", str(odir),
            "--workers", "3",
            "--het-policy", "reject",
            "--peer-exclude-col", "cohort_role=connected",
            "--peer-min-ratio", str(min_r),
            "--null-peers", "15",
            "--with-pedigree-model",
            "--with-genetic-kinship",
            "--loco",
        ]
        if excl_tv:
            cmd.extend(["--peer-exclude-col", "tv_only_guard=1"])
        logf = (work / f"{pool}.log").open("w", encoding="utf-8")
        print(f"[{monotonic()-t0:.1f}s] Spawning {pool} (bundle={n_prof} profiles, targets={len(read_tsv(work / f'targets_{pool}.tsv'))}, min_r={min_r}, excl_tv={excl_tv}, workers=3)", flush=True)
        p = subprocess.Popen(cmd, env=env, stdout=logf, stderr=subprocess.STDOUT)
        procs.append((pool, p, logf))

    del merged_mat  # free RAM while workers run

    failed = []
    for pool, p, logf in procs:
        rc = p.wait()
        logf.close()
        print(f"[{monotonic()-t0:.1f}s] Finished {pool}: rc={rc}", flush=True)
        if rc != 0:
            failed.append(pool)

    if failed:
        for pool in failed:
            print(f"=== FAILED LOG: {pool} ===")
            print((work / f"{pool}.log").read_text(encoding="utf-8")[-2000:])
        raise SystemExit(1)

    print(f"[{monotonic()-t0:.1f}s] ALL Stage-2 global + 5 regional local-peer runs succeeded!", flush=True)


if __name__ == "__main__":
    main()
