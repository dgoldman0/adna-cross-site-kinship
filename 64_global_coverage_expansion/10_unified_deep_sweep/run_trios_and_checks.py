#!/usr/bin/env python3
"""Run 53 unordered 152-history joint Genetic Kinship trios on Study 64 Wave 5 regional
local-peer bundles plus targeted extra local checks (e.g., Rostovka I11048 x Tatarka-Hill
I20305 on Siberia/Far-East-heavy peers).
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np


TRIOS: list[tuple[str, str, tuple[str, str, str]]] = [
    # Mae Hong Son Log Coffin caves (4.9 km cross-site + Yappa Nhae 2 within-site)
    ("MHS_THL002_YPN001_YPN021", "local_se_asia_sw_nm", ("THL002.SG", "YPN001.SG", "YPN021.SG")),
    ("MHS_THL002_YPN001_YPN030", "local_se_asia_sw_nm", ("THL002.SG", "YPN001.SG", "YPN030.SG")),
    ("MHS_THL002_YPN021_YPN030", "local_se_asia_sw_nm", ("THL002.SG", "YPN021.SG", "YPN030.SG")),
    ("MHS_THL002_YPN001_YPN027", "local_se_asia_sw_nm", ("THL002.SG", "YPN001.SG", "YPN027.SG")),
    ("MHS_YPN001_YPN021_YPN027", "local_se_asia_sw_nm", ("YPN001.SG", "YPN021.SG", "YPN027.SG")),
    ("MHS_YPN010_YPN011_YPN020", "local_se_asia_sw_nm", ("YPN010.SG", "YPN011.SG", "YPN020.SG")),

    # Okunevo Minusinsk Basin tri-site network (Okunev-Ulus <-> Uybat-5 <-> Verkhny-Askiz)
    ("Okunevo_662_664_683", "local_siberia_steppe_nm", ("RISE662.AG", "RISE664.SG", "RISE683.SG")),
    ("Okunevo_662_680_683", "local_siberia_steppe_nm", ("RISE662.AG", "RISE680.SG", "RISE683.SG")),
    ("Okunevo_516_662_683", "local_siberia_steppe_nm", ("RISE516.SG", "RISE662.AG", "RISE683.SG")),
    ("Okunevo_515_516_662", "local_siberia_steppe_nm", ("RISE515.SG", "RISE516.SG", "RISE662.AG")),
    ("Okunevo_515_516_672", "local_siberia_steppe_nm", ("RISE515.SG", "RISE516.SG", "RISE672.SG")),
    ("Okunevo_515_516_673", "local_siberia_steppe_nm", ("RISE515.SG", "RISE516.SG", "RISE673.SG")),

    # Bulgan Early Neolithic Mongolia (Marzyn-Khutul <-> Kharuulyn-Gozgor 50.2 km)
    ("Bulgan_11698_13698_14000_nm", "local_siberia_steppe_nm", ("I11698.AG", "I13698.AG", "I14000.AG")),
    ("Bulgan_11698_13698_14000_all", "local_baikal_fareast_alludg", ("I11698.AG", "I13698.AG", "I14000.AG")),
    ("Bulgan_11696_11697_11698", "local_siberia_steppe_nm", ("I11696.AG", "I11697.AG", "I11698.AG")),
    ("Bulgan_11696_11698_14000", "local_siberia_steppe_nm", ("I11696.AG", "I11698.AG", "I14000.AG")),

    # Afanasievo 565.7 km (Inskoy-Dol <-> Kamyshta-1)
    ("Afanasievo_11752_25160_32499", "local_siberia_steppe_nm", ("I11752.AG", "I25160.AG", "I32499.TW")),
    ("Afanasievo_11752_32499_32501", "local_siberia_steppe_nm", ("I11752.AG", "I32499.TW", "I32501.TW")),

    # Altai Neolithic, Baikal, Tatarka-Hill / Rostovka, Kamenka-2, Tuzovskie-Bugry-1
    ("Altai_UstIsha_Solontcy", "local_siberia_steppe_nm", ("I1965.SG", "I20314.AG", "I2073.AG")),
    ("Baikal_DA248_DA340_DA341", "local_baikal_fareast_alludg", ("DA248.SG", "DA340.SG", "DA341.SG")),
    ("Tatarka_10998_20305_20549", "local_siberia_steppe_nm", ("I10998.AG", "I20305.AG", "I20549.AG")),
    ("Tatarka_20305_20547_20549", "local_siberia_steppe_nm", ("I20305.AG", "I20547.AG", "I20549.AG")),
    ("Rostovka_Tatarka_11048_20305_20549", "local_siberia_steppe_nm", ("I11048.AG.TW", "I20305.AG", "I20549.AG")),
    ("Rostovka_Tatarka_11048_10998_20305", "local_siberia_steppe_nm", ("I11048.AG.TW", "I10998.AG", "I20305.AG")),
    ("Kamenka2_yak022_023_024", "local_baikal_fareast_alludg", ("yak022.SG", "yak023.SG", "yak024.SG")),
    ("TuzBugry_10965_12628_13260", "local_siberia_steppe_nm", ("I10965.AG", "I12628.AG", "I13260.AG")),

    # Nepluyevsky Barrow UDG=minus rescues & component merge
    ("Nepluyevsky_b2a_b2b_b32", "local_siberia_steppe_nm", ("b2a-1.AG.SG", "b2b-1.AG.SG", "b32-1.AG.SG")),
    ("Nepluyevsky_b13_b2a_b32", "local_siberia_steppe_nm", ("b13-1.AG.SG", "b2a-1.AG.SG", "b32-1.AG.SG")),
    ("Nepluyevsky_b1_b27_b32", "local_siberia_steppe_nm", ("b1-1.AG.SG", "b27-1.SG", "b32-1.AG.SG")),
    ("Nepluyevsky_b2a_b2b_b7", "local_siberia_steppe_nm", ("b2a-1.AG.SG", "b2b-1.AG.SG", "b7-1.AG.SG")),

    # Devil's-Gate-Cave component merge
    ("DevilsGate_DG_236_238", "local_baikal_fareast_alludg", ("DevilsGate.SG", "NEO236.SG", "NEO238.SG")),
    ("DevilsGate_236_238_240", "local_baikal_fareast_alludg", ("NEO236.SG", "NEO238.SG", "NEO240.SG")),
    ("DevilsGate_DG_235_240", "local_baikal_fareast_alludg", ("DevilsGate.SG", "NEO235.SG", "NEO240.SG")),

    # South Caucasus (Bazaleti<->Varsimaantkari, Zhinvali<->Nedzikhi, Atskuri, Aghitu-3)
    ("SCauc_BZT001_VRS003_VRS008", "local_caucasus_alludg", ("BZT001_ss", "VRS003_ss", "VRS008_ss")),
    ("SCauc_DZN004_NDZ001_NDZ005", "local_caucasus_alludg", ("DZN004_ss", "NDZ001_ss", "NDZ005_ss")),
    ("SCauc_ATK001_003_004", "local_caucasus_alludg", ("ATK001_ss", "ATK003_ss", "ATK004_ss")),
    ("SCauc_ATK003_004_005", "local_caucasus_alludg", ("ATK003_ss", "ATK004_ss", "ATK005_ss")),
    ("SCauc_ATK003_004_006", "local_caucasus_alludg", ("ATK003_ss", "ATK004_ss", "ATK006_ss")),
    ("SCauc_AG3007_016_019", "local_caucasus_alludg", ("AG3007_ss", "AG3016_ss", "AG3019_ss")),

    # Tibet / Himalayas / SW China / Shandong
    ("Zongri_C050_C4778_C4780", "local_tibet_himalaya_nm", ("C050.AG", "C4778.AG", "C4780.AG")),
    ("Zongri_C4778_C4780_CSP048", "local_tibet_himalaya_nm", ("C4778.AG", "C4780.AG", "CSP048.AG")),
    ("Gebusailu_GBSL1_18_3", "local_tibet_himalaya_nm", ("GBSL1.AG", "GBSL18.AG", "GBSL3.AG")),
    ("Qulongsazha_1_12_2", "local_tibet_himalaya_nm", ("QLSZ1.AG", "QLSZ12.AG", "QLSZ2.AG")),
    ("Qulongsazha_10_13_3", "local_tibet_himalaya_nm", ("QLSZ10.AG", "QLSZ13.AG", "QLSZ3.AG")),
    ("Qulongsazha_10_7_8", "local_tibet_himalaya_nm", ("QLSZ10.AG", "QLSZ7.AG", "QLSZ8.AG")),
    ("Kyang_KM4_KS20_KS8", "local_tibet_himalaya_nm", ("KM4.AG.SG", "KS20_KS25.AG.SG", "KS8.AG.SG")),
    ("Mebrak_2113_4681_63", "local_tibet_himalaya_nm", ("M2113.AG.SG", "M4681.AG", "M63_M339_M359.AG")),
    ("Udegram_1985_3260_6900", "local_tibet_himalaya_nm", ("I1985.AG", "I3260.AG", "I6900.AG")),
    ("Xingyi_M1_M2_M4", "local_se_asia_sw_nm", ("XingyiM1.SG", "XingyiM2.SG", "XingyiM4.SG")),
    ("Xingyi_M18_M19_M4", "local_se_asia_sw_nm", ("XingyiM18.SG", "XingyiM19.SG", "XingyiM4.SG")),
    ("Xingyi_M4_M5_W4", "local_se_asia_sw_nm", ("XingyiM4.SG", "XingyiM5.AG", "XingyiW4.SG")),
    ("Xingyi_M11_M12_M14", "local_se_asia_sw_nm", ("XingyiM11.SG", "XingyiM12.SG", "XingyiM14.SG")),
    ("BeiQian_4579_4623_4624", "local_baikal_fareast_alludg", ("BQ4579.AG", "BQ4623.AG", "BQ4624.AG")),
    ("BeiQian_4614_4623_4624", "local_baikal_fareast_alludg", ("BQ4614.AG", "BQ4623.AG", "BQ4624.AG")),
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--local-dir", type=Path, required=True)
    ap.add_argument("--exclude-holds", type=Path, required=True)
    ap.add_argument("--tools-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    t0 = time.time()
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

    # 1. Extra targeted Stage-2 check: Rostovka I11048 x Tatarka-Hill I20305/I20549/I10998 on local_baikal_fareast_alludg
    rdir = args.out_dir / "rostovka_baikal_alludg"
    rdir.mkdir(parents=True, exist_ok=True)
    write_tsv(rdir / "pairs.tsv", [
        dict(a="I11048.AG.TW", b="I20305.AG"),
        dict(a="I11048.AG.TW", b="I20549.AG"),
        dict(a="I10998.AG", b="I11048.AG.TW"),
        dict(a="I10998.AG", b="I20305.AG"),
        dict(a="I10998.AG", b="I20549.AG"),
        dict(a="I20305.AG", b="I20549.AG"),
        dict(a="I20547.AG", b="I20549.AG"),
    ])
    if not (rdir / "stage2/validation_summary.tsv").exists():
        subprocess.run([
            sys.executable, str(args.tools_dir / "stage2_validate.py"),
            "--bundle", str(args.local_dir / "local_baikal_fareast_alludg/bundle"),
            "--embedding", str(args.local_dir / "local_baikal_fareast_alludg/embedding_sub.npz"),
            "--pairs-tsv", str(rdir / "pairs.tsv"),
            "--exclude-pairs", str(args.exclude_holds),
            "--peer-exclude-col", "cohort_role=connected",
            "--peer-min-ratio", "0.90",
            "--null-peers", "15",
            "--with-pedigree-model", "--with-genetic-kinship", "--loco",
            "--out", str(rdir / "stage2"),
        ], check=True, env=env, stdout=subprocess.DEVNULL)
    extra_rows = read_tsv(rdir / "stage2/validation_summary.tsv")
    write_tsv(args.out_dir / "rostovka_tatarka_alludg_summary.tsv", extra_rows)
    print("=== EXTRA TARGETED CHECK: ROSTOVKA / TATARKA-HILL ON local_baikal_fareast_alludg ===", flush=True)
    for r in extra_rows:
        print(
            f"  {r['a']:14s} x {r['b']:14s} | 4w={r['total_4way_12cm']}cM (n={r['n_tracts_4way']}, 0n={r['zero_null_tracts_all']}/{r['zero_null_tracts_tv']}) "
            f"sub={r['genome_sub_median']}({r['common_4way_sub_both6']}/6) GK={r['gk_best_tv']}({r['gk_llr_tv']},L={r['loco_tv']})",
            flush=True,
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
            print(f"[SKIP trio {label}] missing member in {pool}: {[m for m in members if m not in gid_map]}", flush=True)
            continue
        tidxs = [gid_map[m] for m in members]
        excl_tv = pool.endswith("_nm")
        min_r = 0.90 if not excl_tv else 0.91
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
                    f"[TRIO {label:34s}] refs={sr['refs']:2d} tv_sites={str(sr['sites_n']):>6s} peak={sr['peak_ll']:7.2f} "
                    f"gain={sr['gain_over_single_pair']:+7.2f} centres={sr['centres_within_2ll']} "
                    f"top={sr['top_templates'][:52]} (n<=2LL={sr['n_within_2ll']})",
                    flush=True,
                )

    write_tsv(args.out_dir / "trios_summary.tsv", trio_summary)
    print(f"Wrote {len(trio_summary)} trio rows to {args.out_dir / 'trios_summary.tsv'} in {time.time()-t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
