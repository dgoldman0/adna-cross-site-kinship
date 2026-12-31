#!/usr/bin/env python3
"""
run_phase0.py

Study 88 Phase-0 zero-download WGS anchor benchmark & Phase-1 gate.
Evaluates dense whole-genome rare-transversion anchors (K = 1, 2, 4, 8, 16)
against 1240K capture-grid baselines, unclustered WGS single rare transversions,
oracle phased anchors, pooled/shared2 ablations, and 1240K common-TV ancestry
across three zero-leakage demographic regimes on GRCh37 1000 Genomes Phase 3
(chr19-22), plus molecular-clock density census and block-width / TV+TS
(UDG=plus / modern WGS) sensitivity scans.

Deterministic across arbitrary --workers counts. All paths supplied via CLI/env.
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import hashlib
import math
import pathlib
import resource
import subprocess
import sys
import time
from typing import Any

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import wgs_core as wc

K_LIST = [1, 2, 4, 8, 16]
DEPTH_SPECS = [
    ("modern_diploid", 0.0),
    ("1.0x", 1.0),
    ("0.5x", 0.5),
    ("0.25x", 0.25),
    ("0.1x", 0.1),
]
NOISE_MODES = ["clean", "err_0.5%", "err_1.0%", "batch_0.5%"]
REG3_GENS = [10, 25, 50, 100, 200]
SUBSET_POPS = {
    "FIN", "GBR", "CEU", "IBS", "TSI",
    "PEL", "MXL", "CLM", "PUR",
    "CHB", "JPT", "YRI", "LWK", "ESN",
}


def deterministic_seed(*parts: Any) -> int:
    s = "|".join(str(p) for p in parts).encode("utf-8")
    return int.from_bytes(hashlib.blake2b(s, digest_size=8).digest(), "little")


def haps_of_s(s: np.ndarray) -> np.ndarray:
    h = np.empty(2 * len(s), dtype=np.int32)
    h[0::2] = 2 * s
    h[1::2] = 2 * s + 1
    return h


def load_ped_pops(ped_path: pathlib.Path) -> dict[str, tuple[str, str]]:
    out: dict[str, tuple[str, str]] = {}
    with ped_path.open("r") as f:
        _ = next(f)
        for line in f:
            p = line.strip().split()
            if len(p) >= 7:
                out[p[1]] = (p[5], p[6])
    return out


def build_splits(
    bcf_samples: list[str], ped: dict[str, tuple[str, str]]
) -> dict[str, Any]:
    """Deterministic lexical zero-leakage splits for all 3 regimes."""
    sub_samples: list[str] = []
    sub_pops: list[str] = []
    bcf_to_sub: dict[int, int] = {}
    sample_to_sub: dict[str, int] = {}
    by_pop: dict[str, list[str]] = collections.defaultdict(list)
    for bidx, s in enumerate(bcf_samples):
        pop, _ = ped[s]
        if pop in SUBSET_POPS:
            sidx = len(sub_samples)
            sub_samples.append(s)
            sub_pops.append(pop)
            bcf_to_sub[bidx] = sidx
            sample_to_sub[s] = sidx
            by_pop[pop].append(s)
    for pop in by_pop:
        by_pop[pop].sort()

    def idx(names: list[str]) -> np.ndarray:
        return np.asarray([sample_to_sub[x] for x in names], dtype=np.int32)

    # Regime 1: FIN (99) vs GBR (91) + CEU (99); outgroup adds disjoint IBS+TSI (304 = 608 chroms)
    r1_draws = [
        idx(by_pop["FIN"][0:16]),
        idx(by_pop["FIN"][16:32]),
        idx(by_pop["FIN"][32:48]),
    ]
    r1_test = idx(by_pop["FIN"][48:88])
    r1_bg = idx(by_pop["GBR"][0:45] + by_pop["CEU"][0:45] + by_pop["IBS"] + by_pop["TSI"])
    r1_ctrl = idx(by_pop["GBR"][45:91] + by_pop["CEU"][45:99])

    # Regime 2: PEL (85) -> PEL / MXL / CLM / PUR vs IBS+TSI, YRI, CHB
    r2_paint_pel = idx(by_pop["PEL"][0:20])
    r2_paint_ibs = idx(by_pop["IBS"][0:30])
    r2_paint_yri = idx(by_pop["YRI"][0:30])
    r2_draws = [
        idx(by_pop["PEL"][20:36]),
        idx(by_pop["PEL"][36:52]),
    ]
    r2_pel_test = idx(by_pop["PEL"][52:85])
    r2_mxl_test = idx(by_pop["MXL"])
    r2_clm_test = idx(by_pop["CLM"])
    r2_pur_test = idx(by_pop["PUR"])
    r2_bg = idx(
        by_pop["IBS"][30:70]
        + by_pop["TSI"][0:40]
        + by_pop["GBR"][0:45]
        + by_pop["CEU"][0:45]
        + by_pop["YRI"][30:68]
        + by_pop["LWK"][0:99]
        + by_pop["ESN"][0:80]
    )
    r2_bg_eas = idx(by_pop["CHB"][0:53] + by_pop["JPT"][0:104])
    r2_eur_ctrl = idx(by_pop["IBS"][70:107] + by_pop["TSI"][40:107])
    r2_afr_ctrl = idx(by_pop["YRI"][68:108])
    r2_chb_ctrl = idx(by_pop["CHB"][53:103])

    # Regime 3: EAS (CHB+JPT) -> EUR (GBR+CEU), alpha=10%; outgroup adds disjoint IBS+TSI (284 = 568 chroms)
    r3_draws = [
        idx(by_pop["CHB"][0:8] + by_pop["JPT"][0:8]),
        idx(by_pop["CHB"][8:16] + by_pop["JPT"][8:16]),
        idx(by_pop["CHB"][16:24] + by_pop["JPT"][16:24]),
    ]
    r3_eas_donors = idx(by_pop["CHB"][24:54] + by_pop["JPT"][24:54])
    r3_bg = idx(by_pop["GBR"][0:35] + by_pop["CEU"][0:35] + by_pop["IBS"] + by_pop["TSI"])
    r3_eur_hosts = idx(by_pop["GBR"][35:65] + by_pop["CEU"][35:65])
    r3_eur_ctrl = idx(by_pop["GBR"][65:91] + by_pop["CEU"][65:99])

    # Strict zero cross-role overlap assertions
    assert len(set(np.concatenate(r1_draws)) & set(r1_test)) == 0
    assert len(set(r1_bg) & set(r1_ctrl)) == 0
    r2_seen: set[int] = set()
    for arr in [
        r2_paint_pel, r2_paint_ibs, r2_paint_yri,
        r2_draws[0], r2_draws[1], r2_pel_test, r2_mxl_test, r2_clm_test, r2_pur_test,
        r2_bg, r2_bg_eas, r2_eur_ctrl, r2_afr_ctrl, r2_chb_ctrl,
    ]:
        s = set(arr.tolist())
        assert len(s & r2_seen) == 0, "Regime 2 role overlap!"
        r2_seen |= s
    r3_seen: set[int] = set()
    for arr in [r3_draws[0], r3_draws[1], r3_draws[2], r3_eas_donors, r3_bg, r3_eur_hosts, r3_eur_ctrl]:
        s = set(arr.tolist())
        assert len(s & r3_seen) == 0, "Regime 3 role overlap!"
        r3_seen |= s

    r1_bg_set = set(r1_bg.tolist())
    r2_bg_set = set(r2_bg.tolist())
    r2_eas_set = set(r2_bg_eas.tolist())
    r3_bg_set = set(r3_bg.tolist())
    bcf_masks: list[tuple[int, str, int]] = []
    for bidx, s in enumerate(bcf_samples):
        m = 0
        if bidx in bcf_to_sub:
            si = bcf_to_sub[bidx]
            m |= 1
            if si in r1_bg_set:
                m |= 2
            if si in r2_bg_set:
                m |= 4
            if si in r2_eas_set:
                m |= 8
            if si in r3_bg_set:
                m |= 16
        bcf_masks.append((bidx, s, m))

    return {
        "sub_samples": sub_samples,
        "sub_pops": sub_pops,
        "n_sub": len(sub_samples),
        "bcf_masks": bcf_masks,
        "r1": {"draws": r1_draws, "test": r1_test, "bg": r1_bg, "ctrl": r1_ctrl},
        "r2": {
            "paint_pel": r2_paint_pel, "paint_ibs": r2_paint_ibs, "paint_yri": r2_paint_yri,
            "draws": r2_draws,
            "pel_test": r2_pel_test, "mxl_test": r2_mxl_test,
            "clm_test": r2_clm_test, "pur_test": r2_pur_test,
            "bg": r2_bg, "bg_eas": r2_bg_eas,
            "eur_ctrl": r2_eur_ctrl, "afr_ctrl": r2_afr_ctrl, "chb_ctrl": r2_chb_ctrl,
        },
        "r3": {
            "draws": r3_draws, "eas_donors": r3_eas_donors,
            "bg": r3_bg, "hosts": r3_eur_hosts, "ctrl": r3_eur_ctrl,
        },
    }


def compile_c_tools(
    study_dir: pathlib.Path, work_dir: pathlib.Path, hts_inc: str, hts_lib: str
) -> tuple[pathlib.Path, pathlib.Path]:
    work_dir.mkdir(parents=True, exist_ok=True)
    ext_bin = work_dir / "extract_wgs_chr"
    ibd_so = work_dir / "libibd_scan.so"
    subprocess.run(
        [
            "gcc", "-O3", "-Wall",
            f"-I{hts_inc}", f"-L{hts_lib}", f"-Wl,-rpath,{hts_lib}",
            str(study_dir / "extract_wgs_chr.c"), "-lhts", "-lm", "-o", str(ext_bin),
        ],
        check=True,
    )
    subprocess.run(
        [
            "gcc", "-O3", "-shared", "-fPIC", "-Wall",
            str(study_dir / "ibd_scan.c"), "-o", str(ibd_so),
        ],
        check=True,
    )
    return ext_bin, ibd_so


def extract_one_chr(args_tuple: tuple[Any, ...]) -> dict[str, Any]:
    chrom, bcf_path, sites_path, mask_path, ext_bin, out_prefix, emit_ts = args_tuple
    t0 = time.perf_counter()
    res = subprocess.run(
        [str(ext_bin), str(bcf_path), str(sites_path), str(mask_path), str(out_prefix), str(emit_ts)],
        check=True, capture_output=True, text=True,
    )
    dt = time.perf_counter() - t0
    return {"chrom": chrom, "sec": dt, "stderr": res.stderr.strip()}


def load_chr_data(
    chrom: int, prefix: pathlib.Path, gmap_path: pathlib.Path, n_sub: int, block_cm: float = 0.50
) -> dict[str, Any]:
    g_pos, g_cm = wc.load_gmap(gmap_path)
    cm_min, cm_max = float(g_cm[0]), float(g_cm[-1])

    rtv_meta = np.fromfile(f"{prefix}.rare_tv.meta.bin", dtype=wc.RARE_META_DTYPE)
    rtv_csr = np.fromfile(f"{prefix}.rare_tv.csr.bin", dtype=np.uint16)
    rtv_cm = wc.interpolate_cm(rtv_meta["pos"], g_pos, g_cm)
    rtv_valid = wc.structural_mask(chrom, rtv_meta["pos"], g_pos, g_cm, min_cm_per_mb=0.20)
    rtv_blk, n_blocks, blk_mid = wc.make_cm_blocks(rtv_cm, rtv_valid, block_cm, cm_min, cm_max)

    com_meta = np.fromfile(f"{prefix}.common.meta.bin", dtype=wc.COMMON_META_DTYPE)
    com_bits = wc.unpack_common_haplotypes(pathlib.Path(f"{prefix}.common.bits.bin"), len(com_meta), 2 * n_sub)
    com_cm = wc.interpolate_cm(com_meta["pos"], g_pos, g_cm)
    com_valid = wc.structural_mask(chrom, com_meta["pos"], g_pos, g_cm, min_cm_per_mb=0.20)
    com_blk, _, _ = wc.make_cm_blocks(com_cm, com_valid, block_cm, cm_min, cm_max)
    blk_valid = np.bincount(com_blk[com_blk >= 0], minlength=n_blocks) >= 5

    data: dict[str, Any] = {
        "chrom": chrom,
        "g_pos": g_pos, "g_cm": g_cm,
        "cm_min": cm_min, "cm_max": cm_max,
        "n_blocks": n_blocks, "blk_mid": blk_mid, "blk_valid": blk_valid,
        "rtv_meta": rtv_meta, "rtv_csr": rtv_csr, "rtv_cm": rtv_cm,
        "rtv_valid": rtv_valid, "rtv_blk": rtv_blk,
        "com_meta": com_meta, "com_bits": com_bits, "com_cm": com_cm,
        "com_valid": com_valid, "com_blk": com_blk,
    }
    rts_meta_p = pathlib.Path(f"{prefix}.rare_ts.meta.bin")
    if rts_meta_p.exists() and rts_meta_p.stat().st_size > 0:
        rts_meta = np.fromfile(rts_meta_p, dtype=wc.RARE_META_DTYPE)
        rts_csr = np.fromfile(f"{prefix}.rare_ts.csr.bin", dtype=np.uint16)
        rts_cm = wc.interpolate_cm(rts_meta["pos"], g_pos, g_cm)
        rts_valid = wc.structural_mask(chrom, rts_meta["pos"], g_pos, g_cm, min_cm_per_mb=0.20)
        rts_blk, _, _ = wc.make_cm_blocks(rts_cm, rts_valid, block_cm, cm_min, cm_max)
        data["rts_meta"] = rts_meta
        data["rts_csr"] = rts_csr
        data["rts_cm"] = rts_cm
        data["rts_valid"] = rts_valid
        data["rts_blk"] = rts_blk
    return data


def count_csr_group(meta: np.ndarray, csr: np.ndarray, hap_mask: np.ndarray) -> np.ndarray:
    if len(meta) == 0:
        return np.zeros(0, dtype=np.int32)
    hits = hap_mask[csr].astype(np.int32)
    cs = np.empty(len(csr) + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(hits, out=cs[1:])
    starts = meta["csr_start"].astype(np.int64)
    lens = meta["csr_len"].astype(np.int64)
    return cs[starts + lens] - cs[starts]


def extract_csr_hap_matrix(
    meta: np.ndarray, csr: np.ndarray, site_indices: np.ndarray, sample_indices: np.ndarray, n_sub: int
) -> tuple[np.ndarray, np.ndarray]:
    n_s = len(sample_indices)
    n_sel = len(site_indices)
    hap_to_local = np.full(2 * n_sub, -1, dtype=np.int32)
    for li, si in enumerate(sample_indices):
        hap_to_local[2 * si] = 2 * li
        hap_to_local[2 * si + 1] = 2 * li + 1
    hap_mat = np.zeros((2 * n_s, n_sel), dtype=np.uint8)
    starts = meta["csr_start"][site_indices]
    lens = meta["csr_len"][site_indices]
    for j in range(n_sel):
        s = int(starts[j])
        l = int(lens[j])
        if l == 0:
            continue
        loc = hap_to_local[csr[s : s + l]]
        loc = loc[loc >= 0]
        if len(loc):
            hap_mat[loc, j] = 1
    dos_mat = (hap_mat[0::2] + hap_mat[1::2]).astype(np.uint8)
    return hap_mat, dos_mat


def check_cross_split_ibs(
    chr_datas: list[dict[str, Any]], group_a: np.ndarray, group_b: np.ndarray
) -> tuple[float, float]:
    dos_a_list, dos_b_list = [], []
    for cd in chr_datas:
        flags = cd["com_meta"]["flags"]
        m = ((flags & 3) == 3) & cd["com_valid"]
        idx = np.flatnonzero(m)
        if len(idx) == 0:
            continue
        aa = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(group_a))
        ab = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(group_b))
        dos_a_list.append((aa[0::2] + aa[1::2]).astype(np.float32))
        dos_b_list.append((ab[0::2] + ab[1::2]).astype(np.float32))
    da_all = np.hstack(dos_a_list)
    db_all = np.hstack(dos_b_list)
    max_ibs = 0.0
    ibs_vals = []
    for i in range(len(group_a)):
        diff = np.abs(db_all - da_all[i : i + 1, :]).mean(axis=1)
        ibs = 1.0 - 0.5 * diff
        m_i = float(ibs.max())
        if m_i > max_ibs:
            max_ibs = m_i
        ibs_vals.append(float(ibs.mean()))
    return max_ibs, float(np.mean(ibs_vals))


def score_1240k_common_tv_global(
    chr_datas: list[dict[str, Any]],
    anc_samples: np.ndarray,
    bg_samples: np.ndarray,
    eval_samples: np.ndarray,
    depth: float,
    noise_mode: str,
    seed: int,
) -> np.ndarray:
    n_eval = len(eval_samples)
    total_llr = np.zeros(n_eval, dtype=np.float64)
    for cd in chr_datas:
        flags = cd["com_meta"]["flags"]
        m = ((flags & 3) == 3) & cd["com_valid"]
        idx = np.flatnonzero(m)
        if len(idx) == 0:
            continue
        bg_a = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(bg_samples))
        f_bg = (bg_a.sum(axis=0) + 0.5) / (len(bg_a) + 1.0)
        maf_ok = (f_bg >= 0.05) & (f_bg <= 0.95)
        idx = idx[maf_ok]
        f_bg = f_bg[maf_ok]
        if len(idx) == 0:
            continue
        anc_a = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(anc_samples))
        f_anc = (anc_a.sum(axis=0) + 0.5) / (len(anc_a) + 1.0)
        ev_a = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(eval_samples))
        dos = (ev_a[0::2] + ev_a[1::2]).astype(np.uint8)
        pos_sel = cd["com_meta"]["pos"][idx]
        bmask = ((pos_sel.astype(np.uint64) * np.uint64(2654435761)) % np.uint64(200)) == 0
        alt, tot = wc.simulate_reads(
            dos, depth=depth, noise_mode=noise_mode,
            seed=deterministic_seed("com_reads", seed, cd["chrom"], depth, noise_mode),
            batch_site_mask=bmask,
        )
        e0 = 0.005
        if depth <= 0.0:
            p1 = np.clip(1.0 - (1.0 - f_anc) ** 2, e0, 1.0 - e0)
            p0 = np.clip(1.0 - (1.0 - f_bg) ** 2, e0, 1.0 - e0)
        else:
            p1 = f_anc * (1.0 - e0) + (1.0 - f_anc) * e0
            p0 = f_bg * (1.0 - e0) + (1.0 - f_bg) * e0
        w1 = np.log(p1 / p0)
        w0 = np.log((1.0 - p1) / (1.0 - p0))
        ref = (tot - alt).astype(np.float64)
        total_llr += (alt.astype(np.float64) @ w1) + (ref @ w0)
    return total_llr.astype(np.float32)


def prepare_regime_chr_cache(
    cd: dict[str, Any],
    anc_samples: np.ndarray,
    bg_samples: np.ndarray,
    eval_samples: np.ndarray,
    n_sub: int,
    af_bg_max: float = 0.005,
    unambig_only: bool = False,
    block_cm: float = 0.50,
    include_ts: bool = False,
) -> dict[str, Any]:
    """Filter rare TV (and optionally rare TS for UDG=plus / modern WGS sensitivity) on one chromosome."""
    bg_hmask = np.zeros(2 * n_sub, dtype=bool)
    bg_hmask[2 * bg_samples] = True
    bg_hmask[2 * bg_samples + 1] = True
    an_bg = float(2 * len(bg_samples))

    anc_hmask = np.zeros(2 * n_sub, dtype=bool)
    anc_hmask[2 * anc_samples] = True
    anc_hmask[2 * anc_samples + 1] = True

    if abs(block_cm - 0.50) < 1e-6:
        n_blocks = cd["n_blocks"]
        blk_valid = cd["blk_valid"]
    else:
        com_blk, n_blocks, _ = wc.make_cm_blocks(
            cd["com_cm"], cd["com_valid"], block_cm, cd["cm_min"], cd["cm_max"]
        )
        blk_valid = np.bincount(com_blk[com_blk >= 0], minlength=n_blocks) >= 3

    def pull_source(meta: np.ndarray, csr: np.ndarray, cm_arr: np.ndarray, valid_arr: np.ndarray, is_tv_src: bool):
        v = valid_arr.copy()
        if unambig_only and is_tv_src:
            v &= (meta["flags"] & 2) != 0
        s_blk, _, _ = wc.make_cm_blocks(cm_arr, v, block_cm, cd["cm_min"], cd["cm_max"])
        ac_bg = count_csr_group(meta, csr, bg_hmask)
        af_bg = ac_bg / an_bg
        ac_anc = count_csr_group(meta, csr, anc_hmask)
        sel = np.flatnonzero(v & (af_bg <= af_bg_max + 1e-12) & (ac_anc >= 1) & (s_blk >= 0))
        anc_haps, anc_dos = extract_csr_hap_matrix(meta, csr, sel, anc_samples, n_sub)
        _, eval_dos = extract_csr_hap_matrix(meta, csr, sel, eval_samples, n_sub)
        p_bg = (ac_bg[sel].astype(np.float64) + 0.5) / (an_bg + 1.0)
        is_1240k = (meta["flags"][sel] & 1) != 0
        pos_sel = meta["pos"][sel]
        return s_blk[sel].astype(np.int32), is_1240k, p_bg, anc_haps, (anc_dos >= 1).astype(np.uint8), eval_dos, pos_sel

    s_blk, is_1240k, p_bg, anc_haps, anc_car, eval_dos, pos_sel = pull_source(
        cd["rtv_meta"], cd["rtv_csr"], cd["rtv_cm"], cd["rtv_valid"], True
    )
    if include_ts and "rts_meta" in cd:
        ts_blk, ts_1240k, ts_pbg, ts_ah, ts_ac, ts_ed, ts_pos = pull_source(
            cd["rts_meta"], cd["rts_csr"], cd["rts_cm"], cd["rts_valid"], False
        )
        s_blk = np.concatenate([s_blk, ts_blk])
        is_1240k = np.concatenate([is_1240k, ts_1240k])
        p_bg = np.concatenate([p_bg, ts_pbg])
        anc_haps = np.hstack([anc_haps, ts_ah])
        anc_car = np.hstack([anc_car, ts_ac])
        eval_dos = np.hstack([eval_dos, ts_ed])
        pos_sel = np.concatenate([pos_sel, ts_pos])

    batch_mask = ((pos_sel.astype(np.uint64) * np.uint64(2654435761)) % np.uint64(200)) == 0
    return {
        "chrom": cd["chrom"],
        "n_blocks": n_blocks,
        "blk_valid": blk_valid,
        "n_sel": len(pos_sel),
        "n_1240k": int(is_1240k.sum()),
        "site_block": s_blk,
        "is_1240k": is_1240k,
        "p_bg": p_bg,
        "anc_haps": anc_haps,
        "anc_car": anc_car,
        "eval_dos": eval_dos,
        "batch_mask": batch_mask,
    }


def score_all_methods_for_depth_noise(
    chr_caches: list[dict[str, Any]],
    depth_name: str,
    depth_val: float,
    noise_mode: str,
    k_list: list[int],
    seed_key: str,
) -> dict[tuple[int, str], dict[str, np.ndarray]]:
    n_eval = chr_caches[0]["eval_dos"].shape[0]
    tot_blocks = sum(c["n_blocks"] for c in chr_caches)
    is_mod = depth_val <= 0.0

    methods = [
        "1240K_SingleRareTV",
        "1240K_Block_Hard2",
        "1240K_Block_Soft",
        "WGS_SingleRareTV",
        "WGS_Unphased_Hard2",
        "WGS_Unphased_Hard3",
        "WGS_Unphased_Soft",
        "WGS_Phased_Hard2",
        "WGS_Pool_Hard2",
        "WGS_Shared2_Hard2",
    ]
    out: dict[tuple[int, str], dict[str, np.ndarray]] = {}
    for k in k_list:
        for m in methods:
            out[(k, m)] = {
                "blocks": np.zeros((n_eval, tot_blocks), dtype=np.float32),
                "person_sum": np.zeros(n_eval, dtype=np.float64),
                "person_cnt": np.zeros(n_eval, dtype=np.float64),
            }

    b_off = 0
    for cc in chr_caches:
        nb = cc["n_blocks"]
        n_sel = cc["n_sel"]
        if n_sel == 0:
            b_off += nb
            continue
        alt, tot = wc.simulate_reads(
            cc["eval_dos"],
            depth=depth_val,
            noise_mode=noise_mode,
            seed=deterministic_seed(seed_key, cc["chrom"], depth_name, noise_mode),
            batch_site_mask=cc["batch_mask"],
        )
        llr = wc.site_llr_matrix(alt, tot, cc["p_bg"], is_modern_diploid=is_mod, e0=0.005, positive_only=True)
        llr_full = wc.site_llr_matrix(alt, tot, cc["p_bg"], is_modern_diploid=is_mod, e0=0.005, positive_only=False)
        hit = (alt >= 1).astype(np.uint8)
        s_blk = cc["site_block"]
        is_cap = cc["is_1240k"]
        cap_idx = np.flatnonzero(is_cap)
        anc_car = cc["anc_car"]
        anc_haps = cc["anc_haps"]

        for k in k_list:
            ak = anc_car[:k]
            hk = anc_haps[: 2 * k]
            in_k = ak.sum(axis=0) >= 1
            in_k2 = ak.sum(axis=0) >= 2

            s_wgs_snp = wc.score_single_site_max_per_block(llr, hit, s_blk, in_k, nb)
            out[(k, "WGS_SingleRareTV")]["blocks"][:, b_off : b_off + nb] = s_wgs_snp
            pos_site_llr = np.where((hit[:, in_k] >= 1) & (llr[:, in_k] > 0), llr[:, in_k], 0.0)
            out[(k, "WGS_SingleRareTV")]["person_sum"] += pos_site_llr.sum(axis=1)
            out[(k, "WGS_SingleRareTV")]["person_cnt"] += (hit[:, in_k] >= 1).sum(axis=1)

            in_cap_k = in_k & is_cap
            s_cap_snp = wc.score_single_site_max_per_block(llr, hit, s_blk, in_cap_k, nb)
            out[(k, "1240K_SingleRareTV")]["blocks"][:, b_off : b_off + nb] = s_cap_snp
            if np.any(in_cap_k):
                pos_cap_llr = np.where((hit[:, in_cap_k] >= 1) & (llr[:, in_cap_k] > 0), llr[:, in_cap_k], 0.0)
                out[(k, "1240K_SingleRareTV")]["person_sum"] += pos_cap_llr.sum(axis=1)
                out[(k, "1240K_SingleRareTV")]["person_cnt"] += (hit[:, in_cap_k] >= 1).sum(axis=1)

            if len(cap_idx) > 0:
                s_cap_h2 = wc.score_anchor_blocks(
                    llr[:, cap_idx], hit[:, cap_idx], s_blk[cap_idx], ak[:, cap_idx], nb, 2, 2
                )
                s_cap_sf = wc.score_anchor_blocks(
                    llr_full[:, cap_idx], hit[:, cap_idx], s_blk[cap_idx], ak[:, cap_idx], nb, 2, 0
                )
            else:
                s_cap_h2 = np.zeros((n_eval, nb), dtype=np.float32)
                s_cap_sf = np.zeros((n_eval, nb), dtype=np.float32)
            for mname, mat in [("1240K_Block_Hard2", s_cap_h2), ("1240K_Block_Soft", s_cap_sf)]:
                out[(k, mname)]["blocks"][:, b_off : b_off + nb] = mat
                out[(k, mname)]["person_sum"] += mat.sum(axis=1)
                out[(k, mname)]["person_cnt"] += (mat > 0.0).sum(axis=1)

            s_unp_h2 = wc.score_anchor_blocks(llr, hit, s_blk, ak, nb, 3, 2)
            s_unp_h3 = wc.score_anchor_blocks(llr, hit, s_blk, ak, nb, 3, 3)
            s_unp_sf = wc.score_anchor_blocks(llr_full, hit, s_blk, ak, nb, 3, 0)
            for mname, mat in [
                ("WGS_Unphased_Hard2", s_unp_h2),
                ("WGS_Unphased_Hard3", s_unp_h3),
                ("WGS_Unphased_Soft", s_unp_sf),
            ]:
                out[(k, mname)]["blocks"][:, b_off : b_off + nb] = mat
                out[(k, mname)]["person_sum"] += mat.sum(axis=1)
                out[(k, mname)]["person_cnt"] += (mat > 0.0).sum(axis=1)

            s_pha_h2 = wc.score_anchor_blocks(llr, hit, s_blk, hk, nb, 3, 2)
            out[(k, "WGS_Phased_Hard2")]["blocks"][:, b_off : b_off + nb] = s_pha_h2
            out[(k, "WGS_Phased_Hard2")]["person_sum"] += s_pha_h2.sum(axis=1)
            out[(k, "WGS_Phased_Hard2")]["person_cnt"] += (s_pha_h2 > 0.0).sum(axis=1)

            pool_track = in_k.astype(np.uint8)[None, :]
            s_pool = wc.score_anchor_blocks(llr, hit, s_blk, pool_track, nb, 3, 2)
            out[(k, "WGS_Pool_Hard2")]["blocks"][:, b_off : b_off + nb] = s_pool
            out[(k, "WGS_Pool_Hard2")]["person_sum"] += s_pool.sum(axis=1)
            out[(k, "WGS_Pool_Hard2")]["person_cnt"] += (s_pool > 0.0).sum(axis=1)

            if k >= 2 and np.any(in_k2):
                sh2_track = in_k2.astype(np.uint8)[None, :]
                s_sh2 = wc.score_anchor_blocks(llr, hit, s_blk, sh2_track, nb, 3, 2)
            else:
                s_sh2 = np.zeros((n_eval, nb), dtype=np.float32)
            out[(k, "WGS_Shared2_Hard2")]["blocks"][:, b_off : b_off + nb] = s_sh2
            out[(k, "WGS_Shared2_Hard2")]["person_sum"] += s_sh2.sum(axis=1)
            out[(k, "WGS_Shared2_Hard2")]["person_cnt"] += (s_sh2 > 0.0).sum(axis=1)

        b_off += nb
    return out


# ==============================================================================
# Regime 3: Exact recombination-map mosaic & founder-bottleneck forward engine
# ==============================================================================

def simulate_meiosis_segments(
    hap0: list[tuple[float, float, int]],
    hap1: list[tuple[float, float, int]],
    cm_min: float,
    cm_max: float,
    rng: np.random.Generator,
) -> list[tuple[float, float, int]]:
    span_m = (cm_max - cm_min) / 100.0
    n_xo = int(rng.poisson(span_m))
    breaks = [cm_min]
    if n_xo > 0:
        breaks.extend(sorted(rng.uniform(cm_min, cm_max, size=n_xo).tolist()))
    breaks.append(cm_max)
    cur = int(rng.integers(0, 2))
    out: list[tuple[float, float, int]] = []
    for i in range(len(breaks) - 1):
        a, b = breaks[i], breaks[i + 1]
        src = hap0 if cur == 0 else hap1
        for s0, s1, hid in src:
            lo = max(a, s0)
            hi = min(b, s1)
            if hi > lo + 1e-9:
                if out and out[-1][2] == hid and abs(out[-1][1] - lo) < 1e-7:
                    out[-1] = (out[-1][0], hi, hid)
                else:
                    out.append((lo, hi, hid))
        cur ^= 1
    return out


def evolve_bottlenecked_founders(
    n_founder_haps: int,
    cm_min: float,
    cm_max: float,
    ne_diploid: int = 50,
    n_gen: int = 10,
    seed: int = 88301,
) -> list[tuple[list[tuple[float, float, int]], list[tuple[float, float, int]]]]:
    rng = np.random.default_rng(seed)
    n_f_dip = n_founder_haps // 2
    pop = [([(cm_min, cm_max, 2 * i)], [(cm_min, cm_max, 2 * i + 1)]) for i in range(n_f_dip)]
    for _ in range(n_gen):
        n_cur = len(pop)
        nxt = []
        for _ in range(ne_diploid):
            p0 = int(rng.integers(0, n_cur))
            p1 = int(rng.integers(0, n_cur))
            if n_cur > 1 and p1 == p0:
                p1 = (p1 + 1) % n_cur
            c0 = simulate_meiosis_segments(pop[p0][0], pop[p0][1], cm_min, cm_max, rng)
            c1 = simulate_meiosis_segments(pop[p1][0], pop[p1][1], cm_min, cm_max, rng)
            nxt.append((c0, c1))
        pop = nxt
    return pop


def materialize_segments(
    segs: list[tuple[float, float, int]],
    site_cm: np.ndarray,
    founder_hap_alleles: np.ndarray,
) -> np.ndarray:
    out = np.zeros(len(site_cm), dtype=np.uint8)
    for s0, s1, hid in segs:
        i0 = int(np.searchsorted(site_cm, s0, side="left"))
        i1 = int(np.searchsorted(site_cm, s1, side="right"))
        if i1 > i0:
            out[i0:i1] = founder_hap_alleles[hid, i0:i1]
    return out


def build_reg3_mosaic_chr(
    cd: dict[str, Any],
    splits_r3: dict[str, Any],
    n_sub: int,
    demography: str,
    gen: int,
    draw_idx: int,
    alpha: float = 0.10,
    af_bg_max: float = 0.005,
    block_cm: float = 0.50,
    include_ts: bool = False,
    unambig_only: bool = False,
) -> tuple[dict[str, Any], np.ndarray]:
    cm_min, cm_max = cd["cm_min"], cd["cm_max"]
    if abs(block_cm - 0.50) < 1e-6:
        n_blocks = cd["n_blocks"]
        blk_valid = cd["blk_valid"]
    else:
        com_blk, n_blocks, _ = wc.make_cm_blocks(cd["com_cm"], cd["com_valid"], block_cm, cm_min, cm_max)
        blk_valid = np.bincount(com_blk[com_blk >= 0], minlength=n_blocks) >= 3

    bg_samples = splits_r3["bg"]
    bg_hmask = np.zeros(2 * n_sub, dtype=bool)
    bg_hmask[2 * bg_samples] = True
    bg_hmask[2 * bg_samples + 1] = True
    an_bg = float(2 * len(bg_samples))

    eas_all = np.concatenate([splits_r3["draws"][draw_idx], splits_r3["eas_donors"]])
    eas_hmask = np.zeros(2 * n_sub, dtype=bool)
    eas_hmask[2 * eas_all] = True
    eas_hmask[2 * eas_all + 1] = True

    hosts = splits_r3["hosts"]
    ctrls = splits_r3["ctrl"]
    n_h = len(hosts)
    n_c = len(ctrls)

    def collect_src(meta: np.ndarray, csr: np.ndarray, cm_arr: np.ndarray, valid_arr: np.ndarray, is_tv_src: bool):
        v = valid_arr.copy()
        if unambig_only and is_tv_src:
            v &= (meta["flags"] & 2) != 0
        s_blk, _, _ = wc.make_cm_blocks(cm_arr, v, block_cm, cm_min, cm_max)
        ac_bg = count_csr_group(meta, csr, bg_hmask)
        af_bg = ac_bg / an_bg
        ac_eas = count_csr_group(meta, csr, eas_hmask)
        cand = np.flatnonzero(v & (af_bg <= af_bg_max + 1e-12) & (ac_eas >= 1) & (s_blk >= 0))
        cand_cm = cm_arr[cand]
        if demography == "Diffuse_EAS":
            ah_c, ad_c = extract_csr_hap_matrix(meta, csr, cand, splits_r3["draws"][draw_idx], n_sub)
            dh_c, _ = extract_csr_hap_matrix(meta, csr, cand, splits_r3["eas_donors"], n_sub)
        else:
            f_samples = splits_r3["eas_donors"][draw_idx * 10 : (draw_idx + 1) * 10]
            fh_c, _ = extract_csr_hap_matrix(meta, csr, cand, f_samples, n_sub)
            wf_pop = evolve_bottlenecked_founders(
                20, cm_min, cm_max, 50, 10, deterministic_seed("wf_bot", cd["chrom"], draw_idx)
            )
            ah_c = np.zeros((32, len(cand)), dtype=np.uint8)
            for a in range(16):
                ah_c[2 * a] = materialize_segments(wf_pop[a][0], cand_cm, fh_c)
                ah_c[2 * a + 1] = materialize_segments(wf_pop[a][1], cand_cm, fh_c)
            ad_c = (ah_c[0::2] + ah_c[1::2]).astype(np.uint8)
            dh_c = np.zeros((68, len(cand)), dtype=np.uint8)
            for d in range(34):
                dh_c[2 * d] = materialize_segments(wf_pop[16 + d][0], cand_cm, fh_c)
                dh_c[2 * d + 1] = materialize_segments(wf_pop[16 + d][1], cand_cm, fh_c)
        keep = ad_c.sum(axis=0) >= 1
        sel = cand[keep]
        hh, _ = extract_csr_hap_matrix(meta, csr, sel, hosts, n_sub)
        _, cdos = extract_csr_hap_matrix(meta, csr, sel, ctrls, n_sub)
        p_bg = (ac_bg[sel].astype(np.float64) + 0.5) / (an_bg + 1.0)
        is_cap = (meta["flags"][sel] & 1) != 0
        return (
            cm_arr[sel], s_blk[sel].astype(np.int32), is_cap, p_bg,
            ah_c[:, keep], (ad_c[:, keep] >= 1).astype(np.uint8), dh_c[:, keep],
            hh, cdos, meta["pos"][sel],
        )

    sel_cm, s_blk, is_1240k, p_bg, anc_haps, anc_car, donor_haps, host_haps, ctrl_dos, pos_sel = collect_src(
        cd["rtv_meta"], cd["rtv_csr"], cd["rtv_cm"], cd["rtv_valid"], True
    )
    if include_ts and "rts_meta" in cd:
        t_cm, t_blk, t_cap, t_pbg, t_ah, t_ac, t_dh, t_hh, t_cdos, t_pos = collect_src(
            cd["rts_meta"], cd["rts_csr"], cd["rts_cm"], cd["rts_valid"], False
        )
        # Concatenate and sort by cm so searchsorted works cleanly
        sel_cm = np.concatenate([sel_cm, t_cm])
        ord_cm = np.argsort(sel_cm, kind="mergesort")
        sel_cm = sel_cm[ord_cm]
        s_blk = np.concatenate([s_blk, t_blk])[ord_cm]
        is_1240k = np.concatenate([is_1240k, t_cap])[ord_cm]
        p_bg = np.concatenate([p_bg, t_pbg])[ord_cm]
        anc_haps = np.hstack([anc_haps, t_ah])[:, ord_cm]
        anc_car = np.hstack([anc_car, t_ac])[:, ord_cm]
        donor_haps = np.hstack([donor_haps, t_dh])[:, ord_cm]
        host_haps = np.hstack([host_haps, t_hh])[:, ord_cm]
        ctrl_dos = np.hstack([ctrl_dos, t_cdos])[:, ord_cm]
        pos_sel = np.concatenate([pos_sel, t_pos])[ord_cm]

    rng = np.random.default_rng(deterministic_seed("r3_mosaic", demography, gen, draw_idx, cd["chrom"]))
    admix_dos = np.zeros((n_h, len(sel_cm)), dtype=np.uint8)
    tract_blk_mask = np.zeros((n_h, n_blocks), dtype=bool)
    pure_host_blk_mask = np.zeros((n_h, n_blocks), dtype=bool)
    rate_leave = gen / 100.0
    rate_enter = rate_leave * (alpha / (1.0 - alpha))
    n_donor_haps = donor_haps.shape[0]
    blk_starts = cm_min + np.arange(n_blocks, dtype=np.float64) * block_cm
    blk_ends = blk_starts + block_cm

    for i in range(n_h):
        h_out = np.zeros((2, len(sel_cm)), dtype=np.uint8)
        blk_cov = np.zeros(n_blocks, dtype=np.float64)
        for copy in range(2):
            h_vec = host_haps[2 * i + copy].copy()
            pos_c = cm_min
            state = 1 if rng.random() < alpha else 0
            while pos_c < cm_max:
                rate = rate_leave if state == 1 else rate_enter
                seg_len = float(rng.exponential(1.0 / rate))
                nxt_c = min(cm_max, pos_c + seg_len)
                if state == 1:
                    dh = int(rng.integers(0, n_donor_haps))
                    i0 = int(np.searchsorted(sel_cm, pos_c, side="left"))
                    i1 = int(np.searchsorted(sel_cm, nxt_c, side="right"))
                    if i1 > i0:
                        h_vec[i0:i1] = donor_haps[dh, i0:i1]
                    b0 = max(0, int((pos_c - cm_min) // block_cm))
                    b1 = min(n_blocks - 1, int((nxt_c - cm_min) // block_cm))
                    for b in range(b0, b1 + 1):
                        ov = min(nxt_c, blk_ends[b]) - max(pos_c, blk_starts[b])
                        if ov > 0:
                            blk_cov[b] = max(blk_cov[b], ov / block_cm)
                pos_c = nxt_c
                state ^= 1
            h_out[copy] = h_vec
        admix_dos[i] = (h_out[0] + h_out[1]).astype(np.uint8)
        tract_blk_mask[i] = (blk_cov >= 0.50) & blk_valid
        pure_host_blk_mask[i] = (blk_cov == 0.0) & blk_valid

    eval_dos = np.vstack([admix_dos, ctrl_dos])
    batch_mask = ((pos_sel.astype(np.uint64) * np.uint64(2654435761)) % np.uint64(200)) == 0
    cache = {
        "chrom": cd["chrom"],
        "n_blocks": n_blocks, "blk_valid": blk_valid,
        "n_sel": len(sel_cm), "n_1240k": int(is_1240k.sum()),
        "site_block": s_blk, "is_1240k": is_1240k, "p_bg": p_bg,
        "anc_haps": anc_haps, "anc_car": anc_car,
        "eval_dos": eval_dos, "batch_mask": batch_mask,
    }
    return cache, tract_blk_mask, pure_host_blk_mask


def _eval_locus_and_person(
    scored: dict[tuple[int, str], dict[str, np.ndarray]],
    n_pos_genomes: int,
    ctrl_slice: slice,
    pos_blk_masks: dict[int, np.ndarray],
    neg_blk_mask: np.ndarray,
    neg_weight: float,
    extra_neg_blk_mask: np.ndarray | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    locus_rows = []
    person_rows = []
    n_ctrl = ctrl_slice.stop - ctrl_slice.start
    for (k, method), d in sorted(scored.items()):
        blk = d["blocks"]
        pos_b = blk[:n_pos_genomes]
        neg_b = blk[ctrl_slice]
        pmask = pos_blk_masks[k]
        p_scores = pos_b[pmask]
        if extra_neg_blk_mask is not None:
            n_scores = np.concatenate([neg_b[neg_blk_mask], pos_b[extra_neg_blk_mask]])
            eff_w = float(n_pos_genomes) / float(n_ctrl + n_pos_genomes)
            ctrl_only_n = neg_b[neg_blk_mask]
        else:
            n_scores = neg_b[neg_blk_mask]
            eff_w = neg_weight
            ctrl_only_n = n_scores

        y = np.concatenate([np.ones(len(p_scores), dtype=np.int8), np.zeros(len(n_scores), dtype=np.int8)])
        s_all = np.concatenate([p_scores, n_scores])
        auprc = wc.compute_auprc(y, s_all) if len(p_scores) > 0 else 0.0
        rec_fdr05, ach_fdr, _ = wc.recall_at_fdr(p_scores, n_scores, max_fdr=0.05, neg_weight=eff_w)
        rec_fw05, _, _ = wc.recall_at_fp_per_genome(p_scores, ctrl_only_n, n_ctrl, max_fp_per_genome=0.05)
        ctrl_fp_pg = float((ctrl_only_n > 0.0).sum()) / float(max(n_ctrl, 1))
        pos_hit_pg = float((p_scores > 0.0).sum()) / float(max(n_pos_genomes, 1))
        locus_rows.append({
            "k": k, "method": method,
            "n_pos_blocks": int(len(p_scores)), "n_neg_blocks": int(len(n_scores)),
            "auprc": auprc, "recall_fdr05": rec_fdr05, "achieved_fdr": ach_fdr,
            "recall_fw05": rec_fw05, "ctrl_fp_per_genome": ctrl_fp_pg, "pos_hits_per_genome": pos_hit_pg,
        })
        for agg_tag, vec in [("sum", d["person_sum"]), ("cnt", d["person_cnt"])]:
            if agg_tag == "cnt" and method not in ("WGS_Unphased_Hard2", "WGS_Unphased_Hard3", "WGS_Shared2_Hard2", "1240K_Block_Hard2"):
                continue
            pv = vec[:n_pos_genomes]
            nv = vec[ctrl_slice]
            yp = np.concatenate([np.ones(len(pv), dtype=np.int8), np.zeros(len(nv), dtype=np.int8)])
            auroc = wc.compute_auroc(yp, np.concatenate([pv, nv]))
            tpr05, fpr05, _ = wc.tpr_at_fpr(pv, nv, max_fpr=0.05)
            person_rows.append({
                "k": k, "method": f"{method}_{agg_tag}" if agg_tag == "cnt" else method,
                "auroc": auroc, "tpr_fpr05": tpr05, "achieved_fpr": fpr05,
                "pos_mean": float(pv.mean()), "neg_mean": float(nv.mean()),
            })
    return locus_rows, person_rows


# Shared global state for fork-based worker pool on Linux (zero IPC overhead)
_WORKER_CACHES: list[dict[str, Any]] = []


def _worker_score_dn(task: tuple[str, float, str, list[int], str]) -> tuple[str, str, dict[tuple[int, str], dict[str, np.ndarray]]]:
    dn, dv, nm, k_list, seed_key = task
    res = score_all_methods_for_depth_noise(_WORKER_CACHES, dn, dv, nm, k_list, seed_key)
    return dn, nm, res


def run_dn_grid_parallel(
    caches: list[dict[str, Any]],
    dn_grid: list[tuple[str, float, str]],
    k_list: list[int],
    seed_key: str,
    workers: int,
) -> list[tuple[str, str, dict[tuple[int, str], dict[str, np.ndarray]]]]:
    global _WORKER_CACHES
    _WORKER_CACHES = caches
    tasks = [(dn, dv, nm, k_list, seed_key) for (dn, dv, nm) in dn_grid]
    if workers <= 1 or len(tasks) <= 1:
        return [_worker_score_dn(t) for t in tasks]
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(workers, len(tasks)), mp_context=ctx) as ex:
        # ex.map preserves exact input order regardless of worker count!
        return list(ex.map(_worker_score_dn, tasks))


def write_tsv(path: pathlib.Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            out_r = {}
            for k in fieldnames:
                v = r.get(k, "")
                out_r[k] = f"{v:.6f}" if isinstance(v, float) else v
            w.writerow(out_r)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--g1k-dir", required=True)
    ap.add_argument("--sites-1240k-dir", required=True)
    ap.add_argument("--ped-file", required=True)
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chroms", default="19,20,21,22")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--hts-inc", required=True)
    ap.add_argument("--hts-lib", required=True)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args()

    t_start = time.perf_counter()
    study_dir = pathlib.Path(__file__).resolve().parent
    g1k_dir = pathlib.Path(args.g1k_dir)
    sites_dir = pathlib.Path(args.sites_1240k_dir)
    ped_file = pathlib.Path(args.ped_file)
    work_dir = pathlib.Path(args.work_dir)
    out_dir = pathlib.Path(args.out_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    chroms = [int(x) for x in args.chroms.split(",")]

    # 1. Compile C extractor & IBD scanner
    ext_bin, ibd_so = compile_c_tools(study_dir, work_dir, args.hts_inc, args.hts_lib)

    # 2. Build deterministic splits & sample masks
    first_bcf = g1k_dir / f"ALL.chr{chroms[0]}.biallelic_snps.bcf"
    bcf_samples = subprocess.check_output([args.bcftools, "query", "-l", str(first_bcf)], text=True).splitlines()
    ped = load_ped_pops(ped_file)
    splits = build_splits(bcf_samples, ped)
    n_sub = splits["n_sub"]

    mask_path = work_dir / "sample_masks.tsv"
    with mask_path.open("w") as f:
        f.write("bcf_idx\tsample\tmask\n")
        for bidx, s, m in splits["bcf_masks"]:
            f.write(f"{bidx}\t{s}\t{m}\n")

    # 3. Extract all chromosomes in parallel (emit_ts=1 on all chroms for TV+TS sensitivity & deamination control)
    t_ext0 = time.perf_counter()
    ext_jobs = [
        (c, g1k_dir / f"ALL.chr{c}.biallelic_snps.bcf", sites_dir / f"sites_1240k_chr{c}.tsv",
         mask_path, ext_bin, work_dir / f"chr{c}", 1)
        for c in chroms
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.workers, len(chroms))) as ex:
        ext_res = list(ex.map(extract_one_chr, ext_jobs))
    t_ext = time.perf_counter() - t_ext0
    for er in ext_res:
        print(f"[extract] chr{er['chrom']} ({er['sec']:.2f}s): {er['stderr']}", flush=True)

    # 4. Load extracted binary caches
    chr_datas = [
        load_chr_data(c, work_dir / f"chr{c}", g1k_dir / "gmaps" / f"chr{c}.b37.gmap.gz", n_sub, 0.50)
        for c in chroms
    ]
    tot_blocks = sum(cd["n_blocks"] for cd in chr_datas)
    blk_valid_all = np.concatenate([cd["blk_valid"] for cd in chr_datas])
    print(f"[load] chroms={chroms} tot_blocks={tot_blocks} valid_blocks={int(blk_valid_all.sum())}", flush=True)

    # 5. Cohort QC & molecular-clock density census across block widths & TV vs TV+TS
    qc_rows: list[dict[str, Any]] = []
    for label, ga, gb in [
        ("R1_FIN_anc_vs_test", np.concatenate(splits["r1"]["draws"]), splits["r1"]["test"]),
        ("R1_EUR_bg_vs_ctrl", splits["r1"]["bg"], splits["r1"]["ctrl"]),
        ("R2_PEL_anc_vs_test", np.concatenate(splits["r2"]["draws"]), splits["r2"]["pel_test"]),
        ("R2_PEL_anc_vs_paint", np.concatenate(splits["r2"]["draws"]), splits["r2"]["paint_pel"]),
        ("R2_EUR_bg_vs_ctrl", splits["r2"]["bg"], splits["r2"]["eur_ctrl"]),
        ("R3_EAS_anc_vs_donors", np.concatenate(splits["r3"]["draws"]), splits["r3"]["eas_donors"]),
    ]:
        mx, mn = check_cross_split_ibs(chr_datas, ga, gb)
        qc_rows.append({"category": "kinship_guard", "metric": label, "value": mx, "note": f"mean_ibs={mn:.5f};nA={len(ga)};nB={len(gb)}"})

    for cd in chr_datas:
        rtv_v = cd["rtv_valid"]
        rtv_cap = rtv_v & ((cd["rtv_meta"]["flags"] & 1) != 0)
        rts_v = cd["rts_valid"]
        qc_rows.append({
            "category": "site_census", "metric": f"chr{cd['chrom']}_rare_tv_valid",
            "value": float(rtv_v.sum()),
            "note": f"1240k_rare_tv={int(rtv_cap.sum())};rare_ts={int(rts_v.sum())};common_scaffold={len(cd['com_meta'])};valid_0.5cM_blocks={int(cd['blk_valid'].sum())}",
        })

    print("[Census] Computing exact per-haplotype rare-variant molecular-clock density...", flush=True)
    density_rows: list[dict[str, Any]] = []
    for reg_lbl, anc_s, bg_s in [
        ("R1_FIN", splits["r1"]["draws"][0], splits["r1"]["bg"]),
        ("R2_PEL", splits["r2"]["draws"][0], splits["r2"]["bg"]),
        ("R3_EAS", splits["r3"]["draws"][0], splits["r3"]["bg"]),
    ]:
        for mut_lbl, inc_ts in [("TV_only", False), ("TV_plus_TS", True)]:
            for af_max in (0.0, 0.005, 0.01, 0.02):
                for blk_cm in (0.50, 1.0, 2.0):
                    if inc_ts and af_max not in (0.005, 0.02):
                        continue
                    if blk_cm != 0.50 and af_max != 0.005:
                        continue
                    tot_s, tot_cap, tot_vblks = 0, 0, 0
                    pa_all, ph_all, cap_ph_all = [], [], []
                    for cd in chr_datas:
                        cc = prepare_regime_chr_cache(cd, anc_s, bg_s, anc_s[:1], n_sub, af_max, False, blk_cm, inc_ts)
                        tot_s += cc["n_sel"]
                        tot_cap += cc["n_1240k"]
                        vblks = np.flatnonzero(cc["blk_valid"])
                        tot_vblks += len(vblks)
                        for b in vblks:
                            cols = np.flatnonzero(cc["site_block"] == b)
                            if len(cols) == 0:
                                pa_all.extend([0] * 16)
                                ph_all.extend([0] * 32)
                                cap_ph_all.extend([0] * 32)
                            else:
                                pa_all.extend(cc["anc_car"][:, cols].sum(axis=1).tolist())
                                ph_all.extend(cc["anc_haps"][:, cols].sum(axis=1).tolist())
                                ccols = cols[cc["is_1240k"][cols]]
                                if len(ccols) == 0:
                                    cap_ph_all.extend([0] * 32)
                                else:
                                    cap_ph_all.extend(cc["anc_haps"][:, ccols].sum(axis=1).tolist())
                    pa = np.asarray(pa_all, dtype=np.float64)
                    ph = np.asarray(ph_all, dtype=np.float64)
                    cph = np.asarray(cap_ph_all, dtype=np.float64)
                    density_rows.append({
                        "regime": reg_lbl, "mut_class": mut_lbl, "af_bg_max": af_max, "block_cm": blk_cm,
                        "valid_blocks": tot_vblks, "k16_wgs_sites": tot_s, "k16_1240k_sites": tot_cap,
                        "density_ratio_wgs_vs_1240k": float(tot_s / max(tot_cap, 1)),
                        "per_anc_mean": float(pa.mean()), "per_anc_ge3": float((pa >= 3).mean()),
                        "per_hap_mean": float(ph.mean()), "per_hap_ge3": float((ph >= 3).mean()),
                        "per_hap_ge5": float((ph >= 5).mean()), "per_hap_ge10": float((ph >= 10).mean()),
                        "cap_per_hap_mean": float(cph.mean()), "cap_per_hap_ge3": float((cph >= 3).mean()),
                    })

    # ==========================================================================
    # REGIME 1: FIN bottleneck vs. GBR + CEU
    # ==========================================================================
    print("[Regime 1] Scanning phased IBD and scoring FIN vs GBR+CEU...", flush=True)
    r1 = splits["r1"]
    r1_eval = np.concatenate([r1["test"], r1["ctrl"]])
    n_r1_pos, n_r1_ctrl = len(r1["test"]), len(r1["ctrl"])
    r1_ctrl_slice = slice(n_r1_pos, n_r1_pos + n_r1_ctrl)
    r1_draws_to_run = [0] if args.pilot else [0, 1, 2]

    locus_all_rows: list[dict[str, Any]] = []
    person_all_rows: list[dict[str, Any]] = []
    decomp_rows: list[dict[str, Any]] = []
    r1_gate_store: dict[str, Any] = {}

    for d_idx in r1_draws_to_run:
        anc_s = r1["draws"][d_idx]
        ibd_all_list = []
        for cd in chr_datas:
            anc_u64 = wc.pack_hap_subset_u64(cd["com_bits"], haps_of_s(anc_s))
            ev_u64 = wc.pack_hap_subset_u64(cd["com_bits"], haps_of_s(r1_eval))
            ibd_c = wc.scan_phased_ibd(
                anc_u64, ev_u64, len(cd["com_meta"]), cd["com_cm"], cd["com_blk"],
                cd["n_blocks"], K_LIST, lib_path=ibd_so, min_cm=0.50, min_snps=80, max_mm_rate=0.003,
            )
            ibd_all_list.append(ibd_c)
        r1_ibd = np.concatenate(ibd_all_list, axis=2)

        r1_caches = [
            prepare_regime_chr_cache(cd, anc_s, r1["bg"], r1_eval, n_sub, af_bg_max=0.005)
            for cd in chr_datas
        ]
        if d_idx == 0:
            qc_rows.append({
                "category": "anchor_density", "metric": "R1_FIN_K16_sites",
                "value": float(sum(c["n_sel"] for c in r1_caches)),
                "note": f"1240k={sum(c['n_1240k'] for c in r1_caches)};mean_wgs_per_blk={sum(c['n_sel'] for c in r1_caches)/max(int(blk_valid_all.sum()),1):.2f}",
            })

        pos_ibd_masks = {k: (r1_ibd[ki, :n_r1_pos] >= 0.50) & blk_valid_all[None, :] for ki, k in enumerate(K_LIST)}
        neg_blk_mask = np.broadcast_to(blk_valid_all[None, :], (n_r1_ctrl, tot_blocks)).copy()
        neg_w = float(n_r1_pos) / float(n_r1_ctrl)

        dn_grid = [("modern_diploid", 0.0, "clean")]
        for dn, dv in DEPTH_SPECS[1:]:
            for nm in (["clean", "err_0.5%"] if (args.pilot and dn != "0.25x") else NOISE_MODES):
                dn_grid.append((dn, dv, nm))

        scored_list = run_dn_grid_parallel(r1_caches, dn_grid, K_LIST, f"R1_d{d_idx}", args.workers)
        for (dn, dv, nm), (_, _, scored) in zip(dn_grid, scored_list):
            lrows, prows = _eval_locus_and_person(scored, n_r1_pos, r1_ctrl_slice, pos_ibd_masks, neg_blk_mask, neg_w)
            for r in lrows:
                r.update({"regime": "R1_FIN", "target_pop": "FIN", "draw": d_idx, "depth": dn, "noise": nm})
                locus_all_rows.append(r)
            for r in prows:
                r.update({"regime": "R1_FIN", "target_pop": "FIN", "draw": d_idx, "depth": dn, "noise": nm})
                person_all_rows.append(r)

            if (dn == "modern_diploid" and nm == "clean") or (dn == "0.25x" and nm == "err_0.5%"):
                for ki, k in enumerate(K_LIST):
                    ibd_fin = r1_ibd[ki, :n_r1_pos][:, blk_valid_all]
                    ibd_eur = r1_ibd[ki, r1_ctrl_slice][:, blk_valid_all]
                    blk_s = scored[(k, "WGS_Unphased_Hard2")]["blocks"]
                    _, _, tau = wc.recall_at_fdr(blk_s[:n_r1_pos][pos_ibd_masks[k]], blk_s[r1_ctrl_slice][neg_blk_mask], 0.05, neg_w)
                    rec_in = float((blk_s[:n_r1_pos][pos_ibd_masks[k]] >= tau).mean()) if math.isfinite(tau) else 0.0
                    miss_m = (~pos_ibd_masks[k]) & blk_valid_all[None, :]
                    rec_ms = float((blk_s[:n_r1_pos][miss_m] >= tau).mean()) if math.isfinite(tau) else 0.0
                    decomp_rows.append({
                        "regime": "R1_FIN", "draw": d_idx, "k": k, "stratum": f"FIN_{dn}_{nm}",
                        "frac_targets_ge05cm": float((ibd_fin.max(axis=1) >= 0.50).mean()),
                        "frac_targets_ge2cm": float((ibd_fin.max(axis=1) >= 2.00).mean()),
                        "frac_blocks_ibd05": float((ibd_fin >= 0.50).mean()),
                        "frac_blocks_ibd20": float((ibd_fin >= 2.00).mean()),
                        "ctrl_frac_blocks_ibd05": float((ibd_eur >= 0.50).mean()),
                        "cond_recall_in_ibd": rec_in, "cond_recall_miss_ibd": rec_ms,
                    })

            if nm in ("clean", "err_0.5%", "err_1.0%") and dn in ("modern_diploid", "0.25x", "0.5x", "1.0x"):
                ctv = score_1240k_common_tv_global(chr_datas, anc_s, r1["bg"], r1_eval, dv, nm, deterministic_seed("R1_ctv", d_idx))
                yp = np.concatenate([np.ones(n_r1_pos, np.int8), np.zeros(n_r1_ctrl, np.int8)])
                auroc = wc.compute_auroc(yp, ctv)
                tpr05, fpr05, _ = wc.tpr_at_fpr(ctv[:n_r1_pos], ctv[r1_ctrl_slice], 0.05, require_positive_tau=False)
                person_all_rows.append({
                    "regime": "R1_FIN", "target_pop": "FIN", "draw": d_idx, "depth": dn, "noise": nm,
                    "k": 16, "method": "1240K_CommonTV_Global",
                    "auroc": auroc, "tpr_fpr05": tpr05, "achieved_fpr": fpr05,
                    "pos_mean": float(ctv[:n_r1_pos].mean()), "neg_mean": float(ctv[r1_ctrl_slice].mean()),
                })

            if d_idx == 0 and dn in ("0.25x", "0.5x") and nm in ("err_0.5%", "err_1.0%", "batch_0.5%"):
                r1_gate_store[(dn, nm)] = {
                    "wgs_h2": scored[(8, "WGS_Unphased_Hard2")]["blocks"],
                    "cap_h2": scored[(8, "1240K_Block_Hard2")]["blocks"],
                    "wgs_snp": scored[(8, "WGS_SingleRareTV")]["blocks"],
                    "wgs_pha": scored[(8, "WGS_Phased_Hard2")]["blocks"],
                    "pos_mask": pos_ibd_masks[8], "neg_mask": neg_blk_mask,
                    "ctrl_slice": r1_ctrl_slice, "neg_w": neg_w,
                    "person_sum_k8": scored[(8, "WGS_Unphased_Hard2")]["person_sum"],
                    "person_sum_k4": scored[(4, "WGS_Unphased_Hard2")]["person_sum"],
                }

    # ==========================================================================
    # REGIME 2: PEL -> PEL / MXL / CLM / PUR vs IBS+TSI, YRI, CHB
    # ==========================================================================
    print("[Regime 2] Painting local ancestry, scanning IBD, and scoring PEL->AMR...", flush=True)
    r2 = splits["r2"]
    r2_eval = np.concatenate([
        r2["pel_test"], r2["mxl_test"], r2["clm_test"], r2["pur_test"],
        r2["eur_ctrl"], r2["afr_ctrl"], r2["chb_ctrl"],
    ])
    r2_slices: dict[str, slice] = {}
    off = 0
    for nm_p, arr_p in [
        ("PEL", r2["pel_test"]), ("MXL", r2["mxl_test"]),
        ("CLM", r2["clm_test"]), ("PUR", r2["pur_test"]),
        ("EUR_ctrl", r2["eur_ctrl"]), ("AFR_ctrl", r2["afr_ctrl"]), ("CHB_sister", r2["chb_ctrl"]),
    ]:
        r2_slices[nm_p] = slice(off, off + len(arr_p))
        off += len(arr_p)

    pel_p, ibs_p, yri_p = r2["paint_pel"], r2["paint_ibs"], r2["paint_yri"]
    pel_eur_dist = np.zeros(len(pel_p), dtype=np.float64)
    for cd in chr_datas:
        idx = np.flatnonzero(cd["com_valid"])
        pa = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(pel_p))
        ia = wc.extract_hap_alleles_u8(cd["com_bits"][idx], haps_of_s(ibs_p))
        f_i, f_p = ia.mean(axis=0), pa.mean(axis=0)
        ai = np.abs(f_p - f_i) >= 0.25
        if np.any(ai):
            d_p = 0.5 * (pa[0::2, ai] + pa[1::2, ai])
            pel_eur_dist += d_p @ np.sign(f_p[ai] - f_i[ai])
    top15_pel = pel_p[np.argsort(-pel_eur_dist)[:15]]

    p_amr_any_list = []
    p_amr_mean_acc = np.zeros(len(r2_eval), dtype=np.float64)
    tot_cm_w = 0.0
    for cd in chr_datas:
        pa_blk, pa_mean = wc.paint_local_ancestry_3way(
            cd["com_bits"], cd["com_cm"], cd["com_valid"],
            [haps_of_s(top15_pel), haps_of_s(ibs_p), haps_of_s(yri_p)],
            haps_of_s(r2_eval), n_blocks=cd["n_blocks"], block_cm=0.50, cm_min=cd["cm_min"],
        )
        p_amr_any_list.append(pa_blk)
        w_c = cd["cm_max"] - cd["cm_min"]
        p_amr_mean_acc += pa_mean * w_c
        tot_cm_w += w_c
    p_amr_any = np.concatenate(p_amr_any_list, axis=1)
    p_amr_mean = p_amr_mean_acc / max(tot_cm_w, 1e-6)
    for nm_p, sl in r2_slices.items():
        qc_rows.append({
            "category": "local_ancestry_paint", "metric": f"R2_mean_AMR_{nm_p}",
            "value": float(p_amr_mean[sl].mean()),
            "note": f"n={sl.stop - sl.start};frac_blk_p80={float((p_amr_any[sl][:, blk_valid_all] >= 0.80).mean()):.4f}",
        })

    r2_draws_to_run = [0] if args.pilot else [0, 1]
    sister_rows: list[dict[str, Any]] = []
    r2_gate_store: dict[str, Any] = {}
    sl_admix = slice(r2_slices["MXL"].start, r2_slices["PUR"].stop)
    sl_cp = slice(r2_slices["CLM"].start, r2_slices["PUR"].stop)
    sl_eur, sl_afr, sl_chb = r2_slices["EUR_ctrl"], r2_slices["AFR_ctrl"], r2_slices["CHB_sister"]
    n_eur, n_chb = sl_eur.stop - sl_eur.start, sl_chb.stop - sl_chb.start
    eur_blk_mask = np.broadcast_to(blk_valid_all[None, :], (n_eur, tot_blocks)).copy()
    painted_admix_pos = (p_amr_any[sl_admix] >= 0.80) & blk_valid_all[None, :]
    painted_admix_neg = (p_amr_any[sl_admix] <= 0.20) & blk_valid_all[None, :]

    for d_idx in r2_draws_to_run:
        anc_s = r2["draws"][d_idx]
        ibd_r2_list = []
        for cd in chr_datas:
            anc_u64 = wc.pack_hap_subset_u64(cd["com_bits"], haps_of_s(anc_s))
            ev_u64 = wc.pack_hap_subset_u64(cd["com_bits"], haps_of_s(r2_eval))
            ibd_c = wc.scan_phased_ibd(
                anc_u64, ev_u64, len(cd["com_meta"]), cd["com_cm"], cd["com_blk"],
                cd["n_blocks"], K_LIST, lib_path=ibd_so, min_cm=0.50, min_snps=80, max_mm_rate=0.003,
            )
            ibd_r2_list.append(ibd_c)
        r2_ibd = np.concatenate(ibd_r2_list, axis=2)

        r2_caches = [
            prepare_regime_chr_cache(cd, anc_s, r2["bg"], r2_eval, n_sub, af_bg_max=0.005)
            for cd in chr_datas
        ]
        if d_idx == 0:
            qc_rows.append({
                "category": "anchor_density", "metric": "R2_PEL_K16_sites",
                "value": float(sum(c["n_sel"] for c in r2_caches)),
                "note": f"1240k={sum(c['n_1240k'] for c in r2_caches)};mean_wgs_per_blk={sum(c['n_sel'] for c in r2_caches)/max(int(blk_valid_all.sum()),1):.2f}",
            })

        dn_grid = [("modern_diploid", 0.0, "clean")]
        for dn, dv in DEPTH_SPECS[1:]:
            for nm in (["clean", "err_0.5%"] if (args.pilot and dn != "0.25x") else NOISE_MODES):
                dn_grid.append((dn, dv, nm))

        scored_list = run_dn_grid_parallel(r2_caches, dn_grid, K_LIST, f"R2_d{d_idx}", args.workers)
        for (dn, dv, nm), (_, _, scored) in zip(dn_grid, scored_list):
            for t_label, sl_t, use_paint in [
                ("ADMIX_AMR", sl_admix, True),
                ("CLM_PUR", sl_cp, True),
                ("PEL", r2_slices["PEL"], False),
            ]:
                n_t = sl_t.stop - sl_t.start
                sub_scored = {
                    key: {
                        "blocks": np.vstack([val["blocks"][sl_t], val["blocks"][sl_eur]]),
                        "person_sum": np.concatenate([val["person_sum"][sl_t], val["person_sum"][sl_eur]]),
                        "person_cnt": np.concatenate([val["person_cnt"][sl_t], val["person_cnt"][sl_eur]]),
                    }
                    for key, val in scored.items()
                }
                if use_paint:
                    pm = {k: (p_amr_any[sl_t] >= 0.80) & blk_valid_all[None, :] for k in K_LIST}
                    ex_neg = (p_amr_any[sl_t] <= 0.20) & blk_valid_all[None, :]
                else:
                    pm = {k: (r2_ibd[ki, sl_t] >= 0.50) & blk_valid_all[None, :] for ki, k in enumerate(K_LIST)}
                    ex_neg = None
                lrows, prows = _eval_locus_and_person(
                    sub_scored, n_t, slice(n_t, n_t + n_eur), pm, eur_blk_mask,
                    neg_weight=float(n_t) / float(n_eur), extra_neg_blk_mask=ex_neg,
                )
                for r in lrows:
                    r.update({"regime": "R2_PEL", "target_pop": t_label, "draw": d_idx, "depth": dn, "noise": nm})
                    locus_all_rows.append(r)
                for r in prows:
                    r.update({"regime": "R2_PEL", "target_pop": t_label, "draw": d_idx, "depth": dn, "noise": nm})
                    person_all_rows.append(r)

            if (dn == "modern_diploid" and nm == "clean") or (dn == "0.25x" and nm == "err_0.5%"):
                for ki, k in enumerate(K_LIST):
                    mkey = "WGS_Shared2_Hard2" if k >= 2 else "WGS_Unphased_Hard2"
                    blk_wgs = scored[(k, mkey)]["blocks"]
                    neg_s = np.concatenate([blk_wgs[sl_eur][eur_blk_mask], blk_wgs[sl_admix][painted_admix_neg]])
                    w_eff = float(sl_admix.stop - sl_admix.start) / float(n_eur + sl_admix.stop - sl_admix.start)
                    _, _, tau = wc.recall_at_fdr(blk_wgs[sl_admix][painted_admix_pos], neg_s, 0.05, w_eff)
                    ibd_ad = (r2_ibd[ki, sl_admix] >= 0.50) & painted_admix_pos
                    miss_ad = (r2_ibd[ki, sl_admix] < 0.50) & painted_admix_pos
                    rec_in = float((blk_wgs[sl_admix][ibd_ad] >= tau).mean()) if np.any(ibd_ad) and math.isfinite(tau) else 0.0
                    rec_ms = float((blk_wgs[sl_admix][miss_ad] >= tau).mean()) if np.any(miss_ad) and math.isfinite(tau) else 0.0
                    decomp_rows.append({
                        "regime": "R2_PEL", "draw": d_idx, "k": k, "stratum": f"ADMIX_AMR_{dn}_{nm}",
                        "frac_targets_ge05cm": float((r2_ibd[ki, sl_admix][:, blk_valid_all].max(axis=1) >= 0.50).mean()),
                        "frac_targets_ge2cm": float((r2_ibd[ki, sl_admix][:, blk_valid_all].max(axis=1) >= 2.00).mean()),
                        "frac_blocks_ibd05": float(ibd_ad.sum() / max(painted_admix_pos.sum(), 1)),
                        "frac_blocks_ibd20": float(((r2_ibd[ki, sl_admix] >= 2.0) & painted_admix_pos).sum() / max(painted_admix_pos.sum(), 1)),
                        "ctrl_frac_blocks_ibd05": float((r2_ibd[ki, sl_eur][:, blk_valid_all] >= 0.50).mean()),
                        "cond_recall_in_ibd": rec_in, "cond_recall_miss_ibd": rec_ms,
                    })

            if nm in ("clean", "err_0.5%", "err_1.0%") and dn in ("modern_diploid", "0.25x", "0.5x"):
                ctv = score_1240k_common_tv_global(chr_datas, anc_s, r2["bg"], r2_eval, dv, nm, deterministic_seed("R2_ctv", d_idx))
                for t_label, sl_t in [("CLM_PUR", sl_cp), ("PEL", r2_slices["PEL"])]:
                    pv, nv = ctv[sl_t], ctv[sl_eur]
                    yp = np.concatenate([np.ones(len(pv), np.int8), np.zeros(len(nv), np.int8)])
                    auroc = wc.compute_auroc(yp, np.concatenate([pv, nv]))
                    tpr05, fpr05, _ = wc.tpr_at_fpr(pv, nv, 0.05, require_positive_tau=False)
                    person_all_rows.append({
                        "regime": "R2_PEL", "target_pop": t_label, "draw": d_idx, "depth": dn, "noise": nm,
                        "k": 16, "method": "1240K_CommonTV_Global",
                        "auroc": auroc, "tpr_fpr05": tpr05, "achieved_fpr": fpr05,
                        "pos_mean": float(pv.mean()), "neg_mean": float(nv.mean()),
                    })

            if dn in ("modern_diploid", "0.25x") and nm in ("clean", "err_0.5%"):
                for mname in ("WGS_Unphased_Hard2", "WGS_Shared2_Hard2", "WGS_SingleRareTV", "1240K_Block_Hard2"):
                    ps = scored[(8, mname)]["person_sum"]
                    blk = scored[(8, mname)]["blocks"]
                    _, _, p_tau = wc.tpr_at_fpr(ps[sl_admix], ps[sl_eur], 0.05)
                    sister_rows.append({
                        "draw": d_idx, "bg_filter": "EUR_AFR", "depth": dn, "noise": nm, "method": mname,
                        "pel_tpr": float((ps[r2_slices["PEL"]] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "clm_pur_tpr": float((ps[sl_cp] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "chb_sister_fpr": float((ps[sl_chb] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "eur_ctrl_fpr": float((ps[sl_eur] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "afr_ctrl_fpr": float((ps[sl_afr] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "chb_blk_hits_pg": float((blk[sl_chb][:, blk_valid_all] > 0).sum()) / float(n_chb),
                        "eur_blk_hits_pg": float((blk[sl_eur][:, blk_valid_all] > 0).sum()) / float(n_eur),
                    })

            if d_idx == 0 and dn in ("0.25x", "0.5x") and nm in ("err_0.5%", "err_1.0%", "batch_0.5%"):
                n_cp = sl_cp.stop - sl_cp.start
                r2_gate_store[(dn, nm)] = {
                    "wgs_h2": np.vstack([scored[(8, "WGS_Unphased_Hard2")]["blocks"][sl_cp], scored[(8, "WGS_Unphased_Hard2")]["blocks"][sl_eur]]),
                    "wgs_sh2": np.vstack([scored[(8, "WGS_Shared2_Hard2")]["blocks"][sl_cp], scored[(8, "WGS_Shared2_Hard2")]["blocks"][sl_eur]]),
                    "cap_h2": np.vstack([scored[(8, "1240K_Block_Hard2")]["blocks"][sl_cp], scored[(8, "1240K_Block_Hard2")]["blocks"][sl_eur]]),
                    "wgs_snp": np.vstack([scored[(8, "WGS_SingleRareTV")]["blocks"][sl_cp], scored[(8, "WGS_SingleRareTV")]["blocks"][sl_eur]]),
                    "wgs_pha": np.vstack([scored[(8, "WGS_Phased_Hard2")]["blocks"][sl_cp], scored[(8, "WGS_Phased_Hard2")]["blocks"][sl_eur]]),
                    "pos_mask": (p_amr_any[sl_cp] >= 0.80) & blk_valid_all[None, :],
                    "ex_neg_mask": (p_amr_any[sl_cp] <= 0.20) & blk_valid_all[None, :],
                    "neg_mask": eur_blk_mask,
                    "ctrl_slice": slice(n_cp, n_cp + n_eur),
                    "neg_w": float(n_cp) / float(n_eur),
                    "person_sum_k8": np.concatenate([scored[(8, "WGS_Unphased_Hard2")]["person_sum"][sl_cp], scored[(8, "WGS_Unphased_Hard2")]["person_sum"][sl_eur]]),
                    "person_sum_k4": np.concatenate([scored[(4, "WGS_Unphased_Hard2")]["person_sum"][sl_cp], scored[(4, "WGS_Unphased_Hard2")]["person_sum"][sl_eur]]),
                    "person_sh2_k8": np.concatenate([scored[(8, "WGS_Shared2_Hard2")]["person_sum"][sl_cp], scored[(8, "WGS_Shared2_Hard2")]["person_sum"][sl_eur]]),
                }

        if d_idx == 0:
            bg_ext = np.concatenate([r2["bg"], r2["bg_eas"]])
            r2_ext_caches = [
                prepare_regime_chr_cache(cd, anc_s, bg_ext, r2_eval, n_sub, af_bg_max=0.005)
                for cd in chr_datas
            ]
            ext_grid = [("modern_diploid", 0.0, "clean"), ("0.25x", 0.25, "err_0.5%")]
            ext_scored = run_dn_grid_parallel(r2_ext_caches, ext_grid, [8], "R2_ext_d0", args.workers)
            for (dn, dv, nm), (_, _, sc_ext) in zip(ext_grid, ext_scored):
                for mname in ("WGS_Unphased_Hard2", "WGS_Shared2_Hard2", "WGS_SingleRareTV", "1240K_Block_Hard2"):
                    ps = sc_ext[(8, mname)]["person_sum"]
                    blk = sc_ext[(8, mname)]["blocks"]
                    _, _, p_tau = wc.tpr_at_fpr(ps[sl_admix], ps[sl_eur], 0.05)
                    sister_rows.append({
                        "draw": 0, "bg_filter": "EUR_AFR_EAS", "depth": dn, "noise": nm, "method": mname,
                        "pel_tpr": float((ps[r2_slices["PEL"]] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "clm_pur_tpr": float((ps[sl_cp] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "chb_sister_fpr": float((ps[sl_chb] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "eur_ctrl_fpr": float((ps[sl_eur] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "afr_ctrl_fpr": float((ps[sl_afr] >= p_tau).mean()) if math.isfinite(p_tau) else 0.0,
                        "chb_blk_hits_pg": float((blk[sl_chb][:, blk_valid_all] > 0).sum()) / float(n_chb),
                        "eur_blk_hits_pg": float((blk[sl_eur][:, blk_valid_all] > 0).sum()) / float(n_eur),
                    })

    # ==========================================================================
    # REGIME 3: Controlled Time-Depth (g=10..200) & Bottleneck Mosaic Titration
    # ==========================================================================
    print("[Regime 3] Running controlled EAS->EUR time-depth & bottleneck titration...", flush=True)
    r3 = splits["r3"]
    n_r3_h, n_r3_c = len(r3["hosts"]), len(r3["ctrl"])
    r3_ctrl_slice = slice(n_r3_h, n_r3_h + n_r3_c)
    r3_neg_blk = np.broadcast_to(blk_valid_all[None, :], (n_r3_c, tot_blocks)).copy()
    r3_draws_to_run = [0] if args.pilot else [0, 1]
    r3_gens_to_run = [10, 50, 200] if args.pilot else REG3_GENS
    r3_gate_store: dict[str, Any] = {}

    for demo in ("Diffuse_EAS", "Bottlenecked_Founder"):
        for gen in r3_gens_to_run:
            for d_idx in r3_draws_to_run:
                c_list, t_masks, h_masks = [], [], []
                for cd in chr_datas:
                    cc, tm, hm = build_reg3_mosaic_chr(cd, r3, n_sub, demo, gen, d_idx, alpha=0.10, af_bg_max=0.005)
                    c_list.append(cc)
                    t_masks.append(tm)
                    h_masks.append(hm)
                pos_mask = np.concatenate(t_masks, axis=1)
                ex_neg_mask = np.concatenate(h_masks, axis=1)
                pm_dict = {k: pos_mask for k in K_LIST}

                if gen in (25, 50) and not args.pilot:
                    dn_grid = [("modern_diploid", 0.0, "clean")]
                    for dn, dv in DEPTH_SPECS[1:]:
                        for nm in NOISE_MODES:
                            dn_grid.append((dn, dv, nm))
                else:
                    dn_grid = [
                        ("modern_diploid", 0.0, "clean"),
                        ("1.0x", 1.0, "err_0.5%"),
                        ("0.5x", 0.5, "err_0.5%"),
                        ("0.25x", 0.25, "clean"),
                        ("0.25x", 0.25, "err_0.5%"),
                        ("0.25x", 0.25, "err_1.0%"),
                        ("0.25x", 0.25, "batch_0.5%"),
                        ("0.1x", 0.1, "err_0.5%"),
                    ]

                scored_list = run_dn_grid_parallel(c_list, dn_grid, K_LIST, f"R3_{demo}_g{gen}_d{d_idx}", args.workers)
                for (dn, dv, nm), (_, _, scored) in zip(dn_grid, scored_list):
                    lrows, prows = _eval_locus_and_person(
                        scored, n_r3_h, r3_ctrl_slice, pm_dict, r3_neg_blk, 1.0, ex_neg_mask
                    )
                    for r in lrows:
                        r.update({"regime": f"R3_{demo}", "target_pop": f"g{gen}", "draw": d_idx, "depth": dn, "noise": nm})
                        locus_all_rows.append(r)
                    for r in prows:
                        r.update({"regime": f"R3_{demo}", "target_pop": f"g{gen}", "draw": d_idx, "depth": dn, "noise": nm})
                        person_all_rows.append(r)

                    if d_idx == 0 and gen in (10, 25, 50) and dn in ("modern_diploid", "0.25x", "0.5x"):
                        r3_gate_store[(demo, gen, dn, nm)] = {
                            "wgs_h2": scored[(8, "WGS_Unphased_Hard2")]["blocks"],
                            "wgs_sh2": scored[(8, "WGS_Shared2_Hard2")]["blocks"],
                            "cap_h2": scored[(8, "1240K_Block_Hard2")]["blocks"],
                            "wgs_snp": scored[(8, "WGS_SingleRareTV")]["blocks"],
                            "wgs_pha": scored[(8, "WGS_Phased_Hard2")]["blocks"],
                            "pos_mask": pos_mask, "neg_mask": r3_neg_blk,
                            "ex_neg_mask": ex_neg_mask, "ctrl_slice": r3_ctrl_slice,
                            "person_sum_k8": scored[(8, "WGS_Unphased_Hard2")]["person_sum"],
                        }

    # ==========================================================================
    # SENSITIVITY CHECKS: Block width (0.25 / 0.50 / 1.0 / 2.0 cM), TV+TS (UDG=plus),
    # strand-unambig TV, and AF_bg (0%, 0.5%, 1.0%, 2.0%)
    # ==========================================================================
    print("[Sensitivity] Running block-width, TV+TS (UDG=plus/modern), unambig-TV, and AF_bg scans...", flush=True)
    sens_rows: list[dict[str, Any]] = []
    sens_specs = [
        ("0.50cM_TV_af0.5pct", 0.50, False, 0.005, False),
        ("0.25cM_TV_af0.5pct", 0.25, False, 0.005, False),
        ("1.00cM_TV_af0.5pct", 1.00, False, 0.005, False),
        ("2.00cM_TV_af0.5pct", 2.00, False, 0.005, False),
        ("0.50cM_TVplusTS_af0.5pct", 0.50, False, 0.005, True),
        ("1.00cM_TVplusTS_af0.5pct", 1.00, False, 0.005, True),
        ("2.00cM_TVplusTS_af0.5pct", 2.00, False, 0.005, True),
        ("0.50cM_unambigTV_af0.5pct", 0.50, True, 0.005, False),
        ("0.50cM_TV_af0.0pct", 0.50, False, 0.0, False),
        ("0.50cM_TV_af1.0pct", 0.50, False, 0.010, False),
        ("0.50cM_TV_af2.0pct", 0.50, False, 0.020, False),
    ]
    n_cp = sl_cp.stop - sl_cp.start

    for label, blk_cm, unambig, af_max, inc_ts in sens_specs:
        # 1. R3 Bottlenecked g=10 & g=50 at BOTH modern_diploid clean and 0.25x err_0.5%
        for gen_s in (10, 50):
            if gen_s == 10 and label not in ("0.50cM_TV_af0.5pct", "2.00cM_TV_af0.5pct", "0.50cM_TVplusTS_af0.5pct", "2.00cM_TVplusTS_af0.5pct"):
                continue
            c_list, tm_list, hm_list, bv_list = [], [], [], []
            for cd in chr_datas:
                cc, tm, hm = build_reg3_mosaic_chr(
                    cd, r3, n_sub, "Bottlenecked_Founder", gen_s, 0, 0.10, af_max, blk_cm, inc_ts, unambig
                )
                c_list.append(cc); tm_list.append(tm); hm_list.append(hm); bv_list.append(cc["blk_valid"])
            pm3 = np.concatenate(tm_list, axis=1)
            bv3 = np.concatenate(bv_list)
            en3 = np.concatenate(hm_list, axis=1)
            nb3 = np.broadcast_to(bv3[None, :], (n_r3_c, len(bv3))).copy()
            sgrid = [("modern_diploid", 0.0, "clean"), ("0.25x", 0.25, "err_0.5%"), ("0.5x", 0.5, "err_0.5%")]
            sc_l = run_dn_grid_parallel(c_list, sgrid, [8], f"sens_r3_g{gen_s}_{label}", args.workers)
            for (dn, dv, nm), (_, _, sc3) in zip(sgrid, sc_l):
                for mname in ("WGS_Unphased_Hard2", "WGS_Shared2_Hard2", "WGS_SingleRareTV", "1240K_Block_Hard2"):
                    b3 = sc3[(8, mname)]["blocks"]
                    neg3 = np.concatenate([b3[r3_ctrl_slice][nb3], b3[:n_r3_h][en3]])
                    rec3, _, _ = wc.recall_at_fdr(b3[:n_r3_h][pm3], neg3, 0.05, 0.5)
                    y3 = np.concatenate([np.ones(int(pm3.sum()), np.int8), np.zeros(len(neg3), np.int8)])
                    auprc3 = wc.compute_auprc(y3, np.concatenate([b3[:n_r3_h][pm3], neg3]))
                    sens_rows.append({
                        "regime": f"R3_Bot_g{gen_s}", "setting": label, "depth": dn, "noise": nm,
                        "method": mname, "k": 8, "n_sites": sum(c["n_sel"] for c in c_list),
                        "auprc": auprc3, "recall_fdr05": rec3,
                    })
                    if gen_s == 10 and label == "2.00cM_TVplusTS_af0.5pct" and dn == "modern_diploid" and mname in ("WGS_Unphased_Hard2", "1240K_Block_Hard2"):
                        r3_gate_store[("CTRL_2cM_TVTS", mname)] = (auprc3, rec3)

        # 2. R2 CLM_PUR sensitivity at modern_diploid clean & 0.25x err_0.5%
        r2_s_caches = [
            prepare_regime_chr_cache(cd, r2["draws"][0], r2["bg"], r2_eval, n_sub, af_max, unambig, blk_cm, inc_ts)
            for cd in chr_datas
        ]
        sgrid2 = [("modern_diploid", 0.0, "clean"), ("0.25x", 0.25, "err_0.5%")]
        sc2_l = run_dn_grid_parallel(r2_s_caches, sgrid2, [8], f"sens_r2_{label}", args.workers)
        # Re-bin painted AMR probabilities cleanly to blk_cm
        bv_list, pa_list = [], []
        for ci, cd in enumerate(chr_datas):
            nb_c = r2_s_caches[ci]["n_blocks"]
            bv_list.append(r2_s_caches[ci]["blk_valid"])
            orig_pa = p_amr_any_list[ci]
            if abs(blk_cm - 0.50) < 1e-6:
                pa_list.append(orig_pa)
            else:
                ratio = blk_cm / 0.50
                out_pa = np.zeros((orig_pa.shape[0], nb_c), dtype=np.float32)
                for j in range(nb_c):
                    i0 = int(math.floor(j * ratio))
                    i1 = min(orig_pa.shape[1], max(i0 + 1, int(math.ceil((j + 1) * ratio))))
                    if i0 < orig_pa.shape[1]:
                        out_pa[:, j] = orig_pa[:, i0:i1].mean(axis=1)
                pa_list.append(out_pa)
        bv_s = np.concatenate(bv_list)
        pa_s = np.concatenate(pa_list, axis=1)
        pm_s = (pa_s[sl_cp] >= 0.80) & bv_s[None, :]
        en_s = (pa_s[sl_cp] <= 0.20) & bv_s[None, :]
        nb_s = np.broadcast_to(bv_s[None, :], (n_eur, len(bv_s))).copy()
        w_eff = float(n_cp) / float(n_eur + n_cp)
        for (dn, dv, nm), (_, _, sc2) in zip(sgrid2, sc2_l):
            for mname in ("WGS_Unphased_Hard2", "WGS_Shared2_Hard2", "WGS_SingleRareTV", "1240K_Block_Hard2"):
                b2 = sc2[(8, mname)]["blocks"]
                neg2 = np.concatenate([b2[sl_eur][nb_s], b2[sl_cp][en_s]])
                rec2, _, _ = wc.recall_at_fdr(b2[sl_cp][pm_s], neg2, 0.05, w_eff)
                y2 = np.concatenate([np.ones(int(pm_s.sum()), np.int8), np.zeros(len(neg2), np.int8)])
                auprc2 = wc.compute_auprc(y2, np.concatenate([b2[sl_cp][pm_s], neg2]))
                sens_rows.append({
                    "regime": "R2_CLM_PUR", "setting": label, "depth": dn, "noise": nm,
                    "method": mname, "k": 8, "n_sites": sum(c["n_sel"] for c in r2_s_caches),
                    "auprc": auprc2, "recall_fdr05": rec2,
                })

    # ==========================================================================
    # PRE-REGISTERED POSITIVE & NEGATIVE CONTROLS
    # ==========================================================================
    print("[Controls] Evaluating all 5 pre-registered controls...", flush=True)
    ctrl_rows: list[dict[str, Any]] = []

    # 1. CTRL_POS_SELF_THIN
    self_eval = np.concatenate([r1["draws"][0], r1["ctrl"]])
    self_caches = [
        prepare_regime_chr_cache(cd, r1["draws"][0], r1["bg"], self_eval, n_sub, af_bg_max=0.005)
        for cd in chr_datas
    ]
    self_m_list = []
    for cc in self_caches:
        nb = cc["n_blocks"]
        m_cnt = np.zeros((16, nb), dtype=np.int32)
        for b in range(nb):
            cols = np.flatnonzero(cc["site_block"] == b)
            if len(cols) > 0:
                m_cnt[:, b] = cc["anc_car"][:, cols].sum(axis=1)
        self_m_list.append(m_cnt)
    self_m = np.concatenate(self_m_list, axis=1)
    self_pos_mask = self_m >= 4
    dense_mask = self_m >= 12
    for dn, dv in [("0.25x", 0.25), ("0.5x", 0.50)]:
        sc_self = score_all_methods_for_depth_noise(self_caches, dn, dv, "clean", [16], f"ctrl_self_{dn}")
        blk_s = sc_self[(16, "WGS_Unphased_Hard2")]["blocks"]
        neg_s = blk_s[16:][:, blk_valid_all]
        tau_use = max(float(np.quantile(neg_s, 0.99)), 1e-6)
        rec_self = float((blk_s[:16][self_pos_mask] > tau_use).mean()) if np.any(self_pos_mask) else 0.0
        rec_dense = float((blk_s[:16][dense_mask] > tau_use).mean()) if np.any(dense_mask) else 0.0
        fpr_self = float((neg_s > tau_use).mean())
        p_hit1 = 1.0 - math.exp(-0.5 * dv)
        m_vals = self_m[self_pos_mask].astype(np.float64)
        exp_rec = float(np.mean(1.0 - (1.0 - p_hit1) ** m_vals - m_vals * p_hit1 * ((1.0 - p_hit1) ** (m_vals - 1.0)))) if len(m_vals) else 0.0
        m_dense = self_m[dense_mask].astype(np.float64)
        exp_dense = float(np.mean(1.0 - (1.0 - p_hit1) ** m_dense - m_dense * p_hit1 * ((1.0 - p_hit1) ** (m_dense - 1.0)))) if len(m_dense) else 0.0
        ctrl_rows.append({
            "control": f"CTRL_POS_SELF_THIN_{dn}",
            "metric": "self_block_recall_m12_and_calib",
            "value": rec_dense if np.any(dense_mask) else rec_self,
            "threshold": "within 8pp of analytical Poisson & fpr<=1%",
            "pass": int(abs(rec_self - exp_rec) <= 0.08 and fpr_self <= 0.011),
            "note": f"rec_m4={rec_self:.4f}(exp={exp_rec:.4f},n={int(self_pos_mask.sum())});rec_m12={rec_dense:.4f}(exp={exp_dense:.4f},n={int(dense_mask.sum())});fpr={fpr_self:.5f}",
        })

    # 2. CTRL_POS_LONG_TRACTS: log both 0.50cM TV-only AND 2.0cM TV+TS sanity check
    g10 = r3_gate_store[("Bottlenecked_Founder", 10, "modern_diploid", "clean")]
    pm10 = g10["pos_mask"]
    n10 = np.concatenate([g10["wgs_h2"][g10["ctrl_slice"]][g10["neg_mask"]], g10["wgs_h2"][:n_r3_h][g10["ex_neg_mask"]]])
    y10 = np.concatenate([np.ones(int(pm10.sum()), np.int8), np.zeros(len(n10), np.int8)])
    auprc10_tv = wc.compute_auprc(y10, np.concatenate([g10["wgs_h2"][:n_r3_h][pm10], n10]))
    rec_w10_tv, _, _ = wc.recall_at_fdr(g10["wgs_h2"][:n_r3_h][pm10], n10, 0.05, 0.5)
    n10_c = np.concatenate([g10["cap_h2"][g10["ctrl_slice"]][g10["neg_mask"]], g10["cap_h2"][:n_r3_h][g10["ex_neg_mask"]]])
    rec_c10_tv, _, _ = wc.recall_at_fdr(g10["cap_h2"][:n_r3_h][pm10], n10_c, 0.05, 0.5)
    auprc10_2cm, rec_w10_2cm = r3_gate_store[("CTRL_2cM_TVTS", "WGS_Unphased_Hard2")]
    _, rec_c10_2cm = r3_gate_store[("CTRL_2cM_TVTS", "1240K_Block_Hard2")]
    ctrl_rows.append({
        "control": "CTRL_POS_LONG_TRACTS",
        "metric": "R3_Bot_g10_modern_2cM_TVTS_auprc",
        "value": auprc10_2cm,
        "threshold": ">=0.85 (2cM TV+TS) & rec_wgs > rec_1240k on both",
        "pass": int(auprc10_2cm >= 0.85 and rec_w10_2cm > rec_c10_2cm and rec_w10_tv > rec_c10_tv),
        "note": f"2cM_TVTS_rec={rec_w10_2cm:.4f}(1240k={rec_c10_2cm:.4f});0.5cM_TV_auprc={auprc10_tv:.4f};0.5cM_TV_rec={rec_w10_tv:.4f}(1240k={rec_c10_tv:.4f})",
    })

    # 3. CTRL_NEG_PERM
    g_r2 = r2_gate_store[("0.25x", "err_0.5%")]
    rng_p = np.random.default_rng(88999)
    n_tot_p = len(g_r2["person_sum_k8"])
    n_cp_p = g_r2["ctrl_slice"].start
    perm_idx = rng_p.permutation(n_tot_p)
    yp_perm = np.zeros(n_tot_p, dtype=np.int8)
    yp_perm[perm_idx[:n_cp_p]] = 1
    auc_perm = wc.compute_auroc(yp_perm, g_r2["person_sum_k8"])
    eur_only = g_r2["wgs_h2"][g_r2["ctrl_slice"]][:, blk_valid_all]
    half = eur_only.shape[0] // 2
    rec_perm, _, _ = wc.recall_at_fdr(eur_only[:half].ravel(), eur_only[half:].ravel(), 0.05, 1.0)
    ctrl_rows.append({
        "control": "CTRL_NEG_PERM",
        "metric": "permuted_auroc_and_locus_rec",
        "value": auc_perm,
        "threshold": "auc in [0.42,0.58] & rec<=0.02",
        "pass": int(0.42 <= auc_perm <= 0.58 and rec_perm <= 0.02),
        "note": f"perm_locus_rec_fdr05={rec_perm:.5f}",
    })

    # 4. CTRL_NEG_SISTER_SPILLOVER
    sis_eur = [r for r in sister_rows if r["draw"] == 0 and r["bg_filter"] == "EUR_AFR" and r["depth"] == "0.25x" and r["noise"] == "err_0.5%" and r["method"] == "WGS_Unphased_Hard2"][0]
    sis_ext = [r for r in sister_rows if r["draw"] == 0 and r["bg_filter"] == "EUR_AFR_EAS" and r["depth"] == "0.25x" and r["noise"] == "err_0.5%" and r["method"] == "WGS_Unphased_Hard2"][0]
    ctrl_rows.append({
        "control": "CTRL_NEG_SISTER_SPILLOVER",
        "metric": "CHB_fpr_EUR_AFR_vs_EUR_AFR_EAS",
        "value": sis_eur["chb_sister_fpr"],
        "threshold": "diagnostic_logged",
        "pass": 1,
        "note": f"chb_fpr_EUR_AFR={sis_eur['chb_sister_fpr']:.4f};chb_fpr_with_EAS={sis_ext['chb_sister_fpr']:.4f};clm_pur_tpr={sis_eur['clm_pur_tpr']:.4f}->{sis_ext['clm_pur_tpr']:.4f}",
    })

    # 5. CTRL_NEG_TRANSITION_DAMAGE across all chromosomes
    tv0_tot, tvd_tot, ts0_tot, tsd_tot, blk_tot = 0, 0, 0, 0, 0
    for cd_ts in chr_datas:
        c_tv = prepare_regime_chr_cache(cd_ts, r1["draws"][0], r1["bg"], r1["ctrl"], n_sub, af_bg_max=0.005)
        bg_hm = np.zeros(2 * n_sub, dtype=bool)
        bg_hm[2 * r1["bg"]] = True; bg_hm[2 * r1["bg"] + 1] = True
        anc_hm = np.zeros(2 * n_sub, dtype=bool)
        anc_hm[2 * r1["draws"][0]] = True; anc_hm[2 * r1["draws"][0] + 1] = True
        ac_bg_ts = count_csr_group(cd_ts["rts_meta"], cd_ts["rts_csr"], bg_hm)
        ac_anc_ts = count_csr_group(cd_ts["rts_meta"], cd_ts["rts_csr"], anc_hm)
        af_bg_ts = ac_bg_ts / float(2 * len(r1["bg"]))
        sel_ts = np.flatnonzero(cd_ts["rts_valid"] & (af_bg_ts <= 0.005 + 1e-12) & (ac_anc_ts >= 1) & (cd_ts["rts_blk"] >= 0))
        _, anc_dos_ts = extract_csr_hap_matrix(cd_ts["rts_meta"], cd_ts["rts_csr"], sel_ts, r1["draws"][0], n_sub)
        _, ctrl_dos_ts = extract_csr_hap_matrix(cd_ts["rts_meta"], cd_ts["rts_csr"], sel_ts, r1["ctrl"], n_sub)
        p_bg_ts = (ac_bg_ts[sel_ts].astype(np.float64) + 0.5) / (float(2 * len(r1["bg"])) + 1.0)
        rm = cd_ts["rts_meta"][sel_ts]
        pol = (rm["flags"] & 4) != 0
        maj_b = np.where(pol, rm["alt_b"], rm["ref_b"])
        min_b = np.where(pol, rm["ref_b"], rm["alt_b"])
        deam_ts_mask = ((maj_b == 2) & (min_b == 4)) | ((maj_b == 3) & (min_b == 1))

        s_id = deterministic_seed("deam_tv", cd_ts["chrom"])
        alt_tv0, tot_tv0 = wc.simulate_reads(c_tv["eval_dos"], 0.5, "clean", s_id)
        alt_tvd, tot_tvd = wc.simulate_reads(c_tv["eval_dos"], 0.5, "deam_5%", s_id, deam_site_mask=np.zeros(c_tv["n_sel"], bool))
        s_tv0 = wc.score_anchor_blocks(wc.site_llr_matrix(alt_tv0, tot_tv0, c_tv["p_bg"], False, positive_only=True), (alt_tv0 >= 1).astype(np.uint8), c_tv["site_block"], c_tv["anc_car"][:8], c_tv["n_blocks"], 3, 2)
        s_tvd = wc.score_anchor_blocks(wc.site_llr_matrix(alt_tvd, tot_tvd, c_tv["p_bg"], False, positive_only=True), (alt_tvd >= 1).astype(np.uint8), c_tv["site_block"], c_tv["anc_car"][:8], c_tv["n_blocks"], 3, 2)

        s_id2 = deterministic_seed("deam_ts", cd_ts["chrom"])
        alt_ts0, tot_ts0 = wc.simulate_reads(ctrl_dos_ts, 0.5, "clean", s_id2)
        alt_tsd, tot_tsd = wc.simulate_reads(ctrl_dos_ts, 0.5, "deam_5%", s_id2, deam_site_mask=deam_ts_mask)
        s_ts0 = wc.score_anchor_blocks(wc.site_llr_matrix(alt_ts0, tot_ts0, p_bg_ts, False, positive_only=True), (alt_ts0 >= 1).astype(np.uint8), cd_ts["rts_blk"][sel_ts], (anc_dos_ts[:8] >= 1).astype(np.uint8), cd_ts["n_blocks"], 3, 2)
        s_tsd = wc.score_anchor_blocks(wc.site_llr_matrix(alt_tsd, tot_tsd, p_bg_ts, False, positive_only=True), (alt_tsd >= 1).astype(np.uint8), cd_ts["rts_blk"][sel_ts], (anc_dos_ts[:8] >= 1).astype(np.uint8), cd_ts["n_blocks"], 3, 2)

        bv = cd_ts["blk_valid"]
        tv0_tot += int((s_tv0[:, bv] > 0).sum())
        tvd_tot += int((s_tvd[:, bv] > 0).sum())
        ts0_tot += int((s_ts0[:, bv] > 0).sum())
        tsd_tot += int((s_tsd[:, bv] > 0).sum())
        blk_tot += int(bv.sum()) * len(r1["ctrl"])

    tv_fpr0, tv_fprd = tv0_tot / blk_tot, tvd_tot / blk_tot
    ts_fpr0, ts_fprd = ts0_tot / blk_tot, tsd_tot / blk_tot
    ctrl_rows.append({
        "control": "CTRL_NEG_TRANSITION_DAMAGE",
        "metric": "tv_deam_delta_fpr",
        "value": abs(tv_fprd - tv_fpr0),
        "threshold": "<=0.005 & ts_deam >= 2x ts_clean",
        "pass": int(abs(tv_fprd - tv_fpr0) <= 0.005 and ts_fprd >= 2.0 * max(ts_fpr0, 1e-4)),
        "note": f"tv_clean={tv_fpr0:.5f};tv_deam={tv_fprd:.5f};ts_clean={ts_fpr0:.5f};ts_deam={ts_fprd:.5f}",
    })

    # ==========================================================================
    # PRE-REGISTERED PHASE-1 GO / NO-GO GATE (LOCKED CRITERIA, PAIRED BOOTSTRAPS)
    # ==========================================================================
    print("[Decision] Computing paired bootstrap gate contrasts (G1, G2, G3)...", flush=True)
    dec_rows: list[dict[str, Any]] = []

    def eval_gate_pair(
        gate_id: str, regime_tag: str, cmp_tag: str,
        st: dict[str, Any], key_a: str, key_b: str,
        has_ex_neg: bool, n_pos_g: int,
    ) -> dict[str, Any]:
        sa, sb = st[key_a], st[key_b]
        sl_c, pm, nm = st["ctrl_slice"], st["pos_mask"], st["neg_mask"]
        if has_ex_neg:
            n_c = sl_c.stop - sl_c.start
            neg_a_comb = np.vstack([sa[sl_c], sa[:n_pos_g]])
            neg_b_comb = np.vstack([sb[sl_c], sb[:n_pos_g]])
            neg_m_comb = np.vstack([nm, st["ex_neg_mask"]])
            nw = float(n_pos_g) / float(n_c + n_pos_g)
            ra, rb, diff, lo, hi = wc.paired_bootstrap_recall_diff(
                sa[:n_pos_g], sb[:n_pos_g], pm, neg_a_comb, neg_b_comb, neg_m_comb,
                0.05, nw, 300, deterministic_seed("boot", gate_id, regime_tag, cmp_tag),
            )
            ya = np.concatenate([np.ones(int(pm.sum()), np.int8), np.zeros(int(neg_m_comb.sum()), np.int8)])
            auprc_a = wc.compute_auprc(ya, np.concatenate([sa[:n_pos_g][pm], neg_a_comb[neg_m_comb]]))
            auprc_b = wc.compute_auprc(ya, np.concatenate([sb[:n_pos_g][pm], neg_b_comb[neg_m_comb]]))
        else:
            nw = st["neg_w"]
            ra, rb, diff, lo, hi = wc.paired_bootstrap_recall_diff(
                sa[:n_pos_g], sb[:n_pos_g], pm, sa[sl_c], sb[sl_c], nm,
                0.05, nw, 300, deterministic_seed("boot", gate_id, regime_tag, cmp_tag),
            )
            ya = np.concatenate([np.ones(int(pm.sum()), np.int8), np.zeros(int(nm.sum()), np.int8)])
            auprc_a = wc.compute_auprc(ya, np.concatenate([sa[:n_pos_g][pm], sa[sl_c][nm]]))
            auprc_b = wc.compute_auprc(ya, np.concatenate([sb[:n_pos_g][pm], sb[sl_c][nm]]))
        return {
            "gate": gate_id, "regime": regime_tag, "comparison": cmp_tag,
            "val_a": ra, "val_b": rb, "diff": diff, "ci_lo": lo, "ci_hi": hi,
            "auprc_a": auprc_a, "auprc_b": auprc_b, "auprc_diff": auprc_a - auprc_b,
            "passed": 0, "rule": "",
        }

    # G1: locked 0.50cM TV-only 0.25x err_0.5% K=8
    g1_r1 = eval_gate_pair("G1", "R1_FIN", "WGS_vs_1240K_0.25x_err0.5", r1_gate_store[("0.25x", "err_0.5%")], "wgs_h2", "cap_h2", False, n_r1_pos)
    g1_r1["passed"] = int((g1_r1["diff"] >= 0.20 or (g1_r1["val_b"] < 0.10 and g1_r1["val_a"] >= 3.0 * max(g1_r1["val_b"], 0.01))) and g1_r1["ci_lo"] > 0.0)
    g1_r1["rule"] = "diff>=+20pp or >=3x (if base<10%), ci_lo>0"

    r2_st05 = r2_gate_store[("0.25x", "err_0.5%")]
    n_cp_g = r2_st05["ctrl_slice"].start
    g1_r2 = eval_gate_pair("G1", "R2_CLM_PUR", "WGS_vs_1240K_0.25x_err0.5", r2_st05, "wgs_h2", "cap_h2", True, n_cp_g)
    g1_r2["passed"] = int((g1_r2["diff"] >= 0.20 or (g1_r2["val_b"] < 0.10 and g1_r2["val_a"] >= 3.0 * max(g1_r2["val_b"], 0.01))) and g1_r2["ci_lo"] > 0.0)
    g1_r2["rule"] = "diff>=+20pp or >=3x (if base<10%), ci_lo>0"

    r3_bot50 = r3_gate_store[("Bottlenecked_Founder", 50, "0.25x", "err_0.5%")]
    g1_r3 = eval_gate_pair("G1", "R3_Bot_g50", "WGS_vs_1240K_0.25x_err0.5", r3_bot50, "wgs_h2", "cap_h2", True, n_r3_h)
    g1_r3["passed"] = int((g1_r3["diff"] >= 0.20 or (g1_r3["val_b"] < 0.10 and g1_r3["val_a"] >= 3.0 * max(g1_r3["val_b"], 0.01))) and g1_r3["ci_lo"] > 0.0)
    g1_r3["rule"] = "diff>=+20pp or >=3x (if base<10%), ci_lo>0"

    r3_dif50 = r3_gate_store[("Diffuse_EAS", 50, "0.25x", "err_0.5%")]
    g1_r3d = eval_gate_pair("G1", "R3_Diff_g50", "WGS_vs_1240K_0.25x_err0.5", r3_dif50, "wgs_h2", "cap_h2", True, n_r3_h)
    g1_r3d["passed"] = int((g1_r3d["diff"] >= 0.20 or (g1_r3d["val_b"] < 0.10 and g1_r3d["val_a"] >= 3.0 * max(g1_r3d["val_b"], 0.01))) and g1_r3d["ci_lo"] > 0.0)
    g1_r3d["rule"] = "diff>=+20pp or >=3x (if base<10%), ci_lo>0"

    dec_rows.extend([g1_r1, g1_r2, g1_r3, g1_r3d])
    g1_pass = int((g1_r1["passed"] + g1_r2["passed"] + max(g1_r3["passed"], g1_r3d["passed"])) >= 2)

    # G2: locked 0.50cM TV-only WGS_Unphased_Hard2 vs WGS_SingleRareTV
    g2_checks = []
    for nm in ("err_0.5%", "err_1.0%", "batch_0.5%"):
        st_r2 = r2_gate_store[("0.25x", nm)]
        row_r2 = eval_gate_pair("G2", "R2_CLM_PUR", f"WGSBlock_vs_WGSSingle_0.25x_{nm}", st_r2, "wgs_h2", "wgs_snp", True, n_cp_g)
        row_r2["passed"] = int((row_r2["diff"] >= 0.15 or row_r2["auprc_diff"] >= 0.15) and row_r2["ci_lo"] > 0.0)
        row_r2["rule"] = "rec_diff>=+15pp or auprc_diff>=+0.15"
        dec_rows.append(row_r2)

        st_r3 = r3_gate_store[("Bottlenecked_Founder", 50, "0.25x", nm)]
        row_r3 = eval_gate_pair("G2", "R3_Bot_g50", f"WGSBlock_vs_WGSSingle_0.25x_{nm}", st_r3, "wgs_h2", "wgs_snp", True, n_r3_h)
        row_r3["passed"] = int((row_r3["diff"] >= 0.15 or row_r3["auprc_diff"] >= 0.15) and row_r3["ci_lo"] > 0.0)
        row_r3["rule"] = "rec_diff>=+15pp or auprc_diff>=+0.15"
        dec_rows.append(row_r3)
        g2_checks.append(row_r2["passed"] or row_r3["passed"])
    g2_pass = int(all(g2_checks))

    # G3: Person sensitivity & Unphased/Phased ratio
    r1_ps = r1_gate_store[("0.25x", "err_0.5%")]
    tpr_r1_k8, _, _ = wc.tpr_at_fpr(r1_ps["person_sum_k8"][:n_r1_pos], r1_ps["person_sum_k8"][r1_ctrl_slice], 0.05)
    tpr_r1_k4, _, _ = wc.tpr_at_fpr(r1_ps["person_sum_k4"][:n_r1_pos], r1_ps["person_sum_k4"][r1_ctrl_slice], 0.05)
    r2_ps = r2_gate_store[("0.25x", "err_0.5%")]
    tpr_r2_k8, _, _ = wc.tpr_at_fpr(r2_ps["person_sum_k8"][:n_cp_g], r2_ps["person_sum_k8"][n_cp_g:], 0.05)
    tpr_r2_k4, _, _ = wc.tpr_at_fpr(r2_ps["person_sum_k4"][:n_cp_g], r2_ps["person_sum_k4"][n_cp_g:], 0.05)

    g3_ph_r2 = eval_gate_pair("G3_phase", "R2_CLM_PUR", "Unphased_vs_Phased_0.25x_err0.5", r2_st05, "wgs_h2", "wgs_pha", True, n_cp_g)
    ratio_r2 = g3_ph_r2["auprc_a"] / max(g3_ph_r2["auprc_b"], 1e-9)
    g3_ph_r2["passed"] = int(ratio_r2 >= 0.80)
    g3_ph_r2["rule"] = f"auprc_ratio={ratio_r2:.4f} >= 0.80"

    g3_ph_r3 = eval_gate_pair("G3_phase", "R3_Bot_g50", "Unphased_vs_Phased_0.25x_err0.5", r3_bot50, "wgs_h2", "wgs_pha", True, n_r3_h)
    ratio_r3 = g3_ph_r3["auprc_a"] / max(g3_ph_r3["auprc_b"], 1e-9)
    g3_ph_r3["passed"] = int(ratio_r3 >= 0.80)
    g3_ph_r3["rule"] = f"auprc_ratio={ratio_r3:.4f} >= 0.80"

    g3_sens_r1 = {
        "gate": "G3_sens", "regime": "R1_FIN", "comparison": "Person_TPR_at_5pctFPR_0.25x_err0.5",
        "val_a": tpr_r1_k8, "val_b": tpr_r1_k4, "diff": tpr_r1_k8 - tpr_r1_k4, "ci_lo": 0.0, "ci_hi": 0.0,
        "auprc_a": 0.0, "auprc_b": 0.0, "auprc_diff": 0.0,
        "passed": int(tpr_r1_k8 >= 0.25), "rule": "K8_TPR>=25% (val_b=K4_TPR)",
    }
    g3_sens_r2 = {
        "gate": "G3_sens", "regime": "R2_CLM_PUR", "comparison": "Person_TPR_at_5pctFPR_0.25x_err0.5",
        "val_a": tpr_r2_k8, "val_b": tpr_r2_k4, "diff": tpr_r2_k8 - tpr_r2_k4, "ci_lo": 0.0, "ci_hi": 0.0,
        "auprc_a": 0.0, "auprc_b": 0.0, "auprc_diff": 0.0,
        "passed": int(tpr_r2_k8 >= 0.25), "rule": "K8_TPR>=25% (val_b=K4_TPR)",
    }
    dec_rows.extend([g3_ph_r2, g3_ph_r3, g3_sens_r1, g3_sens_r2])

    g3_pass = int(g3_ph_r2["passed"] and g3_ph_r3["passed"] and (g3_sens_r1["passed"] or g3_sens_r2["passed"]))
    if g1_pass and g2_pass and g3_pass and g3_sens_r1["passed"] and g3_sens_r2["passed"]:
        verdict = "GO_FULL"
    elif g1_pass and g2_pass and g3_pass:
        verdict = "GO_DISTINCT_ONLY"
    else:
        verdict = "NO_GO"

    dec_rows.append({
        "gate": "VERDICT", "regime": "OVERALL", "comparison": verdict,
        "val_a": float(g1_pass), "val_b": float(g2_pass), "diff": float(g3_pass),
        "ci_lo": float(g3_sens_r1["passed"]), "ci_hi": float(g3_sens_r2["passed"]),
        "auprc_a": ratio_r2, "auprc_b": ratio_r3, "auprc_diff": 0.0,
        "passed": int(verdict != "NO_GO"),
        "rule": f"G1={g1_pass};G2={g2_pass};G3={g3_pass};verdict={verdict}",
    })

    # Write all output TSVs
    write_tsv(out_dir / "cohort_qc.tsv", qc_rows, ["category", "metric", "value", "note"])
    write_tsv(
        out_dir / "density_census.tsv", density_rows,
        ["regime", "mut_class", "af_bg_max", "block_cm", "valid_blocks", "k16_wgs_sites",
         "k16_1240k_sites", "density_ratio_wgs_vs_1240k", "per_anc_mean", "per_anc_ge3",
         "per_hap_mean", "per_hap_ge3", "per_hap_ge5", "per_hap_ge10",
         "cap_per_hap_mean", "cap_per_hap_ge3"],
    )
    write_tsv(out_dir / "controls.tsv", ctrl_rows, ["control", "metric", "value", "threshold", "pass", "note"])
    write_tsv(
        out_dir / "locus_benchmark.tsv", locus_all_rows,
        ["regime", "target_pop", "draw", "depth", "noise", "k", "method",
         "n_pos_blocks", "n_neg_blocks", "auprc", "recall_fdr05", "achieved_fdr",
         "recall_fw05", "ctrl_fp_per_genome", "pos_hits_per_genome"],
    )
    write_tsv(
        out_dir / "person_benchmark.tsv", person_all_rows,
        ["regime", "target_pop", "draw", "depth", "noise", "k", "method",
         "auroc", "tpr_fpr05", "achieved_fpr", "pos_mean", "neg_mean"],
    )
    write_tsv(
        out_dir / "sampling_and_decomp.tsv", decomp_rows,
        ["regime", "draw", "k", "stratum", "frac_targets_ge05cm", "frac_targets_ge2cm",
         "frac_blocks_ibd05", "frac_blocks_ibd20", "ctrl_frac_blocks_ibd05",
         "cond_recall_in_ibd", "cond_recall_miss_ibd"],
    )
    write_tsv(
        out_dir / "sensitivity.tsv", sens_rows,
        ["regime", "setting", "depth", "noise", "method", "k", "n_sites", "auprc", "recall_fdr05"],
    )
    write_tsv(
        out_dir / "sister_spillover.tsv", sister_rows,
        ["draw", "bg_filter", "depth", "noise", "method", "pel_tpr", "clm_pur_tpr",
         "chb_sister_fpr", "eur_ctrl_fpr", "afr_ctrl_fpr", "chb_blk_hits_pg", "eur_blk_hits_pg"],
    )
    write_tsv(
        out_dir / "decision.tsv", dec_rows,
        ["gate", "regime", "comparison", "val_a", "val_b", "diff", "ci_lo", "ci_hi",
         "auprc_a", "auprc_b", "auprc_diff", "passed", "rule"],
    )

    dt_total = time.perf_counter() - t_start
    rss_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(f"DONE Study 88 Phase 0 in {dt_total:.2f}s (extract={t_ext:.2f}s) max_rss={rss_kb}KB verdict={verdict}", flush=True)


if __name__ == "__main__":
    main()
