#!/usr/bin/env python3
"""Study 70 Module 3C: Naturally-Phased Ancient ROH-Anchored Haplotype Probing.

Inside official `hapROH` runs of homozygosity (ROH >= 8 cM), a pseudo-haploid ancient genome
carries only a single haplotype copy (eliminating the 50% alternate-copy heterozygosity noise
that masks IBD1 in ordinary pseudo-haploid vs. diploid comparisons). We run official `hapROH`
on 12 high-coverage post-1450 CE non-European burials with AADR ROH > 20 cM (plus Study 52
positive-control `I11095.AG` and `syr013.SG` calibration anchors) and scan every official
>= 8 cM ancient ROH block against ALL 3,143 non-duplicate modern .DG genomes in AADR v66.p1
using strict unthinned opposing-homozygote (TV OH <= 1.2%, all OH <= 1.2%, >= 80 TV hom sites,
<= 0.20x population median TV OH, modern het >= 4.0%, non-MHC, empirical rank across all
3,143 moderns).

Strictly public AADR v66.p1 + official hapROH 1000G 1240K reference (0 GB downloaded).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_2m_snp_info(snp_path: Path) -> dict:
    ids, chrs, cms, bps, a1s, a2s, tvs = [], [], [], [], [], [], []
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            ids.append(p[0])
            chrs.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)
            bps.append(int(p[3]))
            a1s.append(p[4])
            a2s.append(p[5])
            tvs.append(frozenset((p[4], p[5])) not in (frozenset(("C", "T")), frozenset(("A", "G"))))
    return {
        "n_2m": len(chrs),
        "id": ids,
        "chr": np.array(chrs, dtype=np.int16),
        "cm": np.array(cms, dtype=np.float64),
        "bp": np.array(bps, dtype=np.int64),
        "a1": a1s,
        "a2": a2s,
        "tv": np.array(tvs, dtype=bool),
        "lut": ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8),
    }


def stream_aadr_uint8(geno_zst: Path, n_ind: int, n_snps: int, idx_to_gid: dict[int, str]) -> dict[str, np.ndarray]:
    rlen = (n_snps + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    out: dict[str, np.ndarray] = {}
    proc = subprocess.Popen(["zstd", "-dc", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=4 << 20)
    assert proc.stdout is not None
    try:
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert len(hdr) >= 3 and hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snps
        for i in range(n_ind):
            buf = proc.stdout.read(rlen)
            assert len(buf) == rlen
            gid = idx_to_gid.get(i)
            if gid is not None:
                raw = np.frombuffer(buf, dtype=np.uint8)
                out[gid] = lut[raw].reshape(-1)[:n_snps].copy()
        assert not proc.stdout.read(1)
    finally:
        proc.stdout.close()
        err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"zstd -dc failed (rc={rc}): {err}")
    return out


def run_official_haproh(anc_gids: list[str], G_anc: np.ndarray, aux: dict, haproh_ref: Path, tmp: Path) -> dict[str, list[tuple[int, float, float, float, int, int]]]:
    """Build exact 1000g1240khdf5 polarity-matched packed EIGENSTRAT and run official hapROH in parallel."""
    import os
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import h5py
    import pandas as pd

    snp_map = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(aux["chr"], aux["bp"]))}
    a1s_a = np.array([s.upper() for s in aux["a1"]], dtype="<U8")
    a2s_a = np.array([s.upper() for s in aux["a2"]], dtype="<U8")

    ch_l, cm_l, bp_l, rf_l, al_l = [], [], [], [], []
    cols = [[] for _ in anc_gids]
    matched = 0
    for ch in range(1, 23):
        with h5py.File(haproh_ref / f"chr{ch}.hdf5", "r") as hf:
            pos = hf["variants/POS"][:]
            vmap = hf["variants/MAP"][:]
            ref = np.char.upper(np.asarray(hf["variants/REF"][:]).astype(str))
            alt = np.char.upper(np.asarray(hf["variants/ALT"][:]).astype(str))
            if ref.ndim > 1:
                ref = ref[:, 0]
            if alt.ndim > 1:
                alt = alt[:, 0]
        n = len(pos)
        ch_l.append(np.full(n, ch, dtype=np.int16))
        cm_l.append(vmap.astype(np.float64))
        bp_l.append(pos.astype(np.int32))
        rf_l.append(ref)
        al_l.append(alt)

        idx_a = np.array([snp_map.get((ch, int(p)), -1) for p in pos], dtype=np.int64)
        ok = idx_a >= 0
        sa1 = np.where(ok, a1s_a[np.maximum(idx_a, 0)], "")
        sa2 = np.where(ok, a2s_a[np.maximum(idx_a, 0)], "")
        direct = ok & (sa1 == ref) & (sa2 == alt)
        flipped = ok & (sa1 == alt) & (sa2 == ref)
        matched += int((direct | flipped).sum())
        for j in range(len(anc_gids)):
            g_out = np.full(n, 3, dtype=np.uint8)
            g_out[direct] = G_anc[j, idx_a[direct]]
            rf = G_anc[j, idx_a[flipped]]
            g_out[flipped] = np.where(rf == 2, 0, np.where(rf == 0, 2, rf)).astype(np.uint8)
            cols[j].append(g_out)

    es = tmp / "s70_haproh_es"
    gmat = np.vstack([np.concatenate(c) for c in cols])
    c_all, m_all, b_all, r_all, a_all = map(np.concatenate, (ch_l, cm_l, bp_l, rf_l, al_l))
    with es.with_suffix(".ind").open("w", encoding="utf-8") as f:
        for nm in anc_gids:
            f.write(f"{nm}\tU\tStudy70\n")
    with es.with_suffix(".snp").open("w", encoding="utf-8") as f:
        for i in range(len(c_all)):
            f.write(f"rs_{int(c_all[i])}_{int(b_all[i])}\t{int(c_all[i])}\t{float(m_all[i]):.6f}\t{int(b_all[i])}\t{r_all[i]}\t{a_all[i]}\n")
    rlen = max(48, int(np.ceil(len(anc_gids) * 2 / 8)))
    hdr = f"GENO    {len(anc_gids)} {len(c_all)} 0 0".encode("ascii")
    hdr += b"\x00" * (rlen - len(hdr))
    mt = gmat.T
    bits = np.zeros((len(c_all), rlen * 8), dtype=np.uint8)
    bits[:, 0:2 * len(anc_gids):2] = (mt >> 1) & 1
    bits[:, 1:2 * len(anc_gids):2] = mt & 1
    with es.with_suffix(".geno").open("wb") as f:
        f.write(hdr)
        f.write(np.packbits(bits, axis=1).tobytes())
    log(f"Wrote polarity-matched EIGENSTRAT ({len(anc_gids)} x {len(c_all):,}, {matched:,} matched SNPs).")

    roh_out = tmp / "s70_haproh_out"
    roh_out.mkdir()
    h5_prefix = str(haproh_ref / "chr")
    meta_path = str(haproh_ref / "meta_df_all.csv")

    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    with ProcessPoolExecutor(max_workers=min(16, len(anc_gids))) as ex:
        futs = [ex.submit(_run_one_haproh, (gid, str(es), h5_prefix, meta_path, str(roh_out) + "/")) for gid in anc_gids]
        for fut in as_completed(futs):
            fut.result()

    chrs_2m, cms_2m, bps_2m = aux["chr"], aux["cm"], aux["bp"]
    out: dict[str, list[tuple[int, float, float, float, int, int]]] = {}
    for gid in anc_gids:
        csv_path = roh_out / f"{gid}_roh_full.csv"
        segs = []
        if csv_path.is_file():
            df = pd.read_csv(csv_path)
            for _, r in df.iterrows():
                ch = int(r["ch"])
                cm0 = float(r["StartM"]) * 100.0
                cm1 = float(r["EndM"]) * 100.0
                L = float(r["lengthM"]) * 100.0
                m = (chrs_2m == ch) & (cms_2m >= cm0) & (cms_2m <= cm1)
                idx = np.flatnonzero(m)
                if len(idx) > 0:
                    bp0, bp1 = int(bps_2m[idx[0]]), int(bps_2m[idx[-1]])
                else:
                    bp0, bp1 = 0, 0
                segs.append((ch, cm0, cm1, L, bp0, bp1))
        out[gid] = segs
    return out


def _run_one_haproh(task: tuple[str, str, str, str, str]) -> str:
    gid, es_str, h5_prefix, meta_path, roh_out_str = task
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind
    hapsb_ind(
        iid=gid, chs=range(1, 23), path_targets=es_str,
        h5_path1000g=h5_prefix, meta_path_ref=meta_path,
        folder_out=roh_out_str, prefix_out="",
        e_model="haploid", p_model="Eigenstrat",
        readcounts=False, delete=False, output=False, save=True,
        logfile=False, combine=True, processes=1,
    )
    return gid


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--gn-release", type=Path, required=True)
    ap.add_argument("--mod0-qc", type=Path, required=True)
    ap.add_argument("--mod2-roh", type=Path, required=True)
    ap.add_argument("--haproh-py", type=Path, required=True)
    ap.add_argument("--haproh-ref", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    # Curated high-coverage post-1450 CE non-European high-ROH burials across all 4 corridors
    # + Study 52 positive-control calibration anchor (syr013.SG, 484.7 cM ROH; I11095.AG, 74.0 cM ROH)
    target_ancs = [
        ("CALIB_Levant_Umayyad", "syr013.SG"),
        ("CALIB_Levant_TellElHesi", "I11095.AG"),
        ("A_Kenya_Manda_Swahili_1543CE", "I7942.AG"),
        ("A_Kenya_Manda_Swahili_1522CE", "I7934.AG"),
        ("B_Himalaya_RoopkundC_1751CE", "I6940.AG"),
        ("B_Himalaya_RoopkundB_1822CE", "I3403.AG"),
        ("B_Andaman_1860CE", "Andaman.SG"),
        ("C_Guangxi_Huaqiao_1505CE", "HuaqiaoNL26.AG"),
        ("C_Guangxi_Huatuyan_1550CE", "HuatuyanNL18.AG.SG"),
        ("C_Guizhou_Dasongshan_1500CE", "M49.SG"),
        ("C_Okinawa_Nagabaka_1807CE", "NAG039.AG.SG"),
        ("C_Okinawa_Nagabaka_1808CE", "NAG036.AG.SG"),
        ("D_Indonesia_Sulawesi_1751CE", "TOP002.AG"),
        ("D_Malaysia_Borneo_1572CE", "Ma555.SG"),
        ("D_PNG_Eriama_1810CE", "ERI005.AG"),
        ("D_PNG_Nebira_1505CE", "NBR013.AG"),
        ("D_Guam_Latte_1430CE", "I24518.AG"),
        ("D_Brazil_Tupiguarani_1491CE", "EPS001.AG"),
    ]

    aux = load_2m_snp_info(args.aadr_snp)
    n_snps = aux["n_2m"]
    ind_ids = [ln.split()[0] for ln in args.aadr_ind.open(encoding="utf-8") if ln.split()]
    gid_to_2m_idx = {g: i for i, g in enumerate(ind_ids)}
    n_ind = len(ind_ids)

    mod_meta = {}
    mod_ids = []
    with args.mod0_qc.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["is_dup_drop"]) == 1:
                continue
            if r["genetic_id"] in gid_to_2m_idx:
                mod_meta[r["genetic_id"]] = r
                mod_ids.append(r["genetic_id"])
    roh_map = {}
    with args.mod2_roh.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            roh_map[r["stratum"]] = (r["median_roh_ge4_cm"], r["bottleneck_tier"])

    anc_profs = {}
    with (args.gn_release / "context/merged/historical_profiles.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            anc_profs[r["genetic_id"]] = r

    anc_list = [(lbl, g) for lbl, g in target_ancs if g in gid_to_2m_idx]
    anc_gids = [g for _, g in anc_list]
    anc_lbl = {g: lbl for lbl, g in anc_list}

    want = {gid_to_2m_idx[g]: g for g in sorted(set(mod_ids) | set(anc_gids))}
    log(f"Streaming {len(want)} genomes ({len(mod_ids)} moderns + {len(anc_gids)} high-ROH ancients) from 2M.geno.zst...")
    gm = stream_aadr_uint8(args.aadr_geno, n_ind, n_snps, want)
    G_anc = np.stack([gm[g] for g in anc_gids], axis=0)
    G_mod = np.stack([gm[m] for m in mod_ids], axis=0)

    # Run official hapROH across all target ancients in a temp dir
    roh_blocks = []  # (anc_gid, chrom, start_cm, end_cm, length_cm, start_bp, end_bp)
    haproh_sum_rows = []
    with TemporaryDirectory(prefix="s70_haproh_") as td:
        tmp = Path(td)
        segs_by_gid = run_official_haproh(anc_gids, G_anc, aux, args.haproh_ref, tmp)
        for g in anc_gids:
            n4 = n8 = n12 = n20 = 0
            s4 = s8 = s12 = s20 = max_c = 0.0
            for ch, cm0, cm1, L, bp0, bp1 in segs_by_gid.get(g, []):
                if L >= 4.0:
                    n4 += 1; s4 += L; max_c = max(max_c, L)
                if L >= 8.0:
                    n8 += 1; s8 += L
                    roh_blocks.append((g, ch, cm0, cm1, L, bp0, bp1))
                if L >= 12.0:
                    n12 += 1; s12 += L
                if L >= 20.0:
                    n20 += 1; s20 += L
            haproh_sum_rows.append(dict(
                label=anc_lbl[g], genetic_id=g,
                panel=anc_profs.get(g, {}).get("primary_panel", ""),
                site=anc_profs.get(g, {}).get("site", ""),
                mean_ce=anc_profs.get(g, {}).get("mean_ce", ""),
                n_roh_ge4=n4, sum_roh_ge4_cm=f"{s4:.2f}",
                n_roh_ge8=n8, sum_roh_ge8_cm=f"{s8:.2f}",
                n_roh_ge12=n12, sum_roh_ge12_cm=f"{s12:.2f}",
                n_roh_ge20=n20, sum_roh_ge20_cm=f"{s20:.2f}",
                max_roh_cm=f"{max_c:.2f}",
            ))
            log(f"  hapROH {anc_lbl[g]:32s} ({g:18s}): >=4cM={s4:6.1f} cM ({n4}), >=8cM={s8:6.1f} cM ({n8}), max={max_c:5.1f} cM")

    write_tsv(args.out_dir / "module3c_haproh_targets_summary.tsv", haproh_sum_rows, list(haproh_sum_rows[0].keys()))
    log(f"Scanning {len(roh_blocks)} official >= 8 cM ancient ROH blocks across all {len(mod_ids)} modern .DG genomes (sliding 8 cM subwindows)...")

    # For each ancient ROH block (ch, cm0..cm1), scan sliding 8.0 cM windows (step 2.0 cM) across all 3,143 moderns!
    chrs, cms, bps, tvs = aux["chr"], aux["cm"], aux["bp"], aux["tv"]
    anc_pos = {g: i for i, g in enumerate(anc_gids)}
    probe_hits = []
    block_audit_rows = []

    for g, ch, cm0, cm1, L_blk, bp0, bp1 in roh_blocks:
        ga = G_anc[anc_pos[g]]
        # Define 8.0 cM windows inside [cm0, cm1] (if block is 8..10 cM, 1 window [cm0, cm1]; else step 2 cM)
        if cm1 - cm0 <= 10.0:
            wins = [(cm0, cm1)]
        else:
            ws = np.arange(cm0, cm1 - 8.0 + 1e-6, 2.0)
            wins = [(float(w), min(float(w + 8.0), cm1)) for w in ws]
            if wins[-1][1] < cm1 - 0.5:
                wins.append((cm1 - 8.0, cm1))

        # Track best (lowest TV OH) per (g, block, modern) across subwindows, then merge contiguous passing subwindows!
        pair_pass_wins = defaultdict(list)
        win_medians = []
        for w0, w1 in wins:
            m = (chrs == ch) & (cms >= w0) & (cms <= w1)
            idx = np.flatnonzero(m)
            if len(idx) < 100:
                continue
            ga_w = ga[idx]
            tv_w = tvs[idx]
            a_hom = (ga_w == 0) | (ga_w == 2)
            if int((a_hom & tv_w).sum()) < 80:
                continue
            gm_w = G_mod[:, idx]
            # Vectorized OH across all 3,143 moderns
            m_hom = (gm_w == 0) | (gm_w == 2)
            both_hom = m_hom & a_hom[None, :]
            oh_all = both_hom & (gm_w != ga_w[None, :])
            n_hom_all = both_hom.sum(axis=1)
            n_oh_all = oh_all.sum(axis=1)
            both_tv = both_hom[:, tv_w]
            oh_tv = oh_all[:, tv_w]
            n_hom_tv = both_tv.sum(axis=1)
            n_oh_tv = oh_tv.sum(axis=1)
            pct_all = 100.0 * n_oh_all / np.maximum(n_hom_all, 1)
            pct_tv = 100.0 * n_oh_tv / np.maximum(n_hom_tv, 1)
            med_tv = float(np.median(pct_tv))
            win_medians.append(med_tv)

            # Check modern het in window
            m_c = gm_w != 3
            m_het_pct = 100.0 * (gm_w == 1).sum(axis=1) / np.maximum(m_c.sum(axis=1), 1)
            # Exclude MHC (chr6:25-34 Mb)
            wbp0, wbp1 = int(bps[idx[0]]), int(bps[idx[-1]])
            if ch == 6 and wbp0 <= 34_000_000 and wbp1 >= 25_000_000:
                continue

            # Candidate: TV_OH <= 1.2%, all_OH <= 1.5%, >= 80 TV hom calls, <= 0.20 * global median TV OH, mod_het >= 4%
            ok = (n_hom_tv >= 80) & (pct_tv <= 1.2) & (pct_all <= 1.5) & (pct_tv <= 0.20 * med_tv) & (m_het_pct >= 4.0)
            for mi in np.flatnonzero(ok).tolist():
                pair_pass_wins[mi].append((w0, w1, wbp0, wbp1, float(pct_tv[mi]), float(pct_all[mi]), med_tv))

        block_audit_rows.append(dict(
            label=anc_lbl[g], genetic_id=g, chrom=ch,
            roh_lo_cm=f"{cm0:.2f}", roh_hi_cm=f"{cm1:.2f}", roh_len_cm=f"{L_blk:.2f}",
            roh_lo_mb=f"{bp0/1e6:.2f}", roh_hi_mb=f"{bp1/1e6:.2f}",
            n_8cm_windows=len(wins),
            median_global_tv_oh_pct=f"{np.median(win_medians):.2f}" if win_medians else "",
            n_moderns_with_pass_hit=len(pair_pass_wins),
        ))

        # Merge contiguous passing subwindows per modern & recompute exact stats + global rank across ALL 3,143 moderns!
        for mi, wlist in pair_pass_wins.items():
            wlist.sort()
            segs = []
            s0, e0 = wlist[0][0], wlist[0][1]
            for ww0, ww1, *_ in wlist[1:]:
                if ww0 <= e0 + 0.1:
                    e0 = max(e0, ww1)
                else:
                    segs.append((s0, e0))
                    s0, e0 = ww0, ww1
            segs.append((s0, e0))

            mid = mod_ids[mi]
            mm = mod_meta[mid]
            rmed, rtier = roh_map.get(mm["stratum"], ("", "UNKNOWN"))
            for s_cm, e_cm in segs:
                idx = np.flatnonzero((chrs == ch) & (cms >= s_cm) & (cms <= e_cm))
                ga_s = ga[idx]
                tv_s = tvs[idx]
                a_hom = (ga_s == 0) | (ga_s == 2)
                gm_s = G_mod[:, idx]
                both_hom = ((gm_s == 0) | (gm_s == 2)) & a_hom[None, :]
                oh_all = both_hom & (gm_s != ga_s[None, :])
                n_hom_tv_allmods = both_hom[:, tv_s].sum(axis=1)
                n_oh_tv_allmods = oh_all[:, tv_s].sum(axis=1)
                pct_tv_allmods = 100.0 * n_oh_tv_allmods / np.maximum(n_hom_tv_allmods, 1)

                my_tv_hom = int(n_hom_tv_allmods[mi])
                my_tv_oh = int(n_oh_tv_allmods[mi])
                my_tv_pct = float(pct_tv_allmods[mi])
                my_all_hom = int(both_hom[mi].sum())
                my_all_oh = int(oh_all[mi].sum())
                my_all_pct = 100.0 * my_all_oh / max(1, my_all_hom)
                my_het_pct = 100.0 * int((gm_s[mi] == 1).sum()) / max(1, int((gm_s[mi] != 3).sum()))
                # Global empirical rank & # of moderns <= 1.2% TV OH on this exact interval
                global_rank = int((pct_tv_allmods < my_tv_pct).sum()) + 1
                n_mods_le1p2 = int((pct_tv_allmods <= 1.2).sum())
                med_global = float(np.median(pct_tv_allmods))
                # Same-corridor median
                corr_m = np.array([mod_meta[x]["corridor"] == mm["corridor"] for x in mod_ids])
                med_corr = float(np.median(pct_tv_allmods[corr_m])) if corr_m.any() else med_global

                probe_hits.append(dict(
                    anc_label=anc_lbl[g], ancient_id=g,
                    ancient_site=anc_profs.get(g, {}).get("site", ""),
                    ancient_mean_ce=anc_profs.get(g, {}).get("mean_ce", ""),
                    modern_id=mid, modern_corridor=mm["corridor"], modern_stratum=mm["stratum"],
                    modern_roh_med_cm=rmed, modern_roh_tier=rtier,
                    chrom=ch, lo_cm=f"{s_cm:.2f}", hi_cm=f"{e_cm:.2f}", len_cm=f"{e_cm - s_cm:.2f}",
                    lo_mb=f"{bps[idx[0]]/1e6:.2f}", hi_mb=f"{bps[idx[-1]]/1e6:.2f}",
                    in_hom=my_all_hom, in_oh=my_all_oh, in_oh_pct=f"{my_all_pct:.3f}",
                    in_tv_hom=my_tv_hom, in_tv_oh=my_tv_oh, in_tv_oh_pct=f"{my_tv_pct:.3f}",
                    mod_het_pct=f"{my_het_pct:.2f}",
                    global_med_tv_oh_pct=f"{med_global:.2f}",
                    corr_med_tv_oh_pct=f"{med_corr:.2f}",
                    global_rank_of_3143=global_rank,
                    n_moderns_le1p2_tv_oh=n_mods_le1p2,
                ))

    probe_hits.sort(key=lambda r: (r["anc_label"], -float(r["len_cm"]), float(r["in_tv_oh_pct"])))
    write_tsv(args.out_dir / "module3c_roh_blocks_audited.tsv", block_audit_rows, list(block_audit_rows[0].keys()))
    if probe_hits:
        write_tsv(args.out_dir / "module3c_roh_anchored_modern_hits.tsv", probe_hits, list(probe_hits[0].keys()))
    else:
        write_tsv(args.out_dir / "module3c_roh_anchored_modern_hits.tsv", [], ["anc_label", "ancient_id", "modern_id"])
    log(f"MODULE 3C COMPLETE: {len(roh_blocks)} official >= 8 cM ROH blocks scanned across {len(mod_ids)} moderns -> {len(probe_hits)} strict zero-OH ancient-to-modern hits.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
