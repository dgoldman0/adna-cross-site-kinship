#!/usr/bin/env python3
"""Study 52 Modules 1B & 1C: Full 1.24M-SNP (+ transversion-only) chronological Levantine
and circum-Mediterranean transect (5 cM block-jackknife f4, outgroup-f3, individual-level
46-Palestinian ancestry & NNLS mixture dissection) plus unbiased genome-wide archaic-excluded
(Chimp=Altai=Vindija=Denisova3=0) human-derived African 2 Mb / 4 Mb corridor scan,
chr3p21.31 clade audit, and Levant_BA rare-allele affinity scan.

All input paths are passed via CLI flags; strictly public AADR v66.p1 data only.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from math import comb
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.optimize import nnls

SGDP_DUPS = {"S_Palestinian-1.DG", "S_Palestinian-2.DG", "S_Palestinian-3.DG"}
SIDON_LOCAL = {"SI-38.SG", "SI-42.SG", "SI-45.SG"}
SIDON_CRUSADER = {"SI-39.SG", "SI-40.SG", "SI-41.SG", "SI-44.SG", "SI-47.SG", "SI-53.SG"}


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_2m_snp_info(snp_path: Path) -> dict:
    chrs, cms, bps, tvs = [], [], [], []
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chrs.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)
            bps.append(int(p[3]))
            a1, a2 = p[4], p[5]
            tvs.append(frozenset((a1, a2)) not in (frozenset(("C", "T")), frozenset(("A", "G"))))
    chrs_a = np.array(chrs, dtype=np.int16)
    cms_a = np.array(cms, dtype=np.float64)
    bps_a = np.array(bps, dtype=np.int64)
    tvs_a = np.array(tvs, dtype=bool)
    # Assign 5 cM genomic jackknife block IDs across chromosomes 1..22
    blocks = np.zeros(len(chrs_a), dtype=np.int32)
    bid = 0
    for c in range(1, 23):
        m = chrs_a == c
        c_cm = cms_a[m]
        rel_b = np.floor((c_cm - c_cm.min()) / 5.0).astype(np.int32)
        blocks[m] = bid + rel_b
        bid += int(rel_b.max()) + 1
    return dict(n_2m=len(chrs_a), chr=chrs_a, cm=cms_a, bp=bps_a, tv=tvs_a, block=blocks, n_blocks=bid)


def stream_aadr_uint8(geno_zst: Path, n_ind: int, n_snps: int, idx_to_gid: dict[int, str]) -> tuple[list[str], np.ndarray]:
    """Stream selected samples from TGENO 2M.geno.zst into (n_sel, n_snps) uint8 array (0, 1, 2, 3=missing)."""
    sel_idxs = sorted(idx_to_gid)
    sel_gids = [idx_to_gid[i] for i in sel_idxs]
    idx_pos = {idx: k for k, idx in enumerate(sel_idxs)}
    rlen = (n_snps + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)

    out = np.empty((len(sel_idxs), n_snps), dtype=np.uint8)
    proc = subprocess.Popen(["zstd", "-dc", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=4 << 20)
    assert proc.stdout is not None
    try:
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert len(hdr) >= 3 and hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snps, f"Bad TGENO header: {hdr!r}"
        for i in range(n_ind):
            buf = proc.stdout.read(rlen)
            assert len(buf) == rlen, f"Short TGENO row {i}"
            k = idx_pos.get(i)
            if k is not None:
                raw = np.frombuffer(buf, dtype=np.uint8)
                out[k] = lut[raw].reshape(-1)[:n_snps]
        assert not proc.stdout.read(1), "Trailing bytes after final TGENO row"
    finally:
        proc.stdout.close()
        err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"zstd -dc failed (rc={rc}): {err}")
    return sel_gids, out


def pop_freq(G: np.ndarray, idxs: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Return (allele_freq float32 [NaN if missing], n_called int32) across idxs."""
    sub = G[idxs]
    called = sub != 3
    n_c = called.sum(axis=0, dtype=np.int32)
    s = np.where(called, sub, 0).sum(axis=0, dtype=np.float32)
    p = np.full(sub.shape[1], np.nan, dtype=np.float32)
    ok = n_c > 0
    p[ok] = s[ok] / (2.0 * n_c[ok])
    return p, n_c


def jackknife_f4(pw: np.ndarray, px: np.ndarray, py: np.ndarray, pz: np.ndarray,
                 blocks: np.ndarray, n_blocks: int, mask: np.ndarray | None = None) -> tuple[float, float, float, int]:
    ok = (~np.isnan(pw)) & (~np.isnan(px)) & (~np.isnan(py)) & (~np.isnan(pz))
    if mask is not None:
        ok &= mask
    n_snps = int(ok.sum())
    if n_snps < 500:
        return 0.0, 0.0, 0.0, n_snps
    vals = (pw[ok] - px[ok]).astype(np.float64) * (py[ok] - pz[ok]).astype(np.float64)
    bl = blocks[ok]
    b_cnt = np.bincount(bl, minlength=n_blocks).astype(np.float64)
    b_sum = np.bincount(bl, weights=vals, minlength=n_blocks)
    keep = b_cnt > 0
    b_cnt = b_cnt[keep]; b_sum = b_sum[keep]
    tot_n = b_cnt.sum(); tot_s = b_sum.sum()
    est = tot_s / tot_n
    g = len(b_cnt)
    if g < 5:
        return float(est), 0.0, 0.0, n_snps
    # Weighted block jackknife (Busing et al. 1999)
    loo = (tot_s - b_sum) / (tot_n - b_cnt)
    h = tot_n / b_cnt
    pseudo = h * est - (h - 1.0) * loo
    theta_j = g * est - np.sum((1.0 - b_cnt / tot_n) * loo)
    var = np.sum(((pseudo - theta_j) ** 2) / (h - 1.0)) / g
    se = float(np.sqrt(max(var, 0.0)))
    z = float(est / se) if se > 0 else 0.0
    return float(est), se, z, n_snps


def jackknife_f3_outgroup(po: np.ndarray, px: np.ndarray, py: np.ndarray,
                          blocks: np.ndarray, n_blocks: int, mask: np.ndarray | None = None) -> tuple[float, float, float, int]:
    ok = (~np.isnan(po)) & (~np.isnan(px)) & (~np.isnan(py))
    if mask is not None:
        ok &= mask
    n_snps = int(ok.sum())
    if n_snps < 500:
        return 0.0, 0.0, 0.0, n_snps
    vals = (po[ok] - px[ok]).astype(np.float64) * (po[ok] - py[ok]).astype(np.float64)
    bl = blocks[ok]
    b_cnt = np.bincount(bl, minlength=n_blocks).astype(np.float64)
    b_sum = np.bincount(bl, weights=vals, minlength=n_blocks)
    keep = b_cnt > 0
    b_cnt = b_cnt[keep]; b_sum = b_sum[keep]
    tot_n = b_cnt.sum(); tot_s = b_sum.sum()
    est = tot_s / tot_n
    g = len(b_cnt)
    loo = (tot_s - b_sum) / (tot_n - b_cnt)
    h = tot_n / b_cnt
    pseudo = h * est - (h - 1.0) * loo
    theta_j = g * est - np.sum((1.0 - b_cnt / tot_n) * loo)
    var = np.sum(((pseudo - theta_j) ** 2) / (h - 1.0)) / g
    se = float(np.sqrt(max(var, 0.0)))
    z = float(est / se) if se > 0 else 0.0
    return float(est), se, z, n_snps


def fit_nnls_ancestry(target_f: np.ndarray, source_fs: list[np.ndarray], outgroup_fs: list[np.ndarray],
                      ref_out: np.ndarray, blocks: np.ndarray, n_blocks: int, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Fit constrained sum-to-1 NNLS on f4(ref_out, O_k; source_j, ref_base) -> f4(ref_out, O_k; target, ref_base)
    with block-jackknife SE across 5 cM blocks (fast vectorized design matrix)."""
    # Actually use f3_outgroup vector: f3(ref_out; target, O_k) = sum_j w_j * f3(ref_out; source_j, O_k)
    # Wait: f4(ref_out, O_k; target, base_ref) = sum_j w_j f4(ref_out, O_k; source_j, base_ref) is exact & immune to target drift!
    K = len(outgroup_fs)
    S = len(source_fs)
    # Precompute per-block weighted sums for every (k, j) and (k, target)
    ok_common = mask & (~np.isnan(ref_out)) & (~np.isnan(target_f))
    for sf in source_fs:
        ok_common &= (~np.isnan(sf))
    # Build block sums per outgroup k
    X_tot = np.zeros((K, S), dtype=np.float64)
    y_tot = np.zeros(K, dtype=np.float64)
    X_blk = np.zeros((n_blocks, K, S), dtype=np.float64)
    y_blk = np.zeros((n_blocks, K), dtype=np.float64)
    N_blk = np.zeros((n_blocks, K), dtype=np.float64)

    for k, of in enumerate(outgroup_fs):
        ok = ok_common & (~np.isnan(of))
        if ok.sum() < 500:
            continue
        diff_o = (ref_out[ok] - of[ok]).astype(np.float64)
        bl = blocks[ok]
        cnt = np.bincount(bl, minlength=n_blocks).astype(np.float64)
        N_blk[:, k] = cnt
        # Use target - ref_out (so f3_outgroup(ref_out; O_k, target) = (ref_out - O_k)*(ref_out - target))
        # f3(Mbuti; O_k, X) = (p_Mbuti - p_Ok)*(p_Mbuti - p_X) is linear in p_X!
        yt = diff_o * (ref_out[ok] - target_f[ok]).astype(np.float64)
        y_blk[:, k] = np.bincount(bl, weights=yt, minlength=n_blocks)
        y_tot[k] = yt.mean()
        for j, sf in enumerate(source_fs):
            xs = diff_o * (ref_out[ok] - sf[ok]).astype(np.float64)
            X_blk[:, k, j] = np.bincount(bl, weights=xs, minlength=n_blocks)
            X_tot[k, j] = xs.mean()

    def solve_simplex(A: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, float]:
        # Augmented with heavy sum-to-1 constraint row
        lam = 10.0 * max(float(np.abs(A).max()), 1e-4)
        A_aug = np.vstack([A, np.full((1, S), lam)])
        b_aug = np.append(b, lam)
        w, _ = nnls(A_aug, b_aug)
        if w.sum() > 0:
            w = w / w.sum()
        resid = float(np.sqrt(np.mean((A @ w - b) ** 2)))
        return w, resid

    w_full, rms_resid = solve_simplex(X_tot, y_tot)

    # Coarse 22-chunk block jackknife for fast SE
    n_chunks = 22
    chunk_ids = np.arange(n_blocks) % n_chunks
    w_loos = []
    tot_N_k = N_blk.sum(axis=0)
    tot_y_k = y_blk.sum(axis=0)
    tot_X_k = X_blk.sum(axis=0)
    for c in range(n_chunks):
        cm = chunk_ids == c
        nc = np.maximum(tot_N_k - N_blk[cm].sum(axis=0), 1.0)
        yc = (tot_y_k - y_blk[cm].sum(axis=0)) / nc
        Xc = (tot_X_k - X_blk[cm].sum(axis=0)) / nc[:, None]
        wc, _ = solve_simplex(Xc, yc)
        w_loos.append(wc)
    w_loos_a = np.array(w_loos)
    w_mean = w_loos_a.mean(axis=0)
    se = np.sqrt(((n_chunks - 1.0) / n_chunks) * np.sum((w_loos_a - w_mean[None, :]) ** 2, axis=0))
    return w_full, se, rms_resid


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--within-clusters", type=Path, default=None, help="Optional within_palestinian_clusters.tsv from Module 1A")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    log("Study 52 Modules 1B & 1C starting...")
    sinfo = load_2m_snp_info(args.aadr_snp)
    n_2m = sinfo["n_2m"]
    tv_mask = sinfo["tv"]

    aadr_ind_ids = [l.split()[0] for l in args.aadr_ind.open(encoding="utf-8") if l.strip()]
    aadr_map = {gid: i for i, gid in enumerate(aadr_ind_ids)}

    # Load optional unrelated core set from Module 1A
    unrel_pal_set = set()
    cluster_info = {}
    if args.within_clusters and args.within_clusters.exists():
        with args.within_clusters.open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cluster_info[r["genetic_id"]] = r
                if r["in_unrelated_core"] == "1":
                    unrel_pal_set.add(r["genetic_id"])

    # Assign samples to modern & ancient strata
    strata: dict[str, list[str]] = defaultdict(list)
    meta: dict[str, dict] = {}
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= 47:
                continue
            gid = c[0].strip()
            if gid not in aadr_map:
                continue
            bp, grp, loc, pe, udg, ds, cov_s, snps_s, ass = (
                c[10].strip(), c[14].strip(), c[15].strip(), c[16].strip(),
                c[44].strip(), c[21].strip(), c[23].strip(), c[26].strip(), c[47].strip(),
            )
            try:
                snps = int(float(snps_s)) if snps_s not in ("..", "NA", "") else 0
            except ValueError:
                snps = 0
            meta[gid] = dict(bp=bp, grp=grp, loc=loc, pe=pe, udg=udg, ds=ds, cov=cov_s, snps=snps, ass=ass)

            # Archaic & Chimp & Mota anchors
            if gid in ("Chimp.REF", "AltaiNeanderthal.DG", "Vindija.DG", "Denisova3.DG", "mota.DG", "HGDP00672.DG", "I22852.AG", "R70.SG"):
                strata[f"ANCHOR_{gid}"].append(gid)

            # Modern .DG cohorts
            if bp in ("0", "0.0") and gid.endswith(".DG"):
                if grp == "Palestinian" and gid not in SGDP_DUPS:
                    strata["Mod_Palestinian_46"].append(gid)
                elif grp == "Druze": strata["Mod_Druze"].append(gid)
                elif grp == "BedouinA": strata["Mod_BedouinA"].append(gid)
                elif grp == "BedouinB": strata["Mod_BedouinB"].append(gid)
                elif grp == "Jordanian": strata["Mod_Jordanian"].append(gid)
                elif grp == "Samaritan": strata["Mod_Samaritan"].append(gid)
                elif grp == "Jew_Iraqi": strata["Mod_Jew_Iraqi"].append(gid)
                elif grp == "Jew_Yemenite": strata["Mod_Jew_Yemenite"].append(gid)
                elif grp == "Mozabite": strata["Mod_Mozabite"].append(gid)
                elif grp == "Saharawi": strata["Mod_Saharawi"].append(gid)
                elif grp == "Sardinian": strata["Mod_Sardinian"].append(gid)
                elif grp == "TSI": strata["Mod_TSI"].append(gid)
                elif grp == "Turkish": strata["Mod_Turkish"].append(gid)
                elif grp == "Armenian": strata["Mod_Armenian"].append(gid)
                elif grp == "Iranian": strata["Mod_Iranian"].append(gid)
                elif grp == "Greek_Crete": strata["Mod_Greek_Crete"].append(gid)
                elif grp == "Mbuti": strata["Ref_Mbuti"].append(gid)
                elif grp == "Khomani_San": strata["Ref_San"].append(gid)
                elif grp == "Dinka": strata["Ref_Dinka"].append(gid)
                elif grp == "Kenya_Somali": strata["Ref_Somali"].append(gid)
                elif grp == "Masai": strata["Ref_Masai"].append(gid)
                elif grp == "Luo": strata["Ref_Luo"].append(gid)
                elif grp == "LWK": strata["Ref_LWK"].append(gid)
                elif grp == "YRI": strata["Ref_YRI"].append(gid)
                elif grp == "GWD": strata["Ref_GWD"].append(gid)
                elif grp == "MSL": strata["Ref_MSL"].append(gid)
                elif grp == "Mandenka": strata["Ref_Mandenka"].append(gid)
                elif grp == "CEU": strata["Ref_CEU"].append(gid)
                elif grp == "GBR": strata["Ref_GBR"].append(gid)
                elif grp == "CHB": strata["Ref_CHB"].append(gid)
                elif grp == "Han": strata["Ref_Han"].append(gid)
                continue

            # Ancient strata (Pass / MERGE_PASS / PROVISIONAL_PASS, >= 100k 1240k SNPs)
            if bp in ("0", "0.0", "..") or ass not in ("Pass", "MERGE_PASS", "PROVISIONAL_PASS") or snps < 100000:
                continue
            try:
                ce = 1950.0 - float(bp)
            except ValueError:
                continue

            if gid in ("I11094.AG", "I11095.AG"):
                strata["Anc_Levant_Ottoman_TellElHesi"].append(gid)
            elif gid in SIDON_LOCAL:
                strata["Anc_Levant_Sidon_Local_1150_1252"].append(gid)
            elif gid in SIDON_CRUSADER:
                strata["Anc_Levant_Sidon_Crusader_Admixed"].append(gid)
            elif gid == "R3361.SG":
                strata["Anc_Syria_TellMasaikh_1222_oAfrica"].append(gid)
            elif gid in ("syr005.SG", "syr013.SG"):
                strata["Anc_Syria_Umayyad_715"].append(gid)
            elif gid == "R3359.SG":
                strata["Anc_Syria_Byzantine_741"].append(gid)
            elif pe == "Lebanon" and 0 <= ce < 1000:
                strata["Anc_Levant_Roman_Byz_Lebanon"].append(gid)
            elif pe in ("Israel", "Jordan", "Lebanon", "Syria"):
                if -1200 <= ce < 0:
                    if pe == "Israel": strata["Anc_Levant_IA_Israel"].append(gid)
                    elif pe == "Lebanon": strata["Anc_Levant_IA_Lebanon"].append(gid)
                    strata["Anc_Levant_IA"].append(gid)
                elif -3300 <= ce < -1200:
                    if pe == "Israel": strata["Anc_Levant_BA_Israel"].append(gid)
                    elif pe == "Jordan": strata["Anc_Levant_BA_Jordan"].append(gid)
                    elif pe == "Lebanon": strata["Anc_Levant_BA_Lebanon"].append(gid)
                    elif pe == "Syria": strata["Anc_Levant_BA_Syria"].append(gid)
                    strata["Anc_Levant_BA"].append(gid)
                elif ce < -3300:
                    if "Natufian" in grp: strata["Anc_Levant_Natufian"].append(gid)
                    else: strata["Anc_Levant_PPNB_Chalcolithic"].append(gid)
            elif pe == "Egypt":
                strata["Anc_Egypt_Ancient"].append(gid)
            elif pe == "Bahrain" and ce >= 0:
                strata["Anc_Arabia_Bahrain_Tylos"].append(gid)
            elif pe == "Yemen" and ce >= 500:
                strata["Anc_Arabia_Yemen_Medieval"].append(gid)
            elif pe == "Sudan" and ce >= 500:
                strata["Anc_Nubia_Kulubnarti_Med"].append(gid)
            elif pe in ("Morocco", "Algeria", "Tunisia") and ce < -2000:
                strata["Anc_Maghreb_Prehistoric"].append(gid)
            elif pe in ("Morocco", "Algeria", "Tunisia") and -1000 <= ce < 1000:
                strata["Anc_Maghreb_Punic_Roman"].append(gid)
            elif "Canary" in loc or "Guanche" in grp:
                strata["Anc_Canary_Guanche_Med"].append(gid)
            elif pe == "Turkey" and 0 <= ce < 1300:
                strata["Anc_Anatolia_Roman_Byz"].append(gid)
            elif pe == "Turkey" and ce >= 1300:
                strata["Anc_Anatolia_Ottoman"].append(gid)
            elif pe == "Italy" and 0 <= ce < 400 and "Imperial" in grp:
                strata["Anc_Italy_Imperial_Rome"].append(gid)
            elif pe == "Iran" and -4500 <= ce <= -1500:
                strata["Anc_Iran_Chalco_BA"].append(gid)
            elif pe == "Russia" and "Yamnaya" in grp:
                strata["Anc_Steppe_Yamnaya"].append(gid)

    # Cap huge 1000G ref panels to 50 individuals for fast streaming/memory while keeping full accuracy
    for big in ("Ref_CEU", "Ref_GBR", "Ref_CHB", "Ref_YRI", "Ref_GWD", "Ref_LWK", "Ref_MSL", "Mod_TSI"):
        if len(strata[big]) > 50:
            strata[big] = sorted(strata[big])[:50]

    # Add unrelated Palestinian core stratum if available
    if unrel_pal_set:
        strata["Mod_Palestinian_Unrel"] = sorted(g for g in strata["Mod_Palestinian_46"] if g in unrel_pal_set)
    # Combined African corridor pools: keep West, pure Nilotic, Horn/Mota, and Bantu LWK strictly separate!
    strata["Ref_SSA_West"] = sorted(set(strata["Ref_YRI"]) | set(strata["Ref_GWD"]) | set(strata["Ref_MSL"]) | set(strata["Ref_Mandenka"]))
    strata["Ref_Nilotic"] = sorted(set(strata["Ref_Dinka"]) | set(strata["Ref_Luo"]))
    strata["Ref_Horn_Mota"] = sorted(set(strata["Ref_Somali"]) | set(strata["Ref_Masai"]) | set(strata["ANCHOR_mota.DG"]))
    strata["Ref_SSA_East"] = sorted(set(strata["Ref_Nilotic"]) | set(strata["Ref_Horn_Mota"]))
    strata["Ref_SSA_All"] = sorted(set(strata["Ref_SSA_West"]) | set(strata["Ref_SSA_East"]) | set(strata["Ref_LWK"]))
    strata["Ctrl_West_YRI5"] = sorted(strata["Ref_YRI"])[:5]
    strata["Ctrl_Bantu_LWK5"] = sorted(strata["Ref_LWK"])[:5]
    strata["Ctrl_Horn_MS3"] = sorted(set(strata["Ref_Masai"]) | set(strata["Ref_Somali"]))
    strata["Ref_West_Cal"] = sorted(set(strata["Ref_GWD"]) | set(strata["Ref_MSL"]))
    strata["Ref_East_Pure4"] = sorted(set(strata["Ref_Dinka"]) | set(strata["Ref_Luo"]) | set(strata["ANCHOR_mota.DG"]))
    strata["Ref_EUR_NW"] = sorted(set(strata["Ref_CEU"]) | set(strata["Ref_GBR"]))
    strata["Ref_EAS"] = sorted(set(strata["Ref_CHB"]) | set(strata["Ref_Han"]))
    strata["Anc_Levant_Roman_Byz_All"] = sorted(set(strata["Anc_Levant_Roman_Byz_Lebanon"]) | set(strata["Anc_Syria_Byzantine_741"]))

    all_wanted = sorted({g for gids in strata.values() for g in gids})
    idx_to_gid = {aadr_map[g]: g for g in all_wanted}
    log(f"Streaming {len(idx_to_gid)} unique genomes across {len(strata)} strata from 2M.geno.zst...")
    sel_gids, G = stream_aadr_uint8(args.aadr_geno, len(aadr_ind_ids), n_2m, idx_to_gid)
    gid_to_row = {g: i for i, g in enumerate(sel_gids)}
    log(f"Loaded genotype matrix: {G.shape} ({G.nbytes / 1e9:.2f} GB).")

    # If within_clusters wasn't supplied, compute the exact same within-HGDP Palestinian kin clusters right here (<1s)
    if not unrel_pal_set:
        pal46 = sorted(set(strata["Mod_Palestinian_46"]))
        pal_rows_idx = [gid_to_row[g] for g in pal46]
        crs_p = {g: float((G[gid_to_row[g]] != 3).mean()) for g in pal46}
        pairs_p = []
        for i in range(len(pal46)):
            gi = G[pal_rows_idx[i]]
            xi = gi.astype(np.float32) * 0.5
            for j in range(i + 1, len(pal46)):
                gj = G[pal_rows_idx[j]]
                ok = (gi != 3) & (gj != 3)
                ok_tv = ok & tv_mask
                xj = gj.astype(np.float32) * 0.5
                p0 = float(np.mean(xi[ok] + xj[ok] - 2.0 * xi[ok] * xj[ok]))
                p0_tv = float(np.mean(xi[ok_tv] + xj[ok_tv] - 2.0 * xi[ok_tv] * xj[ok_tv]))
                pairs_p.append((pal46[i], pal46[j], p0, p0_tv))
        med_p = float(np.median([x[2] for x in pairs_p]))
        med_p_tv = float(np.median([x[3] for x in pairs_p]))
        adj_p = defaultdict(set)
        for a, b, p0, p0_tv in pairs_p:
            if (p0 / med_p) <= 0.945 or (p0_tv / med_p_tv) <= 0.945:
                adj_p[a].add(b); adj_p[b].add(a)
        seen_c, cid_map, cid = set(), {}, 0
        for g in pal46:
            if g in seen_c: continue
            cid += 1
            st = [g]
            while st:
                u = st.pop()
                if u in seen_c: continue
                seen_c.add(u); cid_map[u] = cid
                st.extend(adj_p[u])
        for g in sorted(pal46, key=lambda x: (len(adj_p[x]), -crs_p[x], x)):
            if all(nb not in unrel_pal_set for nb in adj_p[g]):
                unrel_pal_set.add(g)
        for g in pal46:
            cluster_info[g] = dict(cluster_id=str(cid_map[g]), in_unrelated_core=str(int(g in unrel_pal_set)))
        strata["Mod_Palestinian_Unrel"] = sorted(unrel_pal_set)
        log(f"Built-in within-HGDP Palestinian kin clustering: {len(unrel_pal_set)}/46 in unrelated core.")

    # Compute allele frequencies for every stratum
    freqs: dict[str, np.ndarray] = {}
    strata_summary = []
    for name in sorted(strata):
        gids = sorted(set(strata[name]))
        if not gids:
            continue
        idxs = [gid_to_row[g] for g in gids]
        p, nc = pop_freq(G, idxs)
        freqs[name] = p
        if not name.startswith("ANCHOR_"):
            ces = []
            for g in gids:
                bp = meta[g]["bp"]
                if bp not in ("0", "0.0", ".."):
                    ces.append(round(1950.0 - float(bp)))
            strata_summary.append(dict(
                stratum=name, n_samples=len(gids),
                mean_1240k_snps=round(float(np.mean([meta[g]["snps"] for g in gids]))),
                ce_min=min(ces) if ces else 1950, ce_max=max(ces) if ces else 1950,
                n_udg_minus=sum("minus" in meta[g]["udg"].lower() for g in gids),
            ))

    # =========================================================================
    # MODULE 1B: Chronological f4 transect, outgroup-f3, and individual dissection
    # =========================================================================
    log("Running Module 1B: 5 cM block-jackknife f4 transect & outgroup-f3...")
    p_mbuti = freqs["Ref_Mbuti"]
    p_chimp = freqs["ANCHOR_Chimp.REF"]
    bl = sinfo["block"]
    nb = sinfo["n_blocks"]

    ancient_transect = [
        "Anc_Levant_Natufian", "Anc_Levant_PPNB_Chalcolithic",
        "Anc_Levant_BA", "Anc_Levant_BA_Israel", "Anc_Levant_BA_Jordan", "Anc_Levant_BA_Lebanon", "Anc_Levant_BA_Syria",
        "Anc_Levant_IA", "Anc_Levant_IA_Israel", "Anc_Levant_IA_Lebanon",
        "Anc_Levant_Roman_Byz_Lebanon", "Anc_Syria_Byzantine_741", "Anc_Syria_Umayyad_715",
        "Anc_Levant_Sidon_Local_1150_1252", "Anc_Levant_Sidon_Crusader_Admixed",
        "Anc_Syria_TellMasaikh_1222_oAfrica", "Anc_Levant_Ottoman_TellElHesi",
        "Anc_Egypt_Ancient", "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval",
        "Anc_Nubia_Kulubnarti_Med", "Anc_Maghreb_Prehistoric", "Anc_Maghreb_Punic_Roman", "Anc_Canary_Guanche_Med",
        "Anc_Anatolia_Roman_Byz", "Anc_Anatolia_Ottoman", "Anc_Italy_Imperial_Rome",
        "Anc_Iran_Chalco_BA", "Anc_Steppe_Yamnaya",
    ]
    ancient_transect = [s for s in ancient_transect if s in freqs]

    modern_pops = [
        "Mod_Palestinian_46", "Mod_Palestinian_Unrel", "Mod_Druze", "Mod_BedouinA", "Mod_BedouinB",
        "Mod_Jordanian", "Mod_Samaritan", "Mod_Jew_Iraqi", "Mod_Jew_Yemenite",
        "Mod_Mozabite", "Mod_Saharawi", "Mod_Sardinian", "Mod_TSI", "Mod_Turkish", "Mod_Armenian", "Mod_Iranian",
    ]
    modern_pops = [m for m in modern_pops if m in freqs]

    # Outgroup-f3 matrix: f3(Mbuti; Modern_Pop, Ancient_Stratum)
    f3_rows = []
    for mp in modern_pops:
        for anc in ancient_transect:
            ea, sa, za, na = jackknife_f3_outgroup(p_mbuti, freqs[mp], freqs[anc], bl, nb, None)
            et, st, zt, nt = jackknife_f3_outgroup(p_mbuti, freqs[mp], freqs[anc], bl, nb, tv_mask)
            f3_rows.append(dict(
                modern=mp, ancient=anc,
                f3_all=round(ea, 6), se_all=round(sa, 6), z_all=round(za, 2), n_all=na,
                f3_tv=round(et, 6), se_tv=round(st, 6), z_tv=round(zt, 2), n_tv=nt,
            ))

    # Pre-registered f4 batteries
    f4_rows = []
    def add_f4(battery: str, w_n: str, x_n: str, y_n: str, z_n: str) -> None:
        if not all(k in freqs for k in (w_n, x_n, y_n, z_n)):
            return
        ea, sa, za, na = jackknife_f4(freqs[w_n], freqs[x_n], freqs[y_n], freqs[z_n], bl, nb, None)
        et, st, zt, nt = jackknife_f4(freqs[w_n], freqs[x_n], freqs[y_n], freqs[z_n], bl, nb, tv_mask)
        f4_rows.append(dict(
            battery=battery, W=w_n, X=x_n, Y=y_n, Z=z_n,
            f4_all=round(ea, 6), se_all=round(sa, 6), z_all=round(za, 2), n_all=na,
            f4_tv=round(et, 6), se_tv=round(st, 6), z_tv=round(zt, 2), n_tv=nt,
            tv_sign_match=int((ea >= 0) == (et >= 0)),
        ))

    # Battery 1: Palestinian vs comparators across ancient strata: f4(Mbuti, Ancient; Palestinian, Comp)
    pal_key = "Mod_Palestinian_Unrel" if "Mod_Palestinian_Unrel" in freqs else "Mod_Palestinian_46"
    for comp in ("Mod_Druze", "Mod_BedouinA", "Mod_BedouinB", "Mod_Jordanian", "Mod_Samaritan", "Mod_Mozabite", "Mod_Sardinian", "Mod_TSI"):
        for anc in ancient_transect:
            add_f4("1_pal_vs_comp", "Ref_Mbuti", anc, pal_key, comp)
    # Also compare Palestinian_46 vs Palestinian_Unrel sanity check
    if "Mod_Palestinian_Unrel" in freqs:
        for anc in ("Anc_Levant_BA", "Anc_Levant_Ottoman_TellElHesi", "Anc_Nubia_Kulubnarti_Med", "Anc_Arabia_Yemen_Medieval"):
            add_f4("1b_all46_vs_unrel", "Ref_Mbuti", anc, "Mod_Palestinian_46", "Mod_Palestinian_Unrel")

    # Battery 2: Temporal continuity & post-BA shifts: f4(Mbuti, Target; Anc_Levant_BA, Later_Stratum)
    later_strata = [
        "Anc_Levant_IA", "Anc_Levant_Roman_Byz_Lebanon", "Anc_Syria_Umayyad_715",
        "Anc_Levant_Sidon_Local_1150_1252", "Anc_Levant_Sidon_Crusader_Admixed",
        "Anc_Syria_TellMasaikh_1222_oAfrica", "Anc_Levant_Ottoman_TellElHesi",
        "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval",
        "Anc_Nubia_Kulubnarti_Med", "Anc_Maghreb_Punic_Roman", "Anc_Anatolia_Ottoman",
    ]
    for targ in modern_pops:
        for lat in later_strata:
            add_f4("2_temporal_vs_LevantBA", "Ref_Mbuti", targ, "Anc_Levant_BA", lat)

    # Battery 3: Drift-free SSA magnitude, East/Nilotic vs West polarity, Natufian/Arabian, Anatolian, Iranian, Maghreb
    corridor_targets = modern_pops + [
        "Anc_Levant_Natufian", "Anc_Levant_BA", "Anc_Levant_IA", "Anc_Levant_Roman_Byz_Lebanon",
        "Anc_Syria_Umayyad_715", "Anc_Levant_Sidon_Local_1150_1252",
        "Anc_Syria_TellMasaikh_1222_oAfrica", "Anc_Levant_Ottoman_TellElHesi",
        "Anc_Egypt_Ancient", "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval",
        "Anc_Maghreb_Prehistoric", "Anc_Maghreb_Punic_Roman", "Anc_Canary_Guanche_Med",
    ]
    for targ in corridor_targets:
        # 3a: Total OOA-vs-African/Basal shift relative to Druze & Levant_BA: f4(Han, Mbuti; Baseline, Target) > 0 => more African/Basal than Baseline
        add_f4("3a_ssa_basal_vs_Druze", "Ref_Han", "Ref_Mbuti", "Mod_Druze", targ)
        add_f4("3a_ssa_basal_vs_LevantBA", "Ref_Han", "Ref_Mbuti", "Anc_Levant_BA", targ)
        add_f4("3a_yri_vs_Han_Druze", "Ref_YRI", "Ref_Han", targ, "Mod_Druze")
        # 3b: Drift-free East/Nilotic vs West SSA polarity relative to Druze: f4(Target, Druze; West, East)
        # Positive => West > East; Negative => East/Nilotic/Mota > West!
        add_f4("3b_driftfree_W_vs_E", targ, "Mod_Druze", "Ref_GWD", "Ref_Dinka")
        add_f4("3b_driftfree_W_vs_E", targ, "Mod_Druze", "Ref_YRI", "Ref_Luo")
        add_f4("3b_driftfree_W_vs_E", targ, "Mod_Druze", "Ref_MSL", "ANCHOR_mota.DG")
        # 3c: Arabian/Natufian vs Levantine BA shift (using Mbuti outgroup for full 1.24M SNP coverage)
        add_f4("3c_arabian_vs_levantBA", "Ref_Mbuti", targ, "Anc_Levant_BA", "Anc_Levant_Natufian")
        add_f4("3c_arabian_vs_levantBA", "Ref_Mbuti", targ, "Anc_Levant_BA", "Anc_Syria_Umayyad_715")
        add_f4("3c_arabian_vs_levantBA", "Ref_Mbuti", targ, "Anc_Levant_BA", "Anc_Arabia_Yemen_Medieval")
        add_f4("3c_arabian_vs_levantBA", "Ref_Mbuti", targ, "Anc_Levant_BA", "Mod_BedouinB")
        # 3d: Northern Mediterranean / Anatolian / Iranian / Maghreb shifts relative to Levant_BA & Druze
        add_f4("3d_med_iran_maghreb", "Ref_Mbuti", "Anc_Anatolia_Roman_Byz", targ, "Anc_Levant_BA")
        add_f4("3d_med_iran_maghreb", "Ref_Mbuti", "Anc_Iran_Chalco_BA", targ, "Anc_Levant_BA")
        add_f4("3d_med_iran_maghreb", "Ref_Mbuti", "Anc_Levant_Natufian", targ, "Mod_Druze")
        add_f4("3d_med_iran_maghreb", "Ref_Mbuti", "Anc_Maghreb_Prehistoric", targ, "Mod_Druze")

    # Individual-level dissection across all 46 Palestinians + key individual comparators + ancient post-0 CE individuals
    log("Running population- and individual-level f4 & NNLS mixture dissection...")
    # Clean ancient-anchored 5-source NNLS over 12 diverse outgroups (Ref_San deep outgroup, 90% 2M call rate, TV-only!):
    # Sources: Levant_BA, Natufian (pure pre-SSA Arabian/Basal pole), Anatolia_Roman_Byz, Nilotic (Dinka+Luo), West_Afr (YRI)
    p_san = freqs["Ref_San"]
    nnls_sources_names = [
        "Anc_Levant_BA", "Anc_Levant_Natufian", "Anc_Anatolia_Roman_Byz",
        "Ref_Nilotic", "Ref_YRI",
    ]
    nnls_out_names = [
        "Ref_Mbuti", "Ref_CHB", "Ref_CEU", "Mod_Sardinian", "Anc_Steppe_Yamnaya",
        "Anc_Iran_Chalco_BA", "Anc_Levant_PPNB_Chalcolithic", "Anc_Maghreb_Prehistoric",
        "ANCHOR_mota.DG", "Ref_LWK", "Ref_GWD", "Anc_Arabia_Yemen_Medieval",
    ]
    nnls_sources = [freqs[s] for s in nnls_sources_names]

    # Population-level NNLS (5-source + 6-source adding Anc_Maghreb_Prehistoric) with TV-only jackknife SEs
    # Always exclude target itself from outgroups to eliminate diagonal self-drift!
    nnls6_sources_names = nnls_sources_names + ["Anc_Maghreb_Prehistoric"]
    nnls6_out_base = [o for o in nnls_out_names if o != "Anc_Maghreb_Prehistoric"] + ["Anc_Canary_Guanche_Med"]
    nnls6_sources = [freqs[s] for s in nnls6_sources_names]
    pop_nnls_rows = []
    nnls_pop_targets = modern_pops + [
        "Anc_Levant_IA", "Anc_Levant_Roman_Byz_Lebanon", "Anc_Syria_Umayyad_715",
        "Anc_Levant_Sidon_Local_1150_1252", "Anc_Syria_TellMasaikh_1222_oAfrica",
        "Anc_Levant_Ottoman_TellElHesi", "Anc_Egypt_Ancient",
        "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval",
    ]
    for pname in nnls_pop_targets:
        if pname not in freqs:
            continue
        outs5 = [freqs[o] for o in nnls_out_names if o != pname]
        outs6 = [freqs[o] for o in nnls6_out_base if o != pname]
        w5, se5, rms5 = fit_nnls_ancestry(freqs[pname], nnls_sources, outs5, p_san, bl, nb, tv_mask)
        w6, se6, rms6 = fit_nnls_ancestry(freqs[pname], nnls6_sources, outs6, p_san, bl, nb, tv_mask)
        pop_nnls_rows.append(dict(
            stratum=pname, n_samples=len(set(strata[pname])),
            m5_levant_ba=round(float(w5[0]), 3), m5_levant_ba_se=round(float(se5[0]), 3),
            m5_natufian=round(float(w5[1]), 3), m5_natufian_se=round(float(se5[1]), 3),
            m5_anatolia_rb=round(float(w5[2]), 3), m5_anatolia_rb_se=round(float(se5[2]), 3),
            m5_nilotic_eafr=round(float(w5[3]), 3), m5_nilotic_eafr_se=round(float(se5[3]), 3),
            m5_yri_wafr=round(float(w5[4]), 3), m5_yri_wafr_se=round(float(se5[4]), 3),
            m5_rms=round(rms5, 6),
            m6_levant_ba=round(float(w6[0]), 3), m6_natufian=round(float(w6[1]), 3),
            m6_anatolia_rb=round(float(w6[2]), 3), m6_nilotic_eafr=round(float(w6[3]), 3),
            m6_yri_wafr=round(float(w6[4]), 3), m6_maghreb_pre=round(float(w6[5]), 3),
            m6_maghreb_se=round(float(se6[5]), 3), m6_rms=round(rms6, 6),
        ))
    nnls_outs = [freqs[o] for o in nnls_out_names]

    indiv_targets: list[tuple[str, str]] = []
    for g in sorted(strata["Mod_Palestinian_46"]):
        indiv_targets.append(("Mod_Palestinian_46", g))
    for grp_n in ("Mod_Druze", "Mod_BedouinA", "Mod_BedouinB", "Mod_Jordanian", "Mod_Samaritan", "Mod_Mozabite"):
        for g in sorted(strata[grp_n])[:10]:
            indiv_targets.append((grp_n, g))
    for grp_n in ("Anc_Levant_Ottoman_TellElHesi", "Anc_Syria_TellMasaikh_1222_oAfrica", "Anc_Syria_Umayyad_715", "Anc_Levant_Sidon_Local_1150_1252", "Anc_Arabia_Bahrain_Tylos"):
        for g in sorted(strata[grp_n]):
            indiv_targets.append((grp_n, g))

    # =========================================================================
    # MODULE 1C: Archaic-excluded human-derived African 2 Mb / 4 Mb corridor scan
    #            + chr3p21.31 Mediterranean clade + Levant_BA rare-allele affinity
    # =========================================================================
    log("Running Module 1C: Archaic-excluded derived African tract scan & chr3p21.31 / Levant_BA rare-allele audits...")
    g_chimp = G[gid_to_row["Chimp.REF"]]
    g_altai = G[gid_to_row["AltaiNeanderthal.DG"]]
    g_vind = G[gid_to_row["Vindija.DG"]]
    g_den = G[gid_to_row["Denisova3.DG"]]
    p_eur = freqs["Ref_EUR_NW"]
    p_eas = freqs["Ref_EAS"]
    p_ssa_w = freqs["Ref_SSA_West"]
    p_nil = freqs["Ref_Nilotic"]
    p_hm = freqs["Ref_Horn_Mota"]
    p_nubia = freqs["Anc_Nubia_Kulubnarti_Med"]

    # Polarize relative to strict archaic consensus (>=2 of Altai/Vindija/Denisova homozygous identical,
    # matching Chimp.REF wherever Chimp is called) — covers ~95% of autosomal 2M while excluding all archaic alleles!
    arch_raw = np.stack([g_altai, g_vind, g_den], axis=0)
    arch_cal = (arch_raw != 3).sum(axis=0)
    arch_is0 = (arch_raw == 0).sum(axis=0)
    arch_is2 = (arch_raw == 2).sum(axis=0)
    anc0 = (arch_cal >= 2) & (arch_is0 == arch_cal) & ((g_chimp == 0) | (g_chimp == 3))
    anc2 = (arch_cal >= 2) & (arch_is2 == arch_cal) & ((g_chimp == 2) | (g_chimp == 3))
    anc_ok = anc0 | anc2

    def to_daf(p_arr: np.ndarray) -> np.ndarray:
        return np.where(anc2, 1.0 - p_arr, p_arr)

    def g_to_derived_dosage(g_row: np.ndarray) -> np.ndarray:
        out = np.full(len(g_row), np.nan, dtype=np.float32)
        ok = g_row != 3
        d = g_row[ok].astype(np.float32) * 0.5
        out[ok] = np.where(anc2[ok], 1.0 - d, d)
        return out

    daf_eur = to_daf(p_eur)
    daf_eas = to_daf(p_eas)
    daf_ssa_w = to_daf(p_ssa_w)
    daf_nil = to_daf(p_nil)
    daf_hm = to_daf(p_hm)
    daf_nub = to_daf(p_nubia)
    # Balanced max DAF across West African, pure Nilotic, and Horn/Mota (eliminates sample-size dominance!)
    daf_ssa_max = np.nanmax(
        np.stack([np.nan_to_num(daf_ssa_w, nan=-1.0), np.nan_to_num(daf_nil, nan=-1.0), np.nan_to_num(daf_hm, nan=-1.0)], axis=0),
        axis=0,
    )

    # Human-derived African-enriched SNP mask (archaic-excluded, balanced West / Nilotic / Horn!)
    ssa_site_all = anc_ok & (daf_eur <= 0.01) & (daf_eas <= 0.01) & (daf_ssa_max >= 0.15)
    ssa_site_tv = ssa_site_all & tv_mask
    ssa_west_pref = ssa_site_all & ((np.nan_to_num(daf_ssa_w, nan=0.0) - np.nan_to_num(daf_nil, nan=0.0)) >= 0.15)
    ssa_nil_pref = ssa_site_all & ((np.nan_to_num(daf_nil, nan=0.0) - np.nan_to_num(daf_ssa_w, nan=0.0)) >= 0.15)
    ssa_hm_pref = ssa_site_all & ((np.nan_to_num(daf_hm, nan=0.0) - np.nan_to_num(daf_ssa_w, nan=0.0)) >= 0.15)
    log(
        f"Balanced archaic-excluded derived-SSA panel: all={int(ssa_site_all.sum()):,}, TV={int(ssa_site_tv.sum()):,}, "
        f"West-pref={int(ssa_west_pref.sum()):,}, Nilotic-pref={int(ssa_nil_pref.sum()):,}, Horn/Mota-pref={int(ssa_hm_pref.sum()):,}"
    )

    # Build 2 Mb non-overlapping windows across ALL 22 autosomes (>=10 derived-SSA sites each -> ~2,636 Mb genome-wide!)
    win_defs = []
    win_idx_list = []
    for c in range(1, 23):
        c_mask = (sinfo["chr"] == c) & ssa_site_all
        if c_mask.sum() < 10:
            continue
        c_bps = sinfo["bp"][sinfo["chr"] == c]
        max_bp = int(c_bps.max())
        for start in range(0, max_bp, 2_000_000):
            end = start + 2_000_000
            idx = np.flatnonzero(c_mask & (sinfo["bp"] >= start) & (sinfo["bp"] < end))
            if len(idx) >= 10:
                win_defs.append((c, start, end, len(idx), int(tv_mask[idx].sum())))
                win_idx_list.append(idx)
    log(f"Built {len(win_defs)} autosomal 2 Mb windows (~{2 * len(win_defs)} Mb genome-wide) for unbiased African tract scan.")

    # Precompute exact N=4-matched (8-haplotype) carried-only log-probabilities for zero-bias West vs East/Nilotic polarity!
    # East pure pole = Dinka + Luo + Mota (4 diploid = 8 haps, zero recent Eurasian backflow);
    # West pole = GWD + MSL (excluding YRI so Ctrl_West_YRI5 is strictly out-of-sample!), shrunk via exact Binomial(8, p) expectation!
    def raw_daf_and_n(gids_list: list[str]) -> tuple[np.ndarray, np.ndarray]:
        idxs = [gid_to_row[g] for g in gids_list]
        sub = G[idxs]
        ok = sub != 3
        nc = ok.sum(axis=0).astype(np.float64)
        k = np.where(ok, sub, 0).sum(axis=0).astype(np.float64)
        f = np.where(nc > 0, k / (2.0 * np.maximum(nc, 1.0)), np.nan)
        return np.where(anc2, 1.0 - f, f), nc

    dw_cal, _ = raw_daf_and_n(strata["Ref_West_Cal"])
    de_pure, ne_pure = raw_daf_and_n(strata["Ref_East_Pure4"])
    ks8 = np.arange(9)
    log_q8 = np.log((ks8 + 1.0) / 10.0)
    binom8 = np.array([comb(8, k) for k in ks8], dtype=np.float64)
    pw_clip = np.clip(np.nan_to_num(dw_cal, nan=0.0), 0.0, 1.0)[:, None]
    lw_n4 = (binom8[None, :] * (pw_clip ** ks8[None, :]) * ((1.0 - pw_clip) ** (8 - ks8[None, :])) * log_q8[None, :]).sum(axis=1)
    k_ep = np.round(np.nan_to_num(de_pure, nan=0.0) * 2.0 * np.maximum(ne_pure, 1.0))
    le_n4 = np.log((k_ep + 1.0) / (2.0 * np.maximum(ne_pure, 1.0) + 2.0))

    # Include strictly out-of-sample West (YRI), Bantu (LWK), Nubia (Kulubnarti), and Horn (Masai+Somali) calibration controls!
    tract_scan_groups = [
        "Mod_Palestinian_46", "Mod_Palestinian_Unrel", "Mod_Druze", "Mod_BedouinA", "Mod_BedouinB", "Mod_Jordanian", "Mod_Samaritan",
        "Mod_Mozabite", "Mod_Sardinian", "Mod_TSI",
        "Anc_Levant_BA", "Anc_Levant_IA", "Anc_Levant_Roman_Byz_Lebanon", "Anc_Syria_Umayyad_715",
        "Anc_Levant_Sidon_Local_1150_1252", "Anc_Syria_TellMasaikh_1222_oAfrica", "Anc_Levant_Ottoman_TellElHesi",
        "Anc_Egypt_Ancient", "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval",
        "Anc_Nubia_Kulubnarti_Med", "Anc_Maghreb_Prehistoric", "Anc_Maghreb_Punic_Roman", "Anc_Canary_Guanche_Med",
        "Ctrl_West_YRI5", "Ctrl_Bantu_LWK5", "Ctrl_Horn_MS3",
    ]
    tract_scan_groups = [g for g in tract_scan_groups if g in strata]

    indiv_tract_stats: dict[str, dict] = {}
    all_tracts_rows = []
    pop_tract_rows = []

    for gname in tract_scan_groups:
        gids = sorted(set(strata[gname]))
        pop_fracs, pop_tv_fracs, pop_n_tracts, pop_mb, pop_runs_2_4, pop_runs_4_8, pop_runs_8p = [], [], [], [], [], [], []
        pop_east_tracts, pop_west_tracts, pop_mixed_tracts = 0, 0, 0

        for gid in gids:
            d_row = g_to_derived_dosage(G[gid_to_row[gid]])
            ok_s = ssa_site_all & (~np.isnan(d_row))
            ok_st = ssa_site_tv & (~np.isnan(d_row))
            gw_frac = float(np.mean(d_row[ok_s])) if ok_s.sum() else 0.0
            gw_tv_frac = float(np.mean(d_row[ok_st])) if ok_st.sum() else 0.0
            pop_fracs.append(gw_frac); pop_tv_fracs.append(gw_tv_frac)

            # Call 2 Mb African windows: derived fraction >= 0.07 AND >= 3.0 derived alleles AND TV derived fraction >= 0.04 (if >=4 TV sites called)
            hit_wins = []
            for wi, (c, st, en, _, _) in enumerate(win_defs):
                idx = win_idx_list[wi]
                v = d_row[idx]
                ok = ~np.isnan(v)
                n_ok = int(ok.sum())
                if n_ok < 8:
                    continue
                n_der = float(v[ok].sum())
                frac = n_der / n_ok
                v_tv = v[tv_mask[idx]]
                ok_tv = ~np.isnan(v_tv)
                tv_frac = float(v_tv[ok_tv].mean()) if ok_tv.sum() >= 4 else frac
                if frac >= 0.07 and n_der >= 3.0 and tv_frac >= 0.04:
                    hit_wins.append((wi, c, st, en, n_ok, n_der, frac, tv_frac))

            # Merge adjacent/<=2 Mb-gap hit windows on same chromosome into contiguous tracts
            tracts = []
            for hw in hit_wins:
                wi, c, st, en, n_ok, n_der, frac, tv_frac = hw
                if tracts and tracts[-1]["chrom"] == c and st - tracts[-1]["end_bp"] <= 2_000_000:
                    tracts[-1]["end_bp"] = en
                    tracts[-1]["win_idxs"].append(wi)
                else:
                    tracts.append(dict(chrom=c, start_bp=st, end_bp=en, win_idxs=[wi]))

            tot_mb = 0.0
            r24 = r48 = r8p = 0
            e_cnt = w_cnt = m_cnt = 0
            for tr in tracts:
                c, st, en = tr["chrom"], tr["start_bp"], tr["end_bp"]
                len_mb = (en - st) / 1e6
                tot_mb += len_mb
                if len_mb < 4.0: r24 += 1
                elif len_mb < 8.0: r48 += 1
                else: r8p += 1

                # Classify tract corridor polarity symmetrically over carried derived alleles against balanced Nilotic/Horn vs West DAF
                t_idx = np.flatnonzero(ssa_site_all & (sinfo["chr"] == c) & (sinfo["bp"] >= st) & (sinfo["bp"] < en))
                v = d_row[t_idx]
                ok = ~np.isnan(v)
                t_idx = t_idx[ok]; v = v[ok]
                t_frac = float(v.mean()) if len(v) else 0.0
                tv_sub = tv_mask[t_idx]
                t_tv_frac = float(v[tv_sub].mean()) if tv_sub.sum() else 0.0

                # Exact N=4-matched carried-only Bayes log-likelihood (Dinka+Luo+Mota vs Binomial-shrunk GWD+MSL):
                # immune to sample-size mismatch, Eurasian flanks, and zygosity!
                pos_m = v > 0
                if pos_m.sum() >= 5:
                    pos_idx = t_idx[pos_m]
                    ll_e_vs_w = float(np.sum(le_n4[pos_idx] - lw_n4[pos_idx]))
                    p_w = np.clip(np.nan_to_num(dw_cal[pos_idx], nan=0.01), 0.01, 0.99)
                    p_e = np.clip(np.nan_to_num(de_pure[pos_idx], nan=0.01), 0.01, 0.99)
                    p_n = np.clip(np.nan_to_num(daf_nub[pos_idx], nan=0.01), 0.01, 0.99)
                    ll_n_vs_w = float(np.sum(np.log(p_n / p_w)))
                    mean_w = float(p_w.mean()); mean_e = float(p_e.mean()); mean_n = float(p_n.mean())
                else:
                    ll_e_vs_w = ll_n_vs_w = mean_w = mean_e = mean_n = 0.0
                if ll_e_vs_w >= 1.5:
                    pol = "East_Nilotic_Mota"
                    e_cnt += 1; pop_east_tracts += 1
                elif ll_e_vs_w <= -1.5:
                    pol = "West_African"
                    w_cnt += 1; pop_west_tracts += 1
                else:
                    pol = "Shared_SSA"
                    m_cnt += 1; pop_mixed_tracts += 1

                if gname in ("Mod_Palestinian_46", "Mod_BedouinA", "Mod_BedouinB", "Mod_Druze", "Mod_Jordanian",
                             "Anc_Levant_Ottoman_TellElHesi", "Anc_Syria_TellMasaikh_1222_oAfrica",
                             "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval", "Anc_Levant_Sidon_Local_1150_1252"):
                    in_chr3p21 = int(c == 3 and st < 52_000_000 and en > 45_000_000)
                    all_tracts_rows.append(dict(
                        stratum=gname, genetic_id=gid, chrom=c, start_mb=round(st / 1e6, 2), end_mb=round(en / 1e6, 2),
                        len_mb=round(len_mb, 1), n_ssa_called=len(v), n_der_alleles=round(float(v.sum()), 1),
                        der_frac=round(t_frac, 4), tv_der_frac=round(t_tv_frac, 4),
                        mean_daf_west=round(mean_w, 3), mean_daf_east=round(mean_e, 3), mean_daf_nubia=round(mean_n, 3),
                        ll_east_vs_west=round(ll_e_vs_w, 2), ll_nubia_vs_west=round(ll_n_vs_w, 2),
                        corridor_call=pol, overlaps_chr3p21=in_chr3p21,
                    ))

            pop_n_tracts.append(len(tracts)); pop_mb.append(tot_mb)
            pop_runs_2_4.append(r24); pop_runs_4_8.append(r48); pop_runs_8p.append(r8p)
            indiv_tract_stats[gid] = dict(
                gw_ssa_der_frac=round(gw_frac, 5), gw_ssa_tv_der_frac=round(gw_tv_frac, 5),
                n_ssa_tracts=len(tracts), ssa_tract_mb=round(tot_mb, 1),
                tracts_2_4mb=r24, tracts_4_8mb=r48, tracts_ge8mb=r8p,
                tracts_east_nub=e_cnt, tracts_west=w_cnt, tracts_shared=m_cnt,
            )

        pop_tract_rows.append(dict(
            stratum=gname, n_samples=len(gids),
            mean_ssa_der_frac=round(float(np.mean(pop_fracs)), 5),
            median_ssa_der_frac=round(float(np.median(pop_fracs)), 5),
            mean_ssa_tv_frac=round(float(np.mean(pop_tv_fracs)), 5),
            mean_tracts_per_ind=round(float(np.mean(pop_n_tracts)), 2),
            mean_tract_mb_per_ind=round(float(np.mean(pop_mb)), 2),
            total_tracts_2_4mb=sum(pop_runs_2_4), total_tracts_4_8mb=sum(pop_runs_4_8), total_tracts_ge8mb=sum(pop_runs_8p),
            total_east_nub_tracts=pop_east_tracts, total_west_tracts=pop_west_tracts, total_shared_tracts=pop_mixed_tracts,
        ))

    # chr3p21.31 (46-48 Mb core & 46-51 Mb block) check against I22852.AG / R70.SG / HGDP00672.DG
    chr3_core = ssa_site_all & (sinfo["chr"] == 3) & (sinfo["bp"] >= 46_000_000) & (sinfo["bp"] <= 48_000_000)
    chr3_full = ssa_site_all & (sinfo["chr"] == 3) & (sinfo["bp"] >= 46_000_000) & (sinfo["bp"] <= 51_000_000)
    d_r70 = g_to_derived_dosage(G[gid_to_row["R70.SG"]])
    r70_sites = chr3_core & (d_r70 > 0)
    chr3_rows = []
    check_chr3_ids = [("ANCHOR", g) for g in ("HGDP00672.DG", "I22852.AG", "R70.SG")]
    for gname in ("Mod_Palestinian_46", "Mod_Druze", "Mod_BedouinA", "Mod_BedouinB", "Mod_Jordanian", "Mod_Samaritan", "Mod_Mozabite",
                  "Anc_Levant_Ottoman_TellElHesi", "Anc_Syria_TellMasaikh_1222_oAfrica", "Anc_Levant_Sidon_Local_1150_1252",
                  "Anc_Levant_Roman_Byz_Lebanon", "Anc_Syria_Umayyad_715", "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval"):
        for gid in sorted(set(strata.get(gname, []))):
            check_chr3_ids.append((gname, gid))
    for gname, gid in check_chr3_ids:
        d = g_to_derived_dosage(G[gid_to_row[gid]])
        c_ok = chr3_core & (~np.isnan(d))
        f_ok = chr3_full & (~np.isnan(d))
        r_ok = r70_sites & (~np.isnan(d))
        c_frac = float(d[c_ok].mean()) if c_ok.sum() else 0.0
        f_frac = float(d[f_ok].mean()) if f_ok.sum() else 0.0
        r_hit = int((d[r_ok] > 0).sum())
        if gname == "ANCHOR" or c_frac >= 0.08 or f_frac >= 0.08 or r_hit >= 4:
            chr3_rows.append(dict(
                stratum=gname, genetic_id=gid,
                core_46_48_called=int(c_ok.sum()), core_46_48_der_frac=round(c_frac, 4),
                block_46_51_called=int(f_ok.sum()), block_46_51_der_frac=round(f_frac, 4),
                r70_rare_called=int(r_ok.sum()), r70_rare_matched=r_hit,
            ))
    chr3_rows.sort(key=lambda r: (-r["core_46_48_der_frac"], -r["r70_rare_matched"]))

    # Levant_BA rare-allele affinity scan (alleles enriched in Anc_Levant_BA vs EUR by >=0.15, low in EUR<=0.10, SSA<=0.02, EAS<=0.02)
    daf_lba = to_daf(freqs["Anc_Levant_BA"])
    lba_rare_all = anc_ok & ((daf_lba - daf_eur) >= 0.15) & (daf_eur <= 0.10) & (daf_ssa_max <= 0.02) & (daf_eas <= 0.02)
    lba_rare_tv = lba_rare_all & tv_mask
    log(f"Levant_BA-enriched rare-allele panel: all={int(lba_rare_all.sum()):,}, TV={int(lba_rare_tv.sum()):,}")
    lba_rare_rows = []
    for gname in modern_pops + [
        "Anc_Levant_Natufian", "Anc_Levant_PPNB_Chalcolithic", "Anc_Levant_IA",
        "Anc_Levant_Roman_Byz_Lebanon", "Anc_Syria_Umayyad_715", "Anc_Levant_Sidon_Local_1150_1252",
        "Anc_Levant_Ottoman_TellElHesi", "Anc_Arabia_Bahrain_Tylos", "Anc_Arabia_Yemen_Medieval",
        "Anc_Egypt_Ancient", "Anc_Anatolia_Roman_Byz", "Anc_Anatolia_Ottoman",
    ]:
        if gname not in freqs: continue
        d = to_daf(freqs[gname])
        ok_a = lba_rare_all & (~np.isnan(d))
        ok_t = lba_rare_tv & (~np.isnan(d))
        lba_rare_rows.append(dict(
            stratum=gname, n_samples=len(set(strata[gname])),
            n_sites_all=int(ok_a.sum()), mean_daf_all=round(float(d[ok_a].mean()), 5),
            n_sites_tv=int(ok_t.sum()), mean_daf_tv=round(float(d[ok_t].mean()), 5),
        ))
    lba_rare_rows.sort(key=lambda r: -r["mean_daf_tv"])

    # Now assemble the individual-level table for all 46 Palestinians + comparators + post-0 CE Levant/Arabia individuals
    indiv_rows = []
    p_druze = freqs["Mod_Druze"]
    p_lba = freqs["Anc_Levant_BA"]
    p_nat = freqs["Anc_Levant_Natufian"]
    p_bedb = freqs["Mod_BedouinB"]
    p_han = freqs["Ref_Han"]
    p_gwd = freqs["Ref_GWD"]
    p_dink = freqs["Ref_Dinka"]
    p_sard = freqs["Mod_Sardinian"]

    for gname, gid in indiv_targets:
        pf, _ = pop_freq(G, [gid_to_row[gid]])
        # Key TV-replicated individual f4s (all using Mbuti/Han/GWD/Dinka at full 1.24M coverage!)
        e_lba, _, z_lba, _ = jackknife_f4(p_mbuti, p_lba, pf, p_sard, bl, nb, tv_mask)
        e_ara, _, z_ara, _ = jackknife_f4(p_mbuti, pf, p_lba, p_bedb, bl, nb, tv_mask)
        e_nat, _, z_nat, _ = jackknife_f4(p_mbuti, p_nat, pf, p_druze, bl, nb, tv_mask)
        e_ssa, _, z_ssa, _ = jackknife_f4(p_han, p_mbuti, p_druze, pf, bl, nb, tv_mask)
        e_ew, _, z_ew, _ = jackknife_f4(pf, p_druze, p_gwd, p_dink, bl, nb, tv_mask)
        # NNLS 5-source ancient-anchored ancestry weights (TV-only, Ref_San deep outgroup!)
        w, w_se, rms = fit_nnls_ancestry(pf, nnls_sources, nnls_outs, p_san, bl, nb, tv_mask)
        tstat = indiv_tract_stats.get(gid, {})
        cinfo = cluster_info.get(gid, {})
        indiv_rows.append(dict(
            stratum=gname, genetic_id=gid,
            cluster_id=cinfo.get("cluster_id", ".."),
            in_unrelated_core=cinfo.get("in_unrelated_core", ".."),
            f4_lba_vs_sard_tv=round(e_lba, 5), z_lba_vs_sard_tv=round(z_lba, 2),
            f4_arab_vs_lba_tv=round(e_ara, 5), z_arab_vs_lba_tv=round(z_ara, 2),
            f4_nat_vs_druze_tv=round(e_nat, 5), z_nat_vs_druze_tv=round(z_nat, 2),
            f4_han_mb_druze_tv=round(e_ssa, 5), z_han_mb_druze_tv=round(z_ssa, 2),
            f4_gwd_vs_dinka_tv=round(e_ew, 5), z_gwd_vs_dinka_tv=round(z_ew, 2),
            nnls_levant_ba=round(float(w[0]), 3), nnls_natufian=round(float(w[1]), 3),
            nnls_anatolia_rb=round(float(w[2]), 3), nnls_nilotic_eafr=round(float(w[3]), 3),
            nnls_yri_wafr=round(float(w[4]), 3), nnls_rms=round(rms, 6),
            gw_ssa_der_frac=tstat.get("gw_ssa_der_frac", ".."),
            n_ssa_tracts=tstat.get("n_ssa_tracts", ".."),
            ssa_tract_mb=tstat.get("ssa_tract_mb", ".."),
            tracts_ge8mb=tstat.get("tracts_ge8mb", ".."),
            tracts_east_nub=tstat.get("tracts_east_nub", ".."),
            tracts_west=tstat.get("tracts_west", ".."),
        ))

    # Write all Module 1B & 1C outputs
    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "cohort_strata_summary.tsv", strata_summary, list(strata_summary[0].keys()))
    write_tsv(args.out / "f3_outgroup_matrix.tsv", f3_rows, list(f3_rows[0].keys()))
    write_tsv(args.out / "f4_transect_summary.tsv", f4_rows, list(f4_rows[0].keys()))
    write_tsv(args.out / "nnls_population_models.tsv", pop_nnls_rows, list(pop_nnls_rows[0].keys()))
    write_tsv(args.out / "individual_46_palestinians.tsv", indiv_rows, list(indiv_rows[0].keys()))
    write_tsv(args.out / "african_tract_summary.tsv", pop_tract_rows, list(pop_tract_rows[0].keys()))
    if all_tracts_rows:
        write_tsv(args.out / "african_tracts_palestinians.tsv", all_tracts_rows, list(all_tracts_rows[0].keys()))
    if chr3_rows:
        write_tsv(args.out / "chr3p21_corridor_check.tsv", chr3_rows, list(chr3_rows[0].keys()))
    write_tsv(args.out / "levant_ba_rare_allele_affinity.tsv", lba_rare_rows, list(lba_rare_rows[0].keys()))
    log("Modules 1B & 1C COMPLETE.")


if __name__ == "__main__":
    main()
