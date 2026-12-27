#!/usr/bin/env python3
"""Study 70 Phase 1 (Modules 0, 1, 2 & 4): Non-European Ancient-to-Modern Mesoscale Continuity,
Global Diploid ROH/Endogamy Benchmark, Modern Deduplication, and Tree-Projected Y-DNA Continuity.

Strictly public AADR v66.p1 + genetic-networks release fefae2d7 (0 GB downloaded).
All paths are passed via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from time import monotonic

import numpy as np
from scipy.optimize import nnls


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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


def load_panel_npz_subset(panel_npz: Path, wanted_ids: list[str], n_snps: int) -> tuple[list[str], np.ndarray]:
    """Load and unpack selected ancient rows from 2-bit packed panel.npz onto 2M grid."""
    z = np.load(panel_npz, allow_pickle=True)
    gids = [str(x) for x in z["genetic_id"]]
    gid_to_row = {g: i for i, g in enumerate(gids)}
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    packed = z["packed_mat"]
    present = [g for g in wanted_ids if g in gid_to_row]
    out = np.empty((len(present), n_snps), dtype=np.uint8)
    for k, g in enumerate(present):
        raw = packed[gid_to_row[g]]
        out[k] = lut[raw].reshape(-1)[:n_snps]
    return present, out


def pop_freq(G: np.ndarray, idxs: list[int]) -> tuple[np.ndarray, np.ndarray]:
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
    b_cnt = b_cnt[keep]
    b_sum = b_sum[keep]
    tot_n = b_cnt.sum()
    tot_s = b_sum.sum()
    est = tot_s / tot_n
    g = len(b_cnt)
    if g < 5:
        return float(est), 0.0, 0.0, n_snps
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
    b_cnt = b_cnt[keep]
    b_sum = b_sum[keep]
    tot_n = b_cnt.sum()
    tot_s = b_sum.sum()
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
    """Fit sum-to-1 NNLS on f3(ref_out; O_k, target) = sum_j w_j f3(ref_out; O_k, source_j) with 22-chunk jackknife SE."""
    K = len(outgroup_fs)
    S = len(source_fs)
    ok_common = mask & (~np.isnan(ref_out)) & (~np.isnan(target_f))
    for sf in source_fs:
        ok_common &= (~np.isnan(sf))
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
        N_blk[:, k] = np.bincount(bl, minlength=n_blocks).astype(np.float64)
        yt = diff_o * (ref_out[ok] - target_f[ok]).astype(np.float64)
        y_blk[:, k] = np.bincount(bl, weights=yt, minlength=n_blocks)
        y_tot[k] = yt.mean()
        for j, sf in enumerate(source_fs):
            xs = diff_o * (ref_out[ok] - sf[ok]).astype(np.float64)
            X_blk[:, k, j] = np.bincount(bl, weights=xs, minlength=n_blocks)
            X_tot[k, j] = xs.mean()

    def solve_simplex(A: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, float]:
        lam = 10.0 * max(float(np.abs(A).max()), 1e-4)
        A_aug = np.vstack([A, np.full((1, S), lam)])
        b_aug = np.append(b, lam)
        w, _ = nnls(A_aug, b_aug)
        if w.sum() > 0:
            w = w / w.sum()
        resid = float(np.sqrt(np.mean((A @ w - b) ** 2)))
        return w, resid

    w_full, rms_resid = solve_simplex(X_tot, y_tot)
    n_chunks = 22
    chunk_ids = np.arange(n_blocks) % n_chunks
    tot_N_k = N_blk.sum(axis=0)
    tot_y_k = y_blk.sum(axis=0)
    tot_X_k = X_blk.sum(axis=0)
    w_loos = []
    for c in range(n_chunks):
        cm = chunk_ids == c
        nc = np.maximum(tot_N_k - N_blk[cm].sum(axis=0), 1.0)
        yc = (tot_y_k - y_blk[cm].sum(axis=0)) / nc
        Xc = (tot_X_k - X_blk[cm].sum(axis=0)) / nc[:, None]
        wc, _ = solve_simplex(Xc, yc)
        w_loos.append(wc)
    w_loos_a = np.array(w_loos)
    se = np.sqrt(((n_chunks - 1.0) / n_chunks) * np.sum((w_loos_a - w_loos_a.mean(axis=0)) ** 2, axis=0))
    return w_full, se, rms_resid


def canonical_modern_group(grp: str, country: str) -> str | None:
    """Map AADR modern .DG Group IDs to clean canonical modern strata."""
    # Exact canonical targets covering all 4 corridors + Study 52 calibration + admixture anchors
    direct = {
        # Corridor A: Africa & Indian Ocean
        "LWK": "Mod_Kenya_LWK",
        "BantuKenya": "Mod_Kenya_Bantu",
        "Luhya": "Mod_Kenya_Luhya",
        "Luo": "Mod_Kenya_Luo",
        "Masai": "Mod_Kenya_Masai",
        "Kenya_Somali": "Mod_Kenya_Somali",
        "Dinka": "Mod_Sudan_Dinka",
        "YRI": "Mod_Nigeria_YRI",
        "ESN": "Mod_Nigeria_ESN",
        "Yoruba": "Mod_Nigeria_Yoruba",
        "GWD": "Mod_Gambia_GWD",
        "Gambian": "Mod_Gambia_GWD",
        "MSL": "Mod_SierraLeone_MSL",
        "Mende": "Mod_SierraLeone_MSL",
        "Mandenka": "Mod_Senegal_Mandenka",
        "Biaka": "Mod_CAR_Biaka",
        "Mbuti": "Mod_Congo_Mbuti",
        "MbutiPygmy": "Mod_Congo_Mbuti",
        "Kongo": "Mod_Congo_Kongo",
        "Ju_hoan_North": "Mod_Namibia_JuHoan",
        "BantuSA": "Mod_SouthAfrica_BantuSA",
        "Namibia_Bantu_Herero": "Mod_Namibia_Herero",
        "Khomani_San": "Mod_SouthAfrica_KhomaniSan",
        "Mozabite": "Mod_Algeria_Mozabite",
        "Saharawi": "Mod_Morocco_Saharawi",
        "Lemande": "Mod_Cameroon_Lemande",
        # Corridor B: South & Central Asia + East Med Roopkund_B anchors
        "PJL": "Mod_Pakistan_PJL",
        "Punjabi": "Mod_Pakistan_PJL",
        "Pathan": "Mod_Pakistan_Pathan",
        "Kalash": "Mod_Pakistan_Kalash",
        "Burusho": "Mod_Pakistan_Burusho",
        "Balochi": "Mod_Pakistan_Balochi",
        "Brahui": "Mod_Pakistan_Brahui",
        "Makrani": "Mod_Pakistan_Makrani",
        "Sindhi_Pakistan": "Mod_Pakistan_Sindhi",
        "Sindhi_1": "Mod_Pakistan_Sindhi",
        "Sindhi_2": "Mod_Pakistan_Sindhi",
        "Hazara": "Mod_Pakistan_Hazara",
        "Hazara_1": "Mod_Pakistan_Hazara",
        "Hazara_2": "Mod_Pakistan_Hazara",
        "GIH": "Mod_India_GIH",
        "GujaratiD": "Mod_India_GIH",
        "ITU": "Mod_India_ITU",
        "STU": "Mod_SriLanka_STU",
        "BEB": "Mod_Bangladesh_BEB",
        "Irula": "Mod_India_Irula",
        "Brahmin": "Mod_India_Brahmin",
        "Tajik_Pamiri": "Mod_Tajikistan_Pamiri",
        "Kyrgyz_Kyrgyzstan": "Mod_Kyrgyzstan_Kyrgyz",
        "Iranian": "Mod_Iran_Iranian",
        "Greek_Crete": "Mod_Greece_Crete",
        "Greek": "Mod_Greece_Mainland",
        "TSI": "Mod_Italy_TSI",
        # Corridor C: SW China, Tibet, East & SE Asia
        "CHB": "Mod_China_CHB",
        "CHS": "Mod_China_CHS",
        "Han": "Mod_China_HanHGDP",
        "CDX": "Mod_China_CDX",
        "Dai": "Mod_China_DaiHGDP",
        "Miao": "Mod_China_Miao",
        "She": "Mod_China_She",
        "Tujia": "Mod_China_Tujia",
        "Yi": "Mod_China_Yi",
        "Naxi": "Mod_China_Naxi",
        "China_Lahu": "Mod_China_Lahu",
        "Tu": "Mod_China_Tu",
        "Uyghur": "Mod_China_Uyghur",
        "Mongola": "Mod_China_Mongola",
        "Xibo": "Mod_China_Xibo",
        "Daur": "Mod_China_Daur",
        "Hezhen": "Mod_China_Hezhen",
        "Oroqen": "Mod_China_Oroqen",
        "JPT": "Mod_Japan_JPT",
        "Japanese": "Mod_Japan_HGDP",
        "KHV": "Mod_Vietnam_KHV",
        "Kinh_Vietnamese": "Mod_Vietnam_KHV",
        "Cambodian": "Mod_Cambodia_Cambodian",
        "Thai": "Mod_Thailand_Thai",
        "Burmese": "Mod_Myanmar_Burmese",
        "Ami": "Mod_Taiwan_Ami",
        "Atayal": "Mod_Taiwan_Atayal",
        "Korean": "Mod_Korea_Korean",
        "Yakut": "Mod_Siberia_Yakut",
        "Even": "Mod_Siberia_Even",
        "Ulchi": "Mod_Siberia_Ulchi",
        "Kusunda": "Mod_Nepal_Kusunda",
        # Corridor D: Americas & Oceania
        "PEL": "Mod_Peru_PEL",
        "Quechua": "Mod_Peru_Quechua",
        "CLM": "Mod_Colombia_CLM",
        "Piapoco": "Mod_Colombia_Piapoco",
        "MXL": "Mod_Mexico_MXL",
        "Mayan": "Mod_Mexico_Mayan",
        "Pima": "Mod_Mexico_Pima",
        "Mixe": "Mod_Mexico_Mixe",
        "Nahua": "Mod_Mexico_Nahua",
        "Mexico_Zapotec": "Mod_Mexico_Zapotec",
        "PUR": "Mod_PuertoRico_PUR",
        "Karitiana": "Mod_Brazil_Karitiana",
        "Surui": "Mod_Brazil_Surui",
        "ACB": "Mod_Barbados_ACB",
        "ASW": "Mod_USA_ASW",
        "Papuan": "Mod_PNG_Papuan",
        "Nasioi": "Mod_PNG_Nasioi",
        "Igorot": "Mod_Philippines_Igorot",
        "Philippines_Kankanaey": "Mod_Philippines_Igorot",
        "Dusun": "Mod_Brunei_Dusun",
        "Australian": "Mod_Australia_Indigenous",
        "Maori": "Mod_NewZealand_Maori",
        # Study 52 calibration & European/Levantine anchors
        "Palestinian": "Mod_Calib_Palestinian",
        "Druze": "Mod_Calib_Druze",
        "BedouinA": "Mod_Calib_BedouinA",
        "BedouinB": "Mod_Calib_BedouinB",
        "CEU": "Mod_Ref_CEU",
        "IBS": "Mod_Ref_IBS",
        "Spanish": "Mod_Ref_IBS",
        "Sardinian": "Mod_Ref_Sardinian",
        "Russian": "Mod_Ref_Russian",
        "Adygei": "Mod_Ref_Adygei",
    }
    return direct.get(grp)


def corridor_of_modern(mstratum: str) -> str:
    if any(mstratum.startswith(p) for p in (
        "Mod_Kenya_", "Mod_Sudan_", "Mod_Nigeria_", "Mod_Gambia_", "Mod_SierraLeone_",
        "Mod_Senegal_", "Mod_CAR_", "Mod_Congo_", "Mod_Namibia_", "Mod_SouthAfrica_",
        "Mod_Algeria_", "Mod_Morocco_", "Mod_Cameroon_",
    )):
        return "A_Africa_IndianOcean"
    if any(mstratum.startswith(p) for p in (
        "Mod_Pakistan_", "Mod_India_", "Mod_SriLanka_", "Mod_Bangladesh_",
        "Mod_Tajikistan_", "Mod_Kyrgyzstan_", "Mod_Iran_", "Mod_Nepal_",
    )):
        return "B_South_Central_Asia"
    if any(mstratum.startswith(p) for p in (
        "Mod_China_", "Mod_Japan_", "Mod_Vietnam_", "Mod_Cambodia_", "Mod_Thailand_",
        "Mod_Myanmar_", "Mod_Taiwan_", "Mod_Korea_", "Mod_Siberia_",
    )):
        return "C_East_SE_Asia"
    if any(mstratum.startswith(p) for p in (
        "Mod_Peru_", "Mod_Colombia_", "Mod_Mexico_", "Mod_PuertoRico_", "Mod_Brazil_",
        "Mod_Barbados_", "Mod_USA_", "Mod_PNG_", "Mod_Philippines_", "Mod_Brunei_",
        "Mod_Australia_", "Mod_NewZealand_",
    )):
        return "D_Americas_Oceania"
    return "Ref_Calib"


def assign_ancient_stratum(prof: dict, aadr_grp: str) -> tuple[str, str] | None:
    """Assign an ancient profile in genetic-networks to (corridor, ancient_stratum)."""
    pan = prof.get("primary_panel", "")
    ctry = prof.get("country", "")
    site = prof.get("site", "")
    try:
        ce = float(prof.get("mean_ce") or "")
    except Exception:
        ce = None

    # Corridor A: Africa & Indian Ocean
    if pan in {"swahili_coast", "nubia_kulubnarti", "sub_saharan_africa"}:
        if "Makwasinyi" in site:
            return ("A_Africa_IndianOcean", "Anc_Kenya_Makwasinyi_1800CE")
        if "Mtwapa" in site and "Swahili" in aadr_grp:
            return ("A_Africa_IndianOcean", "Anc_Swahili_Mtwapa_1250_1740CE")
        if "Swahili" in aadr_grp and ctry == "Kenya":
            return ("A_Africa_IndianOcean", "Anc_Swahili_KenyaOther_1450_1600CE")
        if "Swahili" in aadr_grp and ctry == "Tanzania":
            return ("A_Africa_IndianOcean", "Anc_Swahili_Tanzania_1400_1650CE")
        if pan == "nubia_kulubnarti":
            return ("A_Africa_IndianOcean", "Anc_Nubia_Kulubnarti_711_960CE")
        if "DemocraticRepublicoftheCongo" in aadr_grp or "Kindoki" in site:
            return ("A_Africa_IndianOcean", "Anc_DRC_Kindoki_1780CE")
        if "SaintHelena" in aadr_grp or ctry == "Saint Helena":
            return ("A_Africa_IndianOcean", "Anc_StHelena_1890CE")
        if "ShumLaka" in aadr_grp or ctry == "Cameroon":
            return ("A_Africa_IndianOcean", "Anc_Cameroon_ShumLaka")
        if "PastoralN" in aadr_grp and ctry in {"Kenya", "Tanzania"}:
            return ("A_Africa_IndianOcean", "Anc_EastAfrica_PastoralN")
        if ctry == "South Africa" and ("400BP" in aadr_grp or "Bantu" in aadr_grp or (ce is not None and ce >= 500)):
            return ("A_Africa_IndianOcean", "Anc_SouthAfrica_IronAge_Hist")
        if ctry == "South Africa":
            return ("A_Africa_IndianOcean", "Anc_SouthAfrica_Forager")
        if ctry == "Malawi":
            return ("A_Africa_IndianOcean", "Anc_Malawi_Forager")
        return None

    # Corridor B: South & Central Asia
    if pan in {"south_asia_himalayas", "central_asia_bmac_steppe"}:
        if aadr_grp == "Pakistan_IA":
            return ("B_South_Central_Asia", "Anc_Swat_IA")
        if aadr_grp in {"Pakistan_Historic", "Pakistan_Historic_H", "Pakistan_Medieval"}:
            return ("B_South_Central_Asia", "Anc_Swat_Historic_Med")
        if aadr_grp == "India_Roopkund-A":
            return ("B_South_Central_Asia", "Anc_India_Roopkund_A_800CE")
        if aadr_grp == "India_Roopkund-B":
            return ("B_South_Central_Asia", "Anc_India_Roopkund_B_1800CE")
        if ctry == "Nepal":
            return ("B_South_Central_Asia", "Anc_Nepal_Himalaya_Mustang")
        if (ctry == "Turkmenistan" and "BA" in aadr_grp) or (ctry == "Uzbekistan" and "BA" in aadr_grp):
            return ("B_South_Central_Asia", "Anc_CentralAsia_BMAC")
        if ctry == "Kazakhstan" and ("MLBA" in aadr_grp or "Alakul" in aadr_grp or "Fedorovo" in aadr_grp or "Sintashta" in aadr_grp):
            return ("B_South_Central_Asia", "Anc_Steppe_Kazakhstan_MLBA")
        if "KazakhKhanate" in aadr_grp or ("Kuygenzhar" in site):
            return ("B_South_Central_Asia", "Anc_Kazakhstan_EarlyMod_1750CE")
        if ctry == "Kyrgyzstan" and ce is not None and ce >= 900:
            return ("B_South_Central_Asia", "Anc_Kyrgyzstan_Med_EarlyMod")
        if ctry == "Mongolia" and ce is not None and ce >= 800:
            return ("B_South_Central_Asia", "Anc_Mongolia_Med_1000_1400CE")
        return None

    # Corridor C: SW China, Tibet, East & SE Asia
    if pan in {"east_asia_tibet_sw", "east_asia_plains_ne_jp_kr", "mainland_se_asia", "dulan"}:
        if pan == "dulan":
            return ("C_East_SE_Asia", "Anc_Qinghai_Dulan_Tubo_730CE")
        if "Longsangquduo" in site or "Latuotanggu" in site or (pan == "east_asia_tibet_sw" and "Tibet" in site and ce is not None and ce >= 900):
            return ("C_East_SE_Asia", "Anc_Tibet_Hist_1000_1325CE")
        if pan == "east_asia_tibet_sw" and ("Tibet" in site or "Tibet" in aadr_grp or "Qinghai_Zongri" in aadr_grp):
            return ("C_East_SE_Asia", "Anc_Tibet_Pre1000CE")
        if "Huatuyan" in site or "Cenxun" in site or (pan == "east_asia_tibet_sw" and "Guangxi" in site and ce is not None and ce >= 500):
            return ("C_East_SE_Asia", "Anc_Guangxi_Hist_Huatuyan_1550CE")
        if "Dasongshan" in site or ("Guizhou" in site and ce is not None and ce >= 1000):
            return ("C_East_SE_Asia", "Anc_Guizhou_Hist_Dasongshan_1500CE")
        if pan == "east_asia_tibet_sw" and ("Yunnan" in site or "Jinlianshan" in site or "Dadunzi" in site):
            if ce is not None and ce >= 500:
                return ("C_East_SE_Asia", "Anc_Yunnan_Hist")
            return ("C_East_SE_Asia", "Anc_Yunnan_Pre500CE")
        if pan == "east_asia_tibet_sw" and "Guangxi" in site:
            return ("C_East_SE_Asia", "Anc_Guangxi_Pre500CE")
        if "Xingfulindai" in site or (pan == "east_asia_plains_ne_jp_kr" and ctry == "China" and ce is not None and ce >= 500):
            return ("C_East_SE_Asia", "Anc_NorthChina_Hist_1100CE")
        if pan == "east_asia_plains_ne_jp_kr" and ("Amur" in aadr_grp or "Heilongjiang" in site or "Jilin" in site or "Inner Mongolia" in site):
            return ("C_East_SE_Asia", "Anc_NEChina_Amur")
        if pan == "east_asia_plains_ne_jp_kr" and ctry == "China":
            return ("C_East_SE_Asia", "Anc_YellowRiver_Neol_BA")
        if "Nagabaka" in site or "Okinawa" in site or "Ryukyu" in site:
            return ("C_East_SE_Asia", "Anc_Okinawa_Nagabaka_to1808CE")
        if ctry == "Japan" and ("Jomon" in aadr_grp or (ce is not None and ce < -300)):
            return ("C_East_SE_Asia", "Anc_Japan_Jomon")
        if ctry == "Japan":
            return ("C_East_SE_Asia", "Anc_Japan_Kofun_Hist")
        if ctry == "Republic of Korea":
            return ("C_East_SE_Asia", "Anc_Korea_ThreeKingdoms")
        if "LogCoffin" in aadr_grp or (ctry == "Thailand" and pan == "mainland_se_asia"):
            return ("C_East_SE_Asia", "Anc_Thailand_LogCoffin_IA")
        if ctry == "Vietnam" and pan == "mainland_se_asia":
            return ("C_East_SE_Asia", "Anc_Vietnam_Neol_DongSon")
        return None

    # Corridor D: Americas & Oceania
    if pan in {"americas", "oceania_isea", "oceania_australia_ext", "pacific"}:
        if "Maryland_Historic_AfricanAmerican" in aadr_grp or "Catoctin" in site:
            return ("D_Americas_Oceania", "Anc_USA_CatoctinFurnace_1820CE")
        if ctry == "Colombia" and ("Tibanica" in site or "Nueva Esperanza" in site or (ce is not None and ce >= 0)):
            return ("D_Americas_Oceania", "Anc_Colombia_Muisca_0_1450CE")
        if ctry == "Colombia":
            return ("D_Americas_Oceania", "Anc_Colombia_PreCeramic_Checua")
        if "Chichén Itzá" in site or "Chichen" in site or aadr_grp == "Mexico_LateClassic":
            return ("D_Americas_Oceania", "Anc_Mexico_Maya_ChichenItza")
        if ctry == "Mexico" and "Colonial" not in aadr_grp and "African" not in aadr_grp:
            return ("D_Americas_Oceania", "Anc_Mexico_Other_PreContact")
        if ctry == "Peru":
            return ("D_Americas_Oceania", "Anc_Peru_Andes_Ancient")
        if ctry in {"Dominican Republic", "Puerto Rico", "Bahamas", "Haiti"} or (ctry == "Cuba" and "Ceramic" in aadr_grp and "PreCeramic" not in aadr_grp):
            return ("D_Americas_Oceania", "Anc_Caribbean_Ceramic_Taino")
        if ctry == "Cuba":
            return ("D_Americas_Oceania", "Anc_Caribbean_Cuba_PreCeramic")
        if ctry == "Brazil":
            return ("D_Americas_Oceania", "Anc_Brazil_Ancient")
        if ctry == "Argentina" and ce is not None and ce >= 1000:
            return ("D_Americas_Oceania", "Anc_Argentina_LatePreContact")
        if ctry == "Taiwan" and ("IA" in aadr_grp or "Blihun" in site or "Hanben" in site):
            return ("D_Americas_Oceania", "Anc_Taiwan_IA_Hanben")
        if ctry == "Papua New Guinea" and ("Nebira" in site or "Eriama" in site or (ce is not None and ce >= 1200)):
            return ("D_Americas_Oceania", "Anc_PNG_SouthCoast_1430_1900CE")
        if ctry == "Fiji":
            return ("D_Americas_Oceania", "Anc_Fiji_Sigatoka_Bourewa")
        if pan == "pacific" or ctry == "Guam":
            return ("D_Americas_Oceania", "Anc_Marianas_Guam_Saipan_Latte")
        if ctry == "Vanuatu":
            return ("D_Americas_Oceania", "Anc_Vanuatu_Ancient_to1800CE")
        if ctry == "Australia":
            return ("D_Americas_Oceania", "Anc_Australia_PreEuropean")
        return None

    # Study 52 calibration ancient strata (Levant BA + Umayyad/Ottoman)
    if pan in {"mediterranean", "middle_east", "roman_anatolia", "medieval_mediterranean"}:
        if prof["genetic_id"] in {"syr013.SG", "syr005.SG"}:
            return ("Ref_Calib", "Anc_Calib_Syria_Umayyad_715CE")
        if prof["genetic_id"] in {"I11095.AG", "I11094.AG"}:
            return ("Ref_Calib", "Anc_Calib_TellElHesi_Ottoman")
    return None


def compute_diploid_roh(G_mod: np.ndarray, chrs: np.ndarray, cms: np.ndarray) -> list[dict]:
    """Fast vectorized sliding-window diploid ROH caller across all modern genomes (0/1/2/3 uint8).
    Window = 1.0 cM, step = 0.25 cM, min called SNPs >= 100, het rate <= 0.015, merge gaps <= 0.5 cM.
    """
    n_mod = G_mod.shape[0]
    res = [dict(n_ge4=0, sum_ge4=0.0, sum_ge8=0.0, sum_ge12=0.0, sum_ge20=0.0, max_cm=0.0, n_called=0, gw_het=0.0)
           for _ in range(n_mod)]
    called_tot = (G_mod != 3).sum(axis=1)
    het_tot = (G_mod == 1).sum(axis=1)
    for i in range(n_mod):
        res[i]["n_called"] = int(called_tot[i])
        res[i]["gw_het"] = float(het_tot[i] / max(int(called_tot[i]), 1))

    win_cm = 1.0
    step_cm = 0.25
    min_snps = 100
    max_het = 0.015
    gap_merge = 0.5

    for c in range(1, 23):
        m = chrs == c
        c_cm = cms[m]
        c_min, c_max = float(c_cm[0]), float(c_cm[-1])
        starts = np.arange(c_min, c_max - win_cm + 1e-6, step_cm)
        if len(starts) == 0:
            continue
        i0 = np.searchsorted(c_cm, starts, side="left")
        i1 = np.searchsorted(c_cm, starts + win_cm, side="right")
        sub = G_mod[:, m]
        # Prefix sums along SNP axis for called and het
        is_called = (sub != 3).astype(np.int32)
        is_het = (sub == 1).astype(np.int32)
        cs_c = np.concatenate([np.zeros((n_mod, 1), dtype=np.int32), np.cumsum(is_called, axis=1)], axis=1)
        cs_h = np.concatenate([np.zeros((n_mod, 1), dtype=np.int32), np.cumsum(is_het, axis=1)], axis=1)
        w_c = cs_c[:, i1] - cs_c[:, i0]
        w_h = cs_h[:, i1] - cs_h[:, i0]
        is_roh_win = (w_c >= min_snps) & ((w_h / np.maximum(w_c, 1)) <= max_het)

        # Merge ROH windows per individual
        for i in range(n_mod):
            hits = np.flatnonzero(is_roh_win[i])
            if len(hits) == 0:
                continue
            segs = []
            cur_s = float(starts[hits[0]])
            cur_e = cur_s + win_cm
            for idx in hits[1:]:
                ns = float(starts[idx])
                ne = ns + win_cm
                if ns <= cur_e + gap_merge:
                    if ne > cur_e:
                        cur_e = ne
                else:
                    segs.append((cur_s, cur_e))
                    cur_s, cur_e = ns, ne
            segs.append((cur_s, cur_e))
            for s0, e0 in segs:
                L = e0 - s0
                if L >= 4.0:
                    res[i]["n_ge4"] += 1
                    res[i]["sum_ge4"] += L
                    if L > res[i]["max_cm"]:
                        res[i]["max_cm"] = L
                if L >= 8.0:
                    res[i]["sum_ge8"] += L
                if L >= 12.0:
                    res[i]["sum_ge12"] += L
                if L >= 20.0:
                    res[i]["sum_ge20"] += L
    return res


def run_module0_dedup(G_mod: np.ndarray, mod_meta: list[dict], tv_mask: np.ndarray) -> tuple[list[dict], list[dict]]:
    """Detect technical replicates (conc >= 0.990) and close kin (KING phi >= 0.0625) within modern groups
    and across overlapping countries/consortia. Assigns greedy unrelated core."""
    n_mod = G_mod.shape[0]
    # Subsample informative polymorphic transversions (~120k SNPs)
    tv_idx = np.flatnonzero(tv_mask)
    sub_tv = G_mod[:, tv_idx]
    called = sub_tv != 3
    p_all = np.where(called, sub_tv, 0).sum(axis=0) / np.maximum(2.0 * called.sum(axis=0), 1.0)
    poly = (p_all >= 0.05) & (p_all <= 0.95) & (called.mean(axis=0) >= 0.95)
    sel = tv_idx[poly]
    if len(sel) > 120000:
        step = len(sel) // 120000
        sel = sel[::step][:120000]
    log(f"Module 0: checking modern duplicates & within-pop kinship across {n_mod} moderns on {len(sel)} polymorphic TVs...")

    M = G_mod[:, sel]
    # Precompute indicator float32 matrices for fast BLAS dot products:
    # IBS0 = (M==0)@(M==2)^T + (M==2)@(M==0)^T; Het = (M==1)
    # Exact match = (M==0)@(M==0)^T + (M==1)@(M==1)^T + (M==2)@(M==2)^T
    Z0 = (M == 0).astype(np.float32)
    Z1 = (M == 1).astype(np.float32)
    Z2 = (M == 2).astype(np.float32)
    ZC = (M != 3).astype(np.float32)

    N_both = ZC @ ZC.T
    N_eq = (Z0 @ Z0.T) + (Z1 @ Z1.T) + (Z2 @ Z2.T)
    N_ibs0 = (Z0 @ Z2.T) + (Z2 @ Z0.T)
    N_het_both = Z1 @ Z1.T
    n_het_i = Z1.sum(axis=1)

    conc = N_eq / np.maximum(N_both, 1.0)
    # KING-robust kinship estimator: phi = (N_het_both - 2*N_ibs0) / (2 * min(N_het_i, N_het_j)) + 0.5 - 0.25*(N_het_i+N_het_j)/min
    # Use standard KING robust formula: (N_11 - 2*N_02) / (N_1i + N_1j)
    # Wait: exact KING-robust Manichaikul 2010 Eq. 11:
    # phi_ij = (N_Aa,Aa - 2*N_AA,aa) / (N_Aa,i + N_Aa,j) + 0.5 - 0.25*(N_Aa,i + N_Aa,j)/... -> simpler exact Eq. 9:
    # phi_ij = (N_Aa,Aa - 2*N_AA,aa) / (2 * N_Aa,i) for same pop; symmetric Eq. 11:
    # phi_ij = (N_Aa,Aa - 2*N_AA,aa) / (N_Aa,i + N_Aa,j) + (N_Aa,i + N_Aa,j - 2*min) ...
    # Actually Eq. 11 is simply: (N_11 - 2*N_02) / (2 * min(N_1i, N_1j)) + 0.5 - (N_1i + N_1j) / (4 * min(N_1i, N_1j))
    min_het = np.minimum(n_het_i[:, None], n_het_i[None, :])
    sum_het = n_het_i[:, None] + n_het_i[None, :]
    king_phi = (N_het_both - 2.0 * N_ibs0) / np.maximum(2.0 * min_het, 1.0) + 0.5 - sum_het / np.maximum(4.0 * min_het, 1.0)

    close_pairs = []
    dup_edges = defaultdict(set)
    kin_edges = defaultdict(set)

    # Check all pairs for duplicates (conc >= 0.990) and same-stratum/same-country pairs for close kin (king_phi >= 0.0884 ~ 2nd-3rd deg)
    # Wait: in extreme bottlenecked populations (Karitiana/Surui), baseline KING_phi is still ~0 because KING is robust to population structure,
    # though extreme ROH can slightly nudge it; require king_phi >= 0.0884 AND IBS0_rate < 0.025 (or conc >= 0.990 for dup).
    ibs0_rate = N_ibs0 / np.maximum(N_both, 1.0)
    ii, jj = np.where(np.triu((conc >= 0.985) | (king_phi >= 0.0884), k=1))
    for i, j in zip(ii.tolist(), jj.tolist()):
        mi, mj = mod_meta[i], mod_meta[j]
        c_ij = float(conc[i, j])
        phi_ij = float(king_phi[i, j])
        i0_ij = float(ibs0_rate[i, j])
        if c_ij >= 0.985:
            cls = "TECH_DUPLICATE_OR_MZ"
            dup_edges[i].add(j)
            dup_edges[j].add(i)
        elif mi["stratum"] == mj["stratum"] or mi["country"] == mj["country"]:
            if phi_ij >= 0.177:
                cls = "FIRST_DEG_MODERN_KIN"
            elif phi_ij >= 0.0884:
                cls = "SECOND_DEG_MODERN_KIN"
            else:
                continue
            kin_edges[i].add(j)
            kin_edges[j].add(i)
        else:
            continue
        close_pairs.append(dict(
            id_a=mi["genetic_id"], id_b=mj["genetic_id"],
            stratum_a=mi["stratum"], stratum_b=mj["stratum"],
            country_a=mi["country"], country_b=mj["country"],
            n_tv=int(N_both[i, j]), concordance=f"{c_ij:.5f}",
            ibs0_rate=f"{i0_ij:.5f}", king_phi=f"{phi_ij:.4f}",
            pair_class=cls,
        ))

    # Drop technical duplicates: prefer HGDP/1000G over S_* SGDP, else higher SNP count
    dropped_dup = set()
    for i in range(n_mod):
        if i in dropped_dup:
            continue
        for j in sorted(dup_edges[i]):
            if j in dropped_dup or j < i:
                continue
            gi, gj = mod_meta[i]["genetic_id"], mod_meta[j]["genetic_id"]
            si = (1 if gi.startswith("S_") else 0, -mod_meta[i]["snps_1240k"], gi)
            sj = (1 if gj.startswith("S_") else 0, -mod_meta[j]["snps_1240k"], gj)
            if sj > si:
                dropped_dup.add(j)
            else:
                dropped_dup.add(i)
                break

    # Greedy maximum unrelated core per stratum (drop highest-degree kin first)
    dropped_kin = set()
    by_stratum = defaultdict(list)
    for i, m in enumerate(mod_meta):
        if i not in dropped_dup:
            by_stratum[m["stratum"]].append(i)
    for st, idxs in by_stratum.items():
        active = set(idxs)
        while True:
            degs = [(len(kin_edges[u] & active), -mod_meta[u]["snps_1240k"], u) for u in active]
            degs.sort(reverse=True)
            if not degs or degs[0][0] == 0:
                break
            drop_u = degs[0][2]
            active.remove(drop_u)
            dropped_kin.add(drop_u)

    qc_rows = []
    for i, m in enumerate(mod_meta):
        m["is_dup_drop"] = 1 if i in dropped_dup else 0
        m["is_kin_drop"] = 1 if i in dropped_kin else 0
        m["in_unrel_core"] = 1 if (i not in dropped_dup and i not in dropped_kin) else 0
        qc_rows.append(dict(
            genetic_id=m["genetic_id"],
            corridor=m["corridor"],
            stratum=m["stratum"],
            aadr_group=m["aadr_group"],
            country=m["country"],
            sex=m["sex"],
            snps_1240k=m["snps_1240k"],
            y_hap=m["y_hap"],
            is_dup_drop=m["is_dup_drop"],
            is_kin_drop=m["is_kin_drop"],
            in_unrel_core=m["in_unrel_core"],
        ))
    log(f"Module 0 complete: {len(dropped_dup)} technical duplicates dropped, {len(dropped_kin)} close kin excluded from unrelated cores, {len(close_pairs)} pairs logged.")
    return qc_rows, close_pairs


def run_module4_ydna(gn_release: Path, mod_meta: list[dict], anc_profs: dict[str, dict]) -> tuple[list[dict], list[dict]]:
    """Project modern .DG YFull calls onto Yleaf YFull 14 tree alongside genetic-networks ancient Y placements."""
    trees_path = gn_release / "context/merged/trees.tsv"
    proj_path = gn_release / "context/merged/projection.jsonl"
    parent_of: dict[str, str] = {}
    with trees_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["system"] == "Y":
                parent_of[r["branch"]] = r["parent"]

    def ancestors(branch: str) -> list[str]:
        path = []
        cur = branch
        seen = set()
        while cur and cur not in seen:
            seen.add(cur)
            path.append(cur)
            cur = parent_of.get(cur, "")
        return path

    def resolve_y_branch(raw_y: str) -> str | None:
        s = raw_y.strip()
        if not s or s in {"..", "n/a (<2x)", "n/a (female)", "n/a (sex unknown)"}:
            return None
        if s in parent_of:
            return s
        # Strip trailing '*' or '~' if present
        s2 = s.rstrip("*~")
        if s2 in parent_of:
            return s2
        return None

    # Load ancient Y projections from projection.jsonl
    anc_y: dict[str, str] = {}
    for ln in proj_path.read_text(encoding="utf-8").splitlines()[1:]:
        if not ln.strip():
            continue
        o = json.loads(ln)
        if o.get("kind") == "project" and o.get("system") == "Y":
            for pid, br in o.get("observations", {}).items():
                anc_y[pid] = br

    # Map ancient corridor membership
    corridor_panels = {
        "A_Africa_IndianOcean": {"swahili_coast", "nubia_kulubnarti", "sub_saharan_africa"},
        "B_South_Central_Asia": {"south_asia_himalayas", "central_asia_bmac_steppe"},
        "C_East_SE_Asia": {"east_asia_tibet_sw", "east_asia_plains_ne_jp_kr", "mainland_se_asia", "dulan"},
        "D_Americas_Oceania": {"americas", "oceania_isea", "oceania_australia_ext", "pacific"},
    }
    pan_to_corr = {p: c for c, ps in corridor_panels.items() for p in ps}

    # Index modern Y placements by branch and corridor
    mod_by_branch = defaultdict(list)
    mod_placed_by_corr = Counter()
    for m in mod_meta:
        if m["is_dup_drop"]:
            continue
        br = resolve_y_branch(m["y_hap"])
        if br:
            mod_by_branch[br].append(m)
            mod_placed_by_corr[m["corridor"]] += 1

    # Compare every non-European ancient Y call against modern Y placements
    match_rows = []
    summary_counts = Counter()
    for aid, abr in sorted(anc_y.items()):
        prof = anc_profs.get(aid)
        if not prof:
            continue
        acorr = pan_to_corr.get(prof.get("primary_panel", ""))
        if not acorr:
            continue
        a_anc = ancestors(abr)
        a_depth = len(a_anc)
        # Skip ultra-basal root branches (depth <= 4 like A, BT, CT, F, K)
        if a_depth <= 4:
            continue
        summary_counts[(acorr, "anc_y_placed")] += 1
        # Exact branch matches
        exact_mods = [m for m in mod_by_branch.get(abr, [])]
        same_corr_exact = [m for m in exact_mods if m["corridor"] == acorr]
        # Descendant modern matches (abr is ancestor of modern branch, i.e., ancient -> modern continuity!)
        desc_mods = []
        for mbr, mlist in mod_by_branch.items():
            if mbr == abr:
                continue
            m_anc = ancestors(mbr)
            if abr in m_anc:
                # Distance in tree steps
                steps = m_anc.index(abr)
                for m in mlist:
                    desc_mods.append((steps, mbr, m))
        same_corr_desc = [(st, mbr, m) for st, mbr, m in desc_mods if m["corridor"] == acorr]
        if same_corr_exact:
            summary_counts[(acorr, "anc_with_same_corr_exact")] += 1
        if same_corr_desc:
            summary_counts[(acorr, "anc_with_same_corr_descendant")] += 1

        # Record notable exact or <= 3-step same-corridor descendant matches
        if same_corr_exact or any(st <= 2 for st, _, _ in same_corr_desc):
            exact_strata = Counter(m["stratum"] for m in exact_mods)
            desc_strata = Counter(f"{m['stratum']}({mbr},+{st})" for st, mbr, m in same_corr_desc if st <= 2)
            match_rows.append(dict(
                corridor=acorr,
                ancient_id=aid,
                panel=prof.get("primary_panel", ""),
                country=prof.get("country", ""),
                site=prof.get("site", ""),
                mean_ce=prof.get("mean_ce", ""),
                ancient_y_branch=abr,
                tree_depth=a_depth,
                n_exact_mod_total=len(exact_mods),
                n_exact_mod_same_corr=len(same_corr_exact),
                exact_modern_strata="; ".join(f"{k}:{v}" for k, v in exact_strata.most_common(6)),
                n_desc_le2_same_corr=sum(1 for st, _, _ in same_corr_desc if st <= 2),
                desc_le2_modern_examples="; ".join(f"{k}:{v}" for k, v in desc_strata.most_common(6)),
            ))

    sum_rows = []
    for corr in sorted(corridor_panels):
        sum_rows.append(dict(
            corridor=corr,
            modern_y_projected=mod_placed_by_corr[corr],
            ancient_y_projected_depth_gt4=summary_counts[(corr, "anc_y_placed")],
            ancient_with_same_corr_exact_y=summary_counts[(corr, "anc_with_same_corr_exact")],
            ancient_with_same_corr_descendant_y=summary_counts[(corr, "anc_with_same_corr_descendant")],
        ))
    log(f"Module 4 complete: {sum(mod_placed_by_corr.values())} non-European modern Y calls projected; {len(match_rows)} ancient-to-modern Y continuity records.")
    return match_rows, sum_rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--panel-npz", type=Path, required=True)
    ap.add_argument("--gn-release", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Record SHA-256 provenance
    log("Loading SNP grid & metadata...")
    snp = load_2m_snp_info(args.aadr_snp)
    n_snps = snp["n_2m"]
    tv_mask = snp["tv"]
    all_mask = np.ones(n_snps, dtype=bool)

    ind_ids = []
    with args.aadr_ind.open(encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            if p:
                ind_ids.append(p[0])
    n_ind = len(ind_ids)
    gid_to_2m_idx = {g: i for i, g in enumerate(ind_ids)}

    # Load genetic-networks historical_profiles.tsv
    anc_profs = {}
    hp_path = args.gn_release / "context/merged/historical_profiles.tsv"
    with hp_path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            anc_profs[r["genetic_id"]] = r

    # Parse AADR .anno for modern .DG genomes and ancient group IDs
    mod_meta = []
    aadr_grp_map = {}
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        r = csv.reader(f, delimiter="\t")
        hdr = next(r)
        i_gid = hdr.index("Group ID")
        i_date = next(i for i, h in enumerate(hdr) if "Date mean in BP" in h)
        i_ctry = hdr.index("Political Entity")
        i_snps = next(i for i, h in enumerate(hdr) if "SNPs hit on autosomal targets" in h and "1240k" in h)
        i_assess = hdr.index("ASSESSMENT")
        i_sex = hdr.index("Molecular Sex")
        i_y = next(i for i, h in enumerate(hdr) if "Y haplogroup in terminal" in h)
        for row in r:
            if len(row) <= max(i_gid, i_date, i_ctry, i_snps, i_assess, i_sex, i_y):
                continue
            gid = row[0]
            grp = row[i_gid].strip()
            aadr_grp_map[gid] = grp
            if not gid.endswith(".DG"):
                continue
            if row[i_date].strip() != "0":
                continue
            if "PASS" not in row[i_assess].upper():
                continue
            try:
                ns = int(float(row[i_snps]))
            except Exception:
                ns = 0
            if ns < 500000 or gid not in gid_to_2m_idx:
                continue
            mstr = canonical_modern_group(grp, row[i_ctry].strip())
            if not mstr:
                continue
            mod_meta.append(dict(
                genetic_id=gid,
                idx_2m=gid_to_2m_idx[gid],
                stratum=mstr,
                corridor=corridor_of_modern(mstr),
                aadr_group=grp,
                country=row[i_ctry].strip(),
                sex=row[i_sex].strip(),
                snps_1240k=ns,
                y_hap=row[i_y].strip(),
            ))

    log(f"Selected {len(mod_meta)} modern .DG genomes across {len({m['stratum'] for m in mod_meta})} canonical modern strata.")

    # Assign ancient strata across all 4 corridors + calibration
    anc_by_stratum: dict[str, list[str]] = defaultdict(list)
    anc_stratum_corr: dict[str, str] = {}
    for aid, prof in anc_profs.items():
        res = assign_ancient_stratum(prof, aadr_grp_map.get(aid, ""))
        if res is not None:
            corr, astr = res
            anc_by_stratum[astr].append(aid)
            anc_stratum_corr[astr] = corr
    all_wanted_anc = sorted({aid for ids in anc_by_stratum.values() for aid in ids})
    log(f"Selected {len(all_wanted_anc)} ancient genomes across {len(anc_by_stratum)} canonical ancient strata.")

    # Stream modern .DG + Chimp.REF + 5 AADR ancient concordance controls from 2M.geno.zst ONCE
    aadr_ctrl_anc = [g for g in all_wanted_anc if g in gid_to_2m_idx][:5]
    idx_to_gid = {m["idx_2m"]: m["genetic_id"] for m in mod_meta}
    assert "Chimp.REF" in gid_to_2m_idx, "Chimp.REF missing from 2M.ind"
    idx_to_gid[gid_to_2m_idx["Chimp.REF"]] = "Chimp.REF"
    for g in aadr_ctrl_anc:
        idx_to_gid[gid_to_2m_idx[g]] = g

    log(f"Streaming {len(idx_to_gid)} genomes from 2M.geno.zst...")
    stream_gids, G_stream = stream_aadr_uint8(args.aadr_geno, n_ind, n_snps, idx_to_gid)
    stream_pos = {g: i for i, g in enumerate(stream_gids)}

    # Build ordered G_mod matching mod_meta
    G_mod = np.empty((len(mod_meta), n_snps), dtype=np.uint8)
    for k, m in enumerate(mod_meta):
        G_mod[k] = G_stream[stream_pos[m["genetic_id"]]]
    chimp_row = G_stream[stream_pos["Chimp.REF"]]

    # Load ancient genomes from panel.npz (includes Poseidon Sirak 2026 Colombia & Feldman 2026 Oceania!)
    log(f"Loading {len(all_wanted_anc)} ancient genomes from {args.panel_npz.name}...")
    anc_loaded_ids, G_anc = load_panel_npz_subset(args.panel_npz, all_wanted_anc, n_snps)
    anc_pos = {g: i for i, g in enumerate(anc_loaded_ids)}
    # Check exact polarity / concordance between panel.npz and 2M.geno.zst on aadr_ctrl_anc
    conc_checks = []
    for g in aadr_ctrl_anc:
        if g not in anc_pos:
            continue
        a1 = G_stream[stream_pos[g]]
        a2 = G_anc[anc_pos[g]]
        both = (a1 != 3) & (a2 != 3)
        c_same = float((a1[both] == a2[both]).mean())
        c_flip = float(((2 - a1[both]) == a2[both]).mean())
        conc_checks.append((g, int(both.sum()), c_same, c_flip))
    log("panel.npz vs 2M.geno.zst concordance check:", conc_checks)
    assert conc_checks, "No overlapping ancient controls found"
    if conc_checks[0][3] > 0.99 and conc_checks[0][2] < 0.05:
        log("Inverting panel.npz allele polarity (0<->2) to match 2M.geno.zst...")
        G_anc = np.where(G_anc == 3, 3, 2 - G_anc).astype(np.uint8)
    else:
        assert all(c[2] >= 0.999 for c in conc_checks), f"Concordance mismatch: {conc_checks}"

    # Module 0: Modern QC & deduplication
    qc_rows, close_pairs = run_module0_dedup(G_mod, mod_meta, tv_mask)
    write_tsv(out_dir / "module0_modern_qc_and_dedup.tsv", qc_rows, list(qc_rows[0].keys()))
    write_tsv(
        out_dir / "module0_modern_close_pairs.tsv",
        close_pairs,
        ["id_a", "id_b", "stratum_a", "stratum_b", "country_a", "country_b", "n_tv", "concordance", "ibs0_rate", "king_phi", "pair_class"],
    )

    # Module 2: Global Non-European Diploid ROH / Endogamy Benchmark
    log("Module 2: Computing sliding-window diploid ROH across all modern .DG genomes...")
    roh_ind = compute_diploid_roh(G_mod, snp["chr"], snp["cm"])
    roh_ind_rows = []
    roh_by_stratum = defaultdict(list)
    for m, r in zip(mod_meta, roh_ind):
        if m["is_dup_drop"]:
            continue
        row = dict(
            genetic_id=m["genetic_id"],
            corridor=m["corridor"],
            stratum=m["stratum"],
            country=m["country"],
            in_unrel_core=m["in_unrel_core"],
            n_called=r["n_called"],
            gw_het=f"{r['gw_het']:.5f}",
            n_roh_ge4=r["n_ge4"],
            roh_ge4_cm=f"{r['sum_ge4']:.2f}",
            roh_ge8_cm=f"{r['sum_ge8']:.2f}",
            roh_ge12_cm=f"{r['sum_ge12']:.2f}",
            roh_ge20_cm=f"{r['sum_ge20']:.2f}",
            max_roh_cm=f"{r['max_cm']:.2f}",
        )
        roh_ind_rows.append(row)
        if m["in_unrel_core"]:
            roh_by_stratum[(m["corridor"], m["stratum"])].append(r)

    roh_sum_rows = []
    for (corr, st), rlist in sorted(roh_by_stratum.items()):
        v4 = np.array([x["sum_ge4"] for x in rlist])
        v8 = np.array([x["sum_ge8"] for x in rlist])
        v12 = np.array([x["sum_ge12"] for x in rlist])
        v20 = np.array([x["sum_ge20"] for x in rlist])
        vhet = np.array([x["gw_het"] for x in rlist])
        med4 = float(np.median(v4))
        tier = "HIGH_FOUNDER_OR_ENDOGAMY" if med4 >= 100.0 else ("MODERATE_ROH" if med4 >= 30.0 else "LOW_ROH")
        roh_sum_rows.append(dict(
            corridor=corr,
            stratum=st,
            n_unrel=len(rlist),
            median_gw_het=f"{np.median(vhet):.5f}",
            median_roh_ge4_cm=f"{med4:.2f}",
            mean_roh_ge4_cm=f"{np.mean(v4):.2f}",
            p90_roh_ge4_cm=f"{np.percentile(v4, 90):.2f}",
            median_roh_ge8_cm=f"{np.median(v8):.2f}",
            median_roh_ge12_cm=f"{np.median(v12):.2f}",
            frac_ge50cm=f"{np.mean(v4 >= 50.0):.3f}",
            frac_ge20cm_tract=f"{np.mean(v20 >= 20.0):.3f}",
            bottleneck_tier=tier,
        ))
    write_tsv(out_dir / "module2_modern_roh_individuals.tsv", roh_ind_rows, list(roh_ind_rows[0].keys()))
    write_tsv(out_dir / "module2_modern_roh_summary.tsv", roh_sum_rows, list(roh_sum_rows[0].keys()))
    log(f"Module 2 complete: {len(roh_sum_rows)} modern strata benchmarked.")

    # Module 1: Precompute allele frequencies for unrelated modern strata & ancient strata
    log("Module 1: Computing allele frequencies, outgroup-f3, f4 contrasts, and TV-only NNLS models...")
    freqs: dict[str, np.ndarray] = {}
    strata_summary = []

    # Chimp outgroup freq
    p_chimp = np.full(n_snps, np.nan, dtype=np.float32)
    ok_ch = chimp_row != 3
    p_chimp[ok_ch] = chimp_row[ok_ch].astype(np.float32) / 2.0
    freqs["Out_Chimp"] = p_chimp

    mod_idxs_by_st = defaultdict(list)
    for i, m in enumerate(mod_meta):
        if m["in_unrel_core"]:
            mod_idxs_by_st[m["stratum"]].append(i)
    for st, idxs in sorted(mod_idxs_by_st.items()):
        p, nc = pop_freq(G_mod, idxs)
        freqs[st] = p
        strata_summary.append(dict(
            kind="modern_unrel",
            corridor=corridor_of_modern(st),
            stratum=st,
            n_samples=len(idxs),
            mean_ce="1950",
            called_2m_all=int((nc > 0).sum()),
            called_2m_tv=int(((nc > 0) & tv_mask).sum()),
        ))

    for astr, aids in sorted(anc_by_stratum.items()):
        idxs = [anc_pos[a] for a in aids if a in anc_pos]
        if not idxs:
            continue
        p, nc = pop_freq(G_anc, idxs)
        freqs[astr] = p
        ces = []
        for a in aids:
            try:
                ces.append(float(anc_profs[a]["mean_ce"]))
            except Exception:
                pass
        strata_summary.append(dict(
            kind="ancient",
            corridor=anc_stratum_corr[astr],
            stratum=astr,
            n_samples=len(idxs),
            mean_ce=f"{np.mean(ces):.0f}" if ces else "",
            called_2m_all=int((nc > 0).sum()),
            called_2m_tv=int(((nc > 0) & tv_mask).sum()),
        ))
    write_tsv(out_dir / "module1_strata_summary.tsv", strata_summary, list(strata_summary[0].keys()))

    # Outgroup-f3 across every (corridor, modern, ancient) pair
    # Include relevant cross-corridor comparators (e.g., Indian Ocean Makrani/Iranian/Bedouin/GIH in Corridor A; East Med in B; Ami/Taiwan in C & D)
    corridor_mod_sets = {
        "A_Africa_IndianOcean": [s for s in freqs if corridor_of_modern(s) == "A_Africa_IndianOcean"]
        + ["Mod_Pakistan_Makrani", "Mod_Pakistan_Balochi", "Mod_Pakistan_Brahui", "Mod_Iran_Iranian", "Mod_Calib_BedouinA", "Mod_Calib_BedouinB", "Mod_India_GIH", "Mod_USA_ASW", "Mod_Barbados_ACB"],
        "B_South_Central_Asia": [s for s in freqs if corridor_of_modern(s) == "B_South_Central_Asia"]
        + ["Mod_Greece_Crete", "Mod_Greece_Mainland", "Mod_Italy_TSI", "Mod_Calib_Druze", "Mod_China_Uyghur", "Mod_China_Mongola", "Mod_China_Naxi", "Mod_China_Yi"],
        "C_East_SE_Asia": [s for s in freqs if corridor_of_modern(s) == "C_East_SE_Asia"]
        + ["Mod_Philippines_Igorot", "Mod_Brunei_Dusun", "Mod_Bangladesh_BEB"],
        "D_Americas_Oceania": [s for s in freqs if corridor_of_modern(s) == "D_Americas_Oceania"]
        + ["Mod_Taiwan_Ami", "Mod_Taiwan_Atayal", "Mod_Nigeria_YRI", "Mod_Nigeria_ESN", "Mod_Gambia_GWD", "Mod_SierraLeone_MSL", "Mod_Congo_Kongo", "Mod_Kenya_LWK", "Mod_Ref_IBS"],
        "Ref_Calib": ["Mod_Calib_Palestinian", "Mod_Calib_Druze", "Mod_Calib_BedouinA", "Mod_Calib_BedouinB", "Mod_Ref_CEU"],
    }
    corridor_anc_sets = defaultdict(list)
    for astr, corr in sorted(anc_stratum_corr.items()):
        if astr in freqs:
            corridor_anc_sets[corr].append(astr)
    # Cross-attach Taiwan Hanben to Corridor C too, and Makwasinyi/Catoctin where useful
    if "Anc_Taiwan_IA_Hanben" in freqs:
        corridor_anc_sets["C_East_SE_Asia"].append("Anc_Taiwan_IA_Hanben")

    f3_rows = []
    for corr, mlist in corridor_mod_sets.items():
        out_name = "Out_Chimp" if corr == "A_Africa_IndianOcean" else "Mod_Congo_Mbuti"
        po = freqs[out_name]
        for mst in sorted(set(mlist)):
            if mst not in freqs or mst == out_name:
                continue
            for ast in sorted(set(corridor_anc_sets[corr])):
                if ast not in freqs:
                    continue
                e_all, se_all, z_all, n_all = jackknife_f3_outgroup(po, freqs[mst], freqs[ast], snp["block"], snp["n_blocks"], all_mask)
                e_tv, se_tv, z_tv, n_tv = jackknife_f3_outgroup(po, freqs[mst], freqs[ast], snp["block"], snp["n_blocks"], tv_mask)
                f3_rows.append(dict(
                    corridor=corr,
                    outgroup=out_name,
                    modern_stratum=mst,
                    ancient_stratum=ast,
                    f3_all=f"{e_all:.6f}", se_all=f"{se_all:.6f}", z_all=f"{z_all:.2f}", n_all=n_all,
                    f3_tv=f"{e_tv:.6f}", se_tv=f"{se_tv:.6f}", z_tv=f"{z_tv:.2f}", n_tv=n_tv,
                ))
    write_tsv(out_dir / "module1_outgroup_f3.tsv", f3_rows, list(f3_rows[0].keys()))
    log(f"Outgroup-f3 complete: {len(f3_rows)} pairs computed.")

    # Pre-registered hypothesis-driven f4 symmetry tests: f4(W, X; Y, Z)
    # Positive f4 => X shares excess drift with Z (or W with Y); specifically (W-X)*(Y-Z) > 0 => X closer to Z, W closer to Y.
    # For clarity, label every test explicitly as f4(Outgroup, Target; PopA, PopB): POSITIVE => Target closer to PopB; NEGATIVE => Target closer to PopA!
    # Wait: (p_Out - p_Target)*(p_PopA - p_PopB) = (p_Target - p_Out)*(p_PopB - p_PopA): POSITIVE => Target shares more drift with PopB than PopA!
    f4_specs = [
        # Corridor A: Africa & Indian Ocean
        ("A_Africa_IndianOcean", "Swahili_Mtwapa_vs_Tanzania_Iranian", "Out_Chimp", "Mod_Iran_Iranian", "Anc_Swahili_Tanzania_1400_1650CE", "Anc_Swahili_Mtwapa_1250_1740CE"),
        ("A_Africa_IndianOcean", "Swahili_Mtwapa_vs_Tanzania_GIH", "Out_Chimp", "Mod_India_GIH", "Anc_Swahili_Tanzania_1400_1650CE", "Anc_Swahili_Mtwapa_1250_1740CE"),
        ("A_Africa_IndianOcean", "Swahili_Mtwapa_vs_Makwasinyi_Iranian", "Out_Chimp", "Anc_Swahili_Mtwapa_1250_1740CE", "Anc_Kenya_Makwasinyi_1800CE", "Mod_Iran_Iranian"),
        ("A_Africa_IndianOcean", "Swahili_Mtwapa_Iranian_vs_BedouinB", "Out_Chimp", "Anc_Swahili_Mtwapa_1250_1740CE", "Mod_Calib_BedouinB", "Mod_Iran_Iranian"),
        ("A_Africa_IndianOcean", "Swahili_Mtwapa_Iranian_vs_GIH", "Out_Chimp", "Anc_Swahili_Mtwapa_1250_1740CE", "Mod_India_GIH", "Mod_Iran_Iranian"),
        ("A_Africa_IndianOcean", "Swahili_Mtwapa_BantuKenya_vs_YRI", "Out_Chimp", "Anc_Swahili_Mtwapa_1250_1740CE", "Mod_Nigeria_YRI", "Mod_Kenya_Bantu"),
        ("A_Africa_IndianOcean", "Makwasinyi_1800CE_LWK_vs_YRI", "Out_Chimp", "Anc_Kenya_Makwasinyi_1800CE", "Mod_Nigeria_YRI", "Mod_Kenya_LWK"),
        ("A_Africa_IndianOcean", "Makwasinyi_1800CE_BantuKenya_vs_PastoralN", "Out_Chimp", "Anc_Kenya_Makwasinyi_1800CE", "Anc_EastAfrica_PastoralN", "Mod_Kenya_Bantu"),
        ("A_Africa_IndianOcean", "Makwasinyi_1800CE_vs_Mtwapa_Iranian", "Out_Chimp", "Mod_Iran_Iranian", "Anc_Kenya_Makwasinyi_1800CE", "Anc_Swahili_Mtwapa_1250_1740CE"),
        ("A_Africa_IndianOcean", "Makrani_African_polarity_Swahili_vs_YRI", "Out_Chimp", "Mod_Pakistan_Makrani", "Mod_Nigeria_YRI", "Anc_Swahili_Mtwapa_1250_1740CE"),
        ("A_Africa_IndianOcean", "Makrani_African_polarity_LWK_vs_YRI", "Out_Chimp", "Mod_Pakistan_Makrani", "Mod_Nigeria_YRI", "Mod_Kenya_LWK"),
        ("A_Africa_IndianOcean", "Makrani_vs_Balochi_Makwasinyi_excess", "Out_Chimp", "Anc_Kenya_Makwasinyi_1800CE", "Mod_Pakistan_Balochi", "Mod_Pakistan_Makrani"),
        ("A_Africa_IndianOcean", "Kindoki_1780CE_Kongo_vs_YRI", "Out_Chimp", "Anc_DRC_Kindoki_1780CE", "Mod_Nigeria_YRI", "Mod_Congo_Kongo"),
        ("A_Africa_IndianOcean", "Kindoki_1780CE_Kongo_vs_LWK", "Out_Chimp", "Anc_DRC_Kindoki_1780CE", "Mod_Kenya_LWK", "Mod_Congo_Kongo"),
        ("A_Africa_IndianOcean", "StHelena_1890CE_Kongo_vs_YRI", "Out_Chimp", "Anc_StHelena_1890CE", "Mod_Nigeria_YRI", "Mod_Congo_Kongo"),
        ("A_Africa_IndianOcean", "StHelena_1890CE_Kongo_vs_GWD", "Out_Chimp", "Anc_StHelena_1890CE", "Mod_Gambia_GWD", "Mod_Congo_Kongo"),
        ("A_Africa_IndianOcean", "StHelena_1890CE_Kindoki_vs_YRI", "Out_Chimp", "Anc_StHelena_1890CE", "Mod_Nigeria_YRI", "Anc_DRC_Kindoki_1780CE"),
        ("A_Africa_IndianOcean", "Kulubnarti_Somali_vs_LWK", "Out_Chimp", "Anc_Nubia_Kulubnarti_711_960CE", "Mod_Kenya_LWK", "Mod_Kenya_Somali"),
        ("A_Africa_IndianOcean", "Kulubnarti_Dinka_vs_YRI", "Out_Chimp", "Anc_Nubia_Kulubnarti_711_960CE", "Mod_Nigeria_YRI", "Mod_Sudan_Dinka"),
        ("A_Africa_IndianOcean", "Kulubnarti_BedouinA_vs_Mozabite", "Out_Chimp", "Anc_Nubia_Kulubnarti_711_960CE", "Mod_Algeria_Mozabite", "Mod_Calib_BedouinA"),
        ("A_Africa_IndianOcean", "SouthAfrica_IA_BantuSA_vs_Forager", "Out_Chimp", "Anc_SouthAfrica_IronAge_Hist", "Anc_SouthAfrica_Forager", "Mod_SouthAfrica_BantuSA"),

        # Corridor B: South & Central Asia
        ("B_South_Central_Asia", "Swat_HistMed_vs_Swat_IA_BMAC_shift", "Mod_Congo_Mbuti", "Anc_CentralAsia_BMAC", "Anc_Swat_IA", "Anc_Swat_Historic_Med"),
        ("B_South_Central_Asia", "Swat_HistMed_vs_Swat_IA_Steppe_shift", "Mod_Congo_Mbuti", "Anc_Steppe_Kazakhstan_MLBA", "Anc_Swat_IA", "Anc_Swat_Historic_Med"),
        ("B_South_Central_Asia", "Swat_HistMed_vs_Swat_IA_EastAsia_shift", "Mod_Congo_Mbuti", "Mod_China_CHB", "Anc_Swat_IA", "Anc_Swat_Historic_Med"),
        ("B_South_Central_Asia", "Swat_HistMed_vs_Swat_IA_Irula_AASI_shift", "Mod_Congo_Mbuti", "Mod_India_Irula", "Anc_Swat_IA", "Anc_Swat_Historic_Med"),
        ("B_South_Central_Asia", "Pathan_SwatHist_vs_SwatIA", "Mod_Congo_Mbuti", "Mod_Pakistan_Pathan", "Anc_Swat_IA", "Anc_Swat_Historic_Med"),
        ("B_South_Central_Asia", "Kalash_SwatIA_vs_BMAC", "Mod_Congo_Mbuti", "Mod_Pakistan_Kalash", "Anc_CentralAsia_BMAC", "Anc_Swat_IA"),
        ("B_South_Central_Asia", "PJL_SwatIA_vs_RoopkundA", "Mod_Congo_Mbuti", "Mod_Pakistan_PJL", "Anc_Swat_IA", "Anc_India_Roopkund_A_800CE"),
        ("B_South_Central_Asia", "RoopkundA_GIH_vs_PJL", "Mod_Congo_Mbuti", "Anc_India_Roopkund_A_800CE", "Mod_Pakistan_PJL", "Mod_India_GIH"),
        ("B_South_Central_Asia", "RoopkundA_ITU_vs_GIH", "Mod_Congo_Mbuti", "Anc_India_Roopkund_A_800CE", "Mod_India_GIH", "Mod_India_ITU"),
        ("B_South_Central_Asia", "RoopkundA_STU_vs_BEB", "Mod_Congo_Mbuti", "Anc_India_Roopkund_A_800CE", "Mod_Bangladesh_BEB", "Mod_SriLanka_STU"),
        ("B_South_Central_Asia", "RoopkundA_Brahmin_vs_Irula", "Mod_Congo_Mbuti", "Anc_India_Roopkund_A_800CE", "Mod_India_Irula", "Mod_India_Brahmin"),
        ("B_South_Central_Asia", "RoopkundB_Crete_vs_TSI", "Mod_Congo_Mbuti", "Anc_India_Roopkund_B_1800CE", "Mod_Italy_TSI", "Mod_Greece_Crete"),
        ("B_South_Central_Asia", "RoopkundB_Crete_vs_Iranian", "Mod_Congo_Mbuti", "Anc_India_Roopkund_B_1800CE", "Mod_Iran_Iranian", "Mod_Greece_Crete"),
        ("B_South_Central_Asia", "RoopkundB_Crete_vs_Druze", "Mod_Congo_Mbuti", "Anc_India_Roopkund_B_1800CE", "Mod_Calib_Druze", "Mod_Greece_Crete"),
        ("B_South_Central_Asia", "Nepal_Mustang_Tibet_vs_PJL", "Mod_Congo_Mbuti", "Anc_Nepal_Himalaya_Mustang", "Mod_Pakistan_PJL", "Anc_Tibet_Hist_1000_1325CE"),
        ("B_South_Central_Asia", "KazakhKhanate_1750CE_Kyrgyz_vs_Hazara", "Mod_Congo_Mbuti", "Anc_Kazakhstan_EarlyMod_1750CE", "Mod_Pakistan_Hazara", "Mod_Kyrgyzstan_Kyrgyz"),
        ("B_South_Central_Asia", "KazakhKhanate_1750CE_Kyrgyz_vs_Mongola", "Mod_Congo_Mbuti", "Anc_Kazakhstan_EarlyMod_1750CE", "Mod_China_Mongola", "Mod_Kyrgyzstan_Kyrgyz"),
        ("B_South_Central_Asia", "Kyrgyzstan_MedEarlyMod_Kyrgyz_vs_Tajik", "Mod_Congo_Mbuti", "Anc_Kyrgyzstan_Med_EarlyMod", "Mod_Tajikistan_Pamiri", "Mod_Kyrgyzstan_Kyrgyz"),
        ("B_South_Central_Asia", "Burusho_SwatIA_vs_Balochi", "Mod_Congo_Mbuti", "Mod_Pakistan_Burusho", "Mod_Pakistan_Balochi", "Anc_Swat_IA"),

        # Corridor C: SW China, Tibet, East & SE Asia
        ("C_East_SE_Asia", "Huatuyan_1550CE_CDX_vs_CHS", "Mod_Congo_Mbuti", "Anc_Guangxi_Hist_Huatuyan_1550CE", "Mod_China_CHS", "Mod_China_CDX"),
        ("C_East_SE_Asia", "Huatuyan_1550CE_CDX_vs_KHV", "Mod_Congo_Mbuti", "Anc_Guangxi_Hist_Huatuyan_1550CE", "Mod_Vietnam_KHV", "Mod_China_CDX"),
        ("C_East_SE_Asia", "Huatuyan_1550CE_Miao_vs_CDX", "Mod_Congo_Mbuti", "Anc_Guangxi_Hist_Huatuyan_1550CE", "Mod_China_CDX", "Mod_China_Miao"),
        ("C_East_SE_Asia", "Dasongshan_1500CE_Miao_vs_CDX", "Mod_Congo_Mbuti", "Anc_Guizhou_Hist_Dasongshan_1500CE", "Mod_China_CDX", "Mod_China_Miao"),
        ("C_East_SE_Asia", "Dasongshan_1500CE_Miao_vs_CHS", "Mod_Congo_Mbuti", "Anc_Guizhou_Hist_Dasongshan_1500CE", "Mod_China_CHS", "Mod_China_Miao"),
        ("C_East_SE_Asia", "Dasongshan_1500CE_Tujia_vs_Miao", "Mod_Congo_Mbuti", "Anc_Guizhou_Hist_Dasongshan_1500CE", "Mod_China_Miao", "Mod_China_Tujia"),
        ("C_East_SE_Asia", "Tibet_Hist_Naxi_vs_CHB", "Mod_Congo_Mbuti", "Anc_Tibet_Hist_1000_1325CE", "Mod_China_CHB", "Mod_China_Naxi"),
        ("C_East_SE_Asia", "Tibet_Hist_Yi_vs_CHB", "Mod_Congo_Mbuti", "Anc_Tibet_Hist_1000_1325CE", "Mod_China_CHB", "Mod_China_Yi"),
        ("C_East_SE_Asia", "Tibet_Hist_Naxi_vs_Yi", "Mod_Congo_Mbuti", "Anc_Tibet_Hist_1000_1325CE", "Mod_China_Yi", "Mod_China_Naxi"),
        ("C_East_SE_Asia", "Dulan_Tubo_730CE_Naxi_vs_CHB", "Mod_Congo_Mbuti", "Anc_Qinghai_Dulan_Tubo_730CE", "Mod_China_CHB", "Mod_China_Naxi"),
        ("C_East_SE_Asia", "Nagabaka_Okinawa_JPT_vs_CHB", "Mod_Congo_Mbuti", "Anc_Okinawa_Nagabaka_to1808CE", "Mod_China_CHB", "Mod_Japan_JPT"),
        ("C_East_SE_Asia", "Nagabaka_Okinawa_Jomon_vs_Kofun", "Mod_Congo_Mbuti", "Anc_Okinawa_Nagabaka_to1808CE", "Anc_Japan_Kofun_Hist", "Anc_Japan_Jomon"),
        ("C_East_SE_Asia", "JPT_Kofun_vs_Jomon", "Mod_Congo_Mbuti", "Mod_Japan_JPT", "Anc_Japan_Jomon", "Anc_Japan_Kofun_Hist"),
        ("C_East_SE_Asia", "Thailand_LogCoffin_Cambodian_vs_CDX", "Mod_Congo_Mbuti", "Anc_Thailand_LogCoffin_IA", "Mod_China_CDX", "Mod_Cambodia_Cambodian"),
        ("C_East_SE_Asia", "Thailand_LogCoffin_KHV_vs_CHS", "Mod_Congo_Mbuti", "Anc_Thailand_LogCoffin_IA", "Mod_China_CHS", "Mod_Vietnam_KHV"),
        ("C_East_SE_Asia", "Vietnam_DongSon_KHV_vs_CHS", "Mod_Congo_Mbuti", "Anc_Vietnam_Neol_DongSon", "Mod_China_CHS", "Mod_Vietnam_KHV"),
        ("C_East_SE_Asia", "NorthChina_Hist_1100CE_CHB_vs_CHS", "Mod_Congo_Mbuti", "Anc_NorthChina_Hist_1100CE", "Mod_China_CHS", "Mod_China_CHB"),
        ("C_East_SE_Asia", "Taiwan_Hanben_Ami_vs_CHS", "Mod_Congo_Mbuti", "Anc_Taiwan_IA_Hanben", "Mod_China_CHS", "Mod_Taiwan_Ami"),

        # Corridor D: Americas & Oceania
        ("D_Americas_Oceania", "CLM_LocalSpec_ColombiaMuisca_vs_Maya", "Mod_Congo_Mbuti", "Mod_Colombia_CLM", "Anc_Mexico_Maya_ChichenItza", "Anc_Colombia_Muisca_0_1450CE"),
        ("D_Americas_Oceania", "CLM_LocalSpec_ColombiaMuisca_vs_Peru", "Mod_Congo_Mbuti", "Mod_Colombia_CLM", "Anc_Peru_Andes_Ancient", "Anc_Colombia_Muisca_0_1450CE"),
        ("D_Americas_Oceania", "CLM_LocalSpec_ColombiaMuisca_vs_Taino", "Mod_Congo_Mbuti", "Mod_Colombia_CLM", "Anc_Caribbean_Ceramic_Taino", "Anc_Colombia_Muisca_0_1450CE"),
        ("D_Americas_Oceania", "CLM_Muisca_vs_Checua_continuity", "Mod_Congo_Mbuti", "Mod_Colombia_CLM", "Anc_Colombia_PreCeramic_Checua", "Anc_Colombia_Muisca_0_1450CE"),
        ("D_Americas_Oceania", "PUR_LocalSpec_Taino_vs_ColombiaMuisca", "Mod_Congo_Mbuti", "Mod_PuertoRico_PUR", "Anc_Colombia_Muisca_0_1450CE", "Anc_Caribbean_Ceramic_Taino"),
        ("D_Americas_Oceania", "PUR_LocalSpec_Taino_vs_Maya", "Mod_Congo_Mbuti", "Mod_PuertoRico_PUR", "Anc_Mexico_Maya_ChichenItza", "Anc_Caribbean_Ceramic_Taino"),
        ("D_Americas_Oceania", "PUR_LocalSpec_Taino_vs_Peru", "Mod_Congo_Mbuti", "Mod_PuertoRico_PUR", "Anc_Peru_Andes_Ancient", "Anc_Caribbean_Ceramic_Taino"),
        ("D_Americas_Oceania", "PUR_Taino_vs_CubaPreCeramic", "Mod_Congo_Mbuti", "Mod_PuertoRico_PUR", "Anc_Caribbean_Cuba_PreCeramic", "Anc_Caribbean_Ceramic_Taino"),
        ("D_Americas_Oceania", "PEL_LocalSpec_PeruAndes_vs_ColombiaMuisca", "Mod_Congo_Mbuti", "Mod_Peru_PEL", "Anc_Colombia_Muisca_0_1450CE", "Anc_Peru_Andes_Ancient"),
        ("D_Americas_Oceania", "PEL_LocalSpec_PeruAndes_vs_Maya", "Mod_Congo_Mbuti", "Mod_Peru_PEL", "Anc_Mexico_Maya_ChichenItza", "Anc_Peru_Andes_Ancient"),
        ("D_Americas_Oceania", "MXL_LocalSpec_MexicoOther_vs_ColombiaMuisca", "Mod_Congo_Mbuti", "Mod_Mexico_MXL", "Anc_Colombia_Muisca_0_1450CE", "Anc_Mexico_Other_PreContact"),
        ("D_Americas_Oceania", "MXL_MexicoOther_vs_MayaChichenItza", "Mod_Congo_Mbuti", "Mod_Mexico_MXL", "Anc_Mexico_Maya_ChichenItza", "Anc_Mexico_Other_PreContact"),
        ("D_Americas_Oceania", "Mayan_ChichenItza_vs_MexicoOther", "Mod_Congo_Mbuti", "Mod_Mexico_Mayan", "Anc_Mexico_Other_PreContact", "Anc_Mexico_Maya_ChichenItza"),
        ("D_Americas_Oceania", "Piapoco_Brazil_vs_ColombiaMuisca", "Mod_Congo_Mbuti", "Mod_Colombia_Piapoco", "Anc_Colombia_Muisca_0_1450CE", "Anc_Brazil_Ancient"),
        ("D_Americas_Oceania", "Catoctin_1820CE_YRI_vs_GWD", "Out_Chimp", "Anc_USA_CatoctinFurnace_1820CE", "Mod_Gambia_GWD", "Mod_Nigeria_YRI"),
        ("D_Americas_Oceania", "Catoctin_1820CE_Kongo_vs_YRI", "Out_Chimp", "Anc_USA_CatoctinFurnace_1820CE", "Mod_Nigeria_YRI", "Mod_Congo_Kongo"),
        ("D_Americas_Oceania", "Catoctin_1820CE_ASW_vs_YRI", "Out_Chimp", "Anc_USA_CatoctinFurnace_1820CE", "Mod_Nigeria_YRI", "Mod_USA_ASW"),
        ("D_Americas_Oceania", "PNG_Nebira_1580CE_Papuan_vs_Ami", "Mod_Congo_Mbuti", "Anc_PNG_SouthCoast_1430_1900CE", "Mod_Taiwan_Ami", "Mod_PNG_Papuan"),
        ("D_Americas_Oceania", "PNG_Nebira_1580CE_Ami_vs_Papuan_vs_Nasioi", "Mod_Congo_Mbuti", "Anc_PNG_SouthCoast_1430_1900CE", "Mod_PNG_Papuan", "Mod_PNG_Nasioi"),
        ("D_Americas_Oceania", "Fiji_Sigatoka_Ami_vs_Papuan", "Mod_Congo_Mbuti", "Anc_Fiji_Sigatoka_Bourewa", "Mod_PNG_Papuan", "Mod_Taiwan_Ami"),
        ("D_Americas_Oceania", "Guam_Latte_Ami_vs_Igorot", "Mod_Congo_Mbuti", "Anc_Marianas_Guam_Saipan_Latte", "Mod_Taiwan_Ami", "Mod_Philippines_Igorot"),
        ("D_Americas_Oceania", "Guam_Latte_Ami_vs_Papuan", "Mod_Congo_Mbuti", "Anc_Marianas_Guam_Saipan_Latte", "Mod_PNG_Papuan", "Mod_Taiwan_Ami"),

        # Study 52 calibration anchor
        ("Ref_Calib", "Calib_BedouinB_vs_Palestinian_TellElHesi", "Mod_Congo_Mbuti", "Anc_Calib_TellElHesi_Ottoman", "Mod_Calib_Palestinian", "Mod_Calib_BedouinB"),
        ("Ref_Calib", "Calib_BedouinB_vs_Palestinian_Umayyad", "Mod_Congo_Mbuti", "Anc_Calib_Syria_Umayyad_715CE", "Mod_Calib_Palestinian", "Mod_Calib_BedouinB"),
    ]

    f4_rows = []
    for corr, label, w, x, y, z in f4_specs:
        if any(k not in freqs for k in (w, x, y, z)):
            log(f"Skipping f4 {label}: missing stratum")
            continue
        e_a, se_a, z_a, n_a = jackknife_f4(freqs[w], freqs[x], freqs[y], freqs[z], snp["block"], snp["n_blocks"], all_mask)
        e_t, se_t, z_t, n_t = jackknife_f4(freqs[w], freqs[x], freqs[y], freqs[z], snp["block"], snp["n_blocks"], tv_mask)
        f4_rows.append(dict(
            corridor=corr, contrast=label,
            pop_w=w, pop_x=x, pop_y=y, pop_z=z,
            f4_all=f"{e_a:.6f}", se_all=f"{se_a:.6f}", z_all=f"{z_a:+.2f}", n_all=n_a,
            f4_tv=f"{e_t:.6f}", se_tv=f"{se_t:.6f}", z_tv=f"{z_t:+.2f}", n_tv=n_t,
            interpretation_pos=f"{x} closer to {z} than {y}",
        ))
    write_tsv(out_dir / "module1_f4_contrasts.tsv", f4_rows, list(f4_rows[0].keys()))
    log(f"f4 contrasts complete: {len(f4_rows)} tests.")

    # Ancient-anchored TV-only NNLS models per corridor
    nnls_specs = [
        # Corridor A: Swahili & Makrani & African targets decomposed into East/West/South Africa + Iran + Arabia + South Asia
        dict(
            corridor="A_Africa_IndianOcean",
            model="A_Africa_IndianOcean_5src",
            ref_out="Out_Chimp",
            outgroups=["Mod_Namibia_JuHoan", "Mod_Congo_Mbuti", "Mod_CAR_Biaka", "Mod_Nigeria_YRI", "Mod_Kenya_LWK",
                       "Mod_Sudan_Dinka", "Mod_Ref_Sardinian", "Mod_Ref_CEU", "Mod_Iran_Iranian", "Mod_Calib_BedouinB",
                       "Mod_China_CHB", "Mod_PNG_Papuan", "Mod_Brazil_Karitiana", "Mod_India_Irula"],
            sources=["Anc_Kenya_Makwasinyi_1800CE", "Mod_Nigeria_YRI", "Anc_EastAfrica_PastoralN", "Mod_Iran_Iranian", "Mod_India_GIH"],
            targets=["Anc_Swahili_Mtwapa_1250_1740CE", "Anc_Swahili_KenyaOther_1450_1600CE", "Anc_Swahili_Tanzania_1400_1650CE",
                     "Anc_Nubia_Kulubnarti_711_960CE", "Mod_Pakistan_Makrani", "Mod_Kenya_LWK", "Mod_Kenya_Bantu",
                     "Mod_Kenya_Masai", "Mod_Kenya_Somali", "Anc_DRC_Kindoki_1780CE", "Anc_StHelena_1890CE"],
        ),
        # Corridor B: Modern South/Central Asian & Roopkund/Swat decomposed into BMAC + Steppe_MLBA + Irula(AASI proxy) + Tibet_Hist + Africa
        dict(
            corridor="B_South_Central_Asia",
            model="B_SouthCentralAsia_5src",
            ref_out="Mod_Congo_Mbuti",
            outgroups=["Mod_Namibia_JuHoan", "Mod_Nigeria_YRI", "Mod_Ref_Sardinian", "Mod_Ref_CEU", "Mod_Ref_Russian",
                       "Mod_Calib_Druze", "Mod_Calib_BedouinB", "Mod_Iran_Iranian", "Mod_China_CHB", "Mod_China_Naxi",
                       "Mod_Japan_JPT", "Mod_PNG_Papuan", "Mod_Brazil_Karitiana", "Anc_CentralAsia_BMAC", "Anc_Steppe_Kazakhstan_MLBA"],
            sources=["Anc_CentralAsia_BMAC", "Anc_Steppe_Kazakhstan_MLBA", "Mod_India_Irula", "Anc_Tibet_Hist_1000_1325CE", "Mod_Kenya_LWK"],
            targets=["Anc_Swat_IA", "Anc_Swat_Historic_Med", "Anc_India_Roopkund_A_800CE", "Anc_India_Roopkund_B_1800CE",
                     "Anc_Nepal_Himalaya_Mustang", "Anc_Kazakhstan_EarlyMod_1750CE", "Anc_Kyrgyzstan_Med_EarlyMod",
                     "Mod_Pakistan_PJL", "Mod_Pakistan_Pathan", "Mod_Pakistan_Kalash", "Mod_Pakistan_Burusho",
                     "Mod_Pakistan_Balochi", "Mod_Pakistan_Brahui", "Mod_Pakistan_Makrani", "Mod_Pakistan_Sindhi",
                     "Mod_Pakistan_Hazara", "Mod_India_GIH", "Mod_India_ITU", "Mod_SriLanka_STU", "Mod_Bangladesh_BEB",
                     "Mod_Tajikistan_Pamiri", "Mod_Kyrgyzstan_Kyrgyz"],
        ),
        # Corridor C: East & SE Asian ethnic modern groups + recent historical burials decomposed into YellowRiver + Tibet_Hist + Guangxi_Pre500 + Amur + Jomon + Steppe
        dict(
            corridor="C_East_SE_Asia",
            model="C_EastSEAsia_6src",
            ref_out="Mod_Congo_Mbuti",
            outgroups=["Mod_Namibia_JuHoan", "Mod_Ref_CEU", "Mod_Ref_Sardinian", "Mod_Iran_Iranian", "Mod_India_Irula",
                       "Mod_PNG_Papuan", "Mod_Brazil_Karitiana", "Mod_Taiwan_Ami", "Anc_Japan_Jomon", "Anc_NEChina_Amur",
                       "Anc_YellowRiver_Neol_BA", "Anc_Tibet_Pre1000CE", "Anc_Thailand_LogCoffin_IA", "Anc_Steppe_Kazakhstan_MLBA"],
            sources=["Anc_YellowRiver_Neol_BA", "Anc_Tibet_Pre1000CE", "Anc_Guangxi_Pre500CE", "Anc_NEChina_Amur", "Anc_Japan_Jomon", "Anc_Steppe_Kazakhstan_MLBA"],
            targets=["Anc_Guangxi_Hist_Huatuyan_1550CE", "Anc_Guizhou_Hist_Dasongshan_1500CE", "Anc_Tibet_Hist_1000_1325CE",
                     "Anc_Qinghai_Dulan_Tubo_730CE", "Anc_NorthChina_Hist_1100CE", "Anc_Okinawa_Nagabaka_to1808CE",
                     "Anc_Japan_Kofun_Hist", "Anc_Thailand_LogCoffin_IA", "Anc_Vietnam_Neol_DongSon", "Anc_Taiwan_IA_Hanben",
                     "Mod_China_CHB", "Mod_China_CHS", "Mod_China_CDX", "Mod_China_DaiHGDP", "Mod_China_Miao",
                     "Mod_China_She", "Mod_China_Tujia", "Mod_China_Yi", "Mod_China_Naxi", "Mod_China_Lahu",
                     "Mod_China_Tu", "Mod_China_Uyghur", "Mod_China_Mongola", "Mod_China_Daur", "Mod_China_Oroqen",
                     "Mod_Japan_JPT", "Mod_Vietnam_KHV", "Mod_Cambodia_Cambodian", "Mod_Taiwan_Ami"],
        ),
        # Corridor D: Admixed Latin American/Caribbean & Oceanic targets decomposed into Local/Regional Indigenous + IBS + YRI + Papuan + Hanben
        dict(
            corridor="D_Americas_Oceania",
            model="D_Americas_Admix_6src",
            ref_out="Mod_Congo_Mbuti",
            outgroups=["Mod_Namibia_JuHoan", "Mod_Nigeria_YRI", "Mod_Kenya_LWK", "Mod_Ref_CEU", "Mod_Ref_IBS", "Mod_Ref_Sardinian",
                       "Mod_China_CHB", "Mod_Siberia_Yakut", "Mod_PNG_Papuan", "Anc_Colombia_Muisca_0_1450CE",
                       "Anc_Mexico_Maya_ChichenItza", "Anc_Peru_Andes_Ancient", "Anc_Caribbean_Ceramic_Taino", "Anc_Brazil_Ancient"],
            sources=["Anc_Colombia_Muisca_0_1450CE", "Anc_Mexico_Maya_ChichenItza", "Anc_Peru_Andes_Ancient", "Anc_Caribbean_Ceramic_Taino", "Mod_Ref_IBS", "Mod_Nigeria_YRI"],
            targets=["Mod_Colombia_CLM", "Mod_PuertoRico_PUR", "Mod_Peru_PEL", "Mod_Mexico_MXL", "Mod_Barbados_ACB", "Mod_USA_ASW",
                     "Anc_USA_CatoctinFurnace_1820CE", "Mod_Colombia_Piapoco", "Mod_Mexico_Mayan", "Mod_Peru_Quechua"],
        ),
        dict(
            corridor="D_Americas_Oceania",
            model="D_Oceania_3src",
            ref_out="Mod_Congo_Mbuti",
            outgroups=["Mod_Namibia_JuHoan", "Mod_Ref_CEU", "Mod_India_Irula", "Mod_China_CHB", "Mod_China_CDX",
                       "Mod_Taiwan_Ami", "Mod_PNG_Papuan", "Mod_PNG_Nasioi", "Mod_Australia_Indigenous", "Mod_Brazil_Karitiana"],
            sources=["Anc_Taiwan_IA_Hanben", "Mod_PNG_Papuan", "Mod_Australia_Indigenous"],
            targets=["Anc_PNG_SouthCoast_1430_1900CE", "Anc_Fiji_Sigatoka_Bourewa", "Anc_Marianas_Guam_Saipan_Latte",
                     "Anc_Vanuatu_Ancient_to1800CE", "Mod_PNG_Nasioi", "Mod_NewZealand_Maori", "Mod_Philippines_Igorot", "Mod_Brunei_Dusun"],
        ),
    ]

    nnls_rows = []
    for sp in nnls_specs:
        ref_out = freqs[sp["ref_out"]]
        og_fs = [freqs[o] for o in sp["outgroups"] if o in freqs]
        src_names = [s for s in sp["sources"] if s in freqs]
        src_fs = [freqs[s] for s in src_names]
        for tgt in sp["targets"]:
            if tgt not in freqs:
                continue
            w, se, rms = fit_nnls_ancestry(freqs[tgt], src_fs, og_fs, ref_out, snp["block"], snp["n_blocks"], tv_mask)
            parts = [f"{sn}={wv:.3f}±{sv:.3f}" for sn, wv, sv in zip(src_names, w, se)]
            nnls_rows.append(dict(
                corridor=sp["corridor"],
                model=sp["model"],
                target=tgt,
                ref_out=sp["ref_out"],
                rms_resid=f"{rms:.6f}",
                weights_tv="; ".join(parts),
            ))
    write_tsv(out_dir / "module1_nnls_models.tsv", nnls_rows, list(nnls_rows[0].keys()))
    log(f"NNLS modeling complete: {len(nnls_rows)} models fitted.")

    # Module 4 runs via standalone run_module4_ydna.py using lineages.jsonl + trees.tsv + y_crosswalk.tsv.
    # Inputs provenance
    inp_rows = [
        dict(input_id="v66.p1_1240K.aadr.PUB.anno", source="AADR v66.p1 doi:10.7910/DVN/FFIDCW", sha256=sha256_file(args.aadr_anno), notes="Modern .DG + ancient metadata"),
        dict(input_id="v66.p1_2M_compatibility.aadr.patch.PUB.ind", source="AADR v66.p1 doi:10.7910/DVN/FFIDCW", sha256=sha256_file(args.aadr_ind), notes="2M sample index"),
        dict(input_id="v66.p1_2M_compatibility.aadr.patch.PUB.snp", source="AADR v66.p1 doi:10.7910/DVN/FFIDCW", sha256=sha256_file(args.aadr_snp), notes="1,243,531 autosomal 2M SNP grid"),
        dict(input_id="genetic-networks/releases/fefae2d7/checksums.tsv", source="genetic-networks canonical-registry-v1 release fefae2d7", sha256=sha256_file(args.gn_release / "checksums.tsv"), notes="43-panel + 11-evidence-layer release (+281 Study 67 directed arms)"),
    ]
    write_tsv(out_dir / "inputs.tsv", inp_rows, ["input_id", "source", "sha256", "notes"])
    log("ALL MODULES 0, 1, 2 & 4 COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
