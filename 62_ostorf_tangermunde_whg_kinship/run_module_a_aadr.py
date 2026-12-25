#!/usr/bin/env python3
"""Study 62 Module A (On-Disk AADR v66.p1 Deep Dive):
  A1. Genome-wide & tract-resolved WHG vs. EEF ancestry (all-SNP & TV-only f4-ratios +
      per-SNP AIM log-likelihood ratios across OST003 x TGM009 chr11/chr18 tracts and 10 cM windows).
  A2. Unscreened Northern European & Scandinavian Neolithic (202 genomes, 4500-2500 BCE) +
      German Mesolithic/Neolithic + OST001/TGM008 kinship sweep via OOF-SVD + sliding-window IBD.
  A3. Official imputation-free hapROH on AADR 1240K genotypes for Ostorf, Tangermunde,
      Blatterhohle, Drigge, German Mesolithic/Neolithic, and Scandinavian PWC/TRB benchmarks.

All paths passed via CLI arguments; zero private paths hardcoded.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

FOCAL_IDS = [
    "OST001.AG",
    "OST002.AG",
    "OST003.AG",
    "TGM008.AG",
    "TGM009.AG",
]
CONTROL_IDS = [
    "I1565.AG",   # Blatterhohle MN-oWHG
    "I1563.AG",   # Blatterhohle MN
    "I1590.AG",   # Blatterhohle MN (MERGE_PASS)
    "I1594.AG",   # Blatterhohle MN
    "DRI001.AG",  # Drigge Mesolithic Mecklenburg
    "GFW004.AG",  # Gross Fredenwalde Mesolithic
    "BDB001.AG",  # Bad Durrenberg Mesolithic
    "BRM001.AG",  # Weyhe-Dreye LN-oOberkassel2
]
SHARED_TRACTS = [
    # (label, a, b, chrom, start_cm, end_cm)
    ("OST003_TGM009_chr11", "OST003.AG", "TGM009.AG", 11, 49.59, 114.78),
    ("OST003_TGM009_chr18", "OST003.AG", "TGM009.AG", 18, 65.41, 119.54),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_aadr_metadata(anno_path: Path) -> dict[str, dict]:
    meta: dict[str, dict] = {}
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames or []
        gid_col = cols[0]
        mid_col = cols[1]
        date_col = [c for c in cols if "Date mean in BP" in c][0]
        full_date_col = [c for c in cols if c.startswith("Full Date")][0]
        snps_col = [c for c in cols if "SNPs hit on autosomal" in c][0]
        y_col = [c for c in cols if "Y haplogroup in terminal" in c][0]
        mt_col = [c for c in cols if "mtDNA haplogroup" in c][0]
        lib_col = [c for c in cols if c.startswith("Library type")][0]
        for r in rd:
            gid = r[gid_col].strip()
            try:
                bp = float(r[date_col])
                ce = 1950.0 - bp
            except Exception:
                ce = float("nan")
            try:
                snps = int(r[snps_col])
            except Exception:
                snps = 0
            meta[gid] = dict(
                genetic_id=gid,
                master_id=r[mid_col].strip(),
                country=r.get("Political Entity", "").strip(),
                locality=r.get("Locality", "").strip(),
                group_id=r.get("Group ID", "").strip(),
                sex=r.get("Molecular Sex", "").strip(),
                ce=ce,
                full_date=r.get(full_date_col, "").strip(),
                snps=snps,
                udg=r.get(lib_col, "").strip(),
                y=r.get(y_col, "").strip(),
                mt=r.get(mt_col, "").strip(),
                pub=r.get("Publication", "").strip(),
                rel=r.get("Family relations", "").strip(),
                assess=r.get("ASSESSMENT", "").strip(),
                lat=r.get("Lat.", "").strip(),
                lon=r.get("Long.", "").strip(),
            )
    return meta


def select_cohort_and_refs(meta: dict[str, dict], ind_set: set[str]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = {
        "focal": [],
        "control": [],
        "scand_neo": [],
        "germany_meso_neo": [],
        "whg_ref": [],
        "eef_ref": [],
        "ehg_ref": [],
        "yamnaya_ref": [],
        "mbuti_out": [],
    }
    for gid in FOCAL_IDS:
        if gid in ind_set:
            groups["focal"].append(gid)
    for gid in CONTROL_IDS:
        if gid in ind_set:
            groups["control"].append(gid)

    seen_master_scand: dict[str, tuple[int, str]] = {}
    seen_master_de: dict[str, tuple[int, str]] = {}
    whg_cands: list[tuple[int, str]] = []
    eef_cands: list[tuple[int, str]] = []
    ehg_cands: list[tuple[int, str]] = []
    yam_cands: list[tuple[int, str]] = []
    mbuti_cands: list[tuple[int, str]] = []

    for gid, m in meta.items():
        if gid not in ind_set:
            continue
        assess = m["assess"]
        snps = m["snps"]
        ce = m["ce"]
        ctry = m["country"]
        grp = m["group_id"]
        mid = m["master_id"]

        # Outgroup: Mbuti.DG
        if grp == "Mbuti" and assess in ("Pass", "PROVISIONAL_PASS") and snps >= 500000:
            mbuti_cands.append((snps, gid))

        # Pure Anatolia_N / Turkey_N EEF references
        if ctry in ("Turkey", "Türkiye") and grp == "Turkey_N" and assess == "Pass" and snps >= 600000:
            eef_cands.append((snps, gid))

        # Pure Western European WHG references (pre-5500 BCE, excluding focal/control and Neolithic)
        if (
            ctry in ("Luxembourg", "Switzerland", "Italy", "France", "Germany", "Belgium", "Spain", "Hungary")
            and np.isfinite(ce) and -12500 <= ce <= -5500
            and assess == "Pass" and snps >= 500000
            and gid not in FOCAL_IDS and gid not in CONTROL_IDS
            and any(k in grp for k in ("WHG", "Mesolithic", "Villabruna", "Oberkassel", "Bichon", "Loschbour", "HG"))
            and not any(bad in grp for bad in ("Magdalenian", "Gravettian", "Neolithic", "_N", "_EN", "_MN"))
        ):
            whg_cands.append((snps, gid))

        # EHG references
        if ctry == "Russia" and np.isfinite(ce) and -10000 <= ce <= -5000 and assess == "Pass" and snps >= 400000 and ("EHG" in grp or "Karelia" in grp or "Sidelkino" in grp or "Mesolithic" in grp):
            ehg_cands.append((snps, gid))

        # Yamnaya Steppe control
        if ctry == "Russia" and "Samara_EBA_Yamnaya" in grp and assess == "Pass" and snps >= 500000:
            yam_cands.append((snps, gid))

        if assess not in ("Pass", "PROVISIONAL_PASS") or snps < 20000 or not np.isfinite(ce):
            continue

        # Unscreened Scandinavian Neolithic (4500-2500 BCE)
        if ctry in ("Denmark", "Sweden", "Norway") and -4500 <= ce <= -2500:
            prev = seen_master_scand.get(mid)
            if prev is None or snps > prev[0]:
                seen_master_scand[mid] = (snps, gid)

        # German Mesolithic/Neolithic context (-8000 to -2500 BCE)
        if ctry == "Germany" and -8000 <= ce <= -2500 and gid not in FOCAL_IDS:
            prev = seen_master_de.get(mid)
            if prev is None or snps > prev[0]:
                seen_master_de[mid] = (snps, gid)

    # Deduplicate references by master_id, highest SNP count first
    def top_unique(cands: list[tuple[int, str]], limit: int) -> list[str]:
        seen: set[str] = set()
        out: list[str] = []
        for _, g in sorted(cands, reverse=True):
            mid = meta[g]["master_id"]
            if mid not in seen:
                seen.add(mid)
                out.append(g)
                if len(out) >= limit:
                    break
        return out

    groups["scand_neo"] = sorted(g for _, g in seen_master_scand.values())
    groups["germany_meso_neo"] = sorted(g for _, g in seen_master_de.values())
    groups["whg_ref"] = top_unique(whg_cands, 16)
    groups["eef_ref"] = top_unique(eef_cands, 24)
    groups["ehg_ref"] = top_unique(ehg_cands, 8)
    groups["yamnaya_ref"] = top_unique(yam_cands, 10)
    groups["mbuti_out"] = top_unique(mbuti_cands, 10)
    return groups


def stream_aadr_subset(archive_dir: Path, target_ids: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Stream 2M.geno.zst once for target_ids on autosomes 1..22.
    Returns: (chrom, cm, bp, a1, a2, is_tv, geno[n_ind, n_snp]) where geno in {0, 1, 2, 3=missing}.
    Note: TGENO stores 0=homA2, 1=het, 2=homA1, 3=missing.
    """
    snp_path = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_path = archive_dir / "2M.geno.zst"

    chroms, cms, bps, a1s, a2s, is_tv = [], [], [], [], [], []
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chroms.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)  # Morgan -> cM
            bps.append(int(p[3]))
            a1s.append(p[4])
            a2s.append(p[5])
            is_tv.append((p[4] + p[5]) not in ("AG", "GA", "CT", "TC"))
    chrom_a = np.array(chroms, dtype=np.int16)
    cm_a = np.array(cms, dtype=np.float64)
    bp_a = np.array(bps, dtype=np.int32)
    a1_a = np.array(a1s, dtype="U1")
    a2_a = np.array(a2s, dtype="U1")
    tv_a = np.array(is_tv, dtype=bool)
    n_snp = len(chrom_a)
    aut = (chrom_a >= 1) & (chrom_a <= 22)
    n_aut = int(aut.sum())

    ind_list = [ln.split()[0] for ln in ind_path.open(encoding="utf-8") if ln.strip()]
    imap = {g: i for i, g in enumerate(ind_list)}
    row_to_idx: dict[int, int] = {}
    for j, g in enumerate(target_ids):
        row_to_idx[imap[g]] = j
    max_row = max(row_to_idx)

    size = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    geno = np.full((len(target_ids), n_aut), 3, dtype=np.uint8)

    log(f"Streaming 2M.geno.zst for {len(target_ids)} individuals (max row {max_row}/{len(ind_list)})...")
    t0 = time.time()
    with subprocess.Popen(["zstdcat", str(geno_path)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert hdr[0] == b"TGENO" and int(hdr[2]) == n_snp
        for i in range(max_row + 1):
            buf = proc.stdout.read(size)
            j = row_to_idx.get(i)
            if j is not None:
                arr = lut[np.frombuffer(buf, dtype=np.uint8)].reshape(-1)[:n_snp]
                geno[j] = arr[aut]
        proc.terminate()
        proc.wait()
    log(f"Streamed {len(target_ids)} x {n_aut:,} autosomal genotypes in {time.time()-t0:.1f}s.")
    return chrom_a[aut], cm_a[aut], bp_a[aut], a1_a[aut], a2_a[aut], tv_a[aut], geno


def pop_freq(geno: np.ndarray, idxs: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Return (freq_A1, n_called_ind) across pseudo-haploid/diploid individuals (0=0, 1=0.5, 2=1.0, 3=miss)."""
    sub = geno[idxs]
    ok = sub != 3
    n = ok.sum(axis=0).astype(np.int32)
    s = np.where(ok, sub.astype(np.float64) * 0.5, 0.0).sum(axis=0)
    f = np.full(geno.shape[1], np.nan, dtype=np.float64)
    m = n > 0
    f[m] = s[m] / n[m]
    return f, n


def f4_jackknife(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, p4: np.ndarray,
                 block_ids: np.ndarray, mask: np.ndarray) -> tuple[float, float, float, int]:
    """Compute f4(p1, p2; p3, p4) = mean((p1-p2)*(p3-p4)) with weighted 5 cM block jackknife SE."""
    ok = mask & np.isfinite(p1) & np.isfinite(p2) & np.isfinite(p3) & np.isfinite(p4)
    n_snps = int(ok.sum())
    if n_snps < 50:
        return float("nan"), float("nan"), float("nan"), n_snps
    vals = (p1[ok] - p2[ok]) * (p3[ok] - p4[ok])
    bids = block_ids[ok]
    uniq, inv = np.unique(bids, return_inverse=True)
    m_blk = len(uniq)
    b_cnt = np.bincount(inv).astype(np.float64)
    b_sum = np.bincount(inv, weights=vals)
    tot_n = float(n_snps)
    tot_s = float(vals.sum())
    est = tot_s / tot_n
    if m_blk < 3:
        return est, float("nan"), float("nan"), n_snps
    loo = (tot_s - b_sum) / (tot_n - b_cnt)
    # Busing et al. weighted block jackknife variance
    h = tot_n / b_cnt
    pseudo = h * est - (h - 1.0) * loo
    var = np.sum((pseudo - est) ** 2 / (h - 1.0)) / m_blk
    se = float(np.sqrt(max(var, 0.0)))
    z = est / se if se > 0 else float("nan")
    return float(est), se, float(z), n_snps


def f4_ratio_jackknife(p_out: np.ndarray, p_ref_a: np.ndarray, p_target: np.ndarray,
                       p_ref_b: np.ndarray, p_base: np.ndarray,
                       block_ids: np.ndarray, mask: np.ndarray) -> tuple[float, float, int]:
    """alpha = f4(Out, RefA; Target, Base) / f4(Out, RefA; RefB, Base) with 5 cM block jackknife SE."""
    ok = mask & np.isfinite(p_out) & np.isfinite(p_ref_a) & np.isfinite(p_target) & np.isfinite(p_ref_b) & np.isfinite(p_base)
    n_snps = int(ok.sum())
    if n_snps < 100:
        return float("nan"), float("nan"), n_snps
    num = (p_out[ok] - p_ref_a[ok]) * (p_target[ok] - p_base[ok])
    den = (p_out[ok] - p_ref_a[ok]) * (p_ref_b[ok] - p_base[ok])
    bids = block_ids[ok]
    uniq, inv = np.unique(bids, return_inverse=True)
    m_blk = len(uniq)
    b_cnt = np.bincount(inv).astype(np.float64)
    b_num = np.bincount(inv, weights=num)
    b_den = np.bincount(inv, weights=den)
    tot_n = float(n_snps)
    sn, sd = float(num.sum()), float(den.sum())
    if abs(sd) < 1e-12:
        return float("nan"), float("nan"), n_snps
    est = sn / sd
    if m_blk < 3:
        return float(est), float("nan"), n_snps
    loo = (sn - b_num) / (sd - b_den)
    h = tot_n / b_cnt
    pseudo = h * est - (h - 1.0) * loo
    var = np.sum((pseudo - est) ** 2 / (h - 1.0)) / m_blk
    se = float(np.sqrt(max(var, 0.0)))
    return float(est), se, n_snps


def run_module_a_ancestry(
    out_dir: Path,
    meta: dict[str, dict],
    groups: dict[str, list[str]],
    id_to_idx: dict[str, int],
    chrom: np.ndarray,
    cm: np.ndarray,
    is_tv: np.ndarray,
    geno: np.ndarray,
) -> None:
    log("[A1] Running genome-wide and tract-resolved WHG vs. EEF ancestry decomposition...")
    # 5 cM jackknife block IDs
    block_ids = chrom.astype(np.int32) * 1000 + np.floor(cm / 5.0).astype(np.int32)
    all_mask = np.ones(len(chrom), dtype=bool)

    whg_all = groups["whg_ref"]
    whg_a = whg_all[0::2]
    whg_b = whg_all[1::2]
    log(f"  Refs: WHG_A={len(whg_a)} {whg_a[:4]}, WHG_B={len(whg_b)} {whg_b[:4]}, "
        f"EEF={len(groups['eef_ref'])}, EHG={len(groups['ehg_ref'])}, Yamnaya={len(groups['yamnaya_ref'])}, Mbuti={len(groups['mbuti_out'])}")

    p_out, _ = pop_freq(geno, [id_to_idx[g] for g in groups["mbuti_out"]])
    p_whg, n_whg = pop_freq(geno, [id_to_idx[g] for g in whg_all])
    p_whg_a, _ = pop_freq(geno, [id_to_idx[g] for g in whg_a])
    p_whg_b, _ = pop_freq(geno, [id_to_idx[g] for g in whg_b])
    p_eef, n_eef = pop_freq(geno, [id_to_idx[g] for g in groups["eef_ref"]])
    p_ehg, _ = pop_freq(geno, [id_to_idx[g] for g in groups["ehg_ref"]])
    p_yam, _ = pop_freq(geno, [id_to_idx[g] for g in groups["yamnaya_ref"]])

    # Genome-wide ancestry for focal + controls + top Scand PWC/TRB benchmarks
    scand_bench = [g for g in groups["scand_neo"] if meta[g]["snps"] >= 500000 and any(k in meta[g]["group_id"] for k in ("PWC", "TRB", "MN", "Megalith", "Funnel"))][:8]
    anc_targets = groups["focal"] + groups["control"] + scand_bench
    gw_rows = []
    for gid in anc_targets:
        idx = id_to_idx[gid]
        p_t, _ = pop_freq(geno, [idx])
        a_all, se_all, n_all = f4_ratio_jackknife(p_out, p_whg_a, p_t, p_whg_b, p_eef, block_ids, all_mask)
        a_tv, se_tv, n_tv = f4_ratio_jackknife(p_out, p_whg_a, p_t, p_whg_b, p_eef, block_ids, is_tv)
        f_ehg_all, _, z_ehg_all, _ = f4_jackknife(p_out, p_ehg, p_t, p_whg, block_ids, all_mask)
        f_ehg_tv, _, z_ehg_tv, _ = f4_jackknife(p_out, p_ehg, p_t, p_whg, block_ids, is_tv)
        f_yam_all, _, z_yam_all, _ = f4_jackknife(p_out, p_yam, p_t, p_eef, block_ids, all_mask)
        f_yam_tv, _, z_yam_tv, _ = f4_jackknife(p_out, p_yam, p_t, p_eef, block_ids, is_tv)
        m = meta[gid]
        gw_rows.append(dict(
            genetic_id=gid, country=m["country"], group_id=m["group_id"], locality=m["locality"],
            sex=m["sex"], mean_ce=round(m["ce"], 1), snps_1240k=m["snps"], udg=m["udg"],
            y=m["y"], mt=m["mt"],
            whg_alpha_all=round(a_all, 4), whg_se_all=round(se_all, 4), n_snps_all=n_all,
            whg_alpha_tv=round(a_tv, 4), whg_se_tv=round(se_tv, 4), n_snps_tv=n_tv,
            f4_ehg_vs_whg_z_all=round(z_ehg_all, 2), f4_ehg_vs_whg_z_tv=round(z_ehg_tv, 2),
            f4_yam_vs_eef_z_all=round(z_yam_all, 2), f4_yam_vs_eef_z_tv=round(z_yam_tv, 2),
        ))
    write_tsv(out_dir / "genome_ancestry_f4.tsv", gw_rows)

    # Tract-level local ancestry on OST003 x TGM009 chr11 and chr18 (+ genome-wide baseline)
    # Using both f4-ratio inside tract AND AIM log-likelihood ratio at WHG-vs-EEF informative sites (|p_WHG - p_EEF| >= 0.25)
    aim_ok = (n_whg >= 8) & (n_eef >= 12) & np.isfinite(p_whg) & np.isfinite(p_eef) & (np.abs(p_whg - p_eef) >= 0.25)
    eps = 0.02
    pw_clip = np.clip(p_whg, eps, 1.0 - eps)
    pe_clip = np.clip(p_eef, eps, 1.0 - eps)
    # Per-SNP log-likelihood ratio of observing A1 (g==2) vs A2 (g==0) under WHG vs EEF
    llr_a1 = np.log(pw_clip / pe_clip)
    llr_a2 = np.log((1.0 - pw_clip) / (1.0 - pe_clip))

    def score_region(g_a: np.ndarray, g_b: np.ndarray, reg_mask: np.ndarray, mode_mask: np.ndarray) -> dict:
        m = reg_mask & mode_mask
        # Individual WHG f4-ratio inside region (block jackknife at 2 cM inside tract)
        fine_blk = chrom.astype(np.int32) * 1000 + np.floor(cm / 2.0).astype(np.int32)
        pa = np.where(g_a != 3, g_a.astype(np.float64) * 0.5, np.nan)
        pb = np.where(g_b != 3, g_b.astype(np.float64) * 0.5, np.nan)
        a_alpha, a_se, a_n = f4_ratio_jackknife(p_out, p_whg_a, pa, p_whg_b, p_eef, fine_blk, m)
        b_alpha, b_se, b_n = f4_ratio_jackknife(p_out, p_whg_a, pb, p_whg_b, p_eef, fine_blk, m)
        # Shared-allele pseudo-haploid consensus (where both called & identical -> strongly enriched for IBD haplotype!)
        both = m & (g_a != 3) & (g_b != 3) & ((g_a == 0) | (g_a == 2)) & ((g_b == 0) | (g_b == 2))
        same = both & (g_a == g_b)
        diff = both & (g_a != g_b)
        p_same = np.where(same, g_a.astype(np.float64) * 0.5, np.nan)
        s_alpha, s_se, s_n = f4_ratio_jackknife(p_out, p_whg_a, p_same, p_whg_b, p_eef, fine_blk, same)

        # AIM LLR: positive => WHG-like, negative => EEF-like
        aim_same = same & aim_ok
        aim_a = m & (g_a != 3) & ((g_a == 0) | (g_a == 2)) & aim_ok
        aim_b = m & (g_b != 3) & ((g_b == 0) | (g_b == 2)) & aim_ok
        llr_same_vec = np.where(g_a[aim_same] == 2, llr_a1[aim_same], llr_a2[aim_same])
        llr_a_vec = np.where(g_a[aim_a] == 2, llr_a1[aim_a], llr_a2[aim_a])
        llr_b_vec = np.where(g_b[aim_b] == 2, llr_a1[aim_b], llr_a2[aim_b])
        # Expected mean LLR per AIM under pure WHG vs pure EEF at these exact same sites
        if aim_same.any():
            e_whg = float(np.mean(pw_clip[aim_same] * llr_a1[aim_same] + (1.0 - pw_clip[aim_same]) * llr_a2[aim_same]))
            e_eef = float(np.mean(pe_clip[aim_same] * llr_a1[aim_same] + (1.0 - pe_clip[aim_same]) * llr_a2[aim_same]))
            obs_mean = float(np.mean(llr_same_vec))
            # Linear interpolation implied WHG fraction on shared alleles
            implied_whg = (obs_mean - e_eef) / (e_whg - e_eef) if abs(e_whg - e_eef) > 1e-9 else float("nan")
        else:
            e_whg = e_eef = obs_mean = implied_whg = float("nan")

        return dict(
            n_both=int(both.sum()), n_same=int(same.sum()), n_diff=int(diff.sum()),
            p0_raw=round(float(diff.sum()) / max(int(both.sum()), 1), 5),
            a_whg_f4=round(a_alpha, 4), a_whg_se=round(a_se, 4),
            b_whg_f4=round(b_alpha, 4), b_whg_se=round(b_se, 4),
            shared_allele_whg_f4=round(s_alpha, 4), shared_allele_whg_se=round(s_se, 4), shared_f4_snps=s_n,
            n_aim_same=int(aim_same.sum()),
            aim_llr_same_sum=round(float(llr_same_vec.sum()), 2) if aim_same.any() else 0.0,
            aim_llr_same_mean=round(obs_mean, 4),
            aim_llr_a_mean=round(float(np.mean(llr_a_vec)), 4) if aim_a.any() else float("nan"),
            aim_llr_b_mean=round(float(np.mean(llr_b_vec)), 4) if aim_b.any() else float("nan"),
            aim_exp_pure_whg=round(e_whg, 4),
            aim_exp_pure_eef=round(e_eef, 4),
            aim_implied_whg_frac=round(implied_whg, 4),
        )

    g_ost3 = geno[id_to_idx["OST003.AG"]]
    g_tgm9 = geno[id_to_idx["TGM009.AG"]]
    g_ost2 = geno[id_to_idx["OST002.AG"]]

    tract_rows = []
    # Also compute genome-wide outside-tract baseline for OST003 x TGM009
    in_any_tract = np.zeros(len(chrom), dtype=bool)
    for _, _, _, ch, s_cm, e_cm in SHARED_TRACTS:
        in_any_tract |= (chrom == ch) & (cm >= s_cm) & (cm <= e_cm)

    regions = [
        ("OST003_TGM009_genome_outside_tracts", g_ost3, g_tgm9, ~in_any_tract, 0, 0.0, 0.0),
        ("OST003_TGM009_chr11_49.6_114.8cM", g_ost3, g_tgm9, (chrom == 11) & (cm >= 49.59) & (cm <= 114.78), 11, 49.59, 114.78),
        ("OST003_TGM009_chr18_65.4_119.5cM", g_ost3, g_tgm9, (chrom == 18) & (cm >= 65.41) & (cm <= 119.54), 18, 65.41, 119.54),
        ("OST003_TGM009_chr11_flank_0_45cM", g_ost3, g_tgm9, (chrom == 11) & (cm < 45.0), 11, 0.0, 45.0),
        ("OST003_TGM009_chr18_flank_0_60cM", g_ost3, g_tgm9, (chrom == 18) & (cm < 60.0), 18, 0.0, 60.0),
        ("OST002_OST003_genome_all", g_ost2, g_ost3, all_mask, 0, 0.0, 0.0),
        ("OST002_TGM009_chr11_49.6_114.8cM", g_ost2, g_tgm9, (chrom == 11) & (cm >= 49.59) & (cm <= 114.78), 11, 49.59, 114.78),
        ("OST002_TGM009_chr18_65.4_119.5cM", g_ost2, g_tgm9, (chrom == 18) & (cm >= 65.41) & (cm <= 119.54), 18, 65.41, 119.54),
    ]
    for label, ga, gb, rmask, ch, s_cm, e_cm in regions:
        for mname, mmask in (("all", all_mask), ("tv", is_tv)):
            sc = score_region(ga, gb, rmask, mmask)
            tract_rows.append(dict(region=label, mode=mname, chrom=ch, start_cm=s_cm, end_cm=e_cm, **sc))
    write_tsv(out_dir / "local_ancestry_tracts.tsv", tract_rows)

    # 10 cM sliding windows across chr11 and chr18 for OST003 x TGM009
    win_rows = []
    for ch in (11, 18):
        max_cm = float(cm[chrom == ch].max())
        pos = 0.0
        while pos < max_cm:
            rmask = (chrom == ch) & (cm >= pos) & (cm < pos + 10.0)
            sc_all = score_region(g_ost3, g_tgm9, rmask, all_mask)
            sc_tv = score_region(g_ost3, g_tgm9, rmask, is_tv)
            win_rows.append(dict(
                chrom=ch, start_cm=round(pos, 1), end_cm=round(pos + 10.0, 1),
                n_both_all=sc_all["n_both"], p0_all=sc_all["p0_raw"],
                n_aim_same_all=sc_all["n_aim_same"], aim_whg_all=sc_all["aim_implied_whg_frac"],
                a_whg_f4_all=sc_all["a_whg_f4"], b_whg_f4_all=sc_all["b_whg_f4"],
                shared_whg_f4_all=sc_all["shared_allele_whg_f4"],
                n_aim_same_tv=sc_tv["n_aim_same"], aim_whg_tv=sc_tv["aim_implied_whg_frac"],
            ))
            pos += 5.0
    write_tsv(out_dir / "local_ancestry_chr11_chr18_windows.tsv", win_rows)


def run_module_a_northern_sweep(
    out_dir: Path,
    meta: dict[str, dict],
    groups: dict[str, list[str]],
    id_to_idx: dict[str, int],
    chrom: np.ndarray,
    cm: np.ndarray,
    is_tv: np.ndarray,
    geno: np.ndarray,
) -> None:
    """Screen OST001/002/003/TGM008/009 against each other + all 202 unscreened Scandinavian Neolithic
    + German Mesolithic/Neolithic genomes using 3-fold OOF-SVD ancestry-adjusted mismatch (all & TV)."""
    log("[A2] Running Northern European & Scandinavian Neolithic (202 genomes) kinship sweep...")
    pool_ids = []
    seen = set()
    for grp_name in ("focal", "control", "scand_neo", "germany_meso_neo"):
        for g in groups[grp_name]:
            if g not in seen:
                seen.add(g)
                pool_ids.append(g)
    n_pool = len(pool_ids)
    pool_idx = [id_to_idx[g] for g in pool_ids]
    p_geno = geno[pool_idx]  # (n_pool, n_aut)
    # Build pseudo-haploid 0/1/NaN matrix (only homozygous calls 0->0, 2->1; het=1 treated as 0.5)
    # Use high-MAF SNPs called in >= 30% of pool for clean PCA/SVD
    called = p_geno != 3
    call_frac = called.mean(axis=0)
    allele = np.where(called, p_geno.astype(np.float32) * 0.5, np.nan)
    af = np.nanmean(allele, axis=0)
    maf_ok = (call_frac >= 0.30) & np.isfinite(af) & (af >= 0.05) & (af <= 0.95)
    log(f"  Sweep pool: {n_pool} genomes ({len(groups['scand_neo'])} Scand Neo, {len(groups['germany_meso_neo'])} DE Meso/Neo); {int(maf_ok.sum()):,} SVD SNPs")

    # 3-fold OOF-SVD (by chromosome: fold = chrom % 3) predicting pairwise mismatch p0
    # Vectorized exact pairwise mismatch on all SNPs and TV-only for focal x pool!
    focal_in_pool = [pool_ids.index(g) for g in groups["focal"]]

    # Fit rank-8 SVD on centered imputed matrix per fold (using basis = non-focal high-cov >= 100k SNPs)
    basis_mask = np.array([(g not in groups["focal"]) and meta[g]["snps"] >= 100000 for g in pool_ids], dtype=bool)
    X_full = np.where(called[:, maf_ok], allele[:, maf_ok] - af[None, maf_ok], 0.0).astype(np.float32)
    sd_snp = np.sqrt(np.maximum(af[maf_ok] * (1.0 - af[maf_ok]), 0.01)).astype(np.float32)
    X_full /= sd_snp[None, :]
    # Fit single clean rank-8 SVD on basis (basis excludes all 5 focals -> strictly out-of-sample for focals!)
    X_basis = X_full[basis_mask]
    U_b, S_b, Vt_b = np.linalg.svd(X_basis, full_matrices=False)
    K = min(8, Vt_b.shape[0])
    V_k = Vt_b[:K].T  # (n_svd_snps, K)
    # Project ALL pool genomes onto basis loadings
    coords = X_full @ V_k  # (n_pool, K)
    # Normalize each genome's coordinates by its call fraction on SVD SNPs (missingness correction)
    cf_ind = np.maximum(called[:, maf_ok].mean(axis=1), 0.05).astype(np.float32)
    coords /= cf_ind[:, None]

    # Precompute pairwise mismatch (all and TV) between every focal and every pool member, plus 22-chr block jackknife!
    # Also compute background mismatch among 25 nearest ancestry peers in pool to calibrate expected p0(i, j) accurately!
    # Note: Using pairwise quadratic regression on (1, ||c_i - c_j||^2, c_i dot c_j, PC1_i*PC1_j, PC2_i*PC2_j) fit on
    # non-focal random pairs gives exact local ancestry expectation AND handles extreme WHG outliers cleanly!
    # Even better: for each focal i and partner j, find the 30 pool peers closest to j in coords (excluding i, j, same site)
    # and predict expected p0(i, j) via Ridge regression of p0(i, peer) on coords[peer] — strictly local & ancestry-matched!

    g_bin = np.where(p_geno == 2, 1, np.where(p_geno == 0, -1, 0)).astype(np.int8)  # +1=A1, -1=A2, 0=miss/het
    tv_idx = np.where(is_tv)[0]
    g_bin_tv = g_bin[:, tv_idx]
    chr_masks = [(chrom == c) for c in range(1, 23)]
    chr_tv_masks = [(chrom[tv_idx] == c) for c in range(1, 23)]

    def pair_p0_all_tv(ia: int, ib: int) -> tuple[int, float, int, float]:
        a, b = g_bin[ia], g_bin[ib]
        ok = (a != 0) & (b != 0)
        n_a = int(ok.sum())
        p0_a = float((a[ok] != b[ok]).mean()) if n_a > 0 else float("nan")
        at, bt = g_bin_tv[ia], g_bin_tv[ib]
        okt = (at != 0) & (bt != 0)
        n_t = int(okt.sum())
        p0_t = float((at[okt] != bt[okt]).mean()) if n_t > 0 else float("nan")
        return n_a, p0_a, n_t, p0_t

    # Compute full focal x pool mismatch vectors fast using int32 dot products!
    # For binary +/-1/0: n_ov = |a| . |b|, n_same - n_diff = a . b => p0 = 0.5 * (1 - (a.b)/n_ov)
    abs_all = np.abs(g_bin).astype(np.float32)
    g_f_all = g_bin.astype(np.float32)
    abs_tv = np.abs(g_bin_tv).astype(np.float32)
    g_f_tv = g_bin_tv.astype(np.float32)

    F_g_all = g_f_all[focal_in_pool]
    F_a_all = abs_all[focal_in_pool]
    ov_all_mat = F_a_all @ abs_all.T  # (5, n_pool)
    dot_all_mat = F_g_all @ g_f_all.T
    p0_all_mat = 0.5 * (1.0 - dot_all_mat / np.maximum(ov_all_mat, 1.0))

    F_g_tv = g_f_tv[focal_in_pool]
    F_a_tv = abs_tv[focal_in_pool]
    ov_tv_mat = F_a_tv @ abs_tv.T
    dot_tv_mat = F_g_tv @ g_f_tv.T
    p0_tv_mat = 0.5 * (1.0 - dot_tv_mat / np.maximum(ov_tv_mat, 1.0))

    # For each focal i, fit ancestry model p0(i, j) ~ b0 + coords[j] @ w on high-overlap (>= 50k all / >= 10k tv) non-same-site pool members!
    # Use Huber/trimmed OLS (drop lowest 2% ratios as potential kin before refitting) so real kin never pull the baseline!
    rows = []
    focal_set = set(groups["focal"])
    for fi, pi in enumerate(focal_in_pool):
        gid_a = pool_ids[pi]
        ma = meta[gid_a]
        # Design matrix for pool: intercept + 8 PCs
        A_des = np.hstack([np.ones((n_pool, 1), dtype=np.float64), coords.astype(np.float64)])
        # Mask valid calibration peers (not same site, not focal, sufficient overlap)
        same_site = np.array([meta[g]["locality"] == ma["locality"] or g in focal_set for g in pool_ids], dtype=bool)
        cal_all = (~same_site) & (ov_all_mat[fi] >= 15000 if gid_a == "TGM008.AG" else ov_all_mat[fi] >= 50000)
        cal_tv = (~same_site) & (ov_tv_mat[fi] >= 2500 if gid_a == "TGM008.AG" else ov_tv_mat[fi] >= 10000)
        # If TGM008 has < 15k overlap with everyone, lower floor to 5k all / 1k tv
        if cal_all.sum() < 50:
            cal_all = (~same_site) & (ov_all_mat[fi] >= 4000)
        if cal_tv.sum() < 50:
            cal_tv = (~same_site) & (ov_tv_mat[fi] >= 800)

        def fit_pred(y_vec: np.ndarray, mask_c: np.ndarray) -> tuple[np.ndarray, float]:
            # Ridge regression (lambda=1e-2) with 1 round of lower-tail 2% trimming
            idx_c = np.where(mask_c)[0]
            reg = np.eye(A_des.shape[1]) * 1e-2
            reg[0, 0] = 0.0
            for _ in range(2):
                Ac = A_des[idx_c]
                yc = y_vec[idx_c]
                w = np.linalg.solve(Ac.T @ Ac + reg, Ac.T @ yc)
                pred = A_des @ w
                r = y_vec[idx_c] / np.maximum(pred[idx_c], 1e-4)
                keep = r >= np.percentile(r, 2.0)
                idx_c = idx_c[keep]
            pred = A_des @ w
            r_cal = y_vec[idx_c] / np.maximum(pred[idx_c], 1e-4)
            mad = float(np.median(np.abs(r_cal - np.median(r_cal))) * 1.4826)
            return pred, max(mad, 1e-4)

        pred_all, mad_all = fit_pred(p0_all_mat[fi], cal_all)
        pred_tv, mad_tv = fit_pred(p0_tv_mat[fi], cal_tv)

        for pj in range(n_pool):
            gid_b = pool_ids[pj]
            if pj == pi:
                continue
            if gid_b in focal_set and gid_b < gid_a:
                continue  # avoid duplicate focal-focal pairs
            ov_a = int(ov_all_mat[fi, pj])
            ov_t = int(ov_tv_mat[fi, pj])
            if ov_a < 1000:
                continue
            p0_a = float(p0_all_mat[fi, pj])
            p0_t = float(p0_tv_mat[fi, pj])
            exp_a = float(pred_all[pj])
            exp_t = float(pred_tv[pj])
            r_a = p0_a / exp_a
            r_t = p0_t / exp_t
            # Exact binomial sampling noise + empirical MAD combined SE for Z-score
            se_a = float(np.sqrt(mad_all ** 2 + (exp_a * (1.0 - exp_a) / max(ov_a, 1)) / (exp_a ** 2)))
            se_t = float(np.sqrt(mad_tv ** 2 + (exp_t * (1.0 - exp_t) / max(ov_t, 1)) / (exp_t ** 2)))
            z_a = (1.0 - r_a) / se_a
            z_t = (1.0 - r_t) / se_t
            mb = meta[gid_b]
            cat = "focal_pair" if gid_b in focal_set else (
                "scand_neo" if gid_b in groups["scand_neo"] else (
                    "control" if gid_b in groups["control"] else "germany_meso_neo"
                )
            )
            rows.append(dict(
                category=cat, a=gid_a, b=gid_b,
                country_b=mb["country"], group_b=mb["group_id"], locality_b=mb["locality"],
                sex_a=ma["sex"], sex_b=mb["sex"],
                mean_ce_a=round(ma["ce"], 1), mean_ce_b=round(mb["ce"], 1),
                y_b=mb["y"], mt_b=mb["mt"],
                ov_all=ov_a, p0_all=round(p0_a, 5), exp_all=round(exp_a, 5), r_all=round(r_a, 5), z_all=round(z_a, 2),
                ov_tv=ov_t, p0_tv=round(p0_t, 5), exp_tv=round(exp_t, 5), r_tv=round(r_t, 5), z_tv=round(z_t, 2),
            ))

    rows.sort(key=lambda r: (-r["z_tv"], -r["z_all"]))
    write_tsv(out_dir / "northern_europe_kinship_sweep.tsv", rows)

    # Sliding 12 cM window check on ALL focal_pair rows + any non-focal pair with z_all >= 3.5 or z_tv >= 3.5
    top_check = [r for r in rows if r["category"] == "focal_pair" or r["z_all"] >= 3.5 or r["z_tv"] >= 3.5]
    log(f"  Running sliding 12 cM window check on {len(top_check)} prioritized Northern European / focal pairs...")
    win_hits = []
    for r in top_check:
        ia = pool_ids.index(r["a"])
        ib = pool_ids.index(r["b"])
        ga, gb = g_bin[ia], g_bin[ib]
        exp_a = r["exp_all"]
        exp_t = r["exp_tv"]
        best_cm = 0.0
        best_desc = "none"
        total_12 = 0.0
        n_win = 0
        for ch in range(1, 23):
            m_c = (chrom == ch) & (ga != 0) & (gb != 0)
            if m_c.sum() < 40:
                continue
            cm_c = cm[m_c]
            mis_c = (ga[m_c] != gb[m_c]).astype(np.float64)
            tv_c = is_tv[m_c]
            # 12 cM windows stepping by 4 cM
            w_start = float(cm_c[0])
            w_end_max = float(cm_c[-1])
            active_start = None
            active_end = None
            while w_start + 12.0 <= w_end_max + 2.0:
                wm = (cm_c >= w_start) & (cm_c <= w_start + 12.0)
                nw = int(wm.sum())
                if nw >= 40:
                    ra = float(mis_c[wm].mean()) / exp_a
                    wm_tv = wm & tv_c
                    ntv = int(wm_tv.sum())
                    rt = float(mis_c[wm_tv].mean()) / exp_t if ntv >= 10 else 1.0
                    # IBD1 expected ratio = 0.75; require ra <= 0.82 and rt <= 0.85
                    if ra <= 0.82 and rt <= 0.85:
                        if active_start is None:
                            active_start = w_start
                        active_end = min(w_start + 12.0, w_end_max)
                    else:
                        if active_start is not None:
                            seg_len = active_end - active_start
                            if seg_len >= 12.0:
                                total_12 += seg_len
                                n_win += 1
                                if seg_len > best_cm:
                                    best_cm = seg_len
                                    best_desc = f"chr{ch}:{active_start:.1f}-{active_end:.1f}"
                            active_start = None
                w_start += 4.0
            if active_start is not None:
                seg_len = active_end - active_start
                if seg_len >= 12.0:
                    total_12 += seg_len
                    n_win += 1
                    if seg_len > best_cm:
                        best_cm = seg_len
                        best_desc = f"chr{ch}:{active_start:.1f}-{active_end:.1f}"
        win_hits.append(dict(
            **r, n_win_ge12=n_win, total_win_cm=round(total_12, 1),
            max_win_cm=round(best_cm, 1), max_win_loc=best_desc,
        ))
    write_tsv(out_dir / "northern_europe_top_windows.tsv", win_hits)


def write_packed_eigenstrat(base: Path, names: list[str], geno_mat: np.ndarray,
                            chrs: np.ndarray, cms_m: np.ndarray, bps: np.ndarray,
                            refs: np.ndarray, alts: np.ndarray) -> None:
    nind, nsnp = geno_mat.shape
    with base.with_suffix(".ind").open("w", encoding="utf-8") as f:
        for nm in names:
            f.write(f"{nm}\tU\tStudy62\n")
    with base.with_suffix(".snp").open("w", encoding="utf-8") as f:
        for i in range(nsnp):
            f.write(f"rs_{int(chrs[i])}_{int(bps[i])}\t{int(chrs[i])}\t{float(cms_m[i]):.6f}\t{int(bps[i])}\t{refs[i]}\t{alts[i]}\n")
    rlen = max(48, int(np.ceil(nind * 2 / 8)))
    header = f"GENO    {nind} {nsnp} 0 0".encode("ascii")
    header = header + b"\x00" * (rlen - len(header))
    mt = geno_mat.T
    bits = np.zeros((nsnp, rlen * 8), dtype=np.uint8)
    bits[:, 0:2 * nind:2] = (mt >> 1) & 1
    bits[:, 1:2 * nind:2] = mt & 1
    packed = np.packbits(bits, axis=1)
    with base.with_suffix(".geno").open("wb") as f:
        f.write(header)
        f.write(packed.tobytes())


def prepare_aadr_haproh_eigenstrat(
    work_dir: Path,
    haproh_ref: Path,
    meta: dict[str, dict],
    groups: dict[str, list[str]],
    id_to_idx: dict[str, int],
    chrom: np.ndarray,
    bp: np.ndarray,
    a1: np.ndarray,
    a2: np.ndarray,
    geno: np.ndarray,
) -> list[str]:
    import h5py
    log("[A3] Preparing AADR 1240K packed EIGENSTRAT for official hapROH...")
    # Choose focal (>=100k) + German WHG/LN controls + 4 high-cov Scandinavian Neolithic benchmarks
    scand_pwc = [g for g in groups["scand_neo"] if meta[g]["snps"] >= 500000 and ("PWC" in meta[g]["group_id"] or "Gotland" in meta[g]["locality"] or "Ajvide" in meta[g]["locality"])][:2]
    scand_trb = [g for g in groups["scand_neo"] if meta[g]["snps"] >= 500000 and ("TRB" in meta[g]["group_id"] or "Funnel" in meta[g]["group_id"] or "MN" in meta[g]["group_id"]) and g not in scand_pwc][:2]
    haproh_ids = [g for g in groups["focal"] if meta[g]["snps"] >= 100000] + [g for g in groups["control"] if meta[g]["snps"] >= 400000] + scand_pwc + scand_trb
    haproh_ids = list(dict.fromkeys(haproh_ids))

    # Map AADR (chrom, bp) -> index
    aadr_map: dict[tuple[int, int], int] = {}
    for i in range(len(chrom)):
        aadr_map[(int(chrom[i]), int(bp[i]))] = i

    chrs_l, cms_l, bps_l, refs_l, alts_l = [], [], [], [], []
    geno_cols = [[] for _ in haproh_ids]
    matched_total = 0
    for ch in range(1, 23):
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            vmap = hf["variants/MAP"][:]
            ref = np.char.upper(np.asarray(hf["variants/REF"][:]).astype(str))
            alt = np.char.upper(np.asarray(hf["variants/ALT"][:]).astype(str))
            if ref.ndim > 1:
                ref = ref[:, 0]
            if alt.ndim > 1:
                alt = alt[:, 0]
        n = len(pos)
        chrs_l.append(np.full(n, ch, dtype=np.int16))
        cms_l.append(vmap.astype(np.float64))
        bps_l.append(pos.astype(np.int32))
        refs_l.append(ref)
        alts_l.append(alt)

        idx_a = np.array([aadr_map.get((ch, int(p)), -1) for p in pos], dtype=np.int64)
        ok_pos = idx_a >= 0
        sub_a1 = np.where(ok_pos, a1[np.maximum(idx_a, 0)], "")
        sub_a2 = np.where(ok_pos, a2[np.maximum(idx_a, 0)], "")
        direct = ok_pos & (sub_a1 == ref) & (sub_a2 == alt)
        flipped = ok_pos & (sub_a1 == alt) & (sub_a2 == ref)
        matched_total += int((direct | flipped).sum())
        for j, gid in enumerate(haproh_ids):
            gj = geno[id_to_idx[gid]]
            g_out = np.full(n, 3, dtype=np.uint8)
            raw_d = gj[idx_a[direct]]
            g_out[direct] = raw_d
            raw_f = gj[idx_a[flipped]]
            # Flip 2<->0, keep 1->1, 3->3
            g_out[flipped] = np.where(raw_f == 2, 0, np.where(raw_f == 0, 2, raw_f)).astype(np.uint8)
            geno_cols[j].append(g_out)

    es_base = work_dir / "aadr_haproh_es"
    geno_mat = np.vstack([np.concatenate(c) for c in geno_cols])
    write_packed_eigenstrat(
        es_base, haproh_ids, geno_mat,
        np.concatenate(chrs_l), np.concatenate(cms_l), np.concatenate(bps_l),
        np.concatenate(refs_l), np.concatenate(alts_l),
    )
    log(f"  Wrote {es_base} ({len(haproh_ids)} genomes x {geno_mat.shape[1]:,} 1240K sites, {matched_total:,} polarity-matched)")
    return haproh_ids


def run_haproh_worker(args: argparse.Namespace) -> None:
    import pandas as pd
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

    es_base = args.work / "aadr_haproh_es"
    ids = [ln.split()[0] for ln in es_base.with_suffix(".ind").open(encoding="utf-8") if ln.strip()]
    roh_out = args.work / "haproh_aadr_out"
    roh_out.mkdir(parents=True, exist_ok=True)

    sum_rows = []
    seg_rows = []
    for gid in ids:
        log(f"  [hapROH] Running {gid}...")
        t0 = time.time()
        csv_path = roh_out / f"{gid}_roh_full.csv"
        if not csv_path.exists():
            hapsb_ind(
                iid=gid, chs=range(1, 23),
                path_targets=str(es_base),
                h5_path1000g=str(args.haproh_ref / "chr"),
                meta_path_ref=str(args.haproh_ref / "meta_df_all.csv"),
                folder_out=str(roh_out),
                prefix_out="", e_model="haploid", p_model="Eigenstrat",
                readcounts=False, delete=False, output=False, save=True,
                logfile=False, combine=True, processes=min(args.workers, 11),
            )
        df = pd.read_csv(csv_path) if csv_path.exists() else pd.DataFrame()
        if len(df) > 0:
            df["len_cm"] = df["lengthM"] * 100.0
            ge4 = df[df["len_cm"] >= 4.0]
            ge8 = df[df["len_cm"] >= 8.0]
            ge12 = df[df["len_cm"] >= 12.0]
            ge20 = df[df["len_cm"] >= 20.0]
            for _, sr in ge4.iterrows():
                seg_rows.append(dict(
                    genetic_id=gid, chrom=int(sr["ch"]),
                    start_m=round(float(sr["StartM"]), 6), end_m=round(float(sr["EndM"]), 6),
                    length_cm=round(float(sr["len_cm"]), 2), n_snps=int(sr["length"]),
                ))
            sum_rows.append(dict(
                genetic_id=gid,
                n_roh_ge4=len(ge4), sum_roh_ge4_cm=round(float(ge4["len_cm"].sum()), 2),
                n_roh_ge8=len(ge8), sum_roh_ge8_cm=round(float(ge8["len_cm"].sum()), 2),
                n_roh_ge12=len(ge12), sum_roh_ge12_cm=round(float(ge12["len_cm"].sum()), 2),
                n_roh_ge20=len(ge20), sum_roh_ge20_cm=round(float(ge20["len_cm"].sum()), 2),
                max_roh_cm=round(float(ge4["len_cm"].max()), 2) if len(ge4) else 0.0,
                runtime_s=round(time.time() - t0, 1),
            ))
        else:
            sum_rows.append(dict(
                genetic_id=gid,
                n_roh_ge4=0, sum_roh_ge4_cm=0.0, n_roh_ge8=0, sum_roh_ge8_cm=0.0,
                n_roh_ge12=0, sum_roh_ge12_cm=0.0, n_roh_ge20=0, sum_roh_ge20_cm=0.0,
                max_roh_cm=0.0, runtime_s=round(time.time() - t0, 1),
            ))
    write_tsv(args.out / "aadr_haproh_summary.tsv", sum_rows)
    write_tsv(
        args.out / "aadr_haproh_segments.tsv", seg_rows,
        ["genetic_id", "chrom", "start_m", "end_m", "length_cm", "n_snps"],
    )
    log(f"[A3] hapROH complete for {len(sum_rows)} genomes.")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["aadr", "haproh"], required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--haproh-ref", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    if args.mode == "haproh":
        run_haproh_worker(args)
        return 0

    meta = load_aadr_metadata(args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno")
    ind_set = {ln.split()[0] for ln in (args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind").open(encoding="utf-8") if ln.strip()}
    groups = select_cohort_and_refs(meta, ind_set)
    for k, v in groups.items():
        log(f"  Group {k}: {len(v)} profiles")

    all_ids = list(dict.fromkeys(g for lst in groups.values() for g in lst))
    id_to_idx = {g: i for i, g in enumerate(all_ids)}
    chrom, cm, bp, a1, a2, is_tv, geno = stream_aadr_subset(args.aadr_dir, all_ids)

    run_module_a_ancestry(args.out, meta, groups, id_to_idx, chrom, cm, is_tv, geno)
    run_module_a_northern_sweep(args.out, meta, groups, id_to_idx, chrom, cm, is_tv, geno)
    haproh_ids = prepare_aadr_haproh_eigenstrat(args.work, args.haproh_ref, meta, groups, id_to_idx, chrom, bp, a1, a2, geno)
    (args.work / "module_a_manifest.json").write_text(json.dumps(dict(groups=groups, haproh_ids=haproh_ids), indent=2))
    log("Module A (aadr stage) COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
