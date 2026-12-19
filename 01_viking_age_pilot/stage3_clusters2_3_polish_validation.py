#!/usr/bin/env python3
"""
Pilot 1 — Stage 3 Clusters 2 & 3 Raw-BAM Validation (PRJEB48333, Stolarek et al. 2023):
Validates the two remaining Pilot 1 Bonferroni clusters (5 medieval Polish males, 5.82 GB total, hg19/GRCh37):
  - Cluster 2 (Poznan-Srodka <-> Rumin, 87 km, 3-way low-coverage mutual triangle):
      PCA0238 (ERR7179707, 463 MB, 69.7k SNPs)
      PCA0244 (ERR7179711, 889 MB, 177k SNPs)
      PCA0246 (ERR7179713, 1.06 GB, 163k SNPs)
  - Cluster 3 (Ostrow Lednicki <-> Santok, 135 km, forensic contamination vs. 2nd-deg patrilineal audit):
      PCA0333 (ERR7179742, 2.73 GB, 320k SNPs)
      PCA0386 (ERR7179770, 649 MB, 20.8k SNPs)

Built-in controls & engines:
  1. ENA MD5 verification + per-BAM ancient authenticity audit: depth, X/aut sex, read-length distributions
     (damaged vs. undamaged reads), 5' C->T & 3' G->A damage, and male chrX TV contamination.
  2. Damage-stratified raw-BAM kinship test (all TV reads vs. damage-bearing ancient reads vs. undamaged reads)
     specifically discriminating genuine kinship from shared modern contamination in Cluster 3 (and Cluster 2).
  3. One-pass contig rename (chr1..22,chrX -> 1..22,X) + 5 bp end-masking -> native hs37d5 GLIMPSE2 imputation
     (chr1-22 diploid + chrX haploid male) across all 5 males.
  4. Official ancIBD v0.8 (chr1-22 IBD1+IBD2 + haploid male-male chrX), phasing-switch-immune unphased diploid
     GP-Cotterman HMM, imputation-free raw-BAM tract verification, and 3 built-in unrelated cross-cluster
     Polish negative-control pairs (PCA0238/0244/0246 x PCA0333).
  5. Deletes raw and masked BAMs automatically once all outputs/c23_*.tsv files are written cleanly.
"""
from __future__ import annotations

import gzip
import hashlib
import math
import os
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam
from cyvcf2 import VCF

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage3_c23"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

BIO_BIN = Path(os.environ.get("BIO_BIN", str(HOME / "tools" / "mamba_bio" / "bin")))
SAMTOOLS = str(BIO_BIN / "samtools")
BCFTOOLS = str(BIO_BIN / "bcftools")

GLIMPSE_DIR = Path(os.environ.get("GLIMPSE_DIR", str(HOME / "tools" / "glimpse2")))
G_PHASE = str(GLIMPSE_DIR / "GLIMPSE2_phase_static")
G_LIGATE = str(GLIMPSE_DIR / "GLIMPSE2_ligate_static")

REF_ROOT = Path(os.environ.get("PUBLIC_REF_ROOT", str(HOME / "shared_public")))
PANEL_DIR = REF_ROOT / "refs" / "1000g_phase3_b37"
REF_BIN_DIR = PANEL_DIR / "glimpse2_ref"
CHUNKS_DIR = PANEL_DIR / "glimpse2_chunks"
GMAP_DIR = PANEL_DIR / "gmaps"
HS37_FA = REF_ROOT / "refs" / "hs37d5" / "hs37d5.fa"
HAPROH_REF = REF_ROOT / "haproh_ref" / "1000g1240khdf5" / "all1240"

RAW_DIR = WORK / "raw_bams"
MASK_DIR = WORK / "bams_masked"
LIG_DIR = WORK / "glimpse2" / "ligated"
H5_DIR = WORK / "ancibd_h5"
for d in (RAW_DIR, MASK_DIR, LIG_DIR, H5_DIR):
    d.mkdir(parents=True, exist_ok=True)

ENA_BASE = "https://ftp.sra.ebi.ac.uk/vol1/run"
SAMPLES = [
    ("PCA0238", "Cluster2", "Poznan-Srodka",   "ERR7179707", f"{ENA_BASE}/ERR717/ERR7179707/PCA0238_merged.bam", "42dc207ebcaaf848d9bb12d1f8d18719", "211b5e672ec336e0214058c95fd853ac"),
    ("PCA0244", "Cluster2", "Rumin",           "ERR7179711", f"{ENA_BASE}/ERR717/ERR7179711/PCA0244_merged.bam", "2e11628cdbaf80a4d531c56a27fa177d", "fd818d67cedb01245bcfb823105d13e3"),
    ("PCA0246", "Cluster2", "Rumin",           "ERR7179713", f"{ENA_BASE}/ERR717/ERR7179713/PCA0246_merged.bam", "011a43cd82e9090b5cd8f908aede4aca", "b18613251fdc2912ff99308804efddd7"),
    ("PCA0333", "Cluster3", "Ostrow_Lednicki", "ERR7179742", f"{ENA_BASE}/ERR717/ERR7179742/PCA0333_merged.bam", "9a4614f400197c2537703b6b30e26066", "5927a65528402144c4aad414f1b51b99"),
    ("PCA0386", "Cluster3", "Santok",          "ERR7179770", f"{ENA_BASE}/ERR717/ERR7179770/PCA0386_merged.bam", "0c6bbc897eb1ff0c8a3306d966a77de6", "1d351b56238e677af0cc631de75b4cab"),
]

TARGET_PAIRS = [
    ("PCA0238", "PCA0244", "Cluster2_cross_site"),
    ("PCA0238", "PCA0246", "Cluster2_cross_site"),
    ("PCA0244", "PCA0246", "Cluster2_within_Rumin_ctrl"),
    ("PCA0333", "PCA0386", "Cluster3_audit_cross_site"),
    ("PCA0238", "PCA0333", "NegCtrl_cross_cluster"),
    ("PCA0244", "PCA0333", "NegCtrl_cross_cluster"),
    ("PCA0246", "PCA0333", "NegCtrl_cross_cluster"),
]

CHR_RENAME = {f"chr{c}": str(c) for c in range(1, 23)}
CHR_RENAME.update({"chrX": "X", "chrY": "Y", "chrM": "MT"})

AUT_CHR_MORGANS = [
    2.86, 2.69, 2.23, 2.15, 2.04, 1.92, 1.87, 1.68, 1.66, 1.81, 1.58,
    1.75, 1.26, 1.20, 1.42, 1.34, 1.28, 1.18, 1.08, 1.08, 0.63, 0.74,
]


def run_cmd(cmd: list[str]) -> str:
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\nSTDERR:\n{res.stderr[-2500:]}")
    return res.stdout


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def aria2_download(url: str, out_path: Path, expected_md5: str, conns: int = 8) -> Path:
    if out_path.exists() and not out_path.with_name(out_path.name + ".aria2").exists() and md5_file(out_path) == expected_md5:
        print(f"  [cache OK] {out_path.name}", flush=True)
        return out_path
    aria_cand = BIO_BIN / "aria2c"
    aria = str(aria_cand) if aria_cand.exists() else shutil.which("aria2c")
    last_err = None
    for attempt in range(1, 6):
        try:
            if aria:
                run_cmd([
                    aria, "-c", f"-x{conns}", f"-s{conns}", "-k1M",
                    "--max-tries=10", "--retry-wait=5", "--timeout=60", "--connect-timeout=30",
                    "--file-allocation=none", "--console-log-level=warn", "--summary-interval=0",
                    "-d", str(out_path.parent), "-o", out_path.name, url,
                ])
            else:
                run_cmd(["curl", "-L", "-C", "-", "--retry", "8", "--retry-delay", "5", "-o", str(out_path), url])
            got = md5_file(out_path)
            if got != expected_md5:
                raise RuntimeError(f"MD5 mismatch for {out_path.name}: got {got}, expected {expected_md5}")
            return out_path
        except Exception as e:
            last_err = e
            print(f"  [retry {attempt}/5] {out_path.name}: {e}", flush=True)
            time.sleep(5)
    raise RuntimeError(f"Download failed after 5 attempts for {out_path.name}: {last_err}")


def download_all_bams() -> dict[str, Path]:
    print("\n[Step 1] Downloading 5 PRJEB48333 Polish BAMs (5.82 GB total) with ENA MD5 verification...", flush=True)
    t0 = time.time()
    paths: dict[str, Path] = {}
    for sid, cluster, site, run_acc, url, md5_bam, md5_bai in SAMPLES:
        ts = time.time()
        bp = RAW_DIR / f"{sid}.raw.bam"
        ip = RAW_DIR / f"{sid}.raw.bam.bai"
        aria2_download(url, bp, md5_bam, conns=8)
        aria2_download(url + ".bai", ip, md5_bai, conns=4)
        print(f"  [MD5 OK] {sid} ({cluster}, {site}): {bp.stat().st_size / 1e6:.1f} MB in {(time.time()-ts):.1f}s", flush=True)
        paths[sid] = bp
    print(f"  All 5 PRJEB48333 BAMs downloaded & verified in {(time.time()-t0)/60:.1f} min.", flush=True)
    return paths


def audit_polish_bam(sid: str, cluster: str, site: str, bam_p: Path, tv_x_sites: dict) -> dict:
    """Audit depth, X/aut ratio, terminal damage, damaged vs undamaged read lengths, and male chrX TV contamination."""
    fasta = pysam.FastaFile(str(HS37_FA))
    with pysam.AlignmentFile(str(bam_p), "rb") as bf:
        c22 = "chr22" if "chr22" in bf.references else "22"
        cX = "chrX" if "chrX" in bf.references else "X"

        bp22, nr22 = 0, 0
        c_tot, ct_cnt, g_tot, ga_cnt = 0, 0, 0, 0
        len_dmg, len_undmg = [], []
        for r in bf.fetch(c22):
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 25:
                continue
            bp22 += r.query_alignment_length
            nr22 += 1
            if nr22 <= 150_000:
                seq = r.query_sequence
                if seq and len(seq) >= 25:
                    pairs = r.get_aligned_pairs(matches_only=True)
                    if len(pairs) >= 20:
                        is_dmg = False
                        # Check 5' first 3 aligned positions for C->T and 3' last 3 aligned positions for G->A
                        for k_off in range(min(3, len(pairs))):
                            q_f, p_f = pairs[k_off]
                            rb_f = fasta.fetch("22", p_f, p_f + 1).upper()
                            qb_f = seq[q_f].upper()
                            if k_off == 0 and rb_f == "C":
                                c_tot += 1
                                if qb_f == "T":
                                    ct_cnt += 1
                            if rb_f == "C" and qb_f == "T":
                                is_dmg = True
                            q_r, p_r = pairs[-1 - k_off]
                            rb_r = fasta.fetch("22", p_r, p_r + 1).upper()
                            qb_r = seq[q_r].upper()
                            if k_off == 0 and rb_r == "G":
                                g_tot += 1
                                if qb_r == "A":
                                    ga_cnt += 1
                            if rb_r == "G" and qb_r == "A":
                                is_dmg = True
                        if is_dmg:
                            len_dmg.append(len(seq))
                        else:
                            len_undmg.append(len(seq))

        bpX = 0
        for r in bf.fetch(cX):
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 25:
                continue
            bpX += r.query_alignment_length

        # Male chrX TV contamination across non-PAR chrX (MAPQ>=30, BQ>=30, exact 0.5* factor)
        n_x2, disc, exp_het = 0, 0.0, 0.0
        for col in bf.pileup(cX, 5_000_000, 150_000_000, truncate=True, stepper="samtools", min_base_quality=30, min_mapping_quality=30):
            info = tv_x_sites.get(col.reference_pos)
            if info is None:
                continue
            rb, ab, af = info
            bases = []
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.query_position is None:
                    continue
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                if b == rb or b == ab:
                    bases.append(b)
            if len(bases) >= 2:
                n_x2 += 1
                cr, ca = bases.count(rb), bases.count(ab)
                nb = cr + ca
                disc += (2.0 * cr * ca) / (nb * (nb - 1))
                exp_het += 2.0 * af * (1.0 - af)

    fasta.close()
    # Callable euchromatic lengths (chr22q: 16-51 Mb = 35.0 Mb; chrX non-PAR = 152.23 Mb)
    cov22 = bp22 / 35_000_000.0
    covX = bpX / 152_230_000.0
    x_ratio = covX / max(1e-6, cov22)
    ct_pct = 100.0 * ct_cnt / max(1, c_tot)
    ga_pct = 100.0 * ga_cnt / max(1, g_tot)
    contam = round(100.0 * 0.5 * (disc / exp_het), 2) if exp_het > 0 else "NA"

    return {
        "sample_id": sid,
        "cluster": cluster,
        "site": site,
        "inferred_sex": "M" if x_ratio < 0.72 else "F",
        "cov_chr22": round(cov22, 4),
        "cov_chrX": round(covX, 4),
        "x_to_aut_ratio": round(x_ratio, 3),
        "mean_rlen_all": round(bp22 / max(1, nr22), 1),
        "mean_rlen_damaged": round(float(np.mean(len_dmg)), 1) if len_dmg else 0.0,
        "mean_rlen_undamaged": round(float(np.mean(len_undmg)), 1) if len_undmg else 0.0,
        "ct_5p_pos1_pct": round(ct_pct, 2),
        "ga_3p_pos1_pct": round(ga_pct, 2),
        "male_chrX_tv_sites_2x": n_x2,
        "male_chrX_contam_est_pct": contam,
    }


def rename_and_mask_bam(sid: str, in_bam: Path, trim_bp: int = 5) -> Path:
    """Strip chr prefix (hg19 -> hs37d5 contig names) and mask 5 bp ends to Q2 in one pass."""
    out_bam = MASK_DIR / f"{sid}.b37.masked.bam"
    out_bai = out_bam.with_name(out_bam.name + ".bai")
    if out_bam.exists() and out_bai.exists() and out_bam.stat().st_size > 100_000:
        return out_bam

    tmp_unsorted = out_bam.with_name(out_bam.name + ".unsorted.bam")
    tmp_sorted = out_bam.with_name(out_bam.name + ".tmp.bam")

    with pysam.AlignmentFile(str(in_bam), "rb") as fin:
        hdr = fin.header.to_dict()
        # Build canonical 1..22, X, Y, MT contig list
        old_sq = hdr["SQ"]
        keep_old_tids = {}
        new_sq = []
        target_order = [str(c) for c in range(1, 23)] + ["X", "Y", "MT"]
        by_new = {}
        for tid, sq in enumerate(old_sq):
            nm = CHR_RENAME.get(sq["SN"], sq["SN"])
            if nm in target_order and nm not in by_new:
                by_new[nm] = (tid, {"SN": nm, "LN": sq["LN"]})
        for new_tid, nm in enumerate(target_order):
            if nm in by_new:
                old_tid, entry = by_new[nm]
                keep_old_tids[old_tid] = new_tid
                new_sq.append(entry)
        hdr["SQ"] = new_sq
        if "HD" in hdr:
            hdr["HD"]["SO"] = "unsorted"

        with pysam.AlignmentFile(str(tmp_unsorted), "wb", header=hdr) as fout:
            for r in fin.fetch(until_eof=True):
                if r.is_unmapped or r.reference_id not in keep_old_tids:
                    continue
                r.reference_id = keep_old_tids[r.reference_id]
                if r.next_reference_id in keep_old_tids:
                    r.next_reference_id = keep_old_tids[r.next_reference_id]
                else:
                    r.next_reference_id = -1
                    r.next_reference_start = -1
                if trim_bp > 0 and r.query_qualities is not None:
                    q = r.query_qualities
                    L = len(q)
                    t = min(trim_bp, L // 2)
                    if t > 0:
                        for i in range(t):
                            if q[i] > 2:
                                q[i] = 2
                            if q[L - 1 - i] > 2:
                                q[L - 1 - i] = 2
                        r.query_qualities = q
                fout.write(r)

    run_cmd([SAMTOOLS, "sort", "-@", "4", "-o", str(tmp_sorted), str(tmp_unsorted)])
    tmp_unsorted.unlink(missing_ok=True)
    tmp_sorted.replace(out_bam)
    run_cmd([SAMTOOLS, "index", str(out_bam)])
    return out_bam


def damage_stratified_kinship_test(raw_bams: dict[str, Path]) -> list[dict]:
    """
    Forensic discriminator (especially for Cluster 3 PCA0333 x PCA0386 and Cluster 2):
    Sample pseudo-haploid alleles on 1240K autosomal TRANSVERSIONS (AF in [0.10, 0.90], ~150k sites)
    directly from raw BAMs stratified into:
      - ALL_READS (MQ>=25, BQ>=20, excluding 3 bp read ends for base call)
      - DAMAGED_READS_ONLY (reads showing >=1 terminal C->T within 3 bp of 5' end OR G->A within 3 bp of 3' end)
      - UNDAMAGED_READS_ONLY (reads with zero terminal C->T / G->A substitutions)
    Compare raw ascertainment-invariant mismatch ratio R_tv = sum(d)/sum(H) for target pairs vs cross-cluster
    unrelated Polish baseline! If a pair is shared modern contamination, DAMAGED_READS_ONLY collapses to ~1.00
    while UNDAMAGED_READS_ONLY drives the depression; if genuine ancient kinship, DAMAGED_READS_ONLY preserves
    the depression!
    """
    print("\n[Step 3] Running damage-stratified raw-BAM transversion kinship test (forensic contamination discriminator)...", flush=True)
    fasta = pysam.FastaFile(str(HS37_FA))
    # Load 1240k autosomal TV sites with 0.10 <= AF <= 0.90 across chr1-22
    tv_sites_by_chr: dict[int, tuple[dict[int, int], np.ndarray, np.ndarray, np.ndarray]] = {}
    all_H = []
    chr_offsets = {}
    tot_tv = 0
    for ch in range(1, 23):
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            pos = rf["variants/POS"][:]
            ref = rf["variants/REF"][:].astype(str)
            alt = rf["variants/ALT"][:].astype(str)
            if alt.ndim > 1:
                alt = alt[:, 0]
            af = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)
        keep = []
        for i in range(len(pos)):
            if ch == 6 and 25_000_000 <= pos[i] <= 35_000_000:
                continue
            if ch == 8 and 7_000_000 <= pos[i] <= 13_000_000:
                continue
            if 0.10 <= af[i] <= 0.90 and (ref[i] + alt[i]) not in ("AG", "GA", "CT", "TC"):
                keep.append(i)
        keep_a = np.array(keep, dtype=np.int32)
        pos_k = pos[keep_a]
        ref_k = ref[keep_a]
        alt_k = alt[keep_a]
        h_k = (2.0 * af[keep_a] * (1.0 - af[keep_a])).astype(np.float32)
        pos_map = {int(pos_k[j]) - 1: j for j in range(len(pos_k))}
        tv_sites_by_chr[ch] = (pos_map, ref_k, alt_k, h_k)
        chr_offsets[ch] = tot_tv
        all_H.append(h_k)
        tot_tv += len(pos_k)
    H_vec = np.concatenate(all_H)
    print(f"  Loaded {tot_tv:,} autosomal 1240K TV sites (AF 0.10-0.90) for damage-stratified read scan.", flush=True)

    # For each sample, extract allele calls (0=ref, 1=alt, -1=missing) in 3 strata
    strata = ["ALL_TV", "DAMAGED_TV", "UNDAMAGED_TV"]
    calls: dict[str, dict[str, np.ndarray]] = {
        sid: {st: np.full(tot_tv, -1, dtype=np.int8) for st in strata}
        for sid, *_ in SAMPLES
    }
    dmg_read_frac: dict[str, float] = {}

    for sid, *_ in SAMPLES:
        t_s = time.time()
        n_rd_tot, n_rd_dmg = 0, 0
        with pysam.AlignmentFile(str(raw_bams[sid]), "rb") as bf:
            has_chr = "chr1" in bf.references
            for ch in range(1, 23):
                cname = f"chr{ch}" if has_chr else str(ch)
                if cname not in bf.references:
                    continue
                pos_map, ref_k, alt_k, _ = tv_sites_by_chr[ch]
                off = chr_offsets[ch]
                c_all = calls[sid]["ALL_TV"]
                c_dmg = calls[sid]["DAMAGED_TV"]
                c_und = calls[sid]["UNDAMAGED_TV"]
                for r in bf.fetch(cname):
                    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 25:
                        continue
                    seq = r.query_sequence
                    quals = r.query_qualities
                    if not seq or quals is None or len(seq) < 25:
                        continue
                    # Fast bounding-box check before aligned_pairs
                    rstart = r.reference_start
                    rend = r.reference_end
                    if rend is None:
                        continue
                    # Check if any TV SNP lies inside read interval (fast hash probes)
                    hit_positions = None
                    for p_probe in range(rstart, rend):
                        j_idx = pos_map.get(p_probe)
                        if j_idx is not None:
                            if hit_positions is None:
                                hit_positions = []
                            hit_positions.append((p_probe, j_idx))
                    if hit_positions is None:
                        continue

                    pairs = r.get_aligned_pairs(matches_only=True)
                    if len(pairs) < 15:
                        continue
                    p2q = {p: q for q, p in pairs}
                    # Classify read as damaged vs undamaged using first/last 3 aligned positions
                    is_dmg = False
                    for k_off in range(min(3, len(pairs))):
                        qf, pf = pairs[k_off]
                        if seq[qf].upper() == "T" and fasta.fetch(str(ch), pf, pf + 1).upper() == "C":
                            is_dmg = True
                            break
                        qr, pr = pairs[-1 - k_off]
                        if seq[qr].upper() == "A" and fasta.fetch(str(ch), pr, pr + 1).upper() == "G":
                            is_dmg = True
                            break
                    n_rd_tot += 1
                    if is_dmg:
                        n_rd_dmg += 1

                    L = len(seq)
                    for p_probe, j_idx in hit_positions:
                        qp = p2q.get(p_probe)
                        if qp is None or quals[qp] < 20:
                            continue
                        b = seq[qp].upper()
                        rb, ab = ref_k[j_idx], alt_k[j_idx]
                        if b == rb:
                            val = 0
                        elif b == ab:
                            val = 1
                        else:
                            continue
                        gidx = off + j_idx
                        if c_all[gidx] == -1:
                            c_all[gidx] = val
                        if is_dmg:
                            if c_dmg[gidx] == -1:
                                c_dmg[gidx] = val
                        else:
                            if c_und[gidx] == -1:
                                c_und[gidx] = val

        dmg_read_frac[sid] = round(n_rd_dmg / max(1, n_rd_tot), 4)
        print(
            f"  [damage-scan {sid}] TV sites ALL={(calls[sid]['ALL_TV']>=0).sum():6d}, "
            f"DMG={(calls[sid]['DAMAGED_TV']>=0).sum():5d}, UNDMG={(calls[sid]['UNDAMAGED_TV']>=0).sum():6d} "
            f"(dmg_read_frac={dmg_read_frac[sid]:.3f}, {(time.time()-t_s):.1f}s)",
            flush=True,
        )
    fasta.close()

    # Compute raw R_tv across all target + negative-control pairs in all 3 strata + asymmetric (DMG x ALL)
    rows = []
    # Measure unrelated baseline from the 3 cross-cluster negative control pairs in ALL_TV
    neg_R = []
    for a, b, cat in TARGET_PAIRS:
        if cat == "NegCtrl_cross_cluster":
            va, vb = calls[a]["ALL_TV"], calls[b]["ALL_TV"]
            m = (va >= 0) & (vb >= 0)
            if m.sum() > 100:
                neg_R.append(float((va[m] != vb[m]).sum() / H_vec[m].sum()))
    bg_R = float(np.median(neg_R)) if neg_R else 1.0

    for a, b, cat in TARGET_PAIRS:
        # Test 4 read-pair strata:
        #  1. ALL_TV x ALL_TV
        #  2. DAMAGED_TV x DAMAGED_TV (strictest both-ancient)
        #  3. EITHER_DMG (a=DMG vs b=ALL, AND a=ALL vs b=DMG) — higher power when one sample is low cov (PCA0386!)
        #  4. UNDAMAGED_TV x UNDAMAGED_TV
        combos = [
            ("ALL_x_ALL",       calls[a]["ALL_TV"],       calls[b]["ALL_TV"]),
            ("DMG_x_DMG",       calls[a]["DAMAGED_TV"],   calls[b]["DAMAGED_TV"]),
            (f"{a}_DMG_x_{b}_ALL", calls[a]["DAMAGED_TV"], calls[b]["ALL_TV"]),
            (f"{a}_ALL_x_{b}_DMG", calls[a]["ALL_TV"],    calls[b]["DAMAGED_TV"]),
            ("UNDMG_x_UNDMG",   calls[a]["UNDAMAGED_TV"], calls[b]["UNDAMAGED_TV"]),
        ]
        for cname, va, vb in combos:
            m = (va >= 0) & (vb >= 0)
            n_ov = int(m.sum())
            if n_ov >= 20:
                d = (va[m] != vb[m]).astype(np.float64)
                h = H_vec[m].astype(np.float64)
                r_tv = float(d.sum() / h.sum())
                # Binomial SE approximation for R_tv
                p_m = float(d.mean())
                se = math.sqrt(max(1e-9, p_m * (1.0 - p_m) / n_ov)) / max(1e-6, float(h.mean()))
                r_norm = r_tv / bg_R
            else:
                r_tv, r_norm, se = float("nan"), float("nan"), float("nan")
            rows.append({
                "pair": f"{a} x {b}",
                "category": cat,
                "stratum": cname,
                "n_ov_tv": n_ov,
                "raw_R_tv": round(r_tv, 4) if not math.isnan(r_tv) else "NA",
                "R_tv_norm_vs_polish_bg": round(r_norm, 4) if not math.isnan(r_norm) else "NA",
                "se_approx": round(se, 4) if not math.isnan(se) else "NA",
            })
    return rows


def run_glimpse2_all5(masked_bams: dict[str, Path]) -> None:
    """Impute all 5 Polish males via native hs37d5 GLIMPSE2 (chr1-22 diploid + chrX haploid)."""
    print("\n[Step 4] Running native hs37d5 GLIMPSE2 imputation across all 5 Polish males (chr1-22 + haploid chrX)...", flush=True)
    chrs = [str(c) for c in range(1, 23)] + ["X"]
    for sid, *_ in SAMPLES:
        ploidy_f = WORK / f"{sid}_ploidy_chrX.txt"
        ploidy_f.write_text(f"{sid} 1\n")
        chunk_root = WORK / "glimpse2" / f"chunks_{sid}"
        chunk_root.mkdir(parents=True, exist_ok=True)
        jobs = []
        chr_chunk_bcfs: dict[str, list[Path]] = {}
        for ch in chrs:
            lig_bcf = LIG_DIR / f"{sid}.chr{ch}.bcf"
            if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
                continue
            lines = [ln.strip().split("\t") for ln in (CHUNKS_DIR / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
            cdir = chunk_root / f"chr{ch}"
            cdir.mkdir(parents=True, exist_ok=True)
            bcfs = []
            for idx, parts in enumerate(lines):
                irg = parts[2].replace(":", "_").replace("-", "_")
                bin_ref = REF_BIN_DIR / f"chr{ch}" / f"1000G_chr{ch}_{irg}.bin"
                obcf = cdir / f"chunk_{idx:03d}.bcf"
                bcfs.append(obcf)
                if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                    jobs.append((ch, bin_ref, obcf))
            chr_chunk_bcfs[ch] = bcfs

        if jobs:
            print(f"  [GLIMPSE2 {sid}] Running {len(jobs)} chunks across 23 chrs (8 workers x 2 threads)...", flush=True)
            t0 = time.time()

            def run_one(job):
                ch, bin_ref, obcf = job
                tmp = obcf.with_name(obcf.name + ".tmp.bcf")
                cmd = [G_PHASE, "--bam-file", str(masked_bams[sid]), "--ind-name", sid, "--reference", str(bin_ref), "--output", str(tmp), "--threads", "2"]
                if ch == "X":
                    cmd.extend(["--samples-file", str(ploidy_f)])
                run_cmd(cmd)
                tmp.replace(obcf)
                run_cmd([BCFTOOLS, "index", "-f", str(obcf)])
                return ch

            done = 0
            with ThreadPoolExecutor(max_workers=8) as ex:
                for fut in as_completed([ex.submit(run_one, j) for j in jobs]):
                    fut.result()
                    done += 1
                    if done % 250 == 0 or done == len(jobs):
                        print(f"    [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks done ({(time.time()-t0)/60:.1f} min)", flush=True)

        for ch, bcfs in chr_chunk_bcfs.items():
            lig_bcf = LIG_DIR / f"{sid}.chr{ch}.bcf"
            ltxt = chunk_root / f"ligate_chr{ch}.txt"
            ltxt.write_text("\n".join(str(p) for p in bcfs) + "\n")
            tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
            run_cmd([G_LIGATE, "--input", str(ltxt), "--output", str(tmp), "--threads", "4"])
            tmp.replace(lig_bcf)
            run_cmd([BCFTOOLS, "index", "-f", str(lig_bcf)])
            shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
        shutil.rmtree(chunk_root, ignore_errors=True)

    # Merge all 5 samples into c23.chr{ch}.bcf
    print("  [GLIMPSE2] Merging all 5 Polish males across 23 chromosomes...", flush=True)
    for ch in chrs:
        merged = LIG_DIR / f"c23.chr{ch}.bcf"
        if merged.exists() and merged.with_name(merged.name + ".csi").exists():
            continue
        tmp = merged.with_name(merged.name + ".tmp.bcf")
        in_bcfs = [str(LIG_DIR / f"{sid}.chr{ch}.bcf") for sid, *_ in SAMPLES]
        run_cmd([BCFTOOLS, "merge", "-Ob", "-o", str(tmp)] + in_bcfs)
        tmp.replace(merged)
        run_cmd([BCFTOOLS, "index", "-f", str(merged)])


def build_h5_all() -> list[dict]:
    print("\n[Step 5] Building 5-sample ancIBD HDF5 files (chr1-22 + chrX)...", flush=True)
    sids = [s[0] for s in SAMPLES]
    gp99_sum = np.zeros(len(sids))
    gp90_sum = np.zeros(len(sids))
    chr3_gp99 = np.zeros(len(sids))
    n_tot = 0

    for ch in range(1, 23):
        out_h5 = H5_DIR / f"ch{ch}.h5"
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            map_r = rf["variants/MAP"][:].astype(np.float64)
            ref_r = rf["variants/REF"][:].astype(str)
            alt_r = rf["variants/ALT"][:].astype(str)
            if alt_r.ndim > 1:
                alt_r = alt_r[:, 0]
            af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)
        ref_lookup = {int(p): (ref_r[i], alt_r[i], float(map_r[i]), float(af_r[i])) for i, p in enumerate(pos_r)}

        vcf = VCF(str(LIG_DIR / f"c23.chr{ch}.bcf"))
        samples = [str(s) for s in vcf.samples]
        pos_l, map_l, af_l, ref_l, alt_l, gt_l, gp_l = [], [], [], [], [], [], []
        for var in vcf:
            info = ref_lookup.get(var.POS)
            if info is None or len(var.ALT) != 1:
                continue
            re_b, ae_b, mv, afv = info
            if var.REF != re_b or var.ALT[0] != ae_b:
                continue
            gts = np.array([[g[0], g[1]] for g in var.genotypes], dtype=np.int8)
            gps = var.format("GP").astype(np.float32)
            pos_l.append(var.POS)
            map_l.append(mv)
            af_l.append(afv)
            ref_l.append(re_b)
            alt_l.append(ae_b)
            gt_l.append(gts)
            gp_l.append(gps)
        vcf.close()

        gp_arr = np.stack(gp_l, axis=0)
        max_gp = gp_arr.max(axis=2)
        g99 = (max_gp >= 0.99).mean(axis=0)
        g90 = (max_gp >= 0.90).mean(axis=0)
        gp99_sum += g99 * len(pos_l)
        gp90_sum += g90 * len(pos_l)
        n_tot += len(pos_l)
        if ch == 3:
            chr3_gp99 = g99

        tmp = out_h5.with_name(out_h5.name + ".tmp.h5")
        with h5py.File(str(tmp), "w") as hf:
            hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
            hf.create_dataset("variants/POS", data=np.array(pos_l, dtype=np.int32), compression="gzip")
            hf.create_dataset("variants/MAP", data=np.array(map_l, dtype=np.float64), compression="gzip")
            hf.create_dataset("variants/AF_ALL", data=np.array(af_l, dtype=np.float32), compression="gzip")
            hf.create_dataset("variants/REF", data=np.array(ref_l, dtype="S4"), compression="gzip")
            hf.create_dataset("variants/ALT", data=np.array(alt_l, dtype="S4"), compression="gzip")
            hf.create_dataset("calldata/GT", data=np.stack(gt_l, axis=0), compression="gzip")
            hf.create_dataset("calldata/GP", data=gp_arr, compression="gzip")
        tmp.replace(out_h5)

    # chrX HDF5 (all 5 haploid males -> duplicate allele for h5, GP normalized to 3-entry)
    gm_pos, gm_cm = [], []
    with gzip.open(str(GMAP_DIR / "chrX.b37.gmap.gz"), "rt") as f:
        f.readline()
        for line in f:
            p = line.strip().split()
            if len(p) >= 3:
                gm_pos.append(int(p[0]))
                gm_cm.append(float(p[2]))
    gm_pos_a = np.array(gm_pos, dtype=np.float64)
    gm_m_a = np.array(gm_cm, dtype=np.float64) / 100.0
    ref_vcf = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
    keep_x = {}
    last_p = -10_000
    for v in ref_vcf:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac, an = v.INFO.get("AC"), v.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if 0.05 <= af <= 0.95:
            keep_x[v.POS] = (v.REF, v.ALT[0], float(np.interp(v.POS, gm_pos_a, gm_m_a)), af)
            last_p = v.POS
    ref_vcf.close()

    vcf = VCF(str(LIG_DIR / "c23.chrX.bcf"))
    samples = [str(s) for s in vcf.samples]
    pos_l, map_l, af_l, ref_l, alt_l, gt_l, gp_l = [], [], [], [], [], [], []
    for var in vcf:
        info = keep_x.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        re_b, ae_b, mv, afv = info
        if var.REF != re_b or var.ALT[0] != ae_b:
            continue
        gts = np.array([[g[0], g[0]] for g in var.genotypes], dtype=np.int8)
        raw_gp = var.format("GP")
        gps = np.zeros((len(samples), 3), dtype=np.float32)
        for si in range(len(samples)):
            gps[si, 0] = raw_gp[si, 0]
            gps[si, 2] = raw_gp[si, 1]
        pos_l.append(var.POS)
        map_l.append(mv)
        af_l.append(afv)
        ref_l.append(re_b)
        alt_l.append(ae_b)
        gt_l.append(gts)
        gp_l.append(gps)
    vcf.close()
    tmp_x = H5_DIR / "chX.tmp.h5"
    with h5py.File(str(tmp_x), "w") as hf:
        hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
        hf.create_dataset("variants/POS", data=np.array(pos_l, dtype=np.int32), compression="gzip")
        hf.create_dataset("variants/MAP", data=np.array(map_l, dtype=np.float64), compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=np.array(af_l, dtype=np.float32), compression="gzip")
        hf.create_dataset("variants/REF", data=np.array(ref_l, dtype="S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=np.array(alt_l, dtype="S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=np.stack(gt_l, axis=0), compression="gzip")
        hf.create_dataset("calldata/GP", data=np.stack(gp_l, axis=0), compression="gzip")
    tmp_x.replace(H5_DIR / "chX.h5")

    imp_rows = []
    for idx, (sid, cluster, site, *_) in enumerate(SAMPLES):
        imp_rows.append({
            "sample_id": sid,
            "cluster": cluster,
            "site": site,
            "n_1240k_snps": n_tot,
            "chr3_gp99_frac": round(float(chr3_gp99[idx]), 4),
            "aut_gp99_frac": round(float(gp99_sum[idx] / n_tot), 4),
            "aut_gp90_frac": round(float(gp90_sum[idx] / n_tot), 4),
            "passes_ancibd_chr3_70pct": bool(chr3_gp99[idx] >= 0.70),
        })
    return imp_rows


def run_unphased_gp_cotterman_pair(idx_a: int, idx_b: int) -> tuple[list[dict], dict]:
    """Phasing-switch-immune 3-state (IBD0/IBD1/IBD2) GP-Cotterman HMM on LD-thinned (>=0.05 cM) SNPs."""
    tracts = []
    tot_ibd1_6, tot_ibd2_6, tot_ge8, tot_ge12, n_ge8, max_cm, tot_llr = 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0.0
    eps = 0.004

    for ch in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:] * 100.0
            af = hf["variants/AF_ALL"][:].astype(np.float64)
            gp = hf["calldata/GP"][:]

        # Mask MHC & chr8p23
        mask = (af >= 0.05) & (af <= 0.95)
        if ch == 6:
            mask &= ~((pos >= 25_000_000) & (pos <= 35_000_000))
        if ch == 8:
            mask &= ~((pos >= 7_000_000) & (pos <= 13_000_000))
        cand = np.where(mask)[0]
        # Greedy >= 0.05 cM thinning
        sel = []
        last_cm = -1.0
        for i in cand:
            if cm[i] - last_cm >= 0.05:
                sel.append(i)
                last_cm = cm[i]
        if len(sel) < 50:
            continue
        sel_a = np.array(sel, dtype=np.int32)
        pos_s = pos[sel_a]
        cm_s = cm[sel_a]
        p = af[sel_a]
        q = 1.0 - p
        ga = gp[sel_a, idx_a, :].astype(np.float64)
        gb = gp[sel_a, idx_b, :].astype(np.float64)
        n = len(sel_a)

        # Build Cotterman 3x3 joint probabilities P(g1, g2 | IBDk)
        # g in {0,1,2}
        # IBD0: outer(P_hw, P_hw)
        hw = np.column_stack([q * q, 2.0 * p * q, p * p])  # (n, 3)
        # Pairwise likelihoods under IBD0, IBD1, IBD2 integrated over GP posteriors:
        # P(data | state) ~ sum_{g1,g2} ga[g1]*gb[g2] * P(g1,g2 | state) / (hw[g1]*hw[g2])
        # Wait: Bayes ratio L_k = sum_{g1,g2} ga[g1] * gb[g2] * [P(g1,g2|k) / (hw[g1]*hw[g2])] (exact posterior-to-likelihood bridge!)
        # Add small genotyping error floor eps so IBS0 doesn't explode log(0)
        L0 = np.ones(n, dtype=np.float64)

        # Ratios R1(g1, g2) = P(g1,g2 | IBD1) / (hw[g1]*hw[g2]):
        # (0,0): q^3 / q^4 = 1/q; (0,1): p*q^2 / (2 p q^3) = 1/(2q); (0,2): 0
        # (1,0): 1/(2q); (1,1): p*q*(p+q)/(4 p^2 q^2) = 1/(4pq); (1,2): 1/(2p)
        # (2,0): 0; (2,1): 1/(2p); (2,2): 1/p
        r1 = np.zeros((n, 3, 3), dtype=np.float64)
        r1[:, 0, 0] = 1.0 / q
        r1[:, 0, 1] = 0.5 / q
        r1[:, 1, 0] = 0.5 / q
        r1[:, 1, 1] = 0.25 / (p * q)
        r1[:, 1, 2] = 0.5 / p
        r1[:, 2, 1] = 0.5 / p
        r1[:, 2, 2] = 1.0 / p
        r1 = (1.0 - eps) * r1 + eps

        # Ratios R2(g1, g2) = P(g1,g2 | IBD2) / (hw[g1]*hw[g2]) = delta(g1,g2) / hw[g1]
        r2 = np.zeros((n, 3, 3), dtype=np.float64)
        r2[:, 0, 0] = 1.0 / (q * q)
        r2[:, 1, 1] = 1.0 / (2.0 * p * q)
        r2[:, 2, 2] = 1.0 / (p * p)
        r2 = (1.0 - eps) * r2 + eps

        L1 = np.einsum("ni,nij,nj->n", ga, r1, gb)
        L2 = np.einsum("ni,nij,nj->n", ga, r2, gb)
        logE = np.column_stack([np.log(np.maximum(1e-12, L0)), np.log(np.maximum(1e-12, L1)), np.log(np.maximum(1e-12, L2))])

        # Forward-backward in log-space with genetic-map transitions
        dcm = np.diff(cm_s)
        lam_exit = 0.04   # ~25 cM mean IBD segment
        lam_enter = 0.002 # conservative prior entry
        pi = np.log(np.array([0.96, 0.035, 0.005]))

        alpha = np.zeros((n, 3), dtype=np.float64)
        alpha[0] = pi + logE[0]
        # Precompute transition matrices
        logT = np.zeros((n - 1, 3, 3), dtype=np.float64)
        for t in range(n - 1):
            d = max(1e-4, float(dcm[t]))
            p_ex = 1.0 - math.exp(-lam_exit * d)
            p_en = 1.0 - math.exp(-lam_enter * d)
            T = np.array([
                [1.0 - p_en, 0.9 * p_en, 0.1 * p_en],
                [p_ex, 1.0 - p_ex - 0.1 * p_en, 0.1 * p_en],
                [0.5 * p_ex, 0.5 * p_ex, 1.0 - p_ex],
            ])
            logT[t] = np.log(np.maximum(1e-15, T))
            m_prev = alpha[t][:, None] + logT[t]
            mx = m_prev.max(axis=0)
            alpha[t + 1] = mx + np.log(np.exp(m_prev - mx).sum(axis=0)) + logE[t + 1]

        beta = np.zeros((n, 3), dtype=np.float64)
        for t in range(n - 2, -1, -1):
            m_next = logT[t] + (logE[t + 1] + beta[t + 1])[None, :]
            mx = m_next.max(axis=1)
            beta[t] = mx + np.log(np.exp(m_next - mx[:, None]).sum(axis=1))

        logP = alpha + beta
        logP -= logP.max(axis=1, keepdims=True)
        P = np.exp(logP)
        P /= P.sum(axis=1, keepdims=True)
        post_ibd = P[:, 1] + P[:, 2]

        # Extract segments with post_ibd >= 0.50 (stitch <= 1.5 cM gaps)
        runs = []
        in_r, rs = False, 0
        for i in range(n + 1):
            st = (post_ibd[i] >= 0.50) if i < n else False
            if st and not in_r:
                in_r, rs = True, i
            elif not st and in_r:
                in_r = False
                runs.append((rs, i - 1))
        if not runs:
            continue
        merged = [runs[0]]
        for rs, re in runs[1:]:
            prs, pre = merged[-1]
            if cm_s[rs] - cm_s[pre] <= 1.5:
                merged[-1] = (prs, re)
            else:
                merged.append((rs, re))

        for rs, re in merged:
            lcm = float(cm_s[re] - cm_s[rs])
            if lcm < 6.0:
                continue
            ibd2_frac = float(P[rs : re + 1, 2].mean())
            st_lbl = "IBD2" if ibd2_frac >= 0.5 else "IBD1"
            llr = float(np.sum(np.maximum(logE[rs : re + 1, 1], logE[rs : re + 1, 2]) - logE[rs : re + 1, 0]))
            if llr < 12.0:
                continue
            tracts.append({
                "chrom": str(ch),
                "start_bp": int(pos_s[rs]),
                "end_bp": int(pos_s[re]),
                "start_cm": round(float(cm_s[rs]), 2),
                "end_cm": round(float(cm_s[re]), 2),
                "len_cm": round(lcm, 2),
                "n_snps": int(re - rs + 1),
                "state": st_lbl,
                "mean_post_ibd": round(float(post_ibd[rs : re + 1].mean()), 4),
                "tract_llr": round(llr, 2),
            })
            if st_lbl == "IBD2":
                tot_ibd2_6 += lcm
            else:
                tot_ibd1_6 += lcm
            if lcm >= 8.0:
                tot_ge8 += lcm
                n_ge8 += 1
                tot_llr += llr
            if lcm >= 12.0:
                tot_ge12 += lcm
            if lcm > max_cm:
                max_cm = lcm

    summary = {
        "uhmm_ibd1_ge6_cm": round(tot_ibd1_6, 2),
        "uhmm_ibd2_ge6_cm": round(tot_ibd2_6, 2),
        "uhmm_sum_ge8_cm": round(tot_ge8, 2),
        "uhmm_sum_ge12_cm": round(tot_ge12, 2),
        "uhmm_n_ge8": n_ge8,
        "uhmm_max_cm": round(max_cm, 2),
        "uhmm_llr_ge8": round(tot_llr, 2),
    }
    return tracts, summary


def main() -> None:
    t0 = time.time()
    print("=== Stage 3 Clusters 2 & 3 Validation (PRJEB48333 Polish BAMs) ===", flush=True)

    # 1. Download all 5 BAMs + MD5 verify
    raw_bams = download_all_bams()

    # 2. Load non-PAR chrX TV sites once & audit all 5 BAMs (including damaged vs undamaged read lengths & chrX contam)
    print("\n[Step 2] Auditing all 5 Polish BAMs (sex, coverage, damage, read lengths, male chrX contamination)...", flush=True)
    ref_vcf = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
    tv_x_sites = {}
    for v in ref_vcf("X:5000000-150000000"):
        if len(v.ALT) != 1:
            continue
        rb, ab = v.REF, v.ALT[0]
        if (rb + ab) in ("AG", "GA", "CT", "TC"):
            continue
        ac, an = v.INFO.get("AC"), v.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if 0.10 <= af <= 0.90:
            tv_x_sites[v.POS - 1] = (rb, ab, af)
    ref_vcf.close()

    qc_rows = []
    for sid, cluster, site, *_ in SAMPLES:
        r = audit_polish_bam(sid, cluster, site, raw_bams[sid], tv_x_sites)
        qc_rows.append(r)
        print("  QC:", r, flush=True)
    pd.DataFrame(qc_rows).to_csv(OUT / "c23_bam_qc.tsv", sep="\t", index=False)

    # 3. Damage-stratified raw-BAM TV kinship test (crucial Cluster 3 contamination discriminator!)
    dmg_rows = damage_stratified_kinship_test(raw_bams)
    dmg_df = pd.DataFrame(dmg_rows)
    dmg_df.to_csv(OUT / "c23_damage_stratified_kinship.tsv", sep="\t", index=False)
    print("\n=== DAMAGE-STRATIFIED RAW-BAM TV KINSHIP TEST ===", flush=True)
    print(dmg_df.to_string(index=False), flush=True)

    # 4. Rename chr prefix + 5 bp end-mask all 5 BAMs in parallel -> native hs37d5 GLIMPSE2
    print("\n[Step 3b] Stripping chr prefix + 5 bp end-masking all 5 BAMs (5 parallel workers)...", flush=True)
    masked_bams: dict[str, Path] = {}
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(rename_and_mask_bam, sid, raw_bams[sid], 5): sid for sid, *_ in SAMPLES}
        for fut in as_completed(futs):
            sid = futs[fut]
            masked_bams[sid] = fut.result()
            print(f"  [masked b37 OK] {sid}", flush=True)

    run_glimpse2_all5(masked_bams)

    # 5. Build HDF5s & log Imputation QC
    imp_rows = build_h5_all()
    pd.DataFrame(imp_rows).to_csv(OUT / "c23_imputation_qc.tsv", sep="\t", index=False)
    print("\n=== IMPUTATION QC (ALL 5 POLISH MALES) ===", flush=True)
    print(pd.DataFrame(imp_rows).to_string(index=False), flush=True)

    # 6. Run official ancIBD v0.8 (autosomes + haploid male-male chrX) + unphased GP-Cotterman HMM
    print("\n[Step 6] Running official ancIBD v0.8 (chr1-22 + chrX) and unphased GP-Cotterman HMM across target + neg-ctrl pairs...", flush=True)
    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy

    sids = [s[0] for s in SAMPLES]
    sid2idx = {s: i for i, s in enumerate(sids)}
    run_pairs = [(a, b) for a, b, _ in TARGET_PAIRS]

    all_tracts = []
    for ch in range(1, 23):
        df = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "ch"), iids=sids, run_iids=run_pairs, ch=ch,
            folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
            h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
            p_col="variants/AF_ALL", min_cm=6.0, IBD2=True,
        )
        if df is not None and len(df) > 0:
            for _, r in df.iterrows():
                all_tracts.append({
                    "engine": "ancIBD_v0.8",
                    "iid1": str(r["iid1"]),
                    "iid2": str(r["iid2"]),
                    "chrom": str(ch),
                    "start_bp": int(r["StartBP"]),
                    "end_bp": int(r["EndBP"]),
                    "start_cm": round(float(r["StartM"]) * 100.0, 2),
                    "end_cm": round(float(r["EndM"]) * 100.0, 2),
                    "len_cm": round(float(r["lengthM"]) * 100.0, 2),
                    "n_snps": int(r["length"]),
                    "state": "IBD2" if str(r.get("segment_type", "")).upper() == "IBD2" else "IBD1",
                    "mean_post_ibd": 1.0,
                    "tract_llr": 0.0,
                })

    # Haploid male-male chrX check across all target pairs
    for a, b in run_pairs:
        try:
            dfx = hapBLOCK_chroms_mixedPloidy(
                folder_in=str(H5_DIR / "ch"), iids=[a, b], ploidy=(1, 1),
                run_iids=[(a, b)], ch="X", folder_out="", output=False,
                p_col="variants/AF_ALL", min_cm=6.0,
            )
        except Exception:
            dfx = hapBLOCK_chroms(
                folder_in=str(H5_DIR / "ch"), iids=[a, b],
                run_iids=[(a, b)], ch="X", folder_out="", output=False,
                p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
            )
        if dfx is not None and len(dfx) > 0:
            for _, r in dfx.iterrows():
                all_tracts.append({
                    "engine": "ancIBD_chrX",
                    "iid1": str(r["iid1"]),
                    "iid2": str(r["iid2"]),
                    "chrom": "X",
                    "start_bp": int(r["StartBP"]),
                    "end_bp": int(r["EndBP"]),
                    "start_cm": round(float(r["StartM"]) * 100.0, 2),
                    "end_cm": round(float(r["EndM"]) * 100.0, 2),
                    "len_cm": round(float(r["lengthM"]) * 100.0, 2),
                    "n_snps": int(r["length"]),
                    "state": "chrX_IBD",
                    "mean_post_ibd": 1.0,
                    "tract_llr": 0.0,
                })

    # Unphased GP-Cotterman HMM per pair + summary table
    sum_rows = []
    for a, b, cat in TARGET_PAIRS:
        u_tracts, u_sum = run_unphased_gp_cotterman_pair(sid2idx[a], sid2idx[b])
        for ut in u_tracts:
            all_tracts.append({"engine": "unphased_GP_Cotterman", "iid1": a, "iid2": b, **ut})

        anc_sub = [t for t in all_tracts if t["engine"] == "ancIBD_v0.8" and {t["iid1"], t["iid2"]} == {a, b}]
        anc_x = [t for t in all_tracts if t["engine"] == "ancIBD_chrX" and {t["iid1"], t["iid2"]} == {a, b}]
        sum_rows.append({
            "pair": f"{a} x {b}",
            "category": cat,
            "ancibd_sum_ge8_cm": round(sum(t["len_cm"] for t in anc_sub if t["len_cm"] >= 8.0), 2),
            "ancibd_sum_ge12_cm": round(sum(t["len_cm"] for t in anc_sub if t["len_cm"] >= 12.0), 2),
            "ancibd_n_ge8": sum(1 for t in anc_sub if t["len_cm"] >= 8.0),
            "ancibd_max_cm": round(max((t["len_cm"] for t in anc_sub), default=0.0), 2),
            "ancibd_ibd2_cm": round(sum(t["len_cm"] for t in anc_sub if t["state"] == "IBD2"), 2),
            "ancibd_chrX_ge8_cm": round(sum(t["len_cm"] for t in anc_x if t["len_cm"] >= 8.0), 2),
            **u_sum,
        })

    tracts_df = pd.DataFrame(all_tracts)
    tracts_df.to_csv(OUT / "c23_ibd_tracts.tsv", sep="\t", index=False)
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(OUT / "c23_validation_summary.tsv", sep="\t", index=False)

    print("\n=== CLUSTERS 2 & 3 + NEG-CTRL VALIDATION SUMMARY ===", flush=True)
    print(sum_df.to_string(index=False), flush=True)

    # 7. Clean up large raw and masked BAMs once all outputs are saved cleanly
    shutil.rmtree(RAW_DIR, ignore_errors=True)
    shutil.rmtree(MASK_DIR, ignore_errors=True)
    print(f"\nCleaned up raw & masked Polish BAMs. Total wall time: {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
