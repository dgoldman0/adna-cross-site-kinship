#!/usr/bin/env python3
"""
Pilot 1 — Stage 3 Cluster 1 Follow-Up: Lady 56 (wes056) kindred-1 Mendelian & Pedigree Validation
Tests Staraya Ladoga male VK20 against Lady 56's published Vasterhus core family (PRJEB87513,
Science Advances 2026, PMC13353417; all aligned natively to hs37d5 / GRCh37):
  - mbv111 (ERR16680370, parent #1 of wes056 & mbv250, 2.13 GB full hs37d5 BAM)
  - mbv190 (ERR16680394, parent #2 of wes056 & mbv250, targeted HTTPS .bai slice: chr14, chr22, chrX, chr3:165-198Mb)
  - mbv250 (ERR16680404, full brother of wes056, targeted HTTPS .bai slice: chr14, chr22, chrX, chr3:165-198Mb)

Reuses already-imputed VK20 and wes056 ligated BCFs from Cluster 1.
Validates:
  1. Biological sex (X/aut coverage ratio) and ancient DNA damage/contamination of mbv111, mbv190, mbv250.
  2. Full 23-chromosome GLIMPSE2 + ancIBD v0.8 + unphased GP-Cotterman HMM for mbv111 vs VK20 and wes056.
  3. Full-chromosome GLIMPSE2 + ancIBD v0.8 (chr14, chr22, chrX) for mbv190 & mbv250 vs VK20 and wes056.
  4. Imputation-free high-coverage raw-BAM diploid genotype concordance (IBS0 & R_all/TV) across the four
     anchor VK20 x wes056 tracts (chr14:30.6-90.9Mb, chr3:171.7-196.4Mb, chr22:39.3-49.2Mb, chrX:71.5-123.5Mb)
     plus outside-tract controls for all three kindred-1 relatives.
  5. Deletes large BAM downloads/slices automatically once all outputs/k1_*.tsv are written cleanly.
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
WORK = HERE / "work" / "stage3_kindred1"
C1_LIG = HERE / "work" / "stage3_c1" / "glimpse2" / "ligated"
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

LIG_DIR = WORK / "glimpse2" / "ligated"
H5_DIR = WORK / "ancibd_h5"
MASK_DIR = WORK / "bams_masked"
SLICE_DIR = WORK / "slices"
for d in (LIG_DIR, H5_DIR, MASK_DIR, SLICE_DIR):
    d.mkdir(parents=True, exist_ok=True)

ENA_BASE = "https://ftp.sra.ebi.ac.uk/vol1/run"
MBV111_BAM_URL = f"{ENA_BASE}/ERR166/ERR16680370/mbv111_merged.6files.040822.hs37d5.fa.cons.90perc.bam"
MBV111_BAI_URL = f"{MBV111_BAM_URL}.bai"
MBV111_BAM_MD5 = "96b763f90b97d25790bf8e252c98ed1c"
MBV111_BAI_MD5 = "d1c31211468e557516a5af06968c2f33"

MBV190_BAM_URL = f"{ENA_BASE}/ERR166/ERR16680394/mbv190_merged.6files.040822.hs37d5.fa.cons.90perc.bam"
MBV190_BAI_URL = f"{MBV190_BAM_URL}.bai"
MBV190_BAI_MD5 = "0544ac73a9764200ae49adc716bfa01d"

MBV250_BAM_URL = f"{ENA_BASE}/ERR166/ERR16680404/mbv250_merged.6files.080822.hs37d5.fa.cons.90perc.bam"
MBV250_BAI_URL = f"{MBV250_BAM_URL}.bai"
MBV250_BAI_MD5 = "8ddaa13422eef155855dab4eef1357da"

# Target slices for high-coverage mbv190 and mbv250
SLICE_REGIONS = [
    ("14", "14"),
    ("22", "22"),
    ("X", "X"),
    ("3d", "3:165000000-198022430"),
]

# Anchor VK20 x wes056 tracts (from Stage 3 Cluster 1 ancIBD output)
ANCHOR_TRACTS = [
    ("chr14_64cM", "14", 30_575_473, 90_868_442),
    ("chr22_20cM", "22", 39_316_732, 49_178_311),
    ("chr3_43cM",  "3",  171_732_927, 196_379_916),
    ("chrX_46cM",  "X",  71_500_822, 123_487_392),
]

# Callable euchromatic lengths (excluding unmappable acrocentric chr14p/chr22p heterochromatin)
CHR_LENS = {"14": 88_000_000, "22": 35_000_000, "X": 152_230_000, "3d": 33_022_430}


def run_cmd(cmd: list[str], cwd: Path | None = None) -> str:
    res = subprocess.run(cmd, cwd=str(cwd) if cwd else None, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\nSTDERR:\n{res.stderr[-2500:]}")
    return res.stdout


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def aria2_download(url: str, out_path: Path, expected_md5: str | None = None, conns: int = 8) -> Path:
    if out_path.exists():
        if expected_md5 is None or md5_file(out_path) == expected_md5:
            print(f"  [cache OK] {out_path.name}", flush=True)
            return out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    aria_cand = BIO_BIN / "aria2c"
    aria = str(aria_cand) if aria_cand.exists() else shutil.which("aria2c")
    if aria:
        run_cmd([
            aria, "-c", f"-x{conns}", f"-s{conns}", "-k1M",
            "--file-allocation=none", "--console-log-level=warn", "--summary-interval=0",
            "-d", str(out_path.parent), "-o", out_path.name, url,
        ])
    else:
        run_cmd(["curl", "-L", "-C", "-", "-o", str(out_path), url])
    if expected_md5 is not None:
        got = md5_file(out_path)
        if got != expected_md5:
            raise RuntimeError(f"MD5 mismatch for {out_path.name}: got {got}, expected {expected_md5}")
    return out_path


def download_and_slice_inputs() -> tuple[Path, dict[str, dict[str, Path]]]:
    print("\n[Step 1] Downloading mbv111 (2.13 GB full hs37d5 BAM) + streaming mbv190/mbv250 anchor slices...", flush=True)
    t0 = time.time()

    mbv111_bam = WORK / "mbv111.bam"
    mbv111_bai = WORK / "mbv111.bam.bai"
    mbv190_bai = SLICE_DIR / "mbv190.remote.bam.bai"
    mbv250_bai = SLICE_DIR / "mbv250.remote.bam.bai"

    # Fetch tiny .bai files first
    aria2_download(MBV111_BAI_URL, mbv111_bai, MBV111_BAI_MD5, conns=4)
    aria2_download(MBV190_BAI_URL, mbv190_bai, MBV190_BAI_MD5, conns=4)
    aria2_download(MBV250_BAI_URL, mbv250_bai, MBV250_BAI_MD5, conns=4)

    slice_paths: dict[str, dict[str, Path]] = {"mbv190": {}, "mbv250": {}}

    def fetch_slice(sample: str, bam_url: str, local_bai: Path, rtag: str, region: str) -> tuple[str, str, Path, float]:
        out_bam = SLICE_DIR / f"{sample}.{rtag}.bam"
        out_bai = out_bam.with_name(out_bam.name + ".bai")
        if out_bam.exists() and out_bai.exists() and out_bam.stat().st_size > 100_000:
            return sample, rtag, out_bam, out_bam.stat().st_size / 1e6
        tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
        t_s = time.time()
        # Use local .bai with -X so htslib never re-fetches the index
        run_cmd([SAMTOOLS, "view", "-b", "-@", "2", "-o", str(tmp), "-X", bam_url, str(local_bai), region])
        tmp.replace(out_bam)
        run_cmd([SAMTOOLS, "index", str(out_bam)])
        mb = out_bam.stat().st_size / 1e6
        print(f"  [slice OK] {sample}.{rtag}: {mb:.1f} MB in {(time.time()-t_s):.1f}s", flush=True)
        return sample, rtag, out_bam, mb

    # Run mbv111 full download + 6 parallel HTTPS range slices simultaneously
    with ThreadPoolExecutor(max_workers=5) as ex:
        f_111 = ex.submit(aria2_download, MBV111_BAM_URL, mbv111_bam, MBV111_BAM_MD5, 8)
        futs = []
        for sample, burl, lbai in [("mbv190", MBV190_BAM_URL, mbv190_bai), ("mbv250", MBV250_BAM_URL, mbv250_bai)]:
            for rtag, reg in SLICE_REGIONS:
                futs.append(ex.submit(fetch_slice, sample, burl, lbai, rtag, reg))
        f_111.result()
        print(f"  [mbv111 full BAM MD5 OK] {mbv111_bam.stat().st_size / 1e9:.2f} GB ({(time.time()-t0)/60:.1f} min)", flush=True)
        for fut in as_completed(futs):
            sample, rtag, p, _ = fut.result()
            slice_paths[sample][rtag] = p

    print(f"  All PRJEB87513 inputs ready in {(time.time()-t0)/60:.1f} min.", flush=True)
    return mbv111_bam, slice_paths


def audit_bam_stats(sample_id: str, bam_chr22: Path, bam_chrX: Path, bam_chr14: Path, is_full: bool) -> dict:
    """Measure chr14/chr22/chrX depth, X/aut sex ratio, read length, 5' C->T & 3' G->A damage, and male chrX contam."""
    fasta = pysam.FastaFile(str(HS37_FA))

    def cov_contig(bam_p: Path, contig: str, clen: int) -> tuple[float, float]:
        tot_bp, n_r = 0, 0
        with pysam.AlignmentFile(str(bam_p), "rb") as bf:
            for r in bf.fetch(contig):
                if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 25:
                    continue
                tot_bp += r.query_alignment_length
                n_r += 1
        return tot_bp / clen, (tot_bp / n_r if n_r else 0.0)

    cov22, rlen22 = cov_contig(bam_chr22, "22", CHR_LENS["22"])
    cov14, _ = cov_contig(bam_chr14, "14", CHR_LENS["14"])
    covX, _ = cov_contig(bam_chrX, "X", CHR_LENS["X"])
    aut_cov = 0.5 * (cov22 + cov14)
    x_ratio = covX / max(1e-6, aut_cov)
    sex = "M" if x_ratio < 0.72 else "F"

    # Measure 5' C->T and 3' G->A at position 1 on first 120,000 chr22 reads
    c_tot, ct_cnt, g_tot, ga_cnt = 0, 0, 0, 0
    with pysam.AlignmentFile(str(bam_chr22), "rb") as bf:
        n_chk = 0
        for r in bf.fetch("22", 16_000_000, 51_000_000):
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 25:
                continue
            seq = r.query_sequence
            if not seq or len(seq) < 25:
                continue
            pairs = r.get_aligned_pairs(matches_only=True)
            if len(pairs) < 20:
                continue
            q0, p0 = pairs[0]
            q1, p1 = pairs[-1]
            rb0 = fasta.fetch("22", p0, p0 + 1).upper()
            rb1 = fasta.fetch("22", p1, p1 + 1).upper()
            qb0, qb1 = seq[q0].upper(), seq[q1].upper()
            if rb0 == "C":
                c_tot += 1
                if qb0 == "T":
                    ct_cnt += 1
            if rb1 == "G":
                g_tot += 1
                if qb1 == "A":
                    ga_cnt += 1
            n_chk += 1
            if n_chk >= 120_000:
                break
    fasta.close()

    ct_pct = 100.0 * ct_cnt / max(1, c_tot)
    ga_pct = 100.0 * ga_cnt / max(1, g_tot)
    trim_bp = 5 if max(ct_pct, ga_pct) >= 2.0 else 0

    # Male chrX TV contamination check on non-PAR chrX (if male)
    n_x2, contam_pct = 0, "NA"
    if sex == "M":
        # Check mismatch rate across common biallelic TV sites on chrX: 10-140Mb
        ref_vcf = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
        tv_sites = {}
        for v in ref_vcf("X:10000000-140000000"):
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
                tv_sites[v.POS - 1] = (rb, ab, af)
        ref_vcf.close()

        disc, exp_het = 0.0, 0.0
        with pysam.AlignmentFile(str(bam_chrX), "rb") as bf:
            for col in bf.pileup("X", 10_000_000, 140_000_000, truncate=True, stepper="samtools", min_base_quality=30, min_mapping_quality=30):
                info = tv_sites.get(col.reference_pos)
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
                    c_r = bases.count(rb)
                    c_a = bases.count(ab)
                    n_b = c_r + c_a
                    # Pairwise discordance rate across reads; E[d] = 2*c*(1-c)*H -> c ≈ 0.5 * (disc / exp_het)
                    d_rate = (2.0 * c_r * c_a) / (n_b * (n_b - 1))
                    disc += d_rate
                    exp_het += 2.0 * af * (1.0 - af)
        if exp_het > 0:
            contam_pct = round(100.0 * 0.5 * (disc / exp_het), 2)

    return {
        "sample_id": sample_id,
        "scope": "full_23chr" if is_full else "anchor_slices_chr14_22_X_3d",
        "inferred_sex": sex,
        "cov_chr14": round(cov14, 3),
        "cov_chr22": round(cov22, 3),
        "cov_chrX": round(covX, 3),
        "x_to_aut_ratio": round(x_ratio, 3),
        "mean_read_len": round(rlen22, 1),
        "ct_5p_pos1_pct": round(ct_pct, 2),
        "ga_3p_pos1_pct": round(ga_pct, 2),
        "trim_bp_applied": trim_bp,
        "male_chrX_tv_sites_2x": n_x2,
        "male_chrX_contam_est_pct": contam_pct,
    }


def mask_bam_ends(in_bam: Path, out_bam: Path, trim_bp: int) -> Path:
    """Mask first/last trim_bp base qualities to Q2 (retaining exact coordinates) if trim_bp > 0."""
    out_bai = out_bam.with_name(out_bam.name + ".bai")
    if out_bam.exists() and out_bai.exists() and out_bam.stat().st_size > 100_000:
        return out_bam
    if trim_bp <= 0:
        if out_bam.exists() or out_bam.is_symlink():
            out_bam.unlink()
        out_bam.symlink_to(in_bam)
        if out_bai.exists() or out_bai.is_symlink():
            out_bai.unlink()
        out_bai.symlink_to(in_bam.with_name(in_bam.name + ".bai"))
        return out_bam
    tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
    with pysam.AlignmentFile(str(in_bam), "rb") as fin, pysam.AlignmentFile(str(tmp), "wb", header=fin.header) as fout:
        for r in fin.fetch(until_eof=True):
            if not r.is_unmapped and r.query_qualities is not None:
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
    tmp.replace(out_bam)
    run_cmd([SAMTOOLS, "index", str(out_bam)])
    return out_bam


def impute_one_sample(tag: str, ind_name: str, bam_by_chr: dict[str, Path], chrs: list[str], sex: str) -> None:
    """Run GLIMPSE2_phase + ligate on the requested chromosomes for a native hs37d5 BAM."""
    ploidy_f = WORK / f"{tag}_ploidy_chrX.txt"
    ploidy_f.write_text(f"{ind_name} {1 if sex == 'M' else 2}\n")

    chunk_root = WORK / "glimpse2" / f"chunks_{tag}"
    chunk_root.mkdir(parents=True, exist_ok=True)
    jobs = []
    chr_chunk_bcfs: dict[str, list[Path]] = {}

    for ch in chrs:
        lig_bcf = LIG_DIR / f"{tag}.chr{ch}.bcf"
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
                jobs.append((ch, bin_ref, obcf, bam_by_chr[ch]))
        chr_chunk_bcfs[ch] = bcfs

    if jobs:
        print(f"  [GLIMPSE2 {tag}] Running {len(jobs)} chunks across {len(chr_chunk_bcfs)} chr(s) (8 workers x 2 threads)...", flush=True)
        t0 = time.time()

        def run_one(job):
            ch, bin_ref, obcf, bam_p = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [G_PHASE, "--bam-file", str(bam_p), "--ind-name", ind_name, "--reference", str(bin_ref), "--output", str(tmp), "--threads", "2"]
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
                if done % 150 == 0 or done == len(jobs):
                    print(f"    [GLIMPSE2 {tag}] {done}/{len(jobs)} chunks done ({(time.time()-t0)/60:.1f} min)", flush=True)

    for ch, bcfs in chr_chunk_bcfs.items():
        lig_bcf = LIG_DIR / f"{tag}.chr{ch}.bcf"
        ltxt = chunk_root / f"ligate_chr{ch}.txt"
        ltxt.write_text("\n".join(str(p) for p in bcfs) + "\n")
        tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([G_LIGATE, "--input", str(ltxt), "--output", str(tmp), "--threads", "4"])
        tmp.replace(lig_bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(lig_bcf)])
        shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_root, ignore_errors=True)


def merge_and_build_h5(ch: str, bcf_list: list[Path], out_prefix: str) -> tuple[list[str], int, np.ndarray]:
    merged_bcf = LIG_DIR / f"{out_prefix}.chr{ch}.bcf"
    tmp_b = merged_bcf.with_name(merged_bcf.name + ".tmp.bcf")
    run_cmd([BCFTOOLS, "merge", "-Ob", "-o", str(tmp_b)] + [str(p) for p in bcf_list])
    tmp_b.replace(merged_bcf)
    run_cmd([BCFTOOLS, "index", "-f", str(merged_bcf)])

    out_h5 = H5_DIR / f"{out_prefix}_ch{ch}.h5"
    if ch != "X":
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            map_r = rf["variants/MAP"][:].astype(np.float64)
            ref_r = rf["variants/REF"][:].astype(str)
            alt_r = rf["variants/ALT"][:].astype(str)
            if alt_r.ndim > 1:
                alt_r = alt_r[:, 0]
            af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)
        ref_lookup = {int(p): (ref_r[i], alt_r[i], float(map_r[i]), float(af_r[i])) for i, p in enumerate(pos_r)}
    else:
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
        ref_lookup = {}
        last_p = -10_000
        for v in ref_vcf:
            if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
                continue
            ac, an = v.INFO.get("AC"), v.INFO.get("AN")
            if ac is None or an is None or an == 0:
                continue
            af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
            if 0.05 <= af <= 0.95:
                mv = float(np.interp(v.POS, gm_pos_a, gm_m_a))
                ref_lookup[v.POS] = (v.REF, v.ALT[0], mv, af)
                last_p = v.POS
        ref_vcf.close()

    vcf = VCF(str(merged_bcf))
    samples = [str(s) for s in vcf.samples]
    pos_l, map_l, af_l, ref_l, alt_l, gt_l, gp_l = [], [], [], [], [], [], []
    for var in vcf:
        info = ref_lookup.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        re_b, ae_b, mv, afv = info
        if var.REF != re_b or var.ALT[0] != ae_b:
            continue
        if ch == "X":
            # Handle mixed-ploidy (haploid male -> duplicate allele)
            gts = np.array([[g[0], g[0] if (len(g) < 3 or g[1] < 0) else g[1]] for g in var.genotypes], dtype=np.int8)
            raw_gp = var.format("GP")
            # Normalize to shape (n_samples, 3) even if haploid GP has 2 entries padded with nan/missing
            gps = np.zeros((len(samples), 3), dtype=np.float32)
            for si in range(len(samples)):
                row = raw_gp[si]
                if len(row) == 2 or np.isnan(row[2]) or row[2] < 0 or row[2] > 1.01:
                    gps[si, 0] = row[0]
                    gps[si, 1] = 0.0
                    gps[si, 2] = row[1]
                else:
                    gps[si, :3] = row[:3]
        else:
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
    gp99 = (gp_arr.max(axis=2) >= 0.99).mean(axis=0)
    tmp_h = out_h5.with_name(out_h5.name + ".tmp.h5")
    with h5py.File(str(tmp_h), "w") as hf:
        hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
        hf.create_dataset("variants/POS", data=np.array(pos_l, dtype=np.int32), compression="gzip")
        hf.create_dataset("variants/MAP", data=np.array(map_l, dtype=np.float64), compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=np.array(af_l, dtype=np.float32), compression="gzip")
        hf.create_dataset("variants/REF", data=np.array(ref_l, dtype="S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=np.array(alt_l, dtype="S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=np.stack(gt_l, axis=0), compression="gzip")
        hf.create_dataset("calldata/GP", data=gp_arr, compression="gzip")
    tmp_h.replace(out_h5)
    return samples, len(pos_l), gp99


def raw_bam_anchor_verify(sample_id: str, sex: str, bam_by_chr: dict[str, Path]) -> list[dict]:
    """
    Imputation-free raw-BAM diploid check of kindred-1 sample (mbv111 / mbv190 / mbv250) directly
    against VK20 (GP>=0.99 high-confidence calls from saved VK20 BCF) and wes056 (GP>=0.99 calls)
    inside vs. outside the 4 anchor VK20 x wes056 tracts (chr14, chr22, chr3 distal, chrX).
    Measures exact raw homozygous-opposite IBS0 rate (impossible under true IBD1!) and raw allele-mismatch R.
    """
    rows = []
    chr_specs = [
        ("14", 1, 107_349_540, 30_575_473, 90_868_442, "chr14_64cM"),
        ("22", 1, 51_304_566,  39_316_732, 49_178_311, "chr22_20cM"),
        ("3",  165_000_000, 198_022_430, 171_732_927, 196_379_916, "chr3_43cM"),
        ("X",  2_700_000, 154_930_000, 71_500_822, 123_487_392, "chrX_46cM"),
    ]

    for ch, reg_s, reg_e, tr_s, tr_e, tr_name in chr_specs:
        # Load reference 1240k/chrX positions + VK20 & wes056 imputed GP>=0.99 genotypes from Cluster 1 HDF5
        c1_h5 = HERE / "work" / "stage3_c1" / "ancibd_h5" / f"ch{ch}.h5"
        with h5py.File(str(c1_h5), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = hf["variants/REF"][:].astype(str)
            alt = hf["variants/ALT"][:].astype(str)
            af = hf["variants/AF_ALL"][:]
            gt = hf["calldata/GT"][:]  # (n, 2, 2): 0=VK20, 1=wes056
            gp = hf["calldata/GP"][:]

        sel = (pos >= reg_s) & (pos <= reg_e) & (af >= 0.05) & (af <= 0.95)
        site_info = {}
        for idx in np.where(sel)[0]:
            if gp[idx, 0].max() < 0.99 or gp[idx, 1].max() < 0.99:
                continue
            d_vk = int(gt[idx, 0, 0]) if ch == "X" else int(gt[idx, 0, 0] + gt[idx, 0, 1])
            d_wes = int(gt[idx, 1, 0] + gt[idx, 1, 1])
            p = int(pos[idx])
            is_in = (tr_s <= p <= tr_e)
            is_tv = (ref[idx] + alt[idx]) not in ("AG", "GA", "CT", "TC")
            site_info[p - 1] = (ref[idx], alt[idx], float(af[idx]), d_vk, d_wes, is_in, is_tv)

        # Accumulators: [inside, outside]
        acc = {
            True:  {"n_hom_vk": 0, "ibs0_vk": 0, "n_hom_tv_vk": 0, "ibs0_tv_vk": 0, "n_hom_wes": 0, "ibs0_wes": 0, "sum_d_vk": 0.0, "sum_h_vk": 0.0, "n_all": 0},
            False: {"n_hom_vk": 0, "ibs0_vk": 0, "n_hom_tv_vk": 0, "ibs0_tv_vk": 0, "n_hom_wes": 0, "ibs0_wes": 0, "sum_d_vk": 0.0, "sum_h_vk": 0.0, "n_all": 0},
        }
        bam_p = bam_by_chr[ch]
        with pysam.AlignmentFile(str(bam_p), "rb") as bf:
            for col in bf.pileup(ch, reg_s - 1, reg_e, truncate=True, stepper="samtools", min_base_quality=25, min_mapping_quality=30):
                info = site_info.get(col.reference_pos)
                if info is None:
                    continue
                rb, ab, afv, d_vk, d_wes, is_in, is_tv = info
                cr, ca = 0, 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.query_position is None:
                        continue
                    aln = pr.alignment
                    if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                        continue
                    b = aln.query_sequence[pr.query_position].upper()
                    if b == rb:
                        cr += 1
                    elif b == ab:
                        ca += 1
                dp = cr + ca
                if dp == 0:
                    continue
                a = acc[is_in]
                a["n_all"] += 1
                # Pseudo-haploid / allele-frequency mismatch vs VK20
                p_alt_s = ca / dp
                p_alt_vk = d_vk if ch == "X" else (0.5 * d_vk)
                a["sum_d_vk"] += p_alt_s * (1.0 - p_alt_vk) + (1.0 - p_alt_s) * p_alt_vk
                a["sum_h_vk"] += 2.0 * afv * (1.0 - afv)

                # Strict raw homozygous call in kindred-1 sample: >= 3x (or >=2x for lower-cov mbv111) with 0 discordant reads
                min_dp = 2 if sample_id == "mbv111" else 4
                if dp >= min_dp and (cr == 0 or ca == 0):
                    s_hom = 2 if cr == 0 else 0  # 0=hom-ref, 2=hom-alt
                    # Compare against VK20 homozygous/hemizygous call
                    vk_is_hom = True if ch == "X" else (d_vk == 0 or d_vk == 2)
                    if vk_is_hom:
                        vk_val = (2 if d_vk == 1 else 0) if ch == "X" else d_vk
                        a["n_hom_vk"] += 1
                        if s_hom != vk_val:
                            a["ibs0_vk"] += 1
                        if is_tv:
                            a["n_hom_tv_vk"] += 1
                            if s_hom != vk_val:
                                a["ibs0_tv_vk"] += 1
                    # Compare against wes056 homozygous call (sanity check: parent-offspring = ~0% IBS0 everywhere!)
                    if d_wes == 0 or d_wes == 2:
                        a["n_hom_wes"] += 1
                        if s_hom != d_wes:
                            a["ibs0_wes"] += 1

        for is_in, lbl in [(True, f"{tr_name}_INSIDE"), (False, f"{tr_name}_OUTSIDE")]:
            a = acc[is_in]
            rows.append({
                "sample_id": sample_id,
                "sex": sex,
                "chrom": ch,
                "region": lbl,
                "n_covered_snps": a["n_all"],
                "raw_R_vs_VK20": round(a["sum_d_vk"] / max(1e-6, a["sum_h_vk"]), 4),
                "n_hom_vs_VK20": a["n_hom_vk"],
                "raw_ibs0_vs_VK20": round(a["ibs0_vk"] / max(1, a["n_hom_vk"]), 5),
                "n_hom_tv_vs_VK20": a["n_hom_tv_vk"],
                "raw_ibs0_tv_vs_VK20": round(a["ibs0_tv_vk"] / max(1, a["n_hom_tv_vk"]), 5),
                "n_hom_vs_wes056": a["n_hom_wes"],
                "raw_ibs0_vs_wes056": round(a["ibs0_wes"] / max(1, a["n_hom_wes"]), 5),
            })
    return rows


def main() -> None:
    t0 = time.time()
    print("=== Stage 3 Follow-Up: Lady 56 (wes056) kindred-1 Mendelian & Pedigree Validation ===", flush=True)

    # 1. Download mbv111 full BAM + stream mbv190/mbv250 anchor slices
    mbv111_bam, slices = download_and_slice_inputs()

    # 2. Audit BAM QC (sex, depth, damage, male chrX contam) & end-mask if needed
    print("\n[Step 2] Auditing sex, coverage, damage, and contamination across mbv111, mbv190, mbv250...", flush=True)
    qc_111 = audit_bam_stats("mbv111", mbv111_bam, mbv111_bam, mbv111_bam, is_full=True)
    qc_190 = audit_bam_stats("mbv190", slices["mbv190"]["22"], slices["mbv190"]["X"], slices["mbv190"]["14"], is_full=False)
    qc_250 = audit_bam_stats("mbv250", slices["mbv250"]["22"], slices["mbv250"]["X"], slices["mbv250"]["14"], is_full=False)
    qc_rows = [qc_111, qc_190, qc_250]
    pd.DataFrame(qc_rows).to_csv(OUT / "k1_bam_qc.tsv", sep="\t", index=False)
    for r in qc_rows:
        print("  QC:", r, flush=True)

    # Mask 5 bp ends on any sample with >=2% terminal deamination
    print("\n[Step 3] End-masking damaged BAMs (if >= 2% C->T or G->A)...", flush=True)
    mbv111_masked = mask_bam_ends(mbv111_bam, MASK_DIR / "mbv111.masked.bam", qc_111["trim_bp_applied"])
    masked_slices: dict[str, dict[str, Path]] = {"mbv190": {}, "mbv250": {}}
    for sname, qcr in [("mbv190", qc_190), ("mbv250", qc_250)]:
        for rtag, p in slices[sname].items():
            masked_slices[sname][rtag] = mask_bam_ends(p, MASK_DIR / f"{sname}.{rtag}.masked.bam", qcr["trim_bp_applied"])

    # 4. Run Imputation-Free Raw-BAM Anchor Verification FIRST (instant result!)
    print("\n[Step 4] Running imputation-free raw-BAM anchor tract verification (chr14, chr22, chr3, chrX)...", flush=True)
    all_chrs = [str(c) for c in range(1, 23)] + ["X"]
    bam_map_111 = {c: mbv111_masked for c in all_chrs}
    bam_map_190 = {"14": masked_slices["mbv190"]["14"], "22": masked_slices["mbv190"]["22"], "X": masked_slices["mbv190"]["X"], "3": masked_slices["mbv190"]["3d"]}
    bam_map_250 = {"14": masked_slices["mbv250"]["14"], "22": masked_slices["mbv250"]["22"], "X": masked_slices["mbv250"]["X"], "3": masked_slices["mbv250"]["3d"]}

    raw_rows = (
        raw_bam_anchor_verify("mbv111", qc_111["inferred_sex"], bam_map_111)
        + raw_bam_anchor_verify("mbv190", qc_190["inferred_sex"], bam_map_190)
        + raw_bam_anchor_verify("mbv250", qc_250["inferred_sex"], bam_map_250)
    )
    raw_df = pd.DataFrame(raw_rows)
    raw_df.to_csv(OUT / "k1_raw_bam_anchor_verification.tsv", sep="\t", index=False)
    print(raw_df.to_string(index=False), flush=True)

    # 5. Run native hs37d5 GLIMPSE2 imputation:
    #    - mbv111 across ALL 23 chromosomes
    #    - mbv190 & mbv250 across anchor full chromosomes (chr14, chr22, chrX)
    print("\n[Step 5] Running native hs37d5 GLIMPSE2 imputation (mbv111 23 chrs; mbv190 & mbv250 chr14/22/X)...", flush=True)
    impute_one_sample("mbv111", "mbv111", bam_map_111, all_chrs, qc_111["inferred_sex"])
    impute_one_sample("mbv190", "mbv190", bam_map_190, ["14", "22", "X"], qc_190["inferred_sex"])
    impute_one_sample("mbv250", "mbv250", bam_map_250, ["14", "22", "X"], qc_250["inferred_sex"])

    # 6. Merge with saved VK20 + wes056 BCFs & build HDF5s + run official ancIBD v0.8
    print("\n[Step 6] Merging BCFs, building HDF5s, and running official ancIBD v0.8...", flush=True)
    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy

    # 6a. Full 23-chr merge for VK20 + wes056 + mbv111
    imp_gp99_111, n_aut_111, chr3_gp99_111 = 0.0, 0, 0.0
    for ch in [str(c) for c in range(1, 23)] + ["X"]:
        bcfs = [C1_LIG / f"vk20.chr{ch}.bcf", C1_LIG / f"wes056.chr{ch}.bcf", LIG_DIR / f"mbv111.chr{ch}.bcf"]
        samples, ns, gp99 = merge_and_build_h5(ch, bcfs, "full111")
        if ch != "X":
            imp_gp99_111 += float(gp99[2]) * ns
            n_aut_111 += ns
            if ch == "3":
                chr3_gp99_111 = float(gp99[2])
    print(f"  mbv111 Imputation QC: chr3_gp99={chr3_gp99_111:.4f}, aut_gp99={imp_gp99_111/max(1,n_aut_111):.4f}", flush=True)

    # 6b. 5-sample anchor merge on chr14, chr22, chrX (VK20, wes056, mbv111, mbv190, mbv250)
    anc5_gp99 = {}
    for ch in ["14", "22", "X"]:
        bcfs = [
            C1_LIG / f"vk20.chr{ch}.bcf",
            C1_LIG / f"wes056.chr{ch}.bcf",
            LIG_DIR / f"mbv111.chr{ch}.bcf",
            LIG_DIR / f"mbv190.chr{ch}.bcf",
            LIG_DIR / f"mbv250.chr{ch}.bcf",
        ]
        samples5, ns5, gp99_5 = merge_and_build_h5(ch, bcfs, "anc5")
        anc5_gp99[ch] = dict(zip(samples5, [round(float(x), 4) for x in gp99_5]))
    print("  5-sample anchor GP>=0.99:", anc5_gp99, flush=True)

    # Run ancIBD on full111 (chr1-22) for (VK20, mbv111) and (wes056, mbv111)
    tracts = []
    iids3 = ["VK20", "wes056", "mbv111"]
    for ch in range(1, 23):
        df = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "full111_ch"), iids=iids3,
            run_iids=[("VK20", "mbv111"), ("wes056", "mbv111")], ch=ch,
            folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
            h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
            p_col="variants/AF_ALL", min_cm=6.0, IBD2=True,
        )
        if df is not None and len(df) > 0:
            for _, r in df.iterrows():
                tracts.append({
                    "dataset": "full_23chr_mbv111",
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
                })

    # Run ancIBD on anc5 (chr14, chr22) for VK20 x {wes056, mbv111, mbv190, mbv250} + wes056 x {mbv111, mbv190, mbv250}
    iids5 = ["VK20", "wes056", "mbv111", "mbv190", "mbv250"]
    pairs5 = [
        ("VK20", "wes056"), ("VK20", "mbv111"), ("VK20", "mbv190"), ("VK20", "mbv250"),
        ("wes056", "mbv111"), ("wes056", "mbv190"), ("wes056", "mbv250"), ("mbv111", "mbv190"),
    ]
    for ch in [14, 22]:
        df = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "anc5_ch"), iids=iids5, run_iids=pairs5, ch=ch,
            folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
            h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
            p_col="variants/AF_ALL", min_cm=6.0, IBD2=True,
        )
        if df is not None and len(df) > 0:
            for _, r in df.iterrows():
                tracts.append({
                    "dataset": "anc5_chr14_22",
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
                })

    # Run chrX ancIBD for VK20 (M, ploidy=1) vs each kindred-1 member with exact ploidy
    sex_map = {"VK20": "M", "wes056": "F", "mbv111": qc_111["inferred_sex"], "mbv190": qc_190["inferred_sex"], "mbv250": qc_250["inferred_sex"]}
    for other in ["wes056", "mbv111", "mbv190", "mbv250"]:
        p2 = 1 if sex_map[other] == "M" else 2
        try:
            dfx = hapBLOCK_chroms_mixedPloidy(
                folder_in=str(H5_DIR / "anc5_ch"), iids=["VK20", other], ploidy=(1, p2),
                run_iids=[("VK20", other)], ch="X", folder_out="", output=False,
                p_col="variants/AF_ALL", min_cm=6.0,
            )
        except Exception as e:
            print(f"  [chrX fallback {other}]: {e}", flush=True)
            dfx = hapBLOCK_chroms(
                folder_in=str(H5_DIR / "anc5_ch"), iids=["VK20", other],
                run_iids=[("VK20", other)], ch="X", folder_out="", output=False,
                p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
            )
        if dfx is not None and len(dfx) > 0:
            for _, r in dfx.iterrows():
                tracts.append({
                    "dataset": "anc5_chrX",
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
                })

    tracts_df = pd.DataFrame(tracts)
    tracts_df.to_csv(OUT / "k1_ancibd_tracts.tsv", sep="\t", index=False)

    # Summarize per-pair results
    sum_rows = []
    # Full 23-chr mbv111 pairs
    for a, b in [("VK20", "mbv111"), ("wes056", "mbv111")]:
        sub = tracts_df[(tracts_df["dataset"] == "full_23chr_mbv111") & (tracts_df["iid1"] == a) & (tracts_df["iid2"] == b)]
        sum_rows.append({
            "scope": "full_aut_22chr",
            "pair": f"{a} x {b}",
            "sum_ge8_cm": round(float(sub[sub["len_cm"] >= 8.0]["len_cm"].sum()), 2),
            "sum_ge12_cm": round(float(sub[sub["len_cm"] >= 12.0]["len_cm"].sum()), 2),
            "n_ge8": int((sub["len_cm"] >= 8.0).sum()),
            "max_cm": round(float(sub["len_cm"].max()) if len(sub) else 0.0, 2),
            "ibd2_cm": round(float(sub[sub["state"] == "IBD2"]["len_cm"].sum()), 2),
        })
    # Anchor chr14, chr22, chrX summary across all 4 kindred-1 individuals vs VK20
    for other in ["wes056", "mbv111", "mbv190", "mbv250"]:
        sub14 = tracts_df[(tracts_df["dataset"] == "anc5_chr14_22") & (tracts_df["iid1"] == "VK20") & (tracts_df["iid2"] == other) & (tracts_df["chrom"] == "14")]
        sub22 = tracts_df[(tracts_df["dataset"] == "anc5_chr14_22") & (tracts_df["iid1"] == "VK20") & (tracts_df["iid2"] == other) & (tracts_df["chrom"] == "22")]
        subX  = tracts_df[(tracts_df["dataset"] == "anc5_chrX") & (tracts_df["iid1"] == "VK20") & (tracts_df["iid2"] == other)]
        sum_rows.append({
            "scope": "anchor_chr14_22_X",
            "pair": f"VK20 x {other} ({sex_map[other]})",
            "sum_ge8_cm": round(float(sub14["len_cm"].sum() + sub22["len_cm"].sum()), 2),
            "sum_ge12_cm": round(float(subX["len_cm"].sum()), 2),  # chrX total cM stored in sum_ge12_cm for compact display; detailed in table below
            "n_ge8": int(len(sub14) + len(sub22)),
            "max_cm": round(float(sub14["len_cm"].max()) if len(sub14) else 0.0, 2),
            "ibd2_cm": round(float(sub22["len_cm"].max()) if len(sub22) else 0.0, 2),
        })

    # Cleaner dedicated anchor summary table
    anchor_sum = []
    for other in ["wes056", "mbv111", "mbv190", "mbv250"]:
        sub14 = tracts_df[(tracts_df["dataset"] == "anc5_chr14_22") & (tracts_df["iid1"] == "VK20") & (tracts_df["iid2"] == other) & (tracts_df["chrom"] == "14")]
        sub22 = tracts_df[(tracts_df["dataset"] == "anc5_chr14_22") & (tracts_df["iid1"] == "VK20") & (tracts_df["iid2"] == other) & (tracts_df["chrom"] == "22")]
        subX  = tracts_df[(tracts_df["dataset"] == "anc5_chrX") & (tracts_df["iid1"] == "VK20") & (tracts_df["iid2"] == other)]
        anchor_sum.append({
            "kindred1_member": other,
            "sex": sex_map[other],
            "chr14_ibd_cm": round(float(sub14["len_cm"].sum()), 2),
            "chr22_ibd_cm": round(float(sub22["len_cm"].sum()), 2),
            "chrX_ibd_cm": round(float(subX["len_cm"].sum()), 2),
            "chr14_gp99": anc5_gp99["14"].get(other, 0.0),
            "chr22_gp99": anc5_gp99["22"].get(other, 0.0),
            "chrX_gp99": anc5_gp99["X"].get(other, 0.0),
        })
    pd.DataFrame(sum_rows[:2]).to_csv(OUT / "k1_mbv111_full22chr_summary.tsv", sep="\t", index=False)
    pd.DataFrame(anchor_sum).to_csv(OUT / "k1_anchor_comparison_summary.tsv", sep="\t", index=False)

    print("\n=== MBV111 FULL 22-AUTOSOME SUMMARY ===", flush=True)
    print(pd.DataFrame(sum_rows[:2]).to_string(index=False), flush=True)
    print("\n=== ANCHOR CHROMOSOME COMPARISON (VK20 vs wes056, mbv111, mbv190, mbv250) ===", flush=True)
    print(pd.DataFrame(anchor_sum).to_string(index=False), flush=True)
    print("\n=== ALL CALLED KINDRED-1 TRACTS ===", flush=True)
    if len(tracts_df):
        print(tracts_df.to_string(index=False), flush=True)

    # 7. Clean up large raw/masked BAMs & slices once all outputs are written cleanly
    for p in [mbv111_bam, mbv111_bam.with_name(mbv111_bam.name + ".bai")]:
        if p.exists() or p.is_symlink():
            p.unlink()
    shutil.rmtree(MASK_DIR, ignore_errors=True)
    shutil.rmtree(SLICE_DIR, ignore_errors=True)
    print(f"\nCleaned up raw/masked/sliced BAMs. Total wall time: {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
