#!/usr/bin/env python3
"""Study 37 — Stage 3 Raw-BAM Diploid Imputation & Verification Pipeline:
Streams all 6 ENA genomes for the three long-range (>=25 km) Carpathian Basin discoveries:
  Pair 1 (94.69 km Slovakia-Austria, cross-lab):  CGG_2_018927.SG (PRJEB87274) x MGS231.AG (PRJEB76548)
  Pair 2 (118.77 km Tisza River Avar):            SZOD1-829.SG x TMH-199.SG (PRJEB49971)
  Pair 3 (179.74 km Conquest Great Plain):        HMSZ-231.SG x SP-2.SG (PRJEB49971)

Pipeline per genome (strict MD5 verification, resumable checkpoints, bounded peak disk <= 13 GB):
  1. Download via 4-connection plain-HTTP aria2c (-x 4 -s 4) overlapped with GLIMPSE2 of prior genome;
     verify exact ENA MD5 + log SHA-256 into outputs/stage3_ena_provenance.tsv.
  2. For MGS231 (76 bp SE 1240k FASTQ): run a <30s 100k-read pilot check, trim 3' Illumina adapters
     if detected, align to GRCh37/hs37d5 via bwa mem, sort + markdup, delete FASTQ.
  3. Audit GRCh37 build (SN:1 LN:249250621), chr22 & chrX coverage, genetic sex (X/Aut), 5' C->T and
     3' G->A damage rates, and male chrX TV contamination; mask terminal bases (2 bp for UDG-half /
     ss.USER; 5 bp if pos2 damage >= 2%), delete unmasked raw BAM immediately.
  4. Extract compact raw-BAM pileups (MQ>=30, BQ>=30) across all 1.15M 1240k autosomal SNPs into
     pileups/<id>.npz (~3 MB) and verify polarity-aligned raw-BAM concordance against AADR v66.p1.
  5. Impute chr1-22 + chrX with GLIMPSE2 v2.1.0 (12 workers x --threads 1, bit-for-bit deterministic),
     ligate, extract compact 1240k GT/GP checkpoint (~4 MB) + chrX checkpoint, verify GP>=0.99
     homozygote TV concordance against AADR v66.p1, and delete masked BAM + ligated BCFs.
  6. Combine all 6 checkpoints into joint ancIBD HDF5s (chr1-22 + chrX) and run four independent
     validation engines across all 3 target pairs (plus 12 cross-pair negative controls!):
       (a) Official ancIBD v0.8 (chr1-22 IBD1+IBD2, min_cm=6.0) + chrX IBD,
       (b) Phasing-switch-immune unphased diploid GP-Cotterman IBD1/IBD2 HMM,
       (c) Imputation-free raw-BAM pileup verification inside vs. outside called tracts
           (raw R_all, R_tv, alt/ref k1 symmetry, and >=2x opposing-homozygote IBS0),
       (d) Diploid Mendelian gene-dropping degree posterior (degrees 2..8 + unrelated, 10,000 sims).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import h5py
import numpy as np
import pandas as pd
import pysam
from cyvcf2 import VCF

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

# Verified ENA Portal API manifest (plain HTTP avoids HTTPS TCP resets; MD5 enforced strictly)
GENOMES = [
    dict(
        sample_id="MGS231",
        genetic_id="MGS231.AG",
        study="PRJEB76548",
        run="ERR13760037",
        kind="fastq_se",
        filename="MGS231.A0101.TF1.1_S0_L002_R1_001.fastq.gz",
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR137/ERR13760037/MGS231.A0101.TF1.1_S0_L002_R1_001.fastq.gz",
        size_bytes=1008635417,
        md5="07a50990a8179ade17fc0261918785d9",
        lib_note="ss.USER 1240k SE76",
    ),
    dict(
        sample_id="CGG_2_018927",
        genetic_id="CGG_2_018927.SG",
        study="PRJEB87274",
        run="ERR14752028",
        kind="bam",
        filename="CGG018927.bam",
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14752028/CGG018927.bam",
        size_bytes=10709980139,
        md5="715c2e48491292565fcc6695e32cf7ad",
        lib_note="Shotgun WGS GRCh37",
    ),
    dict(
        sample_id="SP-2",
        genetic_id="SP-2.SG",
        study="PRJEB49971",
        run="ERR8050219",
        kind="bam",
        filename="SP-2.bam",
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR805/ERR8050219/SP-2.bam",
        size_bytes=3404789004,
        md5="3b67b873441de73ae1a71800d66ffd97",
        lib_note="ds.half WGS GRCh37",
    ),
    dict(
        sample_id="TMH-199",
        genetic_id="TMH-199.SG",
        study="PRJEB49971",
        run="ERR8050278",
        kind="bam",
        filename="TMH-199.bam",
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR805/ERR8050278/TMH-199.bam",
        size_bytes=4740042200,
        md5="6ca39a32afc0e8271cce20d9b5b894b7",
        lib_note="ds.half WGS GRCh37",
    ),
    dict(
        sample_id="SZOD1-829",
        genetic_id="SZOD1-829.SG",
        study="PRJEB49971",
        run="ERR8050261",
        kind="bam",
        filename="SZOD1-829.bam",
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR805/ERR8050261/SZOD1-829.bam",
        size_bytes=6500771770,
        md5="8093007c3067b671bbab422f88695a73",
        lib_note="ds.half WGS GRCh37",
    ),
    dict(
        sample_id="HMSZ-231",
        genetic_id="HMSZ-231.SG",
        study="PRJEB49971",
        run="ERR8050080",
        kind="bam",
        filename="HMSZ-231.bam",
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR805/ERR8050080/HMSZ-231.bam",
        size_bytes=9832763211,
        md5="823eaf090229fda3087637451e7ea559",
        lib_note="ds.half WGS GRCh37",
    ),
]

TARGET_PAIRS = [
    ("CGG_2_018927", "MGS231", "94.69 km SK-AT cross-lab"),
    ("SZOD1-829", "TMH-199", "118.77 km Tisza Avar"),
    ("HMSZ-231", "SP-2", "179.74 km Conquest Plain"),
]

AUT_CHR_MORGANS = np.array([
    2.8426, 2.6882, 2.2325, 2.1420, 2.0405, 1.9171, 1.8715, 1.6800,
    1.6614, 1.8091, 1.5822, 1.7459, 1.2551, 1.1860, 1.4134, 1.3403,
    1.2850, 1.1755, 1.0773, 1.0821, 0.6364, 0.7244,
], dtype=np.float64)


def log(*args):
    print(f"[{time.strftime('%H:%M:%S')}]", *args, flush=True)


def run_cmd(cmd: list[str], capture: bool = False) -> str:
    res = subprocess.run(cmd, stdout=subprocess.PIPE if capture else subprocess.DEVNULL, stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\n"
            f"STDERR: {res.stderr.decode(errors='replace')[-1500:]}"
        )
    return res.stdout.decode(errors="replace") if capture else ""


def file_hashes(path: Path) -> tuple[str, str, int]:
    md5 = hashlib.md5()
    sha = hashlib.sha256()
    n = 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            md5.update(chunk)
            sha.update(chunk)
            n += len(chunk)
    return md5.hexdigest(), sha.hexdigest(), n


def download_ena_file(rec: dict, dl_dir: Path, aria2c: str) -> dict:
    """Resumable 4-connection plain-HTTP aria2c download with strict MD5 verification."""
    dl_dir.mkdir(parents=True, exist_ok=True)
    dst = dl_dir / rec["filename"]
    prov_json = dl_dir / f"{rec['sample_id']}.download.json"
    if prov_json.exists() and dst.exists():
        meta = json.loads(prov_json.read_text())
        if meta["md5"] == rec["md5"] and dst.stat().st_size == rec["size_bytes"]:
            log(f"[DL {rec['sample_id']}] Reusing verified {dst.name}")
            return meta

    tmp = dl_dir / f"{rec['filename']}.part"
    aria_ctl = dl_dir / f"{rec['filename']}.part.aria2"
    http_url = rec["url"].replace("https://", "http://")
    t0 = time.time()
    ok = False
    for attempt in range(1, 13):
        cmd = [
            aria2c, "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
            "--max-tries=30", "--retry-wait=10", "--timeout=120", "--connect-timeout=30",
            "--lowest-speed-limit=1K", "--continue=true",
            "--summary-interval=120", "--console-log-level=warn",
            "-d", str(tmp.parent), "-o", tmp.name, http_url,
        ]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if res.returncode == 0 and tmp.exists() and not aria_ctl.exists():
            got_md5, got_sha, got_bytes = file_hashes(tmp)
            if got_bytes == rec["size_bytes"] and got_md5 == rec["md5"]:
                ok = True
                break
            bad = tmp.with_name(tmp.name + f".corrupt_try{attempt}")
            tmp.replace(bad)
            log(f"[DL {rec['sample_id']}] MD5 mismatch on attempt {attempt} (got {got_md5}, expected {rec['md5']}); moved to {bad.name} and retrying cleanly...")
            time.sleep(15)
            continue
        log(f"[DL {rec['sample_id']}] Attempt {attempt}/12 exited {res.returncode}, retrying in 12s...")
        time.sleep(12)

    if not ok:
        raise RuntimeError(f"aria2c failed for {rec['sample_id']} after 12 attempts (resumable .part preserved)")

    tmp.replace(dst)
    dt = max(0.1, time.time() - t0)
    mb_s = (got_bytes / 1e6) / dt
    meta = dict(
        sample_id=rec["sample_id"],
        genetic_id=rec["genetic_id"],
        study_accession=rec["study"],
        run_accession=rec["run"],
        filename=rec["filename"],
        url=http_url,
        size_bytes=got_bytes,
        md5=got_md5,
        sha256=got_sha,
        download_sec=round(dt, 1),
        avg_mb_s=round(mb_s, 2),
    )
    prov_json.write_text(json.dumps(meta, indent=2))
    log(f"[DL {rec['sample_id']}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.0f}s, {mb_s:.1f} MB/s)")
    return meta


def align_mgs231_fastq(fq_gz: Path, out_bam: Path, hs37_fa: Path, bio_bin: Path, threads: int) -> dict:
    """Pilot-verify 100k reads of MGS231 SE76 FASTQ, then align with bwa mem + sort + markdup."""
    bwa = str(bio_bin / "bwa")
    samtools = str(bio_bin / "samtools")
    fastp = bio_bin / "fastp"

    # 1. Fast <30s 100k-read pilot: check adapter fraction and bwa mem mapping rate
    t0 = time.time()
    pilot_fq = out_bam.parent / "mgs231_pilot_100k.fq"
    n_reads = 0
    n_adap = 0
    with gzip.open(str(fq_gz), "rt") as fin, pilot_fq.open("w") as fout:
        while n_reads < 100_000:
            h = fin.readline()
            if not h:
                break
            seq = fin.readline()
            plus = fin.readline()
            qual = fin.readline()
            if "AGATCGGAAGAGC" in seq:
                n_adap += 1
            fout.write(h + seq + plus + qual)
            n_reads += 1
    adap_pct = 100.0 * n_adap / max(1, n_reads)

    # Check bwa mem mapping rate on pilot
    p_sam = run_cmd([bwa, "mem", "-t", str(min(threads, 12)), str(hs37_fa), str(pilot_fq)], capture=True)
    mapped_q30 = 0
    mapped_any = 0
    for line in p_sam.splitlines():
        if line.startswith("@") or not line:
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if (flag & 4) == 0 and (flag & 2304) == 0:
            mapped_any += 1
            if int(cols[4]) >= 30:
                mapped_q30 += 1
    pilot_fq.unlink()
    pilot_sec = time.time() - t0
    log(f"[MGS231 pilot] 100k reads: adapter_hits={adap_pct:.1f}%, bwa_mem mapped={100*mapped_any/n_reads:.1f}%, MQ>=30={100*mapped_q30/n_reads:.1f}% ({pilot_sec:.1f}s)")

    # 2. Full alignment: pipe optional fastp adapter trim (if available & adapter_pct > 5%) -> bwa mem -> samtools sort -> markdup
    t1 = time.time()
    tmp_sorted = out_bam.with_name("MGS231.coord.tmp.bam")
    tmp_md = out_bam.with_name("MGS231.markdup.tmp.bam")
    if fastp.exists() and adap_pct > 5.0:
        cmd_str = (
            f"{fastp} -i {fq_gz} --stdout --thread 4 --length_required 30 --json /dev/null --html /dev/null 2>/dev/null | "
            f"{bwa} mem -t {threads} -R '@RG\\tID:MGS231\\tSM:MGS231\\tPL:ILLUMINA' {hs37_fa} - 2>/dev/null | "
            f"{samtools} sort -@ 6 -m 2G -o {tmp_sorted} -"
        )
    else:
        cmd_str = (
            f"{bwa} mem -t {threads} -R '@RG\\tID:MGS231\\tSM:MGS231\\tPL:ILLUMINA' {hs37_fa} {fq_gz} 2>/dev/null | "
            f"{samtools} sort -@ 6 -m 2G -o {tmp_sorted} -"
        )
    res = subprocess.run(["bash", "-o", "pipefail", "-c", cmd_str], stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise RuntimeError(f"MGS231 bwa mem pipeline failed: {res.stderr.decode(errors='replace')[-1000:]}")

    # Mark duplicates (coordinate-sorted SE: samtools markdup -r? Keep marked flag 0x400 so audit filters is_duplicate cleanly!)
    run_cmd([samtools, "markdup", "-@", "6", str(tmp_sorted), str(tmp_md)])
    tmp_sorted.unlink()
    tmp_md.replace(out_bam)
    run_cmd([samtools, "index", "-@", "8", str(out_bam)])
    aln_sec = time.time() - t1
    log(f"[MGS231 align] Built {out_bam.name} ({out_bam.stat().st_size/1e9:.2f} GB) in {aln_sec:.1f}s")
    return dict(pilot_adap_pct=round(adap_pct, 2), pilot_mq30_pct=round(100 * mapped_q30 / n_reads, 2), align_sec=round(aln_sec, 1))


def audit_and_mask_bam(sample_id: str, raw_bam: Path, masked_bam: Path, hs37_fa: Path, panel_dir: Path, samtools: str) -> dict:
    """Audit GRCh37 BAM (build, cov, sex, damage, male chrX contam) and write terminal-masked BAM."""
    bai = raw_bam.with_name(raw_bam.name + ".bai")
    if not bai.exists():
        run_cmd([samtools, "index", "-@", "8", str(raw_bam)])

    with pysam.AlignmentFile(str(raw_bam), "rb") as af:
        refs = dict(zip(af.references, af.lengths))
        has_chr_prefix = "chr1" in refs and "1" not in refs
        c1_name = "chr1" if has_chr_prefix else "1"
        c22_name = "chr22" if has_chr_prefix else "22"
        cx_name = "chrX" if has_chr_prefix else "X"
        assert refs.get(c1_name) == 249_250_621, f"Unexpected build for {sample_id}: {c1_name}={refs.get(c1_name)}"

        fa = pysam.FastaFile(str(hs37_fa))
        seq1 = fa.fetch("1")
        ct_tot, ct_sub = np.zeros(5, np.int64), np.zeros(5, np.int64)
        ga_tot, ga_sub = np.zeros(5, np.int64), np.zeros(5, np.int64)
        rlens = []
        n_sc = 0
        for aln in af.fetch(c1_name):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            qs = aln.query_sequence
            if not qs or len(qs) < 25:
                continue
            rlens.append(len(qs))
            pairs = aln.get_aligned_pairs(matches_only=True)
            if len(pairs) >= 20:
                ql = len(qs)
                if not aln.is_reverse:
                    for qpos, rpos in pairs[:5]:
                        if qpos < 5 and seq1[rpos].upper() == "C":
                            ct_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ct_sub[qpos] += 1
                    for qpos, rpos in pairs[-5:]:
                        d3 = ql - 1 - qpos
                        if 0 <= d3 < 5 and seq1[rpos].upper() == "G":
                            ga_tot[d3] += 1
                            if qs[qpos].upper() == "A":
                                ga_sub[d3] += 1
                else:
                    for qpos, rpos in pairs[-5:]:
                        d5 = ql - 1 - qpos
                        if 0 <= d5 < 5 and seq1[rpos].upper() == "G":
                            ct_tot[d5] += 1
                            if qs[qpos].upper() == "A":
                                ct_sub[d5] += 1
                    for qpos, rpos in pairs[:5]:
                        if qpos < 5 and seq1[rpos].upper() == "C":
                            ga_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ga_sub[qpos] += 1
            n_sc += 1
            if n_sc >= 120_000:
                break
        fa.close()

        b22 = sum(
            a.query_alignment_length for a in af.fetch(c22_name, 16_000_000, 51_000_000)
            if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30)
        )
        bx = sum(
            a.query_alignment_length for a in af.fetch(cx_name, 5_000_000, 150_000_000)
            if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30)
        )
        cov22 = b22 / 35_000_000.0
        covx = bx / 145_000_000.0
        x_rat = covx / max(1e-6, cov22)
        inferred_sex = "M" if x_rat < 0.72 else "F"

        # Male chrX TV contamination check
        x_2x, x_contam_pct = 0, "NA"
        if inferred_sex == "M":
            ref_x = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
            x_snps = {}
            for v in ref_x("X:5000000-150000000"):
                if len(v.ALT) != 1 or (v.REF + v.ALT[0]) in ("AG", "GA", "CT", "TC"):
                    continue
                ac, an = v.INFO.get("AC"), v.INFO.get("AN")
                if ac is None or an is None or an == 0:
                    continue
                afv = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
                if 0.10 <= afv <= 0.90:
                    x_snps[v.POS - 1] = (v.REF, v.ALT[0], afv)
            ref_x.close()

            het_obs, het_exp = 0.0, 0.0
            for col in af.pileup(cx_name, 5_000_000, 150_000_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                info = x_snps.get(col.reference_pos)
                if info is None:
                    continue
                rb, ab, afv = info
                rc, ac_c = 0, 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                        continue
                    b = pr.alignment.query_sequence[pr.query_position].upper()
                    if b == rb:
                        rc += 1
                    elif b == ab:
                        ac_c += 1
                tot = rc + ac_c
                if tot >= 2:
                    x_2x += 1
                    het_obs += (2.0 * rc * ac_c) / (tot * (tot - 1))
                    het_exp += 2.0 * afv * (1.0 - afv)
            if het_exp > 10:
                x_contam_pct = round(100.0 * 0.5 * (het_obs / het_exp), 2)

    ct1 = float(100.0 * ct_sub[0] / max(1, ct_tot[0]))
    ct2 = float(100.0 * ct_sub[1] / max(1, ct_tot[1]))
    ga1 = float(100.0 * ga_sub[0] / max(1, ga_tot[0]))
    ga2 = float(100.0 * ga_sub[1] / max(1, ga_tot[1]))
    trim_bp = 0 if max(ct1, ga1) <= 1.5 else (2 if max(ct2, ga2) < 2.0 else 5)

    # Mask primary MQ>=30 autosomal + X reads (stripping 'chr' prefix if ever present)
    keep_contigs = {str(c) for c in range(1, 23)} | {"X"}
    if has_chr_prefix:
        keep_contigs = {f"chr{c}" for c in keep_contigs}

    masked_bam.parent.mkdir(parents=True, exist_ok=True)
    tmp = masked_bam.with_name(masked_bam.name + ".tmp.bam")
    with pysam.AlignmentFile(str(raw_bam), "rb") as fin:
        hdr = fin.header.to_dict()
        if has_chr_prefix:
            for sq in hdr.get("SQ", []):
                if sq["SN"].startswith("chr"):
                    sq["SN"] = sq["SN"][3:]
        with pysam.AlignmentFile(str(tmp), "wb", header=hdr) as fout:
            for c_in in [f"chr{c}" if has_chr_prefix else str(c) for c in list(range(1, 23)) + ["X"]]:
                if c_in not in refs:
                    continue
                for aln in fin.fetch(c_in):
                    if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                        continue
                    quals = aln.query_qualities
                    if trim_bp > 0 and quals is not None and len(quals) > 2 * trim_bp:
                        qa = bytearray(quals)
                        for k in range(trim_bp):
                            qa[k] = 2
                            qa[-1 - k] = 2
                        aln.query_qualities = qa
                    fout.write(aln)
    tmp.replace(masked_bam)
    run_cmd([samtools, "index", "-@", "8", str(masked_bam)])

    qc = dict(
        sample_id=sample_id,
        inferred_sex=inferred_sex,
        build="GRCh37",
        cov_chr22=round(cov22, 4),
        cov_chrX=round(covx, 4),
        x_to_aut_ratio=round(x_rat, 3),
        mean_read_len=round(float(np.mean(rlens)), 1),
        ct_5p_pos1_pct=round(ct1, 2),
        ct_5p_pos2_pct=round(ct2, 2),
        ga_3p_pos1_pct=round(ga1, 2),
        ga_3p_pos2_pct=round(ga2, 2),
        trim_bp=trim_bp,
        male_chrX_tv_sites_2x=x_2x,
        male_chrX_contam_est_pct=x_contam_pct,
    )
    log(f"[QC {sample_id}] sex={inferred_sex} cov22={cov22:.2f}x x/aut={x_rat:.3f} len={qc['mean_read_len']} C>T1={ct1:.1f}% C>T2={ct2:.1f}% trim={trim_bp}bp chrX_contam={x_contam_pct}%")
    return qc


def _pileup_one_chr(args: tuple[int, str, str]) -> tuple[int, np.ndarray, np.ndarray]:
    ch, bam_path, haproh_h5 = args
    with h5py.File(haproh_h5, "r") as rf:
        pos_r = rf["variants/POS"][:]
        ref_r = rf["variants/REF"][:].astype(str)
        alt_r = rf["variants/ALT"][:].astype(str)
        if alt_r.ndim > 1:
            alt_r = alt_r[:, 0]
    n = pos_r.size
    rc_arr = np.zeros(n, dtype=np.uint16)
    ac_arr = np.zeros(n, dtype=np.uint16)
    pos_map = {int(pos_r[i]) - 1: (i, ref_r[i], alt_r[i]) for i in range(n)}

    with pysam.AlignmentFile(bam_path, "rb") as af:
        for col in af.pileup(str(ch), min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
            info = pos_map.get(col.reference_pos)
            if info is None:
                continue
            idx, rb, ab = info
            rc, ac = 0, 0
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b == rb:
                    rc += 1
                elif b == ab:
                    ac += 1
            rc_arr[idx] = min(65535, rc)
            ac_arr[idx] = min(65535, ac)
    return ch, rc_arr, ac_arr


def extract_raw_pileups(sample_id: str, masked_bam: Path, haproh_ref: Path, out_npz: Path, workers: int) -> None:
    if out_npz.exists():
        return
    t0 = time.time()
    tasks = [(ch, str(masked_bam), str(haproh_ref / f"chr{ch}.hdf5")) for ch in range(1, 23)]
    res_map = {}
    with ProcessPoolExecutor(max_workers=min(workers, 12)) as ex:
        for ch, rc, ac in ex.map(_pileup_one_chr, tasks):
            res_map[f"rc_{ch}"] = rc
            res_map[f"ac_{ch}"] = ac
    tmp = out_npz.with_name(out_npz.name + ".tmp.npz")
    np.savez_compressed(str(tmp), **res_map)
    tmp.replace(out_npz)
    tot_cov = sum(int(((res_map[f"rc_{c}"] + res_map[f"ac_{c}"]) > 0).sum()) for c in range(1, 23))
    log(f"[Pileup {sample_id}] Covered {tot_cov:,} / ~1.15M 1240k sites (MQ>=30,BQ>=30) in {time.time()-t0:.1f}s")


def impute_one_genome(
    sample_id: str, sex: str, masked_bam: Path, work_dir: Path,
    glimpse_bin: Path, panel_dir: Path, haproh_ref: Path, bcftools: str, workers: int,
) -> dict:
    """Impute single BAM across chr1-22 + chrX using 12 workers x --threads 1, save compact 1240k+X .npz."""
    ckpt = work_dir / "checkpoints" / f"{sample_id}.npz"
    ckpt_json = work_dir / "checkpoints" / f"{sample_id}.imp_qc.json"
    if ckpt.exists() and ckpt_json.exists():
        log(f"[GLIMPSE2 {sample_id}] Reusing existing checkpoint {ckpt.name}")
        return json.loads(ckpt_json.read_text())

    ckpt.parent.mkdir(parents=True, exist_ok=True)
    g_phase = str(glimpse_bin / "GLIMPSE2_phase_static")
    g_ligate = str(glimpse_bin / "GLIMPSE2_ligate_static")
    chunks_dir = panel_dir / "glimpse2_chunks"
    ref_bin_dir = panel_dir / "glimpse2_ref"

    chrs = [str(c) for c in range(1, 23)] + ["X"]
    ploidy_file = work_dir / f"{sample_id}_ploidy_chrX.txt"
    ploidy_file.write_text(f"{sample_id}\t{1 if sex == 'M' else 2}\n")

    chunk_root = work_dir / "glimpse2_tmp" / sample_id
    lig_dir = work_dir / "ligated_tmp" / sample_id
    chunk_root.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    jobs = []
    chr_chunk_bcfs: dict[str, list[Path]] = {}
    for ch in chrs:
        lig_bcf = lig_dir / f"chr{ch}.bcf"
        if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
            continue
        lines = [ln.strip().split("\t") for ln in (chunks_dir / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs = []
        for idx, parts in enumerate(lines):
            irg = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = ref_bin_dir / f"chr{ch}" / f"1000G_chr{ch}_{irg}.bin"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bin_ref, obcf))
        chr_chunk_bcfs[ch] = bcfs

    t0 = time.time()
    if jobs:
        log(f"[GLIMPSE2 {sample_id}] Phasing {len(jobs)} chunks ({workers} workers x --threads 1)...")

        def run_one(job):
            ch, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [
                g_phase, "--bam-file", str(masked_bam), "--ind-name", sample_id,
                "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1",
            ]
            if ch == "X":
                cmd.extend(["--samples-file", str(ploidy_file)])
            run_cmd(cmd)
            tmp.replace(obcf)
            run_cmd([bcftools, "index", "-f", str(obcf)])
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for fut in as_completed([ex.submit(run_one, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 250 == 0 or done == len(jobs):
                    log(f"  [GLIMPSE2 {sample_id}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

    for ch, bcfs in chr_chunk_bcfs.items():
        lig_bcf = lig_dir / f"chr{ch}.bcf"
        ltxt = chunk_root / f"ligate_chr{ch}.txt"
        ltxt.write_text("\n".join(str(p) for p in bcfs) + "\n")
        tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([g_ligate, "--input", str(ltxt), "--output", str(tmp), "--threads", "4"])
        tmp.replace(lig_bcf)
        run_cmd([bcftools, "index", "-f", str(lig_bcf)])
        shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_root, ignore_errors=True)

    # Extract compact 1240k autosomal + thinned chrX GT/GP arrays immediately
    out_arrays = {}
    tot_snps = 0
    gp99_cnt = 0
    gp90_cnt = 0
    chr3_gp99 = 0.0

    for ch in range(1, 23):
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            ref_r = rf["variants/REF"][:].astype(str)
            alt_r = rf["variants/ALT"][:].astype(str)
            if alt_r.ndim > 1:
                alt_r = alt_r[:, 0]
        n = pos_r.size
        pos_idx = {int(pos_r[i]): (i, ref_r[i], alt_r[i]) for i in range(n)}
        gt_arr = np.full((n, 2), -1, dtype=np.int8)
        gp_arr = np.full((n, 3), np.nan, dtype=np.float32)

        vcf = VCF(str(lig_dir / f"chr{ch}.bcf"))
        for var in vcf:
            info = pos_idx.get(var.POS)
            if info is None or len(var.ALT) != 1:
                continue
            i, re, ae = info
            if var.REF != re or var.ALT[0] != ae:
                continue
            g = var.genotypes[0]
            gt_arr[i] = [g[0], g[1]]
            gp_arr[i] = var.format("GP")[0].astype(np.float32)
        vcf.close()

        valid = np.isfinite(gp_arr[:, 0])
        mx = np.where(valid, np.nanmax(gp_arr, axis=1), 0.0)
        tot_snps += int(valid.sum())
        gp99_cnt += int((mx >= 0.99).sum())
        gp90_cnt += int((mx >= 0.90).sum())
        if ch == 3:
            chr3_gp99 = float((mx >= 0.99).sum() / max(1, int(valid.sum())))
        out_arrays[f"gt_{ch}"] = gt_arr
        out_arrays[f"gp_{ch}"] = gp_arr

    # chrX thinned common sites
    ref_vcf = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x = []
    last_p = -10_000
    for v in ref_vcf:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac, an = v.INFO.get("AC"), v.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if 0.05 <= af <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], af))
            last_p = int(v.POS)
    ref_vcf.close()

    nx = len(keep_x)
    x_idx = {p: (i, r, a) for i, (p, r, a, _) in enumerate(keep_x)}
    gt_x = np.full((nx, 2), -1, dtype=np.int8)
    gp_x = np.full((nx, 3), np.nan, dtype=np.float32)
    vcf = VCF(str(lig_dir / "chrX.bcf"))
    for var in vcf:
        info = x_idx.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        i, re, ae = info
        if var.REF != re or var.ALT[0] != ae:
            continue
        g = var.genotypes[0]
        a0 = max(0, g[0])
        a1 = a0 if (len(g) < 3 or g[1] < 0) else max(0, g[1])
        gt_x[i] = [a0, a1]
        gp_raw = var.format("GP")[0].astype(np.float32)
        if gp_raw.size < 3 or np.isnan(gp_raw[2]) or gp_raw[2] < 0:
            p0, p1 = float(np.clip(gp_raw[0], 0, 1)), float(np.clip(gp_raw[1], 0, 1))
            s = p0 + p1
            gp_x[i] = [p0 / s, 0.0, p1 / s] if s > 0 else [0.5, 0.0, 0.5]
        else:
            gp_x[i] = np.clip(gp_raw[:3], 0, 1)
    vcf.close()
    out_arrays["gt_X"] = gt_x
    out_arrays["gp_X"] = gp_x

    tmp_npz = ckpt.with_name(ckpt.name + ".tmp.npz")
    np.savez_compressed(str(tmp_npz), **out_arrays)
    tmp_npz.replace(ckpt)
    shutil.rmtree(lig_dir, ignore_errors=True)

    imp_qc = dict(
        sample_id=sample_id,
        sex=sex,
        n_1240k_snps=tot_snps,
        chr3_gp99_frac=round(chr3_gp99, 4),
        aut_gp99_frac=round(gp99_cnt / max(1, tot_snps), 4),
        aut_gp90_frac=round(gp90_cnt / max(1, tot_snps), 4),
        passes_ancibd_chr3_70pct=bool(chr3_gp99 >= 0.70),
        glimpse2_min=round((time.time() - t0) / 60.0, 2),
    )
    ckpt_json.write_text(json.dumps(imp_qc, indent=2))
    log(f"[GLIMPSE2 {sample_id}] Done in {imp_qc['glimpse2_min']:.1f} min | aut_GP99={imp_qc['aut_gp99_frac']:.4f} chr3_GP99={imp_qc['chr3_gp99_frac']:.4f}")
    return imp_qc


def check_aadr_concordance(sample_id: str, aadr_npz: dict, pileup_npz: Path, imp_npz: Path, haproh_ref: Path) -> dict:
    """Polarity-aligned raw-BAM & imputed GP>=0.99 homozygote concordance vs AADR v66.p1 (all + TV)."""
    a_chr = aadr_npz["chrom"]
    a_bp = aadr_npz["bp"]
    a_a1 = aadr_npz["a1"].astype(str)
    a_a2 = aadr_npz["a2"].astype(str)
    a_call = aadr_npz[sample_id]

    pil = np.load(str(pileup_npz))
    imp = np.load(str(imp_npz))

    imp_all_n = imp_all_ok = imp_tv_n = imp_tv_ok = 0
    raw_tv_n = raw_tv_hit = 0
    for ch in range(1, 23):
        m = (a_chr == ch) & (a_call != 3)
        a_map = {int(a_bp[i]): (a_a1[i], a_a2[i], int(a_call[i])) for i in np.flatnonzero(m)}
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            ref_r = rf["variants/REF"][:].astype(str)
            alt_r = rf["variants/ALT"][:].astype(str)
            if alt_r.ndim > 1:
                alt_r = alt_r[:, 0]
        rc = pil[f"rc_{ch}"]
        ac = pil[f"ac_{ch}"]
        gp = imp[f"gp_{ch}"]
        for i in range(pos_r.size):
            info = a_map.get(int(pos_r[i]))
            if info is None:
                continue
            a1, a2, call = info
            rb, ab = ref_r[i], alt_r[i]
            if (a1, a2) == (rb, ab):
                aadr_alt = 0 if call == 2 else 1  # EIGENSTRAT 2=ref/a1, 0=alt/a2
            elif (a1, a2) == (ab, rb):
                aadr_alt = 1 if call == 2 else 0
            else:
                continue
            is_tv = (rb + ab) not in ("AG", "GA", "CT", "TC")
            # Raw BAM: does the BAM carry >=1 read supporting the AADR allele when depth>=2?
            if is_tv and (int(rc[i]) + int(ac[i])) >= 2:
                raw_tv_n += 1
                if (aadr_alt == 0 and rc[i] > 0) or (aadr_alt == 1 and ac[i] > 0):
                    raw_tv_hit += 1
            # Imputed GP>=0.99 homozygotes
            if np.isfinite(gp[i, 0]):
                if gp[i, 0] >= 0.99:
                    imp_alt = 0
                elif gp[i, 2] >= 0.99:
                    imp_alt = 1
                else:
                    continue
                imp_all_n += 1
                if imp_alt == aadr_alt:
                    imp_all_ok += 1
                if is_tv:
                    imp_tv_n += 1
                    if imp_alt == aadr_alt:
                        imp_tv_ok += 1

    res = dict(
        aadr_imp_gp99_all_n=imp_all_n,
        aadr_imp_gp99_all_conc=round(imp_all_ok / max(1, imp_all_n), 5),
        aadr_imp_gp99_tv_n=imp_tv_n,
        aadr_imp_gp99_tv_conc=round(imp_tv_ok / max(1, imp_tv_n), 5),
        aadr_raw_bam_dp2_tv_n=raw_tv_n,
        aadr_raw_bam_dp2_tv_support=round(raw_tv_hit / max(1, raw_tv_n), 5),
    )
    log(f"[AADR Conc {sample_id}] GP>=0.99 TV={res['aadr_imp_gp99_tv_conc']:.4f} (n={imp_tv_n:,}), all={res['aadr_imp_gp99_all_conc']:.4f}, raw_dp2_TV_support={res['aadr_raw_bam_dp2_tv_support']:.4f}")
    assert res["aadr_imp_gp99_tv_conc"] >= 0.975, f"Low AADR concordance for {sample_id}: {res}"
    return res


def build_joint_h5(sample_ids: list[str], work_dir: Path, haproh_ref: Path, panel_dir: Path) -> Path:
    h5_dir = work_dir / "ancibd_h5"
    h5_dir.mkdir(parents=True, exist_ok=True)
    ckpts = {s: np.load(str(work_dir / "checkpoints" / f"{s}.npz")) for s in sample_ids}

    for ch in range(1, 23):
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            map_r = rf["variants/MAP"][:].astype(np.float64)
            ref_r = rf["variants/REF"][:].astype(str)
            alt_r = rf["variants/ALT"][:].astype(str)
            if alt_r.ndim > 1:
                alt_r = alt_r[:, 0]
            af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)

        gt_stack = np.stack([ckpts[s][f"gt_{ch}"] for s in sample_ids], axis=1)  # (N, S, 2)
        gp_stack = np.stack([ckpts[s][f"gp_{ch}"] for s in sample_ids], axis=1)  # (N, S, 3)
        keep = np.all(np.isfinite(gp_stack[:, :, 0]), axis=1)

        out_h5 = h5_dir / f"ch{ch}.h5"
        tmp = h5_dir / f"ch{ch}.tmp.h5"
        with h5py.File(str(tmp), "w") as hf:
            hf.create_dataset("samples", data=np.array(sample_ids, dtype="S64"))
            hf.create_dataset("variants/POS", data=pos_r[keep].astype(np.int32), compression="gzip")
            hf.create_dataset("variants/MAP", data=map_r[keep].astype(np.float64), compression="gzip")
            hf.create_dataset("variants/AF_ALL", data=af_r[keep].astype(np.float32), compression="gzip")
            hf.create_dataset("variants/REF", data=ref_r[keep].astype("S4"), compression="gzip")
            hf.create_dataset("variants/ALT", data=alt_r[keep].astype("S4"), compression="gzip")
            hf.create_dataset("calldata/GT", data=gt_stack[keep], compression="gzip")
            hf.create_dataset("calldata/GP", data=gp_stack[keep], compression="gzip")
        tmp.replace(out_h5)

    # chrX joint HDF5
    gm_pos, gm_cm = [], []
    with gzip.open(str(panel_dir / "gmaps" / "chrX.b37.gmap.gz"), "rt") as f:
        f.readline()
        for line in f:
            p = line.strip().split()
            if len(p) >= 3:
                gm_pos.append(int(p[0]))
                gm_cm.append(float(p[2]))
    gm_pos = np.array(gm_pos, dtype=np.float64)
    gm_m = np.array(gm_cm, dtype=np.float64) / 100.0

    ref_vcf = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x = []
    last_p = -10_000
    for v in ref_vcf:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac, an = v.INFO.get("AC"), v.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if 0.05 <= af <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], af))
            last_p = int(v.POS)
    ref_vcf.close()

    pos_x = np.array([x[0] for x in keep_x], dtype=np.int32)
    ref_x = np.array([x[1] for x in keep_x], dtype="S4")
    alt_x = np.array([x[2] for x in keep_x], dtype="S4")
    af_x = np.array([x[3] for x in keep_x], dtype=np.float32)
    map_x = np.interp(pos_x.astype(np.float64), gm_pos, gm_m)
    gt_x = np.stack([ckpts[s]["gt_X"] for s in sample_ids], axis=1)
    gp_x = np.stack([ckpts[s]["gp_X"] for s in sample_ids], axis=1)
    keep = np.all(np.isfinite(gp_x[:, :, 0]), axis=1)

    tmp = h5_dir / "chX.tmp.h5"
    with h5py.File(str(tmp), "w") as hf:
        hf.create_dataset("samples", data=np.array(sample_ids, dtype="S64"))
        hf.create_dataset("variants/POS", data=pos_x[keep], compression="gzip")
        hf.create_dataset("variants/MAP", data=map_x[keep], compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=af_x[keep], compression="gzip")
        hf.create_dataset("variants/REF", data=ref_x[keep], compression="gzip")
        hf.create_dataset("variants/ALT", data=alt_x[keep], compression="gzip")
        hf.create_dataset("calldata/GT", data=gt_x[keep], compression="gzip")
        hf.create_dataset("calldata/GP", data=gp_x[keep], compression="gzip")
    tmp.replace(h5_dir / "chX.h5")
    log(f"[HDF5] Built joint ancIBD HDF5s for {len(sample_ids)} samples across chr1-22 + chrX")
    return h5_dir


def run_unphased_gp_cotterman_pair(h5_dir: Path, idx_a: int, idx_b: int, pair_lbl: str) -> tuple[list[dict], dict]:
    tracts = []
    tot_ibd1, tot_ibd2, tot_llr = 0.0, 0.0, 0.0
    lam01, lam10, lam12, lam21, eps = 0.5, 4.0, 0.2, 6.0, 0.005

    for ch in range(1, 23):
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            m_pos = hf["variants/MAP"][:].astype(np.float64) * 100.0
            af = hf["variants/AF_ALL"][:].astype(np.float64)
            gp = hf["calldata/GP"][:].astype(np.float64)

        keep = []
        last_cm = -1e9
        for k in range(m_pos.size):
            if 0.05 <= af[k] <= 0.95 and (m_pos[k] - last_cm) >= 0.035:
                keep.append(k)
                last_cm = m_pos[k]
        keep = np.array(keep, dtype=np.int64)
        cm, bp, p = m_pos[keep], pos[keep], af[keep]
        q = 1.0 - p
        g1, g2 = gp[keep, idx_a, :], gp[keep, idx_b, :]
        n = cm.size

        P0, P1, P2 = q * q, 2.0 * p * q, p * p
        Pvec = np.stack([P0, P1, P2], axis=1)
        L0 = Pvec[:, :, None] * Pvec[:, None, :]
        L1 = np.zeros((n, 3, 3))
        L1[:, 0, 0] = q ** 3
        L1[:, 0, 1] = L1[:, 1, 0] = p * q * q
        L1[:, 1, 1] = p * q
        L1[:, 1, 2] = L1[:, 2, 1] = p * p * q
        L1[:, 2, 2] = p ** 3
        L2 = np.zeros((n, 3, 3))
        L2[:, 0, 0], L2[:, 1, 1], L2[:, 2, 2] = P0, P1, P2
        L1 = (1.0 - eps) * L1 + eps * L0
        L2 = (1.0 - eps) * L2 + eps * L0

        gl1 = np.clip(g1 / np.clip(Pvec, 1e-4, 1.0), 1e-12, 1e6)
        gl1 /= gl1.sum(axis=1, keepdims=True)
        gl2 = np.clip(g2 / np.clip(Pvec, 1e-4, 1.0), 1e-12, 1e6)
        gl2 /= gl2.sum(axis=1, keepdims=True)
        J = gl1[:, :, None] * gl2[:, None, :]

        em0 = np.log(np.clip(np.sum(J * L0, axis=(1, 2)), 1e-30, 1.0))
        em1 = np.log(np.clip(np.sum(J * L1, axis=(1, 2)), 1e-30, 1.0))
        em2 = np.log(np.clip(np.sum(J * L2, axis=(1, 2)), 1e-30, 1.0))
        E = np.stack([em0, em1, em2], axis=1)

        alpha = np.zeros((n, 3))
        pi = np.array([0.96, 0.038, 0.002])
        ll_0 = float(em0.sum())
        lp = np.log(pi) + E[0]
        mx = lp.max()
        s = np.exp(lp - mx)
        z = s.sum()
        alpha[0] = s / z
        ll_hmm = mx + math.log(z)

        T_list = np.zeros((n - 1, 3, 3))
        for i in range(1, n):
            dm = max(1e-6, min(0.5, (cm[i] - cm[i - 1]) * 0.01))
            t01, t10 = 1.0 - math.exp(-lam01 * dm), 1.0 - math.exp(-lam10 * dm)
            t12, t21 = 1.0 - math.exp(-lam12 * dm), 1.0 - math.exp(-lam21 * dm)
            T = np.array([
                [1.0 - t01, t01, 1e-10],
                [t10, max(1e-6, 1.0 - t10 - t12), t12],
                [1e-10, t21, 1.0 - t21],
            ])
            T /= T.sum(axis=1, keepdims=True)
            T_list[i - 1] = T
            f = alpha[i - 1] @ T
            lp = np.log(np.clip(f, 1e-300, 1.0)) + E[i]
            mx = lp.max()
            s = np.exp(lp - mx)
            z = s.sum()
            alpha[i] = s / z
            ll_hmm += mx + math.log(z)

        beta = np.ones((n, 3))
        for i in range(n - 2, -1, -1):
            mx = E[i + 1].max()
            ev = np.exp(E[i + 1] - mx)
            nb = T_list[i] @ (ev * beta[i + 1])
            bz = nb.sum()
            if bz > 0:
                beta[i] = nb / bz

        post = alpha * beta
        post /= post.sum(axis=1, keepdims=True)
        tot_llr += (ll_hmm - ll_0)

        p_ibd = post[:, 1] + post[:, 2]
        runs, in_r, rs = [], False, 0
        for k in range(n + 1):
            st = (p_ibd[k] >= 0.50) if k < n else False
            if st and not in_r:
                in_r, rs = True, k
            elif (not st) and in_r:
                in_r = False
                runs.append((rs, k - 1))
        merged = []
        for rs, re in runs:
            if merged and (cm[rs] - cm[merged[-1][1]]) <= 1.5:
                merged[-1] = (merged[-1][0], re)
            else:
                merged.append((rs, re))
        for rs, re in merged:
            length = float(cm[re] - cm[rs])
            if length < 6.0:
                continue
            st_lbl = "IBD2" if float(post[rs : re + 1, 2].mean()) >= 0.50 else "IBD1"
            t_llr = float(np.sum(np.maximum(em1[rs : re + 1], em2[rs : re + 1]) - em0[rs : re + 1]))
            if t_llr < 4.0:
                continue
            if st_lbl == "IBD2":
                tot_ibd2 += length
            else:
                tot_ibd1 += length
            tracts.append(dict(
                pair=pair_lbl,
                engine="unphased_GP_Cotterman",
                chrom=ch,
                start_bp=int(bp[rs]),
                end_bp=int(bp[re]),
                start_cm=round(float(cm[rs]), 2),
                end_cm=round(float(cm[re]), 2),
                len_cm=round(length, 2),
                n_snps=int(re - rs + 1),
                state=st_lbl,
                mean_post_ibd=round(float(p_ibd[rs : re + 1].mean()), 4),
                tract_llr=round(t_llr, 2),
            ))

    summary = dict(
        uhmm_total_ibd1_ge6_cm=round(tot_ibd1, 2),
        uhmm_total_ibd2_ge6_cm=round(tot_ibd2, 2),
        uhmm_total_ibd_ge8_cm=round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 8.0), 2),
        uhmm_total_ibd_ge12_cm=round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 12.0), 2),
        uhmm_n_tracts_ge8=sum(1 for t in tracts if t["len_cm"] >= 8.0),
        uhmm_max_tract_cm=round(max((t["len_cm"] for t in tracts), default=0.0), 2),
        uhmm_total_llr=round(tot_llr, 2),
    )
    return tracts, summary


def raw_bam_verify_pair(pair_lbl: str, pil_a: dict, pil_b: dict, haproh_ref: Path, called_tracts: list[dict]) -> list[dict]:
    """Imputation-free raw-BAM read-level verification inside vs outside called ancIBD tracts."""
    tract_by_chr: dict[int, list[tuple[int, int, str]]] = {}
    for t in called_tracts:
        if t["chrom"] == "X" or t["len_cm"] < 8.0:
            continue
        ch = int(t["chrom"])
        tract_by_chr.setdefault(ch, []).append((int(t["start_bp"]), int(t["end_bp"]), f"chr{ch}:{t['start_cm']:.1f}-{t['end_cm']:.1f}cM"))

    def init_acc():
        return dict(n_all=0, mis_all=0.0, exp_all=0.0, a22=0.0, a00=0.0, ef2=0.0, eq2=0.0, epq=0.0,
                    n_tv=0, mis_tv=0.0, exp_tv=0.0, n_2x=0, ibs0_2x=0, n_2x_tv=0, ibs0_2x_tv=0)

    acc_in = init_acc()
    acc_out = init_acc()
    per_tract = {lbl: init_acc() for cl in tract_by_chr.values() for _, _, lbl in cl}

    def upd(acc, rc1, ac1, rc2, ac2, afv, is_tv):
        n1, n2 = rc1 + ac1, rc2 + ac2
        x1 = ac1 / n1
        x2 = ac2 / n2
        d = x1 + x2 - 2.0 * x1 * x2
        h = 2.0 * afv * (1.0 - afv)
        acc["n_all"] += 1
        acc["mis_all"] += d
        acc["exp_all"] += h
        acc["a22"] += x1 * x2
        acc["a00"] += (1.0 - x1) * (1.0 - x2)
        acc["ef2"] += afv * afv
        acc["eq2"] += (1.0 - afv) ** 2
        acc["epq"] += afv * (1.0 - afv)
        if is_tv:
            acc["n_tv"] += 1
            acc["mis_tv"] += d
            acc["exp_tv"] += h
        if n1 >= 2 and n2 >= 2:
            opp = int((rc1 >= 2 and ac1 == 0 and ac2 >= 2 and rc2 == 0) or (ac1 >= 2 and rc1 == 0 and rc2 >= 2 and ac2 == 0))
            acc["n_2x"] += 1
            acc["ibs0_2x"] += opp
            if is_tv:
                acc["n_2x_tv"] += 1
                acc["ibs0_2x_tv"] += opp

    for ch in range(1, 23):
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos = rf["variants/POS"][:]
            ref = rf["variants/REF"][:].astype(str)
            alt = rf["variants/ALT"][:].astype(str)
            if alt.ndim > 1:
                alt = alt[:, 0]
            af = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float64)
        rc1, ac1 = pil_a[f"rc_{ch}"], pil_a[f"ac_{ch}"]
        rc2, ac2 = pil_b[f"rc_{ch}"], pil_b[f"ac_{ch}"]
        both = ((rc1 + ac1) > 0) & ((rc2 + ac2) > 0) & (af >= 0.05) & (af <= 0.95)
        intervals = tract_by_chr.get(ch, [])
        for k in np.flatnonzero(both):
            bp = int(pos[k])
            is_tv = (ref[k] + alt[k]) not in ("AG", "GA", "CT", "TC")
            mlbl = None
            for s_bp, e_bp, lbl in intervals:
                if s_bp <= bp <= e_bp:
                    mlbl = lbl
                    break
            if mlbl is not None:
                upd(acc_in, int(rc1[k]), int(ac1[k]), int(rc2[k]), int(ac2[k]), float(af[k]), is_tv)
                upd(per_tract[mlbl], int(rc1[k]), int(ac1[k]), int(rc2[k]), int(ac2[k]), float(af[k]), is_tv)
            else:
                upd(acc_out, int(rc1[k]), int(ac1[k]), int(rc2[k]), int(ac2[k]), float(af[k]), is_tv)

    def summarize(region: str, acc: dict) -> dict:
        return dict(
            pair=pair_lbl,
            region=region,
            n_snps_all=acc["n_all"],
            n_snps_tv=acc["n_tv"],
            raw_R_all=round(acc["mis_all"] / max(1e-6, acc["exp_all"]), 4),
            raw_R_tv=round(acc["mis_tv"] / max(1e-6, acc["exp_tv"]), 4),
            raw_k1_alt=round(2.0 * (acc["a22"] - acc["ef2"]) / max(1e-6, acc["epq"]), 3),
            raw_k1_ref=round(2.0 * (acc["a00"] - acc["eq2"]) / max(1e-6, acc["epq"]), 3),
            n_sites_2x=acc["n_2x"],
            ibs0_2x_count=acc["ibs0_2x"],
            raw_ibs0_2x=round(acc["ibs0_2x"] / max(1, acc["n_2x"]), 5),
            n_sites_2x_tv=acc["n_2x_tv"],
            raw_ibs0_2x_tv=round(acc["ibs0_2x_tv"] / max(1, acc["n_2x_tv"]), 5),
        )

    rows = [summarize("POOLED_INSIDE_CALLED_TRACTS", acc_in), summarize("POOLED_OUTSIDE_CALLED_TRACTS", acc_out)]
    for lbl in sorted(per_tract):
        rows.append(summarize(lbl, per_tract[lbl]))
    return rows


def simulate_degree_posterior(pair_lbl: str, obs_sum8: float, obs_sum12: float, obs_n12: int, obs_max: float) -> list[dict]:
    rng = np.random.default_rng(2026)
    n_sim = 10_000
    bw = np.array([35.0, 30.0, 1.5, 10.0])
    obs_v = np.array([obs_sum8, obs_sum12, float(obs_n12), obs_max])
    results, raw_liks = [], []

    for deg in [2, 3, 4, 5, 6, 7, 8, 99]:
        s8 = np.zeros(n_sim)
        s12 = np.zeros(n_sim)
        n12 = np.zeros(n_sim)
        mx = np.zeros(n_sim)
        if deg < 99:
            m = deg + 1.0
            p_lin = 2.0 ** (-deg)
            p_enter = p_lin / max(1e-9, 1.0 - p_lin)
            for c_len in AUT_CHR_MORGANS:
                for _ in range(2):
                    n_xo = rng.poisson(m * c_len, size=n_sim)
                    for sim_i in range(n_sim):
                        k = int(n_xo[sim_i])
                        if k == 0:
                            if rng.random() < p_lin:
                                seg = c_len * 100.0
                                if seg >= 8.0:
                                    s8[sim_i] += seg
                                    if seg > mx[sim_i]:
                                        mx[sim_i] = seg
                                if seg >= 12.0:
                                    s12[sim_i] += seg
                                    n12[sim_i] += 1
                        else:
                            pts = np.sort(rng.uniform(0.0, c_len, size=k))
                            bounds = np.empty(k + 2)
                            bounds[0], bounds[1:-1], bounds[-1] = 0.0, pts, c_len
                            lens = np.diff(bounds) * 100.0
                            in_ibd = rng.random() < p_lin
                            for seg in lens:
                                if in_ibd:
                                    if seg >= 8.0:
                                        s8[sim_i] += seg
                                        if seg > mx[sim_i]:
                                            mx[sim_i] = seg
                                    if seg >= 12.0:
                                        s12[sim_i] += seg
                                        n12[sim_i] += 1
                                    in_ibd = False
                                else:
                                    in_ibd = rng.random() < p_enter
        else:
            p_bg = rng.random(n_sim) < 0.08
            bg_seg = np.where(p_bg, rng.exponential(4.0, size=n_sim) + 8.0, 0.0)
            s8 = bg_seg
            s12 = np.where(bg_seg >= 12.0, bg_seg, 0.0)
            n12 = (bg_seg >= 12.0).astype(float)
            mx = bg_seg

        mat = np.column_stack([s8, s12, n12, mx])
        diff = (mat - obs_v[None, :]) / bw[None, :]
        lik = float(np.mean(np.exp(-0.5 * np.sum(diff * diff, axis=1))))
        raw_liks.append(lik)
        results.append(dict(
            pair=pair_lbl,
            degree="Unrelated" if deg == 99 else f"Degree_{deg}",
            sim_med_sum8_cm=round(float(np.median(s8)), 1),
            sim_p05_p95_sum8_cm=f"{np.percentile(s8, 5):.1f}-{np.percentile(s8, 95):.1f}",
            sim_med_sum12_cm=round(float(np.median(s12)), 1),
            sim_med_max_cm=round(float(np.median(mx)), 1),
            kde_likelihood=lik,
        ))
    tot_l = sum(raw_liks)
    for r, lk in zip(results, raw_liks):
        r["posterior_prob"] = round(lk / tot_l, 4) if tot_l > 0 else 0.0
    return results


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--bio-bin", type=Path, required=True)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--ref-root", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()

    t0 = time.time()
    work = args.work_dir
    dl_dir = work / "downloads"
    bam_dir = work / "bams_masked"
    pil_dir = work / "pileups"
    qc_dir = work / "qc"
    for d in (dl_dir, bam_dir, pil_dir, qc_dir):
        d.mkdir(parents=True, exist_ok=True)

    aria2c = str(args.bio_bin / "aria2c")
    samtools = str(args.bio_bin / "samtools")
    bcftools = str(args.bio_bin / "bcftools")
    panel_dir = args.ref_root / "refs" / "1000g_phase3_b37"
    hs37_fa = args.ref_root / "refs" / "hs37d5" / "hs37d5.fa"
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"

    aadr_npz = np.load(str(work / "aadr_6genomes.npz"))

    # Overlap downloading genome k+1 while auditing/imputing genome k!
    prov_rows, qc_rows = [], []
    with ThreadPoolExecutor(max_workers=1) as dl_ex:
        dl_futs = {}
        # Kick off first download immediately
        g0 = GENOMES[0]
        ckpt0 = work / "checkpoints" / f"{g0['sample_id']}.npz"
        pil0 = pil_dir / f"{g0['sample_id']}.npz"
        if not (ckpt0.exists() and pil0.exists() and (qc_dir / f"{g0['sample_id']}.json").exists()):
            dl_futs[g0["sample_id"]] = dl_ex.submit(download_ena_file, g0, dl_dir, aria2c)

        for idx, rec in enumerate(GENOMES):
            sid = rec["sample_id"]
            ckpt = work / "checkpoints" / f"{sid}.npz"
            pil_npz = pil_dir / f"{sid}.npz"
            qc_json = qc_dir / f"{sid}.json"
            prov_json = dl_dir / f"{sid}.download.json"

            # Wait for current genome download if needed
            if sid in dl_futs:
                prov = dl_futs[sid].result()
            elif prov_json.exists():
                prov = json.loads(prov_json.read_text())
            else:
                prov = download_ena_file(rec, dl_dir, aria2c)
            prov_rows.append(prov)

            # Immediately launch NEXT genome's download in background so network overlaps with compute!
            if idx + 1 < len(GENOMES):
                nxt = GENOMES[idx + 1]
                nsid = nxt["sample_id"]
                if not ((work / "checkpoints" / f"{nsid}.npz").exists() and (pil_dir / f"{nsid}.npz").exists() and (qc_dir / f"{nsid}.json").exists()):
                    dl_futs[nsid] = dl_ex.submit(download_ena_file, nxt, dl_dir, aria2c)

            if ckpt.exists() and pil_npz.exists() and qc_json.exists():
                qc_rows.append(json.loads(qc_json.read_text()))
                log(f"[{sid}] Complete checkpoint + pileup + QC already present; skipping compute.")
                continue

            raw_path = dl_dir / rec["filename"]
            masked_bam = bam_dir / f"{sid}.masked.bam"

            aln_meta = {}
            if rec["kind"] == "fastq_se":
                raw_bam = dl_dir / f"{sid}.aligned.bam"
                aln_meta = align_mgs231_fastq(raw_path, raw_bam, hs37_fa, args.bio_bin, args.workers)
                if raw_path.exists():
                    raw_path.unlink()  # Delete raw FASTQ once aligned BAM is built
            else:
                raw_bam = raw_path

            bam_qc = audit_and_mask_bam(sid, raw_bam, masked_bam, hs37_fa, panel_dir, samtools)
            # Delete unmasked raw BAM immediately to keep peak disk <= 13 GB
            for p_rm in (raw_bam, raw_bam.with_name(raw_bam.name + ".bai")):
                if p_rm.exists():
                    p_rm.unlink()

            extract_raw_pileups(sid, masked_bam, haproh_ref, pil_npz, args.workers)
            imp_qc = impute_one_genome(sid, bam_qc["inferred_sex"], masked_bam, work, args.glimpse_bin, panel_dir, haproh_ref, bcftools, args.workers)

            # Delete masked BAM immediately after pileup + imputation checkpoints are safely saved
            for p_rm in (masked_bam, masked_bam.with_name(masked_bam.name + ".bai")):
                if p_rm.exists():
                    p_rm.unlink()

            conc = check_aadr_concordance(sid, aadr_npz, pil_npz, ckpt, haproh_ref)
            full_qc = {**bam_qc, **aln_meta, **imp_qc, **conc}
            qc_json.write_text(json.dumps(full_qc, indent=2))
            qc_rows.append(full_qc)

    pd.DataFrame(prov_rows).to_csv(OUT / "stage3_ena_provenance.tsv", sep="\t", index=False)
    pd.DataFrame(qc_rows).to_csv(OUT / "stage3_bam_imputation_qc.tsv", sep="\t", index=False)

    # Joint ancIBD across all 15 pairs among the 6 genomes (3 target pairs + 12 cross-pair negative controls!)
    sample_ids = [r["sample_id"] for r in GENOMES]
    sex_map = {r["sample_id"]: r["inferred_sex"] for r in qc_rows}
    h5_dir = build_joint_h5(sample_ids, work, haproh_ref, panel_dir)

    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy

    all_15_pairs = [(sample_ids[i], sample_ids[j]) for i in range(len(sample_ids)) for j in range(i + 1, len(sample_ids))]
    log(f"[ancIBD] Running official ancIBD v0.8 across all {len(all_15_pairs)} pairs (3 targets + 12 cross-pair controls)...")
    anc_by_pair: dict[tuple[str, str], list[dict]] = {tuple(sorted(p)): [] for p in all_15_pairs}
    for ch in range(1, 23):
        df = hapBLOCK_chroms(
            folder_in=str(h5_dir / "ch"), iids=sample_ids, run_iids=all_15_pairs, ch=ch,
            folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
            h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
            p_col="variants/AF_ALL", min_cm=6.0, IBD2=True,
        )
        if df is not None and len(df) > 0:
            for _, r in df.iterrows():
                pk = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
                anc_by_pair[pk].append(dict(
                    pair=f"{pk[0]} x {pk[1]}",
                    engine="ancIBD_v0.8",
                    chrom=ch,
                    start_bp=int(r["StartBP"]),
                    end_bp=int(r["EndBP"]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2),
                    end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(float(r["lengthM"]) * 100.0, 2),
                    n_snps=int(r["length"]),
                    state="IBD2" if str(r.get("segment_type", "")).upper() == "IBD2" else "IBD1",
                    mean_post_ibd=1.0,
                    tract_llr=0.0,
                ))

    # chrX IBD for the 3 target pairs
    chrx_cm_map = {}
    for a, b, _ in TARGET_PAIRS:
        pk = tuple(sorted((a, b)))
        pl = (1 if sex_map[a] == "M" else 2, 1 if sex_map[b] == "M" else 2)
        try:
            dfx = hapBLOCK_chroms_mixedPloidy(
                folder_in=str(h5_dir / "ch"), iids=sample_ids, ploidy=pl, run_iids=[(a, b)],
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0,
            )
        except Exception as e:
            log(f"  [chrX {a}x{b}] mixedPloidy fallback ({e})")
            dfx = hapBLOCK_chroms(
                folder_in=str(h5_dir / "ch"), iids=sample_ids, run_iids=[(a, b)],
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
            )
        xsum = 0.0
        if dfx is not None and len(dfx) > 0:
            for _, r in dfx.iterrows():
                lcm = float(r["lengthM"]) * 100.0
                if lcm >= 8.0:
                    xsum += lcm
                anc_by_pair[pk].append(dict(
                    pair=f"{pk[0]} x {pk[1]}",
                    engine="ancIBD_chrX",
                    chrom="X",
                    start_bp=int(r["StartBP"]),
                    end_bp=int(r["EndBP"]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2),
                    end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(lcm, 2),
                    n_snps=int(r["length"]),
                    state="chrX_IBD",
                    mean_post_ibd=1.0,
                    tract_llr=0.0,
                ))
        chrx_cm_map[pk] = round(xsum, 2)

    # Run engines 2, 3, 4 on the 3 target pairs + log all 12 cross-pair negative controls!
    target_set = {tuple(sorted((a, b))) for a, b, _ in TARGET_PAIRS}
    all_tracts_rows = []
    raw_bam_rows = []
    ped_rows = []
    summary_rows = []
    neg_ctrl_rows = []

    pils = {s: np.load(str(pil_dir / f"{s}.npz")) for s in sample_ids}

    for a, b, desc in TARGET_PAIRS:
        pk = tuple(sorted((a, b)))
        plbl = f"{pk[0]} x {pk[1]}"
        anc_tr = anc_by_pair[pk]
        anc_aut = [t for t in anc_tr if t["chrom"] != "X"]

        log(f"[Stage 3 Engines 2-4] Auditing {plbl} ({desc})...")
        uhmm_tr, uhmm_sum = run_unphased_gp_cotterman_pair(h5_dir, sample_ids.index(pk[0]), sample_ids.index(pk[1]), plbl)
        all_tracts_rows.extend(anc_tr + uhmm_tr)

        raw_rows = raw_bam_verify_pair(plbl, pils[pk[0]], pils[pk[1]], haproh_ref, anc_aut if anc_aut else uhmm_tr)
        raw_bam_rows.extend(raw_rows)

        sum8 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 8.0)
        sum12 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 12.0)
        sum16 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 16.0)
        sum20 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 20.0)
        n8 = sum(1 for t in anc_aut if t["len_cm"] >= 8.0)
        n12 = sum(1 for t in anc_aut if t["len_cm"] >= 12.0)
        n_chr8 = len({t["chrom"] for t in anc_aut if t["len_cm"] >= 8.0})
        max_cm = max((t["len_cm"] for t in anc_aut), default=0.0)

        ped = simulate_degree_posterior(plbl, sum8, sum12, n12, max_cm)
        ped_rows.extend(ped)
        best_deg = max(ped, key=lambda r: r["posterior_prob"])

        r_in = raw_rows[0]
        r_out = raw_rows[1]
        summary_rows.append(dict(
            pair=plbl,
            description=desc,
            ancibd_sum_ge8_cm=round(sum8, 2),
            ancibd_sum_ge12_cm=round(sum12, 2),
            ancibd_sum_ge16_cm=round(sum16, 2),
            ancibd_sum_ge20_cm=round(sum20, 2),
            ancibd_n_ge8=n8,
            ancibd_n_ge12=n12,
            ancibd_n_chrs_ge8=n_chr8,
            ancibd_max_cm=round(max_cm, 2),
            ancibd_chrX_ge8_cm=chrx_cm_map[pk],
            best_degree=best_deg["degree"],
            best_degree_post=best_deg["posterior_prob"],
            raw_in_R_tv=r_in["raw_R_tv"],
            raw_out_R_tv=r_out["raw_R_tv"],
            raw_in_ibs0_2x=r_in["raw_ibs0_2x"],
            raw_out_ibs0_2x=r_out["raw_ibs0_2x"],
            raw_in_k1_alt=r_in["raw_k1_alt"],
            raw_in_k1_ref=r_in["raw_k1_ref"],
            **uhmm_sum,
        ))

    for p in all_15_pairs:
        pk = tuple(sorted(p))
        if pk in target_set:
            continue
        anc_aut = [t for t in anc_by_pair[pk] if t["chrom"] != "X"]
        neg_ctrl_rows.append(dict(
            a=pk[0], b=pk[1],
            ancibd_sum_ge8_cm=round(sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 8.0), 2),
            ancibd_sum_ge12_cm=round(sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 12.0), 2),
            ancibd_n_ge8=sum(1 for t in anc_aut if t["len_cm"] >= 8.0),
            ancibd_max_cm=round(max((t["len_cm"] for t in anc_aut), default=0.0), 2),
        ))

    pd.DataFrame(summary_rows).to_csv(OUT / "stage3_validation_summary.tsv", sep="\t", index=False)
    pd.DataFrame(all_tracts_rows).to_csv(OUT / "stage3_ibd_tracts.tsv", sep="\t", index=False)
    pd.DataFrame(raw_bam_rows).to_csv(OUT / "stage3_raw_bam_verification.tsv", sep="\t", index=False)
    pd.DataFrame(ped_rows).to_csv(OUT / "stage3_pedigree_posterior.tsv", sep="\t", index=False)
    pd.DataFrame(neg_ctrl_rows).to_csv(OUT / "stage3_negative_controls.tsv", sep="\t", index=False)

    log(f"=== STAGE 3 COMPLETE IN {(time.time()-t0)/60:.1f} min ===")
    print(pd.DataFrame(summary_rows).to_string(index=False), flush=True)
    print("\n--- 12 Cross-Pair Negative Controls (ancIBD) ---", flush=True)
    print(pd.DataFrame(neg_ctrl_rows).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
