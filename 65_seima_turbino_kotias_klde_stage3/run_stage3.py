#!/usr/bin/env python3
"""Study 65: Stage-3 Raw-BAM Diploid Validation of Two Withheld Study 64 Leads:
  - Lead 1 (Seima-Turbino, 1,210.5 km): Rostovka I11048.AG.TW (ERR14766873 / I32545) x
    Tatarka-Hill (I20305, I20549, I10998, I20547) + 4 matched PRJEB86428 controls
    (I23448, I20309, I20528, I33398 [I11049.TW]).
  - Lead 2 (Kotias Klde Mesolithic CHG, ~9,678 BP): KK1.SG (12.2x WGS, ERR1138701) x
    NEO281.SG (4.06x WGS, ERR12119457) + 2 Georgian UP/CHG controls
    (SATP.SG 1.22x WGS, NEO283.SG 0.88x WGS).

Key engineering features:
  - Resumable AWS S3 SRA Normalized downloads with strict MD5 verification & ENA fallback.
  - Per-chromosome parallel sam-dump -> in-stream MQ>=30/dedup/terminal-BQ masking ->
    per-chr indexed BAMs (no monolithic 40 GB BAM doubling; .sra deleted right after recon;
    per-chr BAMs deleted right after compact .npz/.json checkpoints).
  - Lead 1 & Lead 2: GLIMPSE2_phase_avx512 (chr1-22 + chrX, 12 workers x --threads 1),
    official ancIBD v0.8 (min_cm=4.0, IBD2=True) + ancIBD_chrX, unphased GP-Cotterman uHMM,
    ROH-masked IBD & transitive 3-way phased-haplotype overlap, raw-BAM IBS0/R_tv,
    hemizygous male chrX, chrY X-degenerate divergence, HaploGrep 3 MT + full base-by-base
    MT consensus comparison, diploid GP-ROH, Mendelian degree posteriors, and official
    raw-BAM hapROH (separate --mode haproh_raw invoked under .venv_haproh).
  - Lead 2 co-primary imputation-free WGS audit: direct symmetric-DP ML diploid genotype calling
    from raw-BAM MQ>=30/BQ>=30 allele counts (DP>=6/8/10/12 all-SNP + TV, zero GQ het-bias),
    exact KING-robust kinship, windowed diploid IBS0/IBS2, raw-read diploid GL-Cotterman uHMM,
    and direct diploid WGS ROH.

All paths passed via CLI flags; zero private paths hardcoded.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

h5py = None
pd = None
pysam = None
VCF = None

AUTOSOMES = list(range(1, 23))
AUT_CHR_MORGANS = [
    2.86, 2.68, 2.23, 2.14, 2.04, 1.92, 1.87, 1.68, 1.66, 1.81,
    1.58, 1.75, 1.26, 1.20, 1.41, 1.34, 1.28, 1.18, 1.08, 1.08, 0.63, 0.74,
]

LEAD1_TARGETS: list[dict] = [
    dict(
        lead="lead1", sample_id="I32545", genetic_id="I11048.AG.TW", role="focal_rostovka",
        study="PRJEB86428", run="ERR14766873", sex="M", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766873/ERR14766873",
        sra_bytes=218807111, sra_md5="91df464d4f4010f2aa663353afd0e707",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766873/I32545.bam",
        ena_bytes=1075000000, ena_md5="1acd55f970308011c5c7cc9647a103d7",
        note="Rostovka grave 5 I11048.TW M ds.half N-CTS1223 G2a1 (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I20305", genetic_id="I20305.AG", role="focal_tatarka",
        study="PRJEB86428", run="ERR14766842", sex="M", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766842/ERR14766842",
        sra_bytes=167091402, sra_md5="6feb3e7a46c1de503f0fe70b1677a893",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766842/I20305.bam",
        ena_bytes=432500000, ena_md5="549e13b93246a8ba7e0d27b9a990e536",
        note="Tatarka-Hill burial 3 M ss.USER N-CTS6967 C4b1 (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I20549", genetic_id="I20549.AG", role="focal_tatarka",
        study="PRJEB86428", run="ERR14766851", sex="F", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766851/ERR14766851",
        sra_bytes=306229829, sra_md5="b9914e2ad0c631234152d3503f05d8b1",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766851/I20549.bam",
        ena_bytes=720500000, ena_md5="9e715590e2535cc0db8ac74a7bbb18d9",
        note="Tatarka-Hill burial 55 F ds.half Z1a1a (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I10998", genetic_id="I10998.AG", role="focal_tatarka",
        study="PRJEB86428", run="ERR14936915", sex="F", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14936915/ERR14936915",
        sra_bytes=311019603, sra_md5="f5df2e8ac8845a62855e3b6cfc261999",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR149/ERR14936915/I10998.upload2.bam",
        ena_bytes=812700000, ena_md5="757a3cc675fed1541e93f58d8fe2d5d4",
        note="Tatarka-Hill burial 26 F ds.half missing-MT (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I20547", genetic_id="I20547.AG", role="focal_tatarka",
        study="PRJEB86428", run="ERR14766850", sex="F", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766850/ERR14766850",
        sra_bytes=76090876, sra_md5="b6785a0975c4914fe0597e6ea9f79f66",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766850/I20547.bam",
        ena_bytes=205900000, ena_md5="81d259fdb91c32c601cf3cc395cbb1fa",
        note="Tatarka-Hill burial 27A F ds.half 229k D4e4 (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I23448", genetic_id="I23448.AG", role="negctrl_yakutia_lnba",
        study="PRJEB86428", run="ERR14766869", sex="M", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766869/ERR14766869",
        sra_bytes=314298857, sra_md5="f321c57649dc85b60e9ca84a971ee0a1",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766869/I23448.bam",
        ena_bytes=813800000, ena_md5="503cec688aa0e46a1da8ea5599c14362",
        note="Ogonyok Sakha Belkachi M ds.half #5 closest to I11048 (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I20309", genetic_id="I20309.AG", role="negctrl_glazkovo",
        study="PRJEB86428", run="ERR14766844", sex="M", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766844/ERR14766844",
        sra_bytes=230226555, sra_md5="38001cef268586ec80f4d751563fef1b",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766844/I20309.bam",
        ena_bytes=528000000, ena_md5="bae931c48d4397f21259d2395d7008d3",
        note="Sosnoviy Mys-2 Irkutsk Glazkovo M ss.USER #8 closest to I11048 (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I20528", genetic_id="I20528.AG", role="negctrl_yakutia_ba",
        study="PRJEB86428", run="ERR14766848", sex="F", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766848/ERR14766848",
        sra_bytes=79414406, sra_md5="b4db10b21993d2a51e6613e9edcfb6ec",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766848/I20528.bam",
        ena_bytes=206400000, ena_md5="173190ae7b9b779f749b5f98837e9736",
        note="Chuiya Sakha BA F ss.USER #6 closest to I11048 (Zeng 2025)",
    ),
    dict(
        lead="lead1", sample_id="I33398", genetic_id="I11049.AG.TW", role="negctrl_rostovka_samesite",
        study="PRJEB86428", run="ERR14766879", sex="M", non_udg=False, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR14766879/ERR14766879",
        sra_bytes=108129961, sra_md5="8f020d18f9ebac527256f87c105f0778",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14766879/I33398.bam",
        ena_bytes=292700000, ena_md5="1c118143c52c18f690f4a56b5b133176",
        note="Rostovka grave 7 I11049.TW M ds.half R-M417 same-site control (Zeng 2025)",
    ),
]

LEAD2_TARGETS: list[dict] = [
    dict(
        lead="lead2", sample_id="KK1", genetic_id="KK1.SG", role="focal_kotias_meso",
        study="PRJEB11364", run="ERR1138701", sex="M", non_udg=True, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR1138701/ERR1138701",
        sra_bytes=19159152405, sra_md5="50e212fae63a82824eb3678d2387df05",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR113/ERR1138701/KK1_sort_rmdup_merge_IR_q30_mapDamage.bam",
        ena_bytes=40871700000, ena_md5="",
        note="Kotias Klde Mesolithic M 12.2x WGS ds.minus J-Y12379 H13c (Jones 2015)",
    ),
    dict(
        lead="lead2", sample_id="NEO281", genetic_id="NEO281.SG", role="focal_kotias_meso",
        study="PRJEB64656", run="ERR12119457", sex="M", non_udg=True, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR12119457/ERR12119457",
        sra_bytes=2458615270, sra_md5="e4796d329e16ccd94287c7744e015e8a",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR121/ERR12119457/NEO281.neo.merge.bam",
        ena_bytes=10314600000, ena_md5="",
        note="Kotias Klde Mesolithic M 4.06x WGS non-UDG J-Z533 H13c (Allentoft 2024)",
    ),
    dict(
        lead="lead2", sample_id="SATP", genetic_id="SATP.SG", role="negctrl_satsurblia_up",
        study="PRJEB11364", run="ERR1138702", sex="M", non_udg=True, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR1138702/ERR1138702",
        sra_bytes=1798551600, sra_md5="8fbcd1aa5e7f46427e5544b65455ddfb",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR113/ERR1138702/SATP_sort_rmdup_merge_IR_q30_mapDamage.bam",
        ena_bytes=4252800000, ena_md5="",
        note="Satsurblia Late UP M 1.22x WGS ds.minus J1 K3 (Jones 2015)",
    ),
    dict(
        lead="lead2", sample_id="NEO283", genetic_id="NEO283.SG", role="negctrl_kotias_up",
        study="PRJEB64656", run="ERR12053471", sex="F", non_udg=True, impute=True,
        sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR12053471/ERR12053471",
        sra_bytes=613174069, sra_md5="037cfb487d75879c9b741177c97030e9",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR120/ERR12053471/NEO283.sort.rmdup.realign.md.bam",
        ena_bytes=2573700000, ena_md5="",
        note="Kotias Klde UP same cave F 0.88x WGS non-UDG U4'9 (Allentoft 2024)",
    ),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_cmd(cmd: list[str]) -> None:
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\n"
            f"{res.stderr.decode('utf-8', 'ignore')[-600:]}"
        )


def file_hashes(path: Path) -> tuple[str, str, int]:
    md5, sha, n = hashlib.md5(), hashlib.sha256(), 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            md5.update(chunk)
            sha.update(chunk)
            n += len(chunk)
    return md5.hexdigest(), sha.hexdigest(), n


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def decode_allele_arr(arr) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim > 1:
        a = a[:, 0]
    return np.char.upper(a.astype(str))


def targets_for_lead(lead: str) -> list[dict]:
    if lead == "lead1":
        return LEAD1_TARGETS
    if lead == "lead2":
        return LEAD2_TARGETS
    raise ValueError(f"Unknown lead: {lead}")


def ensure_aadr_ref_from_cohort(targets: list[dict], cohort_dir: Path, dst: Path) -> dict[str, np.ndarray]:
    """Extract canonical AADR v66.p1 autosomal calls from Study 64 partitioned_cohort (MSB-first 2-bit packed)."""
    if dst.exists():
        z = np.load(str(dst))
        if all(f"g_{r['sample_id']}" in z.files for r in targets):
            log(f"[AADR-REF] Reusing {dst.name}")
            return {k: z[k] for k in z.files}
    dst.parent.mkdir(parents=True, exist_ok=True)
    d = np.load(str(cohort_dir / "panel.npz"), allow_pickle=True)
    gids = [str(x) for x in d["genetic_id"]]
    gmap = {g: i for i, g in enumerate(gids)}
    packed = d["packed_mat"]

    chroms, bps, a1s, a2s, is_tv = [], [], [], [], []
    with (cohort_dir / "markers.snp").open(encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            chroms.append(int(p[1]))
            bps.append(int(p[3]))
            a1, a2 = p[4].upper(), p[5].upper()
            a1s.append(a1)
            a2s.append(a2)
            is_tv.append((a1 + a2) not in ("AG", "GA", "CT", "TC"))
    M = len(chroms)

    out = dict(
        chrom=np.array(chroms, dtype=np.int16),
        bp=np.array(bps, dtype=np.int32),
        a1=np.array(a1s, dtype="U1"),
        a2=np.array(a2s, dtype="U1"),
        is_tv=np.array(is_tv, dtype=bool),
    )
    for r in targets:
        gid = r["genetic_id"]
        if gid not in gmap:
            raise KeyError(f"Missing {gid} in {cohort_dir}/panel.npz")
        row = packed[gmap[gid]]
        unp = np.empty(len(row) * 4, dtype=np.uint8)
        unp[0::4] = (row >> 6) & 3
        unp[1::4] = (row >> 4) & 3
        unp[2::4] = (row >> 2) & 3
        unp[3::4] = (row >> 0) & 3
        out[f"g_{r['sample_id']}"] = unp[:M]
    tmp = dst.with_name(dst.name + ".tmp.npz")
    np.savez_compressed(str(tmp), **out)
    tmp.replace(dst)
    log(f"[AADR-REF] Extracted {len(targets)} target genotypes ({M:,} SNPs) -> {dst.name}")
    return out


def aria2c_verified(url: str, dst: Path, exp_bytes: int, exp_md5: str, aria2c: str, tag: str, conns: int = 8) -> tuple[str, str, int, float]:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and (exp_bytes <= 0 or dst.stat().st_size == exp_bytes):
        md5, sha, n = file_hashes(dst)
        if not exp_md5 or md5 == exp_md5:
            log(f"[DL {tag}] Reusing verified {dst.name} ({n/1e6:.1f} MB, md5={md5[:10]})")
            return md5, sha, n, 0.1
        log(f"[DL {tag}] Existing file MD5 mismatch ({md5} != {exp_md5}); re-downloading...")
        dst.unlink()

    part = dst.with_name(dst.name + ".part")
    t0 = time.time()
    for attempt in range(1, 11):
        cmd = [
            aria2c, "-x", str(conns), "-s", str(conns), "-k", "10M",
            "--file-allocation=none", "--async-dns=false", "--disable-ipv6=true",
            "--continue=true", "--max-tries=10", "--retry-wait=5",
            "--connect-timeout=30", "--timeout=90", "--lowest-speed-limit=10K",
            "--summary-interval=60", "--console-log-level=warn",
            "-d", str(part.parent), "-o", part.name, url,
        ]
        log(f"[DL {tag}] Attempt {attempt}: {url} ({exp_bytes/1e6:.1f} MB)")
        res = subprocess.run(cmd)
        if res.returncode == 0 and part.exists():
            md5, sha, n = file_hashes(part)
            ok_sz = (exp_bytes <= 0) or (n == exp_bytes)
            ok_md5 = (not exp_md5) or (md5 == exp_md5)
            if ok_sz and ok_md5:
                part.replace(dst)
                dt = max(0.1, time.time() - t0)
                log(f"[DL {tag}] Verified {dst.name} ({n/1e6:.1f} MB in {dt:.1f}s = {n/1e6/dt:.1f} MB/s)")
                return md5, sha, n, dt
            log(f"[DL {tag}] Verification mismatch (size={n}/{exp_bytes}, md5={md5}/{exp_md5}); keeping corrupt copy and retrying...")
            part.replace(part.with_name(part.name + f".corrupt{attempt}"))
            time.sleep(5)
            continue
        log(f"[DL {tag}] Attempt {attempt} failed (rc={res.returncode}); preserving .part/.aria2 and retrying...")
        time.sleep(5)
    raise RuntimeError(f"Download failed for {tag} ({url})")


def probe_sra_contigs(sra_path: Path, sam_dump: str) -> tuple[dict[str, int], bool, str | None]:
    hdr_txt = ""
    for probe in ("1:1-1", "chr1:1-1", "MT:1-1", "chrM:1-1", "chrMT:1-1"):
        p = subprocess.run(
            [sam_dump, "--header", "--aligned-region", probe, str(sra_path)],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
        )
        if "@SQ\t" in p.stdout:
            hdr_txt = p.stdout
            break
    refs = {}
    for ln in hdr_txt.splitlines():
        if ln.startswith("@SQ\t"):
            kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
            if "SN" in kv and "LN" in kv:
                refs[kv["SN"]] = int(kv["LN"])
    has_chr = ("chr1" in refs) and ("1" not in refs)
    c1 = "chr1" if has_chr else "1"
    if refs.get(c1) != 249_250_621:
        raise ValueError(f"Missing GRCh37 primary contigs in {sra_path.name}: {c1}={refs.get(c1)}")
    mt_name = next((c for c in ("MT", "chrM", "chrMT", "rCRS", "NC_012920.1") if c in refs), None)
    return refs, has_chr, mt_name


def measure_damage_from_bam(sid: str, non_udg: bool, bam_path: Path, has_chr: bool, hs37_fa: Path) -> dict:
    c1 = "chr1" if has_chr else "1"
    fa = pysam.FastaFile(str(hs37_fa))
    seq1 = fa.fetch("1")
    ct_tot, ct_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
    ga_tot, ga_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
    rlens = []
    n_sc = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as af:
        for aln in af.fetch(c1):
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
                    for qpos, rpos in pairs[:7]:
                        if qpos < 7 and rpos < len(seq1) and seq1[rpos].upper() == "C":
                            ct_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ct_sub[qpos] += 1
                    for qpos, rpos in pairs[-7:]:
                        d3 = ql - 1 - qpos
                        if 0 <= d3 < 7 and rpos < len(seq1) and seq1[rpos].upper() == "G":
                            ga_tot[d3] += 1
                            if qs[qpos].upper() == "A":
                                ga_sub[d3] += 1
                else:
                    for qpos, rpos in pairs[-7:]:
                        d5 = ql - 1 - qpos
                        if 0 <= d5 < 7 and rpos < len(seq1) and seq1[rpos].upper() == "G":
                            ct_tot[d5] += 1
                            if qs[qpos].upper() == "A":
                                ct_sub[d5] += 1
                    for qpos, rpos in pairs[:7]:
                        if qpos < 7 and rpos < len(seq1) and seq1[rpos].upper() == "C":
                            ga_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ga_sub[qpos] += 1
            n_sc += 1
            if n_sc >= 120_000:
                break
    fa.close()
    ct1 = float(100.0 * ct_sub[0] / max(1, ct_tot[0]))
    ct2 = float(100.0 * ct_sub[1] / max(1, ct_tot[1]))
    ga1 = float(100.0 * ga_sub[0] / max(1, ga_tot[0]))
    ga2 = float(100.0 * ga_sub[1] / max(1, ga_tot[1]))
    trim_bp = 7 if (non_udg or max(ct2, ga2) >= 5.0) else (0 if max(ct1, ga1) <= 1.5 else 2)
    return dict(
        mean_read_len=round(float(np.mean(rlens)), 1) if rlens else 0.0,
        ct_5p_pos1_pct=round(ct1, 2), ct_5p_pos2_pct=round(ct2, 2),
        ga_3p_pos1_pct=round(ga1, 2), ga_3p_pos2_pct=round(ga2, 2),
        trim_bp=trim_bp, n_damage_reads=n_sc,
    )


def _split_mask_bam_one_contig(args: tuple) -> tuple[str, int, int]:
    import pysam as _ps
    raw_bam_str, samtools, cname, bare, out_bam_str, trim_bp, is_mt = args
    out_bam = Path(out_bam_str)
    bai = out_bam.with_name(out_bam.name + ".bai")
    if out_bam.exists() and bai.exists() and out_bam.stat().st_size > 100:
        return bare, -1, 0
    tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
    min_mq = 20 if is_mt else 30
    n_kept = bp_kept = 0
    with _ps.AlignmentFile(raw_bam_str, "rb") as fin:
        hdr = fin.header.to_dict()
        for sq in hdr.get("SQ", []):
            sn = sq["SN"]
            if is_mt and sn == cname:
                sq["SN"] = "MT"
            elif sn.startswith("chr"):
                sq["SN"] = sn[3:]
        with _ps.AlignmentFile(str(tmp), "wb", header=hdr) as fout:
            for aln in fin.fetch(cname):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < min_mq:
                    continue
                if (not is_mt) and trim_bp > 0:
                    quals = aln.query_qualities
                    if quals is not None and len(quals) > 2 * trim_bp:
                        qa = bytearray(quals)
                        for k in range(trim_bp):
                            qa[k] = 2
                            qa[-1 - k] = 2
                        aln.query_qualities = qa
                fout.write(aln)
                n_kept += 1
                bp_kept += aln.query_alignment_length
    tmp.replace(out_bam)
    run_cmd([samtools, "index", str(out_bam)])
    return bare, n_kept, bp_kept


def measure_damage_from_sra(sid: str, non_udg: bool, sra_path: Path, has_chr: bool, hs37_fa: Path, sam_dump: str) -> dict:
    """Stream up to 120k MQ>=30 reads from chr1 directly out of SRA to measure terminal damage & trim_bp."""
    c1 = "chr1" if has_chr else "1"
    fa = pysam.FastaFile(str(hs37_fa))
    seq1 = fa.fetch("1")
    ct_tot, ct_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
    ga_tot, ga_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
    rlens = []
    n_sc = 0
    # Use a 25 Mb region first (fast on 12x WGS); fallback to whole chr1 for low-cov capture
    for reg in (f"{c1}:10000000-35000000", f"{c1}:1-249250621"):
        p = subprocess.Popen(
            [sam_dump, "--header", "--aligned-region", reg, str(sra_path)],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
        )
        assert p.stdout is not None
        try:
            with pysam.AlignmentFile(p.stdout, "r") as af:
                for aln in af:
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
                            for qpos, rpos in pairs[:7]:
                                if qpos < 7 and rpos < len(seq1) and seq1[rpos].upper() == "C":
                                    ct_tot[qpos] += 1
                                    if qs[qpos].upper() == "T":
                                        ct_sub[qpos] += 1
                            for qpos, rpos in pairs[-7:]:
                                d3 = ql - 1 - qpos
                                if 0 <= d3 < 7 and rpos < len(seq1) and seq1[rpos].upper() == "G":
                                    ga_tot[d3] += 1
                                    if qs[qpos].upper() == "A":
                                        ga_sub[d3] += 1
                        else:
                            for qpos, rpos in pairs[-7:]:
                                d5 = ql - 1 - qpos
                                if 0 <= d5 < 7 and rpos < len(seq1) and seq1[rpos].upper() == "G":
                                    ct_tot[d5] += 1
                                    if qs[qpos].upper() == "A":
                                        ct_sub[d5] += 1
                            for qpos, rpos in pairs[:7]:
                                if qpos < 7 and rpos < len(seq1) and seq1[rpos].upper() == "C":
                                    ga_tot[qpos] += 1
                                    if qs[qpos].upper() == "T":
                                        ga_sub[qpos] += 1
                    n_sc += 1
                    if n_sc >= 120_000:
                        break
        finally:
            p.terminate()
            p.wait()
        if n_sc >= 20_000:
            break
    fa.close()
    ct1 = float(100.0 * ct_sub[0] / max(1, ct_tot[0]))
    ct2 = float(100.0 * ct_sub[1] / max(1, ct_tot[1]))
    ga1 = float(100.0 * ga_sub[0] / max(1, ga_tot[0]))
    ga2 = float(100.0 * ga_sub[1] / max(1, ga_tot[1]))
    trim_bp = 7 if (non_udg or max(ct2, ga2) >= 5.0) else (0 if max(ct1, ga1) <= 1.5 else 2)
    return dict(
        mean_read_len=round(float(np.mean(rlens)), 1) if rlens else 0.0,
        ct_5p_pos1_pct=round(ct1, 2), ct_5p_pos2_pct=round(ct2, 2),
        ga_3p_pos1_pct=round(ga1, 2), ga_3p_pos2_pct=round(ga2, 2),
        trim_bp=trim_bp, n_damage_reads=n_sc,
    )


def _reconstruct_mask_one_contig(args: tuple) -> tuple[str, int, int]:
    """Stream sam-dump -> MQ>=30/dedup/bare-contig/terminal-BQ-mask -> indexed per-chr BAM."""
    import pysam as _ps
    sra_str, sam_dump, samtools, cname, clen, bare, out_bam_str, trim_bp, is_mt = args
    out_bam = Path(out_bam_str)
    bai = out_bam.with_name(out_bam.name + ".bai")
    if out_bam.exists() and bai.exists() and out_bam.stat().st_size > 100:
        return bare, -1, 0
    tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
    min_mq = 20 if is_mt else 30
    p = subprocess.Popen(
        [sam_dump, "--header", "--aligned-region", f"{cname}:1-{clen}", sra_str],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    assert p.stdout is not None
    n_kept = 0
    bp_kept = 0
    last_pos = -1
    need_sort = False
    with _ps.AlignmentFile(p.stdout, "r") as fin:
        hdr = fin.header.to_dict()
        for sq in hdr.get("SQ", []):
            sn = sq["SN"]
            if is_mt and sn == cname:
                sq["SN"] = "MT"
            elif sn.startswith("chr"):
                sq["SN"] = sn[3:]
        with _ps.AlignmentFile(str(tmp), "wb", header=hdr) as fout:
            for aln in fin:
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < min_mq:
                    continue
                if aln.reference_start < last_pos:
                    need_sort = True
                last_pos = aln.reference_start
                if (not is_mt) and trim_bp > 0:
                    quals = aln.query_qualities
                    if quals is not None and len(quals) > 2 * trim_bp:
                        qa = bytearray(quals)
                        for k in range(trim_bp):
                            qa[k] = 2
                            qa[-1 - k] = 2
                        aln.query_qualities = qa
                fout.write(aln)
                n_kept += 1
                bp_kept += aln.query_alignment_length
    rc = p.wait()
    if rc != 0:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"sam-dump failed ({rc}) on {sra_str} {cname}")
    if need_sort:
        run_cmd([samtools, "sort", "-@", "2", "-m", "512M", "-o", str(out_bam), str(tmp)])
        tmp.unlink(missing_ok=True)
    else:
        tmp.replace(out_bam)
    run_cmd([samtools, "index", str(out_bam)])
    return bare, n_kept, bp_kept


def acquire_per_chr_masked_bams(
    rec: dict, dl_dir: Path, per_chr_root: Path, hs37_fa: Path, panel_dir: Path,
    aria2c: str, sam_dump: str, samtools: str, workers: int,
) -> tuple[Path, dict, dict]:
    sid = rec["sample_id"]
    chr_dir = per_chr_root / sid
    chr_dir.mkdir(parents=True, exist_ok=True)
    prov_json = dl_dir / f"{sid}.prov.json"
    bam_qc_json = chr_dir / f"{sid}.bam_qc.json"
    if prov_json.exists() and bam_qc_json.exists() and all((chr_dir / f"chr{c}.bam.bai").exists() for c in AUTOSOMES):
        log(f"[BAM {sid}] Reusing existing per-chr masked BAMs")
        return chr_dir, json.loads(prov_json.read_text()), json.loads(bam_qc_json.read_text())

    sra_path = dl_dir / f"{rec['run']}.sra"
    md5, sha, nbytes, dt_dl = aria2c_verified(
        rec["sra_url"], sra_path, rec["sra_bytes"], rec["sra_md5"], aria2c, sid, conns=8,
    )
    t_rec = time.time()
    use_ena_bam = False
    try:
        refs, has_chr, mt_name = probe_sra_contigs(sra_path, sam_dump)
    except ValueError as exc:
        log(f"[SRA->ENA FALLBACK {sid}] {exc}; falling back to ENA plain-HTTP BAM ({rec['ena_url']})")
        sra_path.unlink(missing_ok=True)
        use_ena_bam = True

    if not use_ena_bam:
        src_kind = "aws_sra_normalized"
        src_url = rec["sra_url"]
        dmg = measure_damage_from_sra(sid, rec["non_udg"], sra_path, has_chr, hs37_fa, sam_dump)
        trim_bp = int(dmg["trim_bp"])
        log(f"[DMG {sid}] C>T1={dmg['ct_5p_pos1_pct']:.1f}% C>T2={dmg['ct_5p_pos2_pct']:.1f}% G>A1={dmg['ga_3p_pos1_pct']:.1f}% rlen={dmg['mean_read_len']:.1f} -> trim_bp={trim_bp}")

        jobs = []
        want_c = [str(x) for x in AUTOSOMES] + ["X"] + (["Y"] if rec["sex"] == "M" else [])
        for c in want_c:
            cname = f"chr{c}" if has_chr else c
            if cname in refs:
                jobs.append((str(sra_path), sam_dump, samtools, cname, refs[cname], c, str(chr_dir / f"chr{c}.bam"), trim_bp, False))
        if mt_name is not None:
            jobs.append((str(sra_path), sam_dump, samtools, mt_name, refs[mt_name], "MT", str(chr_dir / "MT.bam"), 0, True))

        log(f"[RECON {sid}] Streaming {len(jobs)} contigs in parallel ({min(workers, 12)} procs)...")
        with ProcessPoolExecutor(max_workers=min(workers, 12)) as ex:
            for _ in ex.map(_reconstruct_mask_one_contig, jobs):
                pass
        dt_rec = time.time() - t_rec
        sra_path.unlink(missing_ok=True)
        log(f"[RECON {sid}] Built {len(jobs)} masked per-chr BAMs in {dt_rec:.1f}s; removed {rec['run']}.sra")
    else:
        src_kind = "ena_http_bam"
        src_url = rec["ena_url"]
        raw_bam = dl_dir / f"{sid}.ena.bam"
        md5, sha, nbytes, dt_dl = aria2c_verified(
            rec["ena_url"], raw_bam, 0, rec["ena_md5"], aria2c, f"{sid}_ena", conns=4,
        )
        t_rec = time.time()
        run_cmd([samtools, "index", "-@", "4", str(raw_bam)])
        with pysam.AlignmentFile(str(raw_bam), "rb") as af:
            refs = dict(zip(af.references, af.lengths))
        has_chr = ("chr1" in refs) and ("1" not in refs)
        c1 = "chr1" if has_chr else "1"
        if refs.get(c1) != 249_250_621:
            raise RuntimeError(f"Unexpected GRCh37 build in ENA BAM {raw_bam.name}: {c1}={refs.get(c1)}")
        mt_name = next((c for c in ("MT", "chrM", "chrMT", "rCRS", "NC_012920.1") if c in refs), None)
        dmg = measure_damage_from_bam(sid, rec["non_udg"], raw_bam, has_chr, hs37_fa)
        trim_bp = int(dmg["trim_bp"])
        log(f"[DMG-ENA {sid}] C>T1={dmg['ct_5p_pos1_pct']:.1f}% C>T2={dmg['ct_5p_pos2_pct']:.1f}% G>A1={dmg['ga_3p_pos1_pct']:.1f}% rlen={dmg['mean_read_len']:.1f} -> trim_bp={trim_bp}")

        jobs = []
        want_c = [str(x) for x in AUTOSOMES] + ["X"] + (["Y"] if rec["sex"] == "M" else [])
        for c in want_c:
            cname = f"chr{c}" if has_chr else c
            if cname in refs:
                jobs.append((str(raw_bam), samtools, cname, c, str(chr_dir / f"chr{c}.bam"), trim_bp, False))
        if mt_name is not None:
            jobs.append((str(raw_bam), samtools, mt_name, "MT", str(chr_dir / "MT.bam"), 0, True))
        log(f"[SPLIT-ENA {sid}] Splitting & masking {len(jobs)} contigs in parallel ({min(workers, 12)} procs)...")
        with ProcessPoolExecutor(max_workers=min(workers, 12)) as ex:
            for _ in ex.map(_split_mask_bam_one_contig, jobs):
                pass
        dt_rec = time.time() - t_rec
        raw_bam.unlink(missing_ok=True)
        raw_bam.with_name(raw_bam.name + ".bai").unlink(missing_ok=True)
        log(f"[SPLIT-ENA {sid}] Built {len(jobs)} masked per-chr BAMs in {dt_rec:.1f}s; removed raw ENA BAM")

    # Compute chr22/chrX coverage and male chrX contamination
    def region_cov(bam_p: Path, contig: str, s: int, e: int) -> float:
        if not bam_p.exists():
            return 0.0
        bp_tot = 0
        with pysam.AlignmentFile(str(bam_p), "rb") as af:
            for a in af.fetch(contig, s, e):
                bp_tot += a.query_alignment_length
        return bp_tot / float(e - s)

    cov22 = region_cov(chr_dir / "chr22.bam", "22", 16_000_000, 51_000_000)
    covx = region_cov(chr_dir / "chrX.bam", "X", 5_000_000, 150_000_000)
    x_rat = covx / max(1e-6, cov22)

    x_2x, x_contam_pct = 0, "NA"
    if rec["sex"] == "M" and (chr_dir / "chrX.bam").exists():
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
        het_obs = het_exp = 0.0
        with pysam.AlignmentFile(str(chr_dir / "chrX.bam"), "rb") as af:
            for col in af.pileup("X", 5_000_000, 150_000_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                info = x_snps.get(col.reference_pos)
                if info is None:
                    continue
                rb, ab, afv = info
                rc = ac_c = 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip:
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
        if het_exp > 5.0:
            x_contam_pct = round(100.0 * 0.5 * (het_obs / het_exp), 2)

    prov = dict(
        sample_id=sid, genetic_id=rec["genetic_id"], lead=rec["lead"], role=rec["role"],
        study=rec["study"], run_accession=rec["run"], source=src_kind,
        url=src_url, size_bytes=nbytes, md5=md5, sha256=sha,
        download_sec=round(dt_dl, 1), reconstruct_sec=round(dt_rec, 1), n_contigs=len(jobs),
    )
    bam_qc = dict(
        sample_id=sid, genetic_id=rec["genetic_id"], role=rec["role"], aadr_sex=rec["sex"],
        build="GRCh37", cov_chr22=round(cov22, 4), cov_chrX=round(covx, 4),
        x_to_aut_ratio=round(x_rat, 3), mean_read_len=dmg["mean_read_len"],
        ct_5p_pos1_pct=dmg["ct_5p_pos1_pct"], ct_5p_pos2_pct=dmg["ct_5p_pos2_pct"],
        ga_3p_pos1_pct=dmg["ga_3p_pos1_pct"], ga_3p_pos2_pct=dmg["ga_3p_pos2_pct"],
        trim_bp=trim_bp, male_chrX_tv_sites_2x=x_2x, male_chrX_contam_est_pct=x_contam_pct,
    )
    prov_json.write_text(json.dumps(prov, indent=2))
    bam_qc_json.write_text(json.dumps(bam_qc, indent=2))
    log(f"[QC {sid}] cov22={cov22:.2f}x covX={covx:.2f}x x/aut={x_rat:.3f} trim={trim_bp}bp chrX_contam={x_contam_pct}%")
    return chr_dir, prov, bam_qc


def _pileup_one_chr(args: tuple[int, str, str]) -> tuple[int, np.ndarray, np.ndarray]:
    import h5py as _h5
    import pysam as _ps
    ch, bam_path, haproh_h5 = args
    with _h5.File(haproh_h5, "r") as rf:
        pos_r = rf["variants/POS"][:]
        ref_r = decode_allele_arr(rf["variants/REF"][:])
        alt_r = decode_allele_arr(rf["variants/ALT"][:])
    n = pos_r.size
    pos_map = {int(pos_r[i]) - 1: (i, ref_r[i], alt_r[i]) for i in range(n)}
    rc = np.zeros(n, dtype=np.uint16)
    ac = np.zeros(n, dtype=np.uint16)
    with _ps.AlignmentFile(bam_path, "rb") as af:
        for col in af.pileup(str(ch), truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
            info = pos_map.get(col.reference_pos)
            if info is None:
                continue
            idx, rb, ab = info
            r_c = a_c = 0
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b == rb:
                    r_c += 1
                elif b == ab:
                    a_c += 1
            rc[idx] = min(65535, r_c)
            ac[idx] = min(65535, a_c)
    return ch, rc, ac


def get_chrx_grid(panel_dir: Path) -> list[tuple[int, str, str, float]]:
    ref_x = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x, last_p = [], -10_000
    for v in ref_x:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac_v, an_v = v.INFO.get("AC"), v.INFO.get("AN")
        if ac_v is None or an_v is None or an_v == 0:
            continue
        afv = float(ac_v[0] if isinstance(ac_v, (tuple, list)) else ac_v) / float(an_v)
        if 0.05 <= afv <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], afv))
            last_p = int(v.POS)
    ref_x.close()
    return keep_x


def extract_raw_pileups(sid: str, chr_dir: Path, haproh_ref: Path, keep_x: list, pil_npz: Path, workers: int) -> None:
    if pil_npz.exists():
        z = np.load(str(pil_npz))
        if "rc_X" in z.files:
            log(f"[PILEUP {sid}] Reusing {pil_npz.name}")
            return
    pil_npz.parent.mkdir(parents=True, exist_ok=True)
    jobs = [(ch, str(chr_dir / f"chr{ch}.bam"), str(haproh_ref / f"chr{ch}.hdf5")) for ch in AUTOSOMES]
    kw = {}
    with ProcessPoolExecutor(max_workers=min(workers, 12)) as ex:
        for ch, rc, ac in ex.map(_pileup_one_chr, jobs):
            kw[f"rc_{ch}"] = rc
            kw[f"ac_{ch}"] = ac

    nx = len(keep_x)
    x_map = {p - 1: (i, r, a) for i, (p, r, a, _) in enumerate(keep_x)}
    rc_x = np.zeros(nx, dtype=np.uint16)
    ac_x = np.zeros(nx, dtype=np.uint16)
    xbam = chr_dir / "chrX.bam"
    if xbam.exists():
        with pysam.AlignmentFile(str(xbam), "rb") as af:
            for col in af.pileup("X", 2_700_000, 154_930_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                info = x_map.get(col.reference_pos)
                if info is None:
                    continue
                idx, rb, ab = info
                r_c = a_c = 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip:
                        continue
                    b = pr.alignment.query_sequence[pr.query_position].upper()
                    if b == rb:
                        r_c += 1
                    elif b == ab:
                        a_c += 1
                rc_x[idx] = min(65535, r_c)
                ac_x[idx] = min(65535, a_c)
    kw["rc_X"] = rc_x
    kw["ac_X"] = ac_x
    tmp = pil_npz.with_name(pil_npz.name + ".tmp.npz")
    np.savez_compressed(str(tmp), **kw)
    tmp.replace(pil_npz)
    n_aut = sum(int(((kw[f"rc_{c}"] + kw[f"ac_{c}"]) > 0).sum()) for c in AUTOSOMES)
    n_4x = sum(int(((kw[f"rc_{c}"] + kw[f"ac_{c}"]) >= 4).sum()) for c in AUTOSOMES)
    log(f"[PILEUP {sid}] Covered {n_aut:,} aut 1240K (>=4x: {n_4x:,}) + {int(((rc_x+ac_x)>0).sum()):,} chrX sites.")


def call_mt_haplogrep3_and_consensus(
    sid: str, mt_bam: Path, out_dir: Path, bcftools: str, haplogrep3: str, hs37_fa: Path,
) -> dict:
    """NUMT-gap-aware HaploGrep 3 call + base-by-base 16,569-bp consensus array for pairwise MT diff."""
    sdir = out_dir / sid
    sdir.mkdir(parents=True, exist_ok=True)
    done_json = sdir / f"{sid}.mt.json"
    cons_npz = sdir / f"{sid}.mt_cons.npz"
    if done_json.exists() and cons_npz.exists():
        return json.loads(done_json.read_text())

    if not mt_bam.exists():
        res = dict(sample_id=sid, mt_reads=0, mt_mean_depth=0.0, mt_cov_ge2_pct=0.0,
                   hg3_raw_haplogroup="NO_MT_BAM", hg3_raw_quality=0.0,
                   hg3_haplogroup="NO_MT_BAM", hg3_quality=0.0, n_polys=0, mt_polys="",
                   not_found_polys="", remaining_polys="")
        np.savez_compressed(str(cons_npz), base=np.full(16569, ord("N"), dtype=np.uint8), depth=np.zeros(16569, dtype=np.uint16))
        done_json.write_text(json.dumps(res, indent=2))
        return res

    # Per-base consensus + depth (MQ>=20, BQ>=20)
    base_arr = np.full(16569, ord("N"), dtype=np.uint8)
    depth_arr = np.zeros(16569, dtype=np.uint16)
    n_reads = 0
    with pysam.AlignmentFile(str(mt_bam), "rb") as af:
        n_reads = sum(1 for _ in af.fetch("MT"))
        for col in af.pileup("MT", 0, 16569, truncate=True, min_mapping_quality=20, min_base_quality=20, stepper="samtools"):
            pos = col.reference_pos
            if not (0 <= pos < 16569):
                continue
            cnts = {"A": 0, "C": 0, "G": 0, "T": 0}
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b in cnts:
                    cnts[b] += 1
            tot = sum(cnts.values())
            depth_arr[pos] = min(65535, tot)
            if tot >= 2:
                best_b, best_c = max(cnts.items(), key=lambda x: x[1])
                if best_c / tot >= 0.80:
                    base_arr[pos] = ord(best_b)
    np.savez_compressed(str(cons_npz), base=base_arr, depth=depth_arr)

    if n_reads < 20:
        res = dict(sample_id=sid, mt_reads=n_reads, mt_mean_depth=round(float(depth_arr.mean()), 1),
                   mt_cov_ge2_pct=round(float(100.0 * (depth_arr >= 2).mean()), 2),
                   hg3_raw_haplogroup="LOW_READS", hg3_raw_quality=0.0,
                   hg3_haplogroup="LOW_READS", hg3_quality=0.0, n_polys=0, mt_polys="",
                   not_found_polys="", remaining_polys="")
        done_json.write_text(json.dumps(res, indent=2))
        return res

    cov2 = depth_arr >= 2
    mean_dp = float(depth_arr.mean())
    cov2_pct = float(100.0 * cov2.mean())
    ranges, in_r, rs = [], False, 0
    for i in range(16569):
        if cov2[i] and not in_r:
            in_r, rs = True, i + 1
        elif (not cov2[i]) and in_r:
            in_r = False
            ranges.append(f"{rs}-{i}")
    if in_r:
        ranges.append(f"{rs}-16569")
    hsd_range = ";".join(ranges) if ranges else "1-16569"

    vcf_filt = sdir / f"{sid}.MT.vcf.gz"
    p1 = subprocess.Popen(
        [bcftools, "mpileup", "-f", str(hs37_fa), "-r", "MT", "-q", "20", "-Q", "20", "-d", "2000", "-a", "DP,AD", "-Ou", str(mt_bam)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen([bcftools, "call", "--ploidy", "1", "-mv", "-Ou"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p3 = subprocess.Popen([bcftools, "view", "-i", "FMT/DP>=2 && QUAL>=20", "-Oz", "-o", str(vcf_filt)], stdin=p2.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    assert p1.stdout and p2.stdout
    p1.stdout.close(); p2.stdout.close()
    _, err3 = p3.communicate()
    p1.wait(); p2.wait()
    if p3.returncode != 0:
        raise RuntimeError(f"bcftools MT call failed for {sid}: {err3.decode('utf-8','ignore')[-300:]}")
    run_cmd([bcftools, "index", "-f", str(vcf_filt)])

    hg3_raw = sdir / f"{sid}.raw.hg3.txt"
    run_cmd([haplogrep3, "classify", "--in", str(vcf_filt), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg3_raw)])

    def parse_hg3(p: Path) -> dict:
        with p.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        return rows[0] if rows else {}

    raw_r = parse_hg3(hg3_raw)
    polys = [t for t in raw_r.get("Input_Sample", "").strip().split() if t]
    hsd_path = sdir / f"{sid}.numt.hsd"
    with hsd_path.open("w", encoding="utf-8") as f:
        f.write("SampleId\tRange\tHaplogroup\tPolymorphisms\n")
        f.write(f"{sid}\t{hsd_range}\t?\t" + "\t".join(polys) + "\n")
    hg3_numt = sdir / f"{sid}.numt.hg3.txt"
    run_cmd([haplogrep3, "classify", "--in", str(hsd_path), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg3_numt)])
    nr = parse_hg3(hg3_numt)
    res = dict(
        sample_id=sid, mt_reads=n_reads, mt_mean_depth=round(mean_dp, 1), mt_cov_ge2_pct=round(cov2_pct, 2),
        hg3_raw_haplogroup=raw_r.get("Haplogroup", "").strip(),
        hg3_raw_quality=round(float(raw_r.get("Quality", "0") or 0.0), 4),
        hg3_haplogroup=nr.get("Haplogroup", "").strip(),
        hg3_quality=round(float(nr.get("Quality", "0") or 0.0), 4),
        n_polys=len(polys), mt_polys=" ".join(polys),
        not_found_polys=nr.get("Not_Found_Polys", "").strip(),
        remaining_polys=nr.get("Remaining_Polys", "").strip(),
    )
    done_json.write_text(json.dumps(res, indent=2))
    log(f"[MT {sid}] reads={n_reads:,} depth={mean_dp:.1f}x cov>=2x={cov2_pct:.1f}% -> HaploGrep3={res['hg3_haplogroup']} (Q={res['hg3_quality']:.4f})")
    return res


def extract_male_chry_vcf(sid: str, ybam: Path, y_dir: Path, bcftools: str, hs37_fa: Path) -> Path | None:
    """Call haploid chrY variants (non-recombining 2.65-28.8 Mb) for direct male-male Y divergence audit."""
    y_dir.mkdir(parents=True, exist_ok=True)
    out_npz = y_dir / f"{sid}.chrY.npz"
    if out_npz.exists():
        return out_npz
    if not ybam.exists():
        return None
    # Call haploid variants AND covered positions (>=2x) on X-degenerate regions (2.65-28.8 Mb)
    vcf_p = y_dir / f"{sid}.chrY.vcf.gz"
    p1 = subprocess.Popen(
        [bcftools, "mpileup", "-f", str(hs37_fa), "-r", "Y:2650000-28800000", "-q", "30", "-Q", "30", "-d", "200", "-a", "DP,AD", "-Ou", str(ybam)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen([bcftools, "call", "--ploidy", "1", "-mv", "-Ou"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p3 = subprocess.Popen([bcftools, "view", "-v", "snps", "-i", "FMT/DP>=2 && QUAL>=20", "-Oz", "-o", str(vcf_p)], stdin=p2.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    assert p1.stdout and p2.stdout
    p1.stdout.close(); p2.stdout.close()
    _, err3 = p3.communicate()
    p1.wait(); p2.wait()
    if p3.returncode != 0:
        log(f"[Y {sid}] Warning: bcftools Y failed ({err3.decode('utf-8','ignore')[-120:]})")
        return None
    run_cmd([bcftools, "index", "-f", str(vcf_p)])
    pos_l, ref_l, alt_l, dp_l = [], [], [], []
    v = VCF(str(vcf_p))
    for var in v:
        if len(var.REF) == 1 and len(var.ALT) == 1 and len(var.ALT[0]) == 1:
            pos_l.append(int(var.POS))
            ref_l.append(var.REF.upper())
            alt_l.append(var.ALT[0].upper())
            dp_l.append(int(var.format("DP")[0][0]))
    v.close()
    # Save compact coverage mask (100-bp bins or exact variant sites + depth histogram)
    np.savez_compressed(
        str(out_npz),
        pos=np.array(pos_l, dtype=np.int32),
        ref=np.array(ref_l, dtype="U1"),
        alt=np.array(alt_l, dtype="U1"),
        dp=np.array(dp_l, dtype=np.uint16),
    )
    # Also retain compact bam depth on union later? Keep vcf_p (<200 KB!) so we can inspect depth at union positions?
    # Better: store per-base depth at union of called sites? No, Y bam gets deleted; store 10kb depth stats + variant list!
    log(f"[Y {sid}] Called {len(pos_l):,} chrY derived SNPs (DP>=2, QUAL>=20)")
    return out_npz


def impute_one_genome(
    sid: str, sex: str, chr_dir: Path, work_dir: Path,
    glimpse_bin: Path, panel_dir: Path, haproh_ref: Path, keep_x: list, bcftools: str, workers: int,
) -> dict:
    ckpt = work_dir / "checkpoints" / f"{sid}.npz"
    qc_json = work_dir / "checkpoints" / f"{sid}.imp_qc.json"
    if ckpt.exists() and qc_json.exists():
        log(f"[GLIMPSE2 {sid}] Reusing checkpoint {ckpt.name}")
        return json.loads(qc_json.read_text())

    ckpt.parent.mkdir(parents=True, exist_ok=True)
    avx = glimpse_bin / "GLIMPSE2_phase_avx512"
    g_phase = str(avx if avx.exists() else (glimpse_bin / "GLIMPSE2_phase_static"))
    g_ligate = str(glimpse_bin / "GLIMPSE2_ligate_static")
    chunks_dir = panel_dir / "glimpse2_chunks"
    ref_bin_dir = panel_dir / "glimpse2_ref"

    chrs = [str(c) for c in AUTOSOMES] + ["X"]
    ploidy_file = work_dir / f"{sid}_ploidy_chrX.txt"
    ploidy_file.write_text(f"{sid}\t{1 if sex == 'M' else 2}\n")

    chunk_root = work_dir / "glimpse2_tmp" / sid
    lig_dir = work_dir / "ligated_tmp" / sid
    chunk_root.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    jobs = []
    chr_bcfs: dict[str, list[Path]] = {}
    for ch in chrs:
        lig_bcf = lig_dir / f"chr{ch}.bcf"
        if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
            continue
        bam_c = chr_dir / f"chr{ch}.bam"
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
                jobs.append((ch, bam_c, bin_ref, obcf))
        chr_bcfs[ch] = bcfs

    t0 = time.time()
    if jobs:
        log(f"[GLIMPSE2 {sid}] Phasing {len(jobs)} chunks via {Path(g_phase).name} ({workers} workers x --threads 1)...")

        def run_one(job):
            ch, bam_c, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [
                g_phase, "--bam-file", str(bam_c), "--ind-name", sid,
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
                    log(f"  [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

    for ch, bcfs in chr_bcfs.items():
        lig_bcf = lig_dir / f"chr{ch}.bcf"
        ltxt = chunk_root / f"ligate_chr{ch}.txt"
        ltxt.write_text("\n".join(str(p) for p in bcfs) + "\n")
        tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([g_ligate, "--input", str(ltxt), "--output", str(tmp), "--threads", "4"])
        tmp.replace(lig_bcf)
        run_cmd([bcftools, "index", "-f", str(lig_bcf)])
        shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_root, ignore_errors=True)

    out_arrays = {}
    tot_snps = gp99_cnt = gp90_cnt = 0
    chr3_gp99 = 0.0
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            ref_r = decode_allele_arr(rf["variants/REF"][:])
            alt_r = decode_allele_arr(rf["variants/ALT"][:])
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
            r_v, a_v = var.REF.upper(), var.ALT[0].upper()
            g = var.genotypes[0]
            gp = var.format("GP")[0].astype(np.float32)
            if r_v == re and a_v == ae:
                gt_arr[i] = [g[0], g[1]]
                gp_arr[i] = gp[:3]
            elif r_v == ae and a_v == re:
                gt_arr[i] = [1 - g[0] if g[0] >= 0 else -1, 1 - g[1] if g[1] >= 0 else -1]
                gp_arr[i] = gp[:3][::-1]
        vcf.close()
        valid = np.isfinite(gp_arr[:, 0])
        mx = np.where(valid, np.nanmax(np.where(valid[:, None], gp_arr, 0.0), axis=1), 0.0)
        tot_snps += int(valid.sum())
        gp99_cnt += int((mx >= 0.99).sum())
        gp90_cnt += int((mx >= 0.90).sum())
        if ch == 3:
            chr3_gp99 = float((mx >= 0.99).sum() / max(1, int(valid.sum())))
        out_arrays[f"gt_{ch}"] = gt_arr
        out_arrays[f"gp_{ch}"] = gp_arr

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
        sample_id=sid, sex=sex, glimpse_binary=Path(g_phase).name,
        n_1240k_snps=tot_snps, chr3_gp99_frac=round(chr3_gp99, 4),
        aut_gp99_frac=round(gp99_cnt / max(1, tot_snps), 4),
        aut_gp90_frac=round(gp90_cnt / max(1, tot_snps), 4),
        passes_ancibd_chr3_70pct=bool(chr3_gp99 >= 0.70),
        glimpse2_min=round((time.time() - t0) / 60.0, 2),
    )
    qc_json.write_text(json.dumps(imp_qc, indent=2))
    log(f"[GLIMPSE2 {sid}] Done in {imp_qc['glimpse2_min']:.1f} min | aut_GP99={imp_qc['aut_gp99_frac']:.4f} chr3_GP99={imp_qc['chr3_gp99_frac']:.4f}")
    return imp_qc


def check_aadr_concordance(sid: str, non_udg: bool, aadr_ref: dict, pil_npz_path: Path, ckpt_path: Path, haproh_ref: Path) -> dict:
    a_chr, a_bp, a_a1, a_a2, a_tv = aadr_ref["chrom"], aadr_ref["bp"], aadr_ref["a1"], aadr_ref["a2"], aadr_ref["is_tv"]
    a_g = aadr_ref[f"g_{sid}"]
    pil = np.load(str(pil_npz_path))
    ckpt = np.load(str(ckpt_path))
    raw_tv_n = raw_tv_ok = gp_all_n = gp_all_ok = gp_tv_n = gp_tv_ok = 0
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        rc, ac = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
        gp = ckpt[f"gp_{ch}"]
        pos_map = {int(p): i for i, p in enumerate(pos)}
        cm = a_chr == ch
        for bp, r_a1, r_a2, tv, g in zip(a_bp[cm], a_a1[cm], a_a2[cm], a_tv[cm], a_g[cm]):
            if g not in (0, 2):
                continue
            idx = pos_map.get(int(bp))
            if idx is None:
                continue
            hr, ha = ref[idx], alt[idx]
            if r_a1 == hr and r_a2 == ha:
                exp_alt = 0 if g == 2 else 1
            elif r_a1 == ha and r_a2 == hr:
                exp_alt = 1 if g == 2 else 0
            else:
                continue
            r_c, a_c = int(rc[idx]), int(ac[idx])
            if tv and (r_c + a_c) >= 1 and (r_c == 0 or a_c == 0):
                raw_tv_n += 1
                raw_tv_ok += int((1 if a_c > 0 else 0) == exp_alt)
            if np.isfinite(gp[idx, 0]) and (gp[idx, 0] >= 0.99 or gp[idx, 2] >= 0.99):
                imp_alt = 0 if gp[idx, 0] >= 0.99 else 1
                gp_all_n += 1
                gp_all_ok += int(imp_alt == exp_alt)
                if tv:
                    gp_tv_n += 1
                    gp_tv_ok += int(imp_alt == exp_alt)
    res = dict(
        raw_bam_tv_sites=raw_tv_n,
        raw_bam_tv_conc=round(raw_tv_ok / max(1, raw_tv_n), 5),
        gp99_aadr_all_sites=gp_all_n,
        gp99_aadr_all_conc=round(gp_all_ok / max(1, gp_all_n), 5),
        gp99_aadr_tv_sites=gp_tv_n,
        gp99_aadr_tv_conc=round(gp_tv_ok / max(1, gp_tv_n), 5),
    )
    floor = 0.97 if non_udg else 0.985
    if raw_tv_n >= 500 and res["raw_bam_tv_conc"] < floor:
        raise RuntimeError(f"IDENTITY GUARD FAILED for {sid}: raw_bam_tv_conc={res['raw_bam_tv_conc']} (< {floor})")
    log(f"[CONC {sid}] raw_tv={res['raw_bam_tv_conc']:.5f} ({raw_tv_n:,}) | gp99_tv={res['gp99_aadr_tv_conc']:.5f} ({gp_tv_n:,})")
    return res


def build_joint_h5(sample_ids: list[str], work: Path, haproh_ref: Path, panel_dir: Path, keep_x: list) -> Path:
    h5_dir = work / "ancibd_h5"
    h5_dir.mkdir(parents=True, exist_ok=True)
    ckpts = {s: np.load(str(work / "checkpoints" / f"{s}.npz")) for s in sample_ids}

    for ch in AUTOSOMES:
        out_h5 = h5_dir / f"ch{ch}.h5"
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            map_r = rf["variants/MAP"][:]
            ref_r = decode_allele_arr(rf["variants/REF"][:])
            alt_r = decode_allele_arr(rf["variants/ALT"][:])
            af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)
        gt_stack = np.stack([ckpts[s][f"gt_{ch}"] for s in sample_ids], axis=1)
        gp_stack = np.stack([ckpts[s][f"gp_{ch}"] for s in sample_ids], axis=1)
        keep = np.all(np.isfinite(gp_stack[:, :, 0]), axis=1) & (af_r > 0.0) & (af_r < 1.0)
        tmp = out_h5.with_name(out_h5.name + ".tmp.h5")
        with h5py.File(str(tmp), "w") as hf:
            hf.create_dataset("samples", data=np.array(sample_ids, dtype="S64"))
            hf.create_dataset("variants/POS", data=pos_r[keep], compression="gzip")
            hf.create_dataset("variants/MAP", data=map_r[keep].astype(np.float64), compression="gzip")
            hf.create_dataset("variants/AF_ALL", data=af_r[keep], compression="gzip")
            hf.create_dataset("variants/REF", data=ref_r[keep].astype("S4"), compression="gzip")
            hf.create_dataset("variants/ALT", data=alt_r[keep].astype("S4"), compression="gzip")
            hf.create_dataset("calldata/GT", data=gt_stack[keep], compression="gzip")
            hf.create_dataset("calldata/GP", data=gp_stack[keep], compression="gzip")
        tmp.replace(out_h5)

    gm_pos, gm_cm = [], []
    with gzip.open(str(panel_dir / "gmaps" / "chrX.b37.gmap.gz"), "rt") as f:
        f.readline()
        for ln in f:
            p = ln.strip().split()
            if len(p) >= 3:
                gm_pos.append(int(p[0])); gm_cm.append(float(p[2]))
    pos_x = np.array([x[0] for x in keep_x], dtype=np.int32)
    ref_x = np.array([x[1] for x in keep_x], dtype="S4")
    alt_x = np.array([x[2] for x in keep_x], dtype="S4")
    af_x = np.array([x[3] for x in keep_x], dtype=np.float32)
    map_x = np.interp(pos_x.astype(np.float64), np.array(gm_pos, dtype=np.float64), np.array(gm_cm, dtype=np.float64) / 100.0)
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
    log(f"[HDF5] Built joint ancIBD HDF5s ({len(sample_ids)} samples, chr1-22 + chrX)")
    return h5_dir


def run_unphased_gp_cotterman_pair(h5_dir: Path, idx_a: int, idx_b: int, pair_lbl: str) -> tuple[list[dict], dict]:
    tracts = []
    tot_ibd1 = tot_ibd2 = tot_llr = 0.0
    lam01, lam10, lam12, lam21, eps = 0.5, 4.0, 0.2, 6.0, 0.005
    for ch in AUTOSOMES:
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            m_pos = hf["variants/MAP"][:].astype(np.float64) * 100.0
            af = hf["variants/AF_ALL"][:].astype(np.float64)
            gp = hf["calldata/GP"][:].astype(np.float64)
        keep, last_cm = [], -1e9
        for k in range(m_pos.size):
            if 0.05 <= af[k] <= 0.95 and (m_pos[k] - last_cm) >= 0.035:
                keep.append(k)
                last_cm = m_pos[k]
        keep_a = np.array(keep, dtype=np.int64)
        cm, bp, p = m_pos[keep_a], pos[keep_a], af[keep_a]
        q = 1.0 - p
        g1, g2 = gp[keep_a, idx_a, :], gp[keep_a, idx_b, :]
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

        gl1 = np.clip(g1 / np.clip(Pvec, 1e-4, 1.0), 1e-12, 1e6); gl1 /= gl1.sum(axis=1, keepdims=True)
        gl2 = np.clip(g2 / np.clip(Pvec, 1e-4, 1.0), 1e-12, 1e6); gl2 /= gl2.sum(axis=1, keepdims=True)
        J = gl1[:, :, None] * gl2[:, None, :]
        em0 = np.log(np.clip(np.sum(J * L0, axis=(1, 2)), 1e-30, 1.0))
        em1 = np.log(np.clip(np.sum(J * L1, axis=(1, 2)), 1e-30, 1.0))
        em2 = np.log(np.clip(np.sum(J * L2, axis=(1, 2)), 1e-30, 1.0))
        E = np.stack([em0, em1, em2], axis=1)

        alpha = np.zeros((n, 3))
        pi = np.array([0.96, 0.038, 0.002])
        ll_0 = float(em0.sum())
        lp = np.log(pi) + E[0]
        mx = lp.max(); s = np.exp(lp - mx); z = s.sum()
        alpha[0] = s / z; ll_hmm = mx + math.log(z)
        T_list = np.zeros((n - 1, 3, 3))
        for i in range(1, n):
            dm = max(1e-6, min(0.5, (cm[i] - cm[i - 1]) * 0.01))
            t01, t10 = 1.0 - math.exp(-lam01 * dm), 1.0 - math.exp(-lam10 * dm)
            t12, t21 = 1.0 - math.exp(-lam12 * dm), 1.0 - math.exp(-lam21 * dm)
            T = np.array([[1.0 - t01, t01, 1e-10], [t10, max(1e-6, 1.0 - t10 - t12), t12], [1e-10, t21, 1.0 - t21]])
            T /= T.sum(axis=1, keepdims=True)
            T_list[i - 1] = T
            f = alpha[i - 1] @ T
            lp = np.log(np.clip(f, 1e-300, 1.0)) + E[i]
            mx = lp.max(); s = np.exp(lp - mx); z = s.sum()
            alpha[i] = s / z; ll_hmm += mx + math.log(z)
        beta = np.ones((n, 3))
        for i in range(n - 2, -1, -1):
            mx = E[i + 1].max()
            nb = T_list[i] @ (np.exp(E[i + 1] - mx) * beta[i + 1])
            bz = nb.sum()
            if bz > 0:
                beta[i] = nb / bz
        post = alpha * beta; post /= post.sum(axis=1, keepdims=True)
        tot_llr += (ll_hmm - ll_0)
        p_ibd = post[:, 1] + post[:, 2]
        runs, in_r, rs = [], False, 0
        for k in range(n + 1):
            st = (p_ibd[k] >= 0.50) if k < n else False
            if st and not in_r:
                in_r, rs = True, k
            elif (not st) and in_r:
                in_r = False; runs.append((rs, k - 1))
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
            st_lbl = "IBD2" if float(post[rs:re + 1, 2].mean()) >= 0.50 else "IBD1"
            t_llr = float(np.sum(np.maximum(em1[rs:re + 1], em2[rs:re + 1]) - em0[rs:re + 1]))
            if t_llr < 4.0:
                continue
            if st_lbl == "IBD2":
                tot_ibd2 += length
            else:
                tot_ibd1 += length
            tracts.append(dict(
                pair=pair_lbl, engine="unphased_GP_Cotterman", chrom=ch,
                start_bp=int(bp[rs]), end_bp=int(bp[re]),
                start_cm=round(float(cm[rs]), 2), end_cm=round(float(cm[re]), 2),
                len_cm=round(length, 2), n_snps=int(re - rs + 1), snps_per_cm=round((re - rs + 1) / max(length, 1e-6), 1),
                state=st_lbl, mean_post_ibd=round(float(p_ibd[rs:re + 1].mean()), 4), tract_llr=round(t_llr, 2),
            ))
    return tracts, dict(
        uhmm_total_ibd_ge8_cm=round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 8.0), 2),
        uhmm_total_ibd_ge12_cm=round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 12.0), 2),
        uhmm_n_tracts_ge8=sum(1 for t in tracts if t["len_cm"] >= 8.0),
        uhmm_max_tract_cm=round(max((t["len_cm"] for t in tracts), default=0.0), 2),
        uhmm_total_llr=round(tot_llr, 2),
    )


def compute_diploid_gp_roh(sample_ids: list[str], h5_dir: Path) -> tuple[list[dict], list[dict], dict]:
    """Diploid GP-ROH (>= 4 cM contiguous runs of het < 0.02)."""
    sum_rows, seg_rows = [], []
    roh_by_sid: dict[str, dict[int, list[tuple[float, float]]]] = {s: {} for s in sample_ids}
    for s_idx, sid in enumerate(sample_ids):
        lens_all = []
        for ch in AUTOSOMES:
            with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
                cm = hf["variants/MAP"][:].astype(np.float64) * 100.0
                gp = hf["calldata/GP"][:, s_idx, :]
            is_het = (gp[:, 1] >= 0.50)
            nbins = int(math.ceil(cm[-1] / 0.5)) + 1
            b_idx = np.clip((cm / 0.5).astype(np.int32), 0, nbins - 1)
            b_tot = np.bincount(b_idx, minlength=nbins)
            b_het = np.bincount(b_idx, weights=is_het.astype(np.float64), minlength=nbins)
            roh_b = (b_tot >= 20) & ((b_het / np.maximum(b_tot, 1)) < 0.02)
            in_r, rs, runs = False, 0, []
            for k in range(nbins + 1):
                st = bool(roh_b[k]) if k < nbins else False
                if st and not in_r:
                    in_r, rs = True, k
                elif (not st) and in_r:
                    in_r = False; runs.append((rs, k - 1))
            merged = []
            for rs, re in runs:
                if merged and (rs - merged[-1][1]) <= 2:
                    merged[-1] = (merged[-1][0], re)
                else:
                    merged.append((rs, re))
            for rs, re in merged:
                s_cm, e_cm = rs * 0.5, (re + 1) * 0.5
                lcm = e_cm - s_cm
                if lcm >= 4.0:
                    lens_all.append(lcm)
                    roh_by_sid[sid].setdefault(ch, []).append((s_cm, e_cm))
                    seg_rows.append(dict(sample_id=sid, chrom=ch, start_cm=round(s_cm, 1), end_cm=round(e_cm, 1), len_cm=round(lcm, 1)))
        la = np.array(lens_all, dtype=float)
        sum_rows.append(dict(
            sample_id=sid,
            gp_roh_n_ge4=int((la >= 4.0).sum()), gp_roh_sum_ge4_cm=round(float(la[la >= 4.0].sum()), 1),
            gp_roh_n_ge8=int((la >= 8.0).sum()), gp_roh_sum_ge8_cm=round(float(la[la >= 8.0].sum()), 1),
            gp_roh_n_ge12=int((la >= 12.0).sum()), gp_roh_sum_ge12_cm=round(float(la[la >= 12.0].sum()), 1),
            gp_roh_max_cm=round(float(la.max()), 1) if len(la) else 0.0,
        ))
    return sum_rows, seg_rows, roh_by_sid


def _interval_overlap_cm(a_s: float, a_e: float, ivs: list[tuple[float, float]]) -> float:
    if not ivs:
        return 0.0
    clips = sorted((max(a_s, s), min(a_e, e)) for s, e in ivs if min(a_e, e) > max(a_s, s))
    if not clips:
        return 0.0
    merged = [clips[0]]
    for s, e in clips[1:]:
        if s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return sum(e - s for s, e in merged)


def audit_tracts_roh_transitive_and_raw_bam(
    sample_ids: list[str], focal_set: set[str], anc_by_pair: dict,
    h5_dir: Path, pils: dict, haproh_ref: Path, roh_by_sid: dict,
) -> tuple[list[dict], list[dict]]:
    """Audit every >= 8 cM autosomal ancIBD tract across all focal pairs:
      - GP>=0.99 IBS0, raw-BAM R_all/R_tv & >=2x IBS0 inside vs outside tracts
      - Overlap with either individual's GP-ROH (isolating ROH-masked non-ROH IBD length!)
      - Transitive 3-way phased haplotype sharing against every other sample in the cohort
    """
    h5_cache = {}
    for ch in AUTOSOMES:
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
            af = hf["variants/AF_ALL"][:].astype(np.float64)
            gt = hf["calldata/GT"][:]
            gp = hf["calldata/GP"][:]
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            rpos = rf["variants/POS"][:]
        rmap = {int(p): i for i, p in enumerate(rpos)}
        h5_to_pil = np.array([rmap.get(int(p), -1) for p in pos], dtype=np.int64)
        is_tv_h = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        h5_cache[ch] = (pos, ref, alt, af, gt, gp, h5_to_pil, is_tv_h)

    tract_rows, raw_rows = [], []
    for pk, tlist in sorted(anc_by_pair.items()):
        a, b = pk
        if not (a in focal_set and b in focal_set):
            continue
        ia, ib = sample_ids.index(a), sample_ids.index(b)
        plbl = f"{a} x {b}"
        aut_ge8 = [t for t in tlist if t["chrom"] != "X" and t["len_cm"] >= 8.0 and t["snps_per_cm"] >= 220.0]

        in_map: dict[int, list[tuple[int, int]]] = {}
        for t in aut_ge8:
            in_map.setdefault(int(t["chrom"]), []).append((int(t["start_bp"]), int(t["end_bp"])))

        acc = {k: dict(n_all=0, mis_all=0.0, exp_all=0.0, n_tv=0, mis_tv=0.0, exp_tv=0.0, n_2x=0, ibs0_2x=0, n_2x_tv=0, ibs0_2x_tv=0)
               for k in ("INSIDE_GE8", "OUTSIDE")}
        for ch in AUTOSOMES:
            pos, ref, alt, af, gt, gp, h5_to_pil, is_tv_h = h5_cache[ch]
            valid_pil = (h5_to_pil >= 0) & (af >= 0.05) & (af <= 0.95)
            idx_h = np.flatnonzero(valid_pil)
            idx_p = h5_to_pil[idx_h]
            rc1, ac1 = pils[a][f"rc_{ch}"][idx_p].astype(np.int32), pils[a][f"ac_{ch}"][idx_p].astype(np.int32)
            rc2, ac2 = pils[b][f"rc_{ch}"][idx_p].astype(np.int32), pils[b][f"ac_{ch}"][idx_p].astype(np.int32)
            both = ((rc1 + ac1) > 0) & ((rc2 + ac2) > 0)
            if not both.any():
                continue
            bp_b, af_b, tv_b = pos[idx_h[both]], af[idx_h[both]], is_tv_h[idx_h[both]]
            r1, a1_, r2, a2_ = rc1[both], ac1[both], rc2[both], ac2[both]
            x1 = a1_ / (r1 + a1_); x2 = a2_ / (r2 + a2_)
            d = x1 + x2 - 2.0 * x1 * x2; h = 2.0 * af_b * (1.0 - af_b)
            in_m = np.zeros(len(bp_b), dtype=bool)
            for sbp, ebp in in_map.get(ch, []):
                in_m |= (bp_b >= sbp) & (bp_b <= ebp)
            for rk, rmask in (("INSIDE_GE8", in_m), ("OUTSIDE", ~in_m)):
                if not rmask.any():
                    continue
                ad = acc[rk]
                ad["n_all"] += int(rmask.sum()); ad["mis_all"] += float(d[rmask].sum()); ad["exp_all"] += float(h[rmask].sum())
                tm = rmask & tv_b
                ad["n_tv"] += int(tm.sum()); ad["mis_tv"] += float(d[tm].sum()); ad["exp_tv"] += float(h[tm].sum())
                m2 = rmask & ((r1 + a1_) >= 2) & ((r2 + a2_) >= 2)
                if m2.any():
                    opp = ((r1[m2] >= 2) & (a1_[m2] == 0) & (a2_[m2] >= 2) & (r2[m2] == 0)) | ((a1_[m2] >= 2) & (r1[m2] == 0) & (r2[m2] >= 2) & (a2_[m2] == 0))
                    ad["n_2x"] += int(m2.sum()); ad["ibs0_2x"] += int(opp.sum())
                    m2t = m2 & tv_b
                    if m2t.any():
                        oppt = ((r1[m2t] >= 2) & (a1_[m2t] == 0) & (a2_[m2t] >= 2) & (r2[m2t] == 0)) | ((a1_[m2t] >= 2) & (r1[m2t] == 0) & (r2[m2t] >= 2) & (a2_[m2t] == 0))
                        ad["n_2x_tv"] += int(m2t.sum()); ad["ibs0_2x_tv"] += int(oppt.sum())

        for rk in ("INSIDE_GE8", "OUTSIDE"):
            ad = acc[rk]
            raw_rows.append(dict(
                pair=plbl, region=rk,
                n_all=ad["n_all"], raw_R_all=round(ad["mis_all"] / max(1e-6, ad["exp_all"]), 4),
                n_tv=ad["n_tv"], raw_R_tv=round(ad["mis_tv"] / max(1e-6, ad["exp_tv"]), 4),
                n_2x=ad["n_2x"], ibs0_2x=ad["ibs0_2x"], raw_ibs0_2x_pct=round(100.0 * ad["ibs0_2x"] / max(1, ad["n_2x"]), 3),
                n_2x_tv=ad["n_2x_tv"], ibs0_2x_tv=ad["ibs0_2x_tv"], raw_ibs0_2x_tv_pct=round(100.0 * ad["ibs0_2x_tv"] / max(1, ad["n_2x_tv"]), 3),
            ))

        for t in aut_ge8:
            ch = int(t["chrom"])
            sbp, ebp = int(t["start_bp"]), int(t["end_bp"])
            s_cm, e_cm, l_cm = float(t["start_cm"]), float(t["end_cm"]), float(t["len_cm"])
            pos, ref, alt, af, gt, gp, h5_to_pil, is_tv_h = h5_cache[ch]
            tm = (pos >= sbp) & (pos <= ebp)
            gp_a, gp_b = gp[tm, ia, :], gp[tm, ib, :]
            gt_a, gt_b = gt[tm, ia, :], gt[tm, ib, :]

            hom_a = (gp_a[:, 0] >= 0.99) | (gp_a[:, 2] >= 0.99)
            hom_b = (gp_b[:, 0] >= 0.99) | (gp_b[:, 2] >= 0.99)
            both_h = hom_a & hom_b
            oh_cnt = int(((gp_a[both_h, 0] >= 0.99) & (gp_b[both_h, 2] >= 0.99)).sum() + ((gp_a[both_h, 2] >= 0.99) & (gp_b[both_h, 0] >= 0.99)).sum())

            hi = (np.max(gp_a, axis=1) >= 0.90) & (np.max(gp_b, axis=1) >= 0.90)
            best_pair, best_id = (0, 0), -1.0
            for ha in (0, 1):
                for hb in (0, 1):
                    idm = float((gt_a[hi, ha] == gt_b[hi, hb]).mean()) if hi.any() else 0.0
                    if idm > best_id:
                        best_id, best_pair = idm, (ha, hb)
            ha, hb = best_pair
            opp_id = float((gt_a[hi, 1 - ha] == gt_b[hi, 1 - hb]).mean()) if hi.any() else 0.0
            sh_mask = hi & (gt_a[:, ha] == gt_b[:, hb])

            # ROH overlap with A, B, and union(A, B)
            roh_a_cm = _interval_overlap_cm(s_cm, e_cm, roh_by_sid.get(a, {}).get(ch, []))
            roh_b_cm = _interval_overlap_cm(s_cm, e_cm, roh_by_sid.get(b, {}).get(ch, []))
            roh_either_cm = _interval_overlap_cm(s_cm, e_cm, roh_by_sid.get(a, {}).get(ch, []) + roh_by_sid.get(b, {}).get(ch, []))
            non_roh_cm = max(0.0, l_cm - roh_either_cm)

            # Transitive check against ALL other samples
            trans_notes = []
            for other in sample_ids:
                if other in (a, b):
                    continue
                io = sample_ids.index(other)
                gt_o, gp_o = gt[tm, io, :], gp[tm, io, :]
                hio = sh_mask & (np.max(gp_o, axis=1) >= 0.90)
                if hio.sum() >= 50:
                    m_same = max(float((gt_o[hio, 0] == gt_a[hio, ha]).mean()), float((gt_o[hio, 1] == gt_a[hio, ha]).mean()))
                    if m_same >= 0.93:
                        trans_notes.append(f"{other}:{m_same:.3f}")

            # Per-tract raw-BAM R_all / R_tv / >=2x IBS0
            idx_h = np.flatnonzero(tm & (h5_to_pil >= 0) & (af >= 0.05) & (af <= 0.95))
            idx_p = h5_to_pil[idx_h]
            rc1, ac1 = pils[a][f"rc_{ch}"][idx_p].astype(np.int32), pils[a][f"ac_{ch}"][idx_p].astype(np.int32)
            rc2, ac2 = pils[b][f"rc_{ch}"][idx_p].astype(np.int32), pils[b][f"ac_{ch}"][idx_p].astype(np.int32)
            bm = ((rc1 + ac1) > 0) & ((rc2 + ac2) > 0)
            r_raw_all = r_raw_tv = float("nan")
            t_n2x = t_ibs0 = 0
            if bm.any():
                x1 = ac1[bm] / (rc1[bm] + ac1[bm]); x2 = ac2[bm] / (rc2[bm] + ac2[bm])
                d_v = x1 + x2 - 2.0 * x1 * x2; h_v = 2.0 * af[idx_h[bm]] * (1.0 - af[idx_h[bm]])
                tv_v = is_tv_h[idx_h[bm]]
                r_raw_all = round(float(d_v.sum() / max(1e-6, h_v.sum())), 4)
                if tv_v.any():
                    r_raw_tv = round(float(d_v[tv_v].sum() / max(1e-6, h_v[tv_v].sum())), 4)
                m2 = ((rc1[bm] + ac1[bm]) >= 2) & ((rc2[bm] + ac2[bm]) >= 2)
                if m2.any():
                    r1m, a1m, r2m, a2m = rc1[bm][m2], ac1[bm][m2], rc2[bm][m2], ac2[bm][m2]
                    t_n2x = int(m2.sum())
                    t_ibs0 = int((((r1m >= 2) & (a1m == 0) & (a2m >= 2) & (r2m == 0)) | ((a1m >= 2) & (r1m == 0) & (r2m >= 2) & (a2m == 0))).sum())

            tract_rows.append(dict(
                pair=plbl, chrom=ch, start_cm=s_cm, end_cm=e_cm, len_cm=l_cm,
                n_snps=t["n_snps"], snps_per_cm=t["snps_per_cm"], state=t["state"],
                roh_a_cm=round(roh_a_cm, 2), roh_b_cm=round(roh_b_cm, 2),
                roh_either_cm=round(roh_either_cm, 2), non_roh_cm=round(non_roh_cm, 2),
                gp99_both_hom=int(both_h.sum()), gp99_oh=oh_cnt, gp99_oh_pct=round(100.0 * oh_cnt / max(1, int(both_h.sum())), 3),
                raw_R_all=r_raw_all, raw_R_tv=r_raw_tv, raw_2x_n=t_n2x, raw_2x_ibs0=t_ibs0,
                best_hap_pair=f"{ha}-{hb}", best_hap_id=round(best_id, 4), opp_hap_id=round(opp_id, 4),
                transitive_sharing=";".join(trans_notes) if trans_notes else "none",
            ))
    return tract_rows, raw_rows


def audit_hemizygous_chrx_raw(male_ids: list[str], pils: dict, keep_x: list, panel_dir: Path) -> tuple[list[dict], list[dict]]:
    gm_pos, gm_cm = [], []
    with gzip.open(str(panel_dir / "gmaps" / "chrX.b37.gmap.gz"), "rt") as f:
        f.readline()
        for ln in f:
            p = ln.strip().split()
            if len(p) >= 3:
                gm_pos.append(int(p[0])); gm_cm.append(float(p[2]))
    pos_x = np.array([x[0] for x in keep_x], dtype=np.float64)
    af_x = np.array([x[3] for x in keep_x], dtype=np.float64)
    tv_x = np.array([(x[1] + x[2]) not in ("AG", "GA", "CT", "TC") for x in keep_x], dtype=bool)
    cm_x = np.interp(pos_x, np.array(gm_pos, dtype=np.float64), np.array(gm_cm, dtype=np.float64))

    rows, win_rows = [], []
    for i in range(len(male_ids)):
        for j in range(i + 1, len(male_ids)):
            a, b = male_ids[i], male_ids[j]
            r1, a1_ = pils[a]["rc_X"].astype(np.int32), pils[a]["ac_X"].astype(np.int32)
            r2, a2_ = pils[b]["rc_X"].astype(np.int32), pils[b]["ac_X"].astype(np.int32)
            ok = ((r1 + a1_) > 0) & ((r2 + a2_) > 0)
            n_all = int(ok.sum())
            if n_all < 20:
                continue
            x1 = a1_[ok] / (r1[ok] + a1_[ok]); x2 = a2_[ok] / (r2[ok] + a2_[ok])
            d = x1 + x2 - 2.0 * x1 * x2; h = 2.0 * af_x[ok] * (1.0 - af_x[ok])
            tv_o, cm_o = tv_x[ok], cm_x[ok]
            best_win_r, best_win_loc = 1.0, "none"
            ws = float(cm_o[0])
            while ws + 12.0 <= float(cm_o[-1]) + 1.0:
                wm = (cm_o >= ws) & (cm_o <= ws + 12.0)
                if wm.sum() >= 15:
                    rw = float(d[wm].sum() / max(1e-6, h[wm].sum()))
                    if rw < best_win_r:
                        best_win_r, best_win_loc = rw, f"X:{ws:.1f}-{ws+12.0:.1f}cM(n={int(wm.sum())})"
                ws += 4.0
            run_s, max_run, max_loc = None, 0.0, "none"
            ws = float(cm_o[0])
            while ws + 10.0 <= float(cm_o[-1]) + 1.0:
                wm = (cm_o >= ws) & (cm_o <= ws + 10.0)
                wmt = wm & tv_o
                rw = float(d[wm].sum() / max(1e-6, h[wm].sum())) if wm.sum() >= 12 else 1.0
                rwt = float(d[wmt].sum() / max(1e-6, h[wmt].sum())) if wmt.sum() >= 5 else float("nan")
                win_rows.append(dict(
                    pair=f"{a} x {b}", start_cm=round(ws, 1), end_cm=round(ws + 10.0, 1),
                    n_all=int(wm.sum()), chrX_R_all=round(rw, 4),
                    n_tv=int(wmt.sum()), chrX_R_tv=round(rwt, 4) if np.isfinite(rwt) else "NA",
                ))
                if wm.sum() >= 12 and rw < 0.35:
                    if run_s is None:
                        run_s = ws
                    if (ws + 10.0 - run_s) > max_run:
                        max_run, max_loc = ws + 10.0 - run_s, f"X:{run_s:.1f}-{ws+10.0:.1f}cM"
                else:
                    run_s = None
                ws += 10.0
            rows.append(dict(
                pair=f"{a} x {b}", n_chrX_all=n_all, n_chrX_tv=int(tv_o.sum()),
                chrX_p0_all=round(float(d.mean()), 4),
                chrX_R_all=round(float(d.sum() / max(1e-6, h.sum())), 4),
                chrX_R_tv=round(float(d[tv_o].sum() / max(1e-6, h[tv_o].sum())), 4) if tv_o.any() else float("nan"),
                min_12cm_R=round(best_win_r, 4), min_12cm_loc=best_win_loc,
                max_lowR_run_cm=round(max_run, 1), max_lowR_run_loc=max_loc,
            ))
    return rows, win_rows


def audit_pairwise_mt_and_y(sids: list[str], male_ids: list[str], mt_dir: Path, y_dir: Path) -> tuple[list[dict], list[dict]]:
    """Direct base-by-base MT consensus comparison + pairwise chrY derived-SNP overlap."""
    mt_rows = []
    cons = {}
    for s in sids:
        p = mt_dir / s / f"{s}.mt_cons.npz"
        if p.exists():
            z = np.load(str(p))
            cons[s] = (z["base"], z["depth"])
    for i in range(len(sids)):
        for j in range(i + 1, len(sids)):
            a, b = sids[i], sids[j]
            if a not in cons or b not in cons:
                continue
            ba, da = cons[a]; bb, db = cons[b]
            ok = (ba != ord("N")) & (bb != ord("N")) & (da >= 3) & (db >= 3)
            n_ok = int(ok.sum())
            diffs = np.flatnonzero(ok & (ba != bb))
            # Filter out poly-C hypervariable artifact regions (303-315, 515-524, 16182-16194)
            clean_diffs = [int(p + 1) for p in diffs if not ((302 <= p <= 314) or (514 <= p <= 523) or (16181 <= p <= 16193))]
            diff_strs = [f"{p}:{chr(ba[p-1])}->{chr(bb[p-1])}" for p in clean_diffs[:25]]
            mt_rows.append(dict(
                pair=f"{a} x {b}", mt_shared_ge3x_bp=n_ok,
                mt_raw_diffs=int(len(diffs)), mt_clean_diffs=len(clean_diffs),
                mt_clean_diff_list=" ".join(diff_strs) if diff_strs else "IDENTICAL",
            ))

    y_rows = []
    ys = {}
    for s in male_ids:
        p = y_dir / f"{s}.chrY.npz"
        if p.exists():
            z = np.load(str(p))
            ys[s] = {int(pos): (str(r), str(a)) for pos, r, a in zip(z["pos"], z["ref"], z["alt"])}
    for i in range(len(male_ids)):
        for j in range(i + 1, len(male_ids)):
            a, b = male_ids[i], male_ids[j]
            if a not in ys or b not in ys:
                continue
            sa, sb = set(ys[a].keys()), set(ys[b].keys())
            inter = sa & sb
            same_alt = sum(1 for p in inter if ys[a][p][1] == ys[b][p][1])
            y_rows.append(dict(
                pair=f"{a} x {b}", y_snps_a=len(sa), y_snps_b=len(sb),
                y_shared_derived=same_alt, y_unique_a=len(sa - sb), y_unique_b=len(sb - sa),
                jaccard=round(same_alt / max(1, len(sa | sb)), 4),
            ))
    return mt_rows, y_rows


def run_lead2_direct_diploid_wgs_audit(
    sids: list[str], pils: dict, haproh_ref: Path, anc_by_pair: dict,
) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    """IMPUTATION-FREE direct diploid WGS analysis on raw MQ>=30/BQ>=30 allele counts (Lead 2).
    Computes exact binomial diploid GT & GQ (err=0.002), KING-robust phi, genome-wide & 10 cM
    windowed diploid IBS0 (all-SNP and pure TV), per-candidate-window diploid IBS0, raw-read
    diploid GL-Cotterman uHMM (ZERO GLIMPSE2), and direct diploid WGS ROH!
    """
    err = 0.002
    log_e = math.log(err)
    log_1e = math.log(1.0 - err)
    log_half = math.log(0.5)

    def call_diploid_gt_gq(rc: np.ndarray, ac: np.ndarray):
        r = rc.astype(np.float64); a = ac.astype(np.float64)
        dp = r + a
        ll0 = r * log_1e + a * log_e
        ll1 = (r + a) * log_half
        ll2 = r * log_e + a * log_1e
        L = np.stack([ll0, ll1, ll2], axis=1)
        order = np.argsort(L, axis=1)
        best = order[:, 2]
        second = order[:, 1]
        idx_ar = np.arange(len(r))
        gq = 10.0 * (L[idx_ar, best] - L[idx_ar, second]) / math.log(10.0)
        # Normalized GLs for uHMM
        mx = L[idx_ar, best][:, None]
        gl = np.exp(np.clip(L - mx, -50.0, 0.0))
        gl /= gl.sum(axis=1, keepdims=True)
        return best.astype(np.int8), gq.astype(np.float32), dp.astype(np.int32), gl

    # Preload haproh chr coordinates & TV flags + direct diploid calls
    chr_data = {}
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos = rf["variants/POS"][:]
            cm = rf["variants/MAP"][:].astype(np.float64) * 100.0
            ref = decode_allele_arr(rf["variants/REF"][:])
            alt = decode_allele_arr(rf["variants/ALT"][:])
            af = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float64)
        tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        calls = {}
        for s in sids:
            calls[s] = call_diploid_gt_gq(pils[s][f"rc_{ch}"], pils[s][f"ac_{ch}"])
        chr_data[ch] = (pos, cm, af, tv, calls)

    # 1. Direct diploid WGS ROH (0.5 cM bins, symmetric DP>=6 ML calling, ZERO GQ het-bias)
    dir_roh_rows = []
    for s in sids:
        lens_all = []
        n_called6 = n_het6 = n_called6_tv = n_het6_tv = 0
        n_called8 = n_het8 = 0
        for ch in AUTOSOMES:
            pos, cm, af, tv, calls = chr_data[ch]
            gt, gq, dp, _ = calls[s]
            ok = (dp >= 6)
            ok_t = ok & tv
            ok8 = (dp >= 8)
            n_called6 += int(ok.sum()); n_het6 += int((ok & (gt == 1)).sum())
            n_called6_tv += int(ok_t.sum()); n_het6_tv += int((ok_t & (gt == 1)).sum())
            n_called8 += int(ok8.sum()); n_het8 += int((ok8 & (gt == 1)).sum())
            if ok.sum() < 200:
                continue
            nbins = int(math.ceil(cm[-1] / 0.5)) + 1
            b_idx = np.clip((cm[ok] / 0.5).astype(np.int32), 0, nbins - 1)
            b_tot = np.bincount(b_idx, minlength=nbins)
            b_het = np.bincount(b_idx, weights=(gt[ok] == 1).astype(np.float64), minlength=nbins)
            roh_b = (b_tot >= 15) & ((b_het / np.maximum(b_tot, 1)) < 0.025)
            in_r, rs, runs = False, 0, []
            for k in range(nbins + 1):
                st = bool(roh_b[k]) if k < nbins else False
                if st and not in_r:
                    in_r, rs = True, k
                elif (not st) and in_r:
                    in_r = False; runs.append((rs, k - 1))
            merged = []
            for rs, re in runs:
                if merged and (rs - merged[-1][1]) <= 2:
                    merged[-1] = (merged[-1][0], re)
                else:
                    merged.append((rs, re))
            for rs, re in merged:
                lcm = (re + 1 - rs) * 0.5
                if lcm >= 4.0:
                    lens_all.append(lcm)
        la = np.array(lens_all, dtype=float)
        dir_roh_rows.append(dict(
            sample_id=s, n_sites_dp6=n_called6, het_rate_dp6_all=round(n_het6 / max(1, n_called6), 5),
            n_sites_dp6_tv=n_called6_tv, het_rate_dp6_tv=round(n_het6_tv / max(1, n_called6_tv), 5),
            n_sites_dp8=n_called8, het_rate_dp8_all=round(n_het8 / max(1, n_called8), 5),
            direct_roh_n_ge4=int((la >= 4.0).sum()), direct_roh_sum_ge4_cm=round(float(la[la >= 4.0].sum()), 1),
            direct_roh_n_ge8=int((la >= 8.0).sum()), direct_roh_sum_ge8_cm=round(float(la[la >= 8.0].sum()), 1),
            direct_roh_n_ge12=int((la >= 12.0).sum()), direct_roh_sum_ge12_cm=round(float(la[la >= 12.0].sum()), 1),
            direct_roh_max_cm=round(float(la.max()), 1) if len(la) else 0.0,
        ))

    # 2. Pairwise unbiased symmetric-DP KING-robust & diploid IBS0 (DP>=6/8/10/12, ZERO GQ het-bias!)
    # Includes genome-wide plus KK1 x NEO281 pooled inside/outside ancIBD>=8 and >=12 cM strata.
    pk_kn = tuple(sorted(("KK1", "NEO281")))
    kn_tracts_ge8 = [
        t for t in anc_by_pair.get(pk_kn, [])
        if t["chrom"] != "X" and float(t["len_cm"]) >= 8.0 and float(t["snps_per_cm"]) >= 220.0
    ]
    kn_tracts_ge12 = [t for t in kn_tracts_ge8 if float(t["len_cm"]) >= 12.0]

    def _king_row(a: str, b: str, region: str, min_dp: int, tv_only: bool, tract_filter=None, invert_filter: bool = False):
        n_tot = n_11 = n_02 = n_het_a = n_het_b = n_ibs2 = 0
        for ch in AUTOSOMES:
            pos, cm, af, tv, calls = chr_data[ch]
            ga, _, dpa, _ = calls[a]; gb, _, dpb, _ = calls[b]
            m = (dpa >= min_dp) & (dpb >= min_dp)
            if tv_only:
                m &= tv
            if tract_filter is not None:
                in_tr = np.zeros(len(cm), dtype=bool)
                for t in tract_filter:
                    if int(t["chrom"]) == ch:
                        in_tr |= (cm >= float(t["start_cm"])) & (cm <= float(t["end_cm"]))
                m &= (~in_tr) if invert_filter else in_tr
            if not m.any():
                continue
            x, y = ga[m], gb[m]
            n_tot += int(m.sum())
            n_11 += int(((x == 1) & (y == 1)).sum())
            n_02 += int((((x == 0) & (y == 2)) | ((x == 2) & (y == 0))).sum())
            n_het_a += int((x == 1).sum())
            n_het_b += int((y == 1).sum())
            n_ibs2 += int((x == y).sum())
        denom = n_het_a + n_het_b
        phi_king = (n_11 - 2.0 * n_02) / max(1.0, denom)
        mhet = max(1, min(n_het_a, n_het_b))
        phi_king_within = (n_11 - 2.0 * n_02) / (2.0 * mhet) + 0.5 - 0.25 * (n_het_a + n_het_b) / mhet
        return dict(
            pair=f"{a} x {b}", region=region, min_dp=min_dp, min_gq=0,
            markers=("TV" if tv_only else "ALL"),
            n_sites=n_tot, n_het_a=n_het_a, n_het_b=n_het_b,
            het_a_pct=round(100.0 * n_het_a / max(1, n_tot), 2),
            het_b_pct=round(100.0 * n_het_b / max(1, n_tot), 2),
            n_AaAa=n_11, n_IBS0=n_02,
            ibs0_pct=round(100.0 * n_02 / max(1, n_tot), 4),
            ibs2_pct=round(100.0 * n_ibs2 / max(1, n_tot), 3),
            phi_king_robust=round(phi_king, 5),
            phi_king_homog=round(phi_king_within, 5),
        )

    king_rows = []
    for i in range(len(sids)):
        for j in range(i + 1, len(sids)):
            a, b = sids[i], sids[j]
            dps = (6, 8, 10, 12) if {a, b} == {"KK1", "NEO281"} else (6, 8)
            for min_dp in dps:
                for tv_only in (False, True):
                    row = _king_row(a, b, "GENOME_WIDE", min_dp, tv_only)
                    if row["n_sites"] >= 100 or {a, b} == {"KK1", "NEO281"}:
                        king_rows.append(row)
    if "KK1" in sids and "NEO281" in sids:
        for min_dp in (6, 8):
            for tv_only in (False, True):
                king_rows.append(_king_row("KK1", "NEO281", "POOLED_ancIBD_GE8", min_dp, tv_only, kn_tracts_ge8, False))
                king_rows.append(_king_row("KK1", "NEO281", "POOLED_ancIBD_GE12", min_dp, tv_only, kn_tracts_ge12, False))
                king_rows.append(_king_row("KK1", "NEO281", "OUTSIDE_ancIBD_GE8", min_dp, tv_only, kn_tracts_ge8, True))

    # 3. Direct diploid 10 cM window scan & candidate-tract audit for KK1 x NEO281 (unbiased symmetric DP>=6)
    win_rows = []
    if "KK1" in sids and "NEO281" in sids:
        cand_wins = [
            ("S64_chr4_full", 4, 48.0, 213.0),
            ("S64_chr4_peak", 4, 48.0, 60.4),
            ("S64_chr18_full", 18, 0.6, 92.2),
            ("S64_chr18_peak", 18, 70.0, 90.0),
            ("S64_chr16_peak", 16, 0.0, 34.4),
            ("S64_chr12_peak", 12, 95.8, 118.6),
            ("DIAG_chr7_peak", 7, 180.0, 190.0),
            ("DIAG_chr11_peak", 11, 30.0, 40.0),
        ]
        for idx_t, t in enumerate(kn_tracts_ge8, 1):
            cand_wins.append((f"ancIBD_t{idx_t}_chr{t['chrom']}", int(t["chrom"]), float(t["start_cm"]), float(t["end_cm"])))
        for ch in AUTOSOMES:
            pos, cm, af, tv, calls = chr_data[ch]
            max_cm = float(cm[-1])
            for st in np.arange(0.0, max_cm, 10.0):
                cand_wins.append((f"WIN10_chr{ch}_{int(st)}", ch, float(st), float(st + 10.0)))

        for label, ch, s_cm, e_cm in cand_wins:
            pos, cm, af, tv, calls = chr_data[ch]
            ga, _, dpa, _ = calls["KK1"]; gb, _, dpb, _ = calls["NEO281"]
            wm = (cm >= s_cm) & (cm <= e_cm) & (dpa >= 6) & (dpb >= 6)
            wmt = wm & tv
            n_a = int(wm.sum()); n_t = int(wmt.sum())
            if n_a < 100:
                continue
            xa, ya = ga[wm], gb[wm]
            ibs0_a = int((((xa == 0) & (ya == 2)) | ((xa == 2) & (ya == 0))).sum())
            ibs0_a_pct = 100.0 * ibs0_a / max(1, n_a)
            xt, yt = ga[wmt], gb[wmt]
            ibs0_t = int((((xt == 0) & (yt == 2)) | ((xt == 2) & (yt == 0))).sum())
            ibs0_t_pct = 100.0 * ibs0_t / max(1, n_t)
            n11_a = int(((xa == 1) & (ya == 1)).sum())
            phi_w = (n11_a - 2.0 * ibs0_a) / max(1.0, int((xa == 1).sum()) + int((ya == 1).sum()))
            if (not label.startswith("WIN10_")) or ibs0_a_pct < 1.0 or phi_w > 0.15:
                win_rows.append(dict(
                    label=label, chrom=ch, start_cm=round(s_cm, 1), end_cm=round(e_cm, 1),
                    n_dp6_all=n_a, ibs0_all=ibs0_a, ibs0_all_pct=round(ibs0_a_pct, 4),
                    n_dp6_tv=n_t, ibs0_tv=ibs0_t, ibs0_tv_pct=round(ibs0_t_pct, 4),
                    het_kk1_pct=round(100.0 * float((xa == 1).mean()), 2),
                    het_neo281_pct=round(100.0 * float((ya == 1).mean()), 2),
                    phi_king_win=round(phi_w, 4),
                ))

    # 4. IMPUTATION-FREE raw-read diploid GL-Cotterman uHMM for KK1 x NEO281 (ZERO GLIMPSE2!)
    raw_gl_tracts = []
    if "KK1" in sids and "NEO281" in sids:
        lam01, lam10, lam12, lam21, eps = 0.5, 4.0, 0.2, 6.0, 0.005
        for ch in AUTOSOMES:
            pos, cm, af, tv, calls = chr_data[ch]
            _, _, dpa, gla = calls["KK1"]; _, _, dpb, glb = calls["NEO281"]
            keep, last_cm = [], -1e9
            for k in range(len(cm)):
                if 0.05 <= af[k] <= 0.95 and dpa[k] >= 2 and dpb[k] >= 2 and (cm[k] - last_cm) >= 0.035:
                    keep.append(k)
                    last_cm = cm[k]
            if len(keep) < 50:
                continue
            ka = np.array(keep, dtype=np.int64)
            c_m, b_p, p = cm[ka], pos[ka], af[ka]
            q = 1.0 - p
            n = len(ka)
            P0, P1, P2 = q * q, 2.0 * p * q, p * p
            Pvec = np.stack([P0, P1, P2], axis=1)
            L0 = Pvec[:, :, None] * Pvec[:, None, :]
            L1 = np.zeros((n, 3, 3))
            L1[:, 0, 0] = q ** 3; L1[:, 0, 1] = L1[:, 1, 0] = p * q * q; L1[:, 1, 1] = p * q
            L1[:, 1, 2] = L1[:, 2, 1] = p * p * q; L1[:, 2, 2] = p ** 3
            L2 = np.zeros((n, 3, 3)); L2[:, 0, 0], L2[:, 1, 1], L2[:, 2, 2] = P0, P1, P2
            L1 = (1.0 - eps) * L1 + eps * L0; L2 = (1.0 - eps) * L2 + eps * L0
            J = gla[ka, :, None] * glb[ka, None, :]
            em0 = np.log(np.clip(np.sum(J * L0, axis=(1, 2)), 1e-30, 1.0))
            em1 = np.log(np.clip(np.sum(J * L1, axis=(1, 2)), 1e-30, 1.0))
            em2 = np.log(np.clip(np.sum(J * L2, axis=(1, 2)), 1e-30, 1.0))
            E = np.stack([em0, em1, em2], axis=1)
            alpha = np.zeros((n, 3))
            lp = np.log(np.array([0.96, 0.038, 0.002])) + E[0]
            mx = lp.max(); s = np.exp(lp - mx); alpha[0] = s / s.sum()
            T_list = np.zeros((n - 1, 3, 3))
            for i in range(1, n):
                dm = max(1e-6, min(0.5, (c_m[i] - c_m[i - 1]) * 0.01))
                t01, t10 = 1.0 - math.exp(-lam01 * dm), 1.0 - math.exp(-lam10 * dm)
                t12, t21 = 1.0 - math.exp(-lam12 * dm), 1.0 - math.exp(-lam21 * dm)
                T = np.array([[1.0 - t01, t01, 1e-10], [t10, max(1e-6, 1.0 - t10 - t12), t12], [1e-10, t21, 1.0 - t21]])
                T /= T.sum(axis=1, keepdims=True)
                T_list[i - 1] = T
                f = alpha[i - 1] @ T
                lp = np.log(np.clip(f, 1e-300, 1.0)) + E[i]
                mx = lp.max(); s = np.exp(lp - mx); alpha[i] = s / s.sum()
            beta = np.ones((n, 3))
            for i in range(n - 2, -1, -1):
                mx = E[i + 1].max()
                nb = T_list[i] @ (np.exp(E[i + 1] - mx) * beta[i + 1])
                if nb.sum() > 0:
                    beta[i] = nb / nb.sum()
            post = alpha * beta; post /= post.sum(axis=1, keepdims=True)
            p_ibd = post[:, 1] + post[:, 2]
            runs, in_r, rs = [], False, 0
            for k in range(n + 1):
                st = (p_ibd[k] >= 0.50) if k < n else False
                if st and not in_r:
                    in_r, rs = True, k
                elif (not st) and in_r:
                    in_r = False; runs.append((rs, k - 1))
            merged = []
            for rs, re in runs:
                if merged and (c_m[rs] - c_m[merged[-1][1]]) <= 1.5:
                    merged[-1] = (merged[-1][0], re)
                else:
                    merged.append((rs, re))
            for rs, re in merged:
                length = float(c_m[re] - c_m[rs])
                if length < 6.0:
                    continue
                t_llr = float(np.sum(np.maximum(em1[rs:re + 1], em2[rs:re + 1]) - em0[rs:re + 1]))
                if t_llr < 4.0:
                    continue
                st_lbl = "IBD2" if float(post[rs:re + 1, 2].mean()) >= 0.50 else "IBD1"
                raw_gl_tracts.append(dict(
                    pair="KK1 x NEO281", engine="imputation_free_raw_GL_Cotterman", chrom=ch,
                    start_bp=int(b_p[rs]), end_bp=int(b_p[re]),
                    start_cm=round(float(c_m[rs]), 2), end_cm=round(float(c_m[re]), 2),
                    len_cm=round(length, 2), n_snps=int(re - rs + 1), state=st_lbl,
                    mean_post_ibd=round(float(p_ibd[rs:re + 1].mean()), 4), tract_llr=round(t_llr, 2),
                ))

    return dir_roh_rows, king_rows, win_rows, raw_gl_tracts


def simulate_degree_posterior(pair_lbl: str, obs_sum8: float, obs_sum12: float, obs_n12: int, obs_max: float) -> list[dict]:
    rng = np.random.default_rng(652026)
    n_sim = 10_000
    bw = np.array([35.0, 30.0, 1.5, 10.0])
    obs_v = np.array([obs_sum8, obs_sum12, float(obs_n12), obs_max])
    results, raw_liks = [], []
    for deg in [1, 2, 3, 4, 5, 6, 7, 8, 99]:
        s8 = np.zeros(n_sim); s12 = np.zeros(n_sim); n12 = np.zeros(n_sim); mx = np.zeros(n_sim)
        if deg == 1:
            s8[:] = rng.normal(3400.0, 120.0, n_sim); s12[:] = rng.normal(3350.0, 120.0, n_sim)
            n12[:] = rng.normal(25.0, 4.0, n_sim); mx[:] = rng.normal(240.0, 35.0, n_sim)
        elif deg < 99:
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
                                    s12[sim_i] += seg; n12[sim_i] += 1
                        else:
                            pts = np.sort(rng.uniform(0.0, c_len, size=k))
                            bounds = np.empty(k + 2)
                            bounds[0], bounds[1:-1], bounds[-1] = 0.0, pts, c_len
                            lens = np.diff(bounds) * 100.0
                            in_s = rng.random() < p_lin
                            for ln_cm in lens:
                                if in_s:
                                    if ln_cm >= 8.0:
                                        s8[sim_i] += ln_cm
                                        if ln_cm > mx[sim_i]:
                                            mx[sim_i] = ln_cm
                                    if ln_cm >= 12.0:
                                        s12[sim_i] += ln_cm; n12[sim_i] += 1
                                    in_s = False
                                else:
                                    in_s = rng.random() < p_enter
        else:
            # Small-deme unrelated background prior (rare 8-14 cM tracts)
            n_bg = rng.poisson(0.5, size=n_sim)
            for sim_i in range(n_sim):
                for _ in range(int(n_bg[sim_i])):
                    seg = 8.0 + rng.exponential(3.0)
                    s8[sim_i] += seg
                    if seg > mx[sim_i]:
                        mx[sim_i] = seg
                    if seg >= 12.0:
                        s12[sim_i] += seg; n12[sim_i] += 1
        sim_m = np.column_stack([s8, s12, n12, mx])
        diff = (sim_m - obs_v[None, :]) / bw[None, :]
        lik = float(np.mean(np.exp(-0.5 * np.sum(diff * diff, axis=1)))) + 1e-300
        raw_liks.append(lik)
        results.append(dict(
            pair=pair_lbl, degree=("unrelated_small_deme" if deg == 99 else f"{deg}th"),
            sim_med_sum8=round(float(np.median(s8)), 1), sim_p05_sum8=round(float(np.percentile(s8, 5)), 1),
            sim_p95_sum8=round(float(np.percentile(s8, 95)), 1), sim_med_max=round(float(np.median(mx)), 1),
            kde_lik=lik,
        ))
    tot = sum(raw_liks)
    for r, l in zip(results, raw_liks):
        r["posterior"] = round(l / tot, 4)
        del r["kde_lik"]
    return results


def run_haproh_raw(args: argparse.Namespace) -> None:
    import h5py as _h5
    import pandas as _pd
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

    targets = targets_for_lead(args.lead)
    rng = np.random.default_rng(652026)
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"
    sids = [r["sample_id"] for r in targets]
    pils = {sid: np.load(str(args.work / "pileups" / f"{sid}.npz")) for sid in sids}

    chrs_l, cms_l, bps_l, refs_l, alts_l = [], [], [], [], []
    gblocks = {sid: [] for sid in sids}
    for ch in AUTOSOMES:
        with _h5.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            vmap = hf["variants/MAP"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        n = len(pos)
        chrs_l.append(np.full(n, ch, dtype=np.int16))
        cms_l.append(vmap.astype(np.float64)); bps_l.append(pos.astype(np.int32))
        refs_l.append(ref); alts_l.append(alt)
        for sid in sids:
            rc = pils[sid][f"rc_{ch}"].astype(np.int32)
            ac = pils[sid][f"ac_{ch}"].astype(np.int32)
            dp = rc + ac
            g = np.full(n, 3, dtype=np.uint8)
            ok = dp > 0
            u = rng.random(int(ok.sum()))
            g[ok] = np.where(u < (rc[ok] / dp[ok]), 2, 0).astype(np.uint8)
            gblocks[sid].append(g)

    es_base = args.work / "raw_haproh_es"
    chrs_a = np.concatenate(chrs_l); cms_a = np.concatenate(cms_l); bps_a = np.concatenate(bps_l)
    refs_a = np.concatenate(refs_l); alts_a = np.concatenate(alts_l)
    gmat = np.vstack([np.concatenate(gblocks[sid]) for sid in sids])
    nind, nsnp = gmat.shape
    with es_base.with_suffix(".ind").open("w", encoding="utf-8") as f:
        for sid in sids:
            f.write(f"{sid}\tU\tStudy65\n")
    with es_base.with_suffix(".snp").open("w", encoding="utf-8") as f:
        for i in range(nsnp):
            f.write(f"rs_{int(chrs_a[i])}_{int(bps_a[i])}\t{int(chrs_a[i])}\t{float(cms_a[i]):.6f}\t{int(bps_a[i])}\t{refs_a[i]}\t{alts_a[i]}\n")
    rlen = max(48, int(math.ceil(nind * 2 / 8)))
    hdr = f"GENO    {nind} {nsnp} 0 0".encode("ascii")
    hdr = hdr + b"\x00" * (rlen - len(hdr))
    mt = gmat.T
    bits = np.zeros((nsnp, rlen * 8), dtype=np.uint8)
    bits[:, 0:2 * nind:2] = (mt >> 1) & 1
    bits[:, 1:2 * nind:2] = mt & 1
    with es_base.with_suffix(".geno").open("wb") as f:
        f.write(hdr); f.write(np.packbits(bits, axis=1).tobytes())

    roh_dir = args.work / "haproh_raw_out"
    roh_dir.mkdir(parents=True, exist_ok=True)
    rows, segs = [], []
    for k, sid in enumerate(sids):
        csv_p = roh_dir / f"{sid}_roh_full.csv"
        if not csv_p.exists():
            hapsb_ind(
                iid=sid, chs=range(1, 23), path_targets=str(es_base),
                h5_path1000g=str(haproh_ref / "chr"), meta_path_ref=str(haproh_ref / "meta_df_all.csv"),
                folder_out=str(roh_dir), prefix_out="", e_model="haploid", p_model="Eigenstrat",
                readcounts=False, delete=False, output=False, save=True,
                logfile=False, combine=True, processes=min(args.workers, 6),
            )
        df = _pd.read_csv(csv_p) if csv_p.exists() else _pd.DataFrame()
        lens = df["lengthM"].values.astype(float) * 100.0 if len(df) else np.array([], dtype=float)
        rows.append(dict(
            sample_id=sid, n_1240k_raw_called=int((gmat[k] != 3).sum()),
            n_roh_ge4=int((lens >= 4.0).sum()), sum_roh_ge4_cm=round(float(lens[lens >= 4.0].sum()), 2),
            n_roh_ge8=int((lens >= 8.0).sum()), sum_roh_ge8_cm=round(float(lens[lens >= 8.0].sum()), 2),
            n_roh_ge12=int((lens >= 12.0).sum()), sum_roh_ge12_cm=round(float(lens[lens >= 12.0].sum()), 2),
            n_roh_ge20=int((lens >= 20.0).sum()), sum_roh_ge20_cm=round(float(lens[lens >= 20.0].sum()), 2),
            max_roh_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
        ))
        for _, r in df.iterrows():
            lcm = float(r["lengthM"]) * 100.0
            if lcm >= 4.0:
                segs.append(dict(
                    sample_id=sid, chrom=int(r["ch"]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2),
                    end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(lcm, 2),
                ))
    write_tsv(args.out / "stage3_raw_haproh_summary.tsv", rows)
    write_tsv(args.out / "stage3_raw_haproh_segments.tsv", segs, ["sample_id", "chrom", "start_cm", "end_cm", "len_cm"])
    log(f"[HAPROH-RAW {args.lead}] Done ({len(rows)} genomes).")


def run_prefetch_sra(args: argparse.Namespace) -> None:
    targets = targets_for_lead(args.lead)
    dl_dir = args.work / "downloads"
    aria2c = str(args.bio_bin / "aria2c")
    for rec in targets:
        sid = rec["sample_id"]
        sra_path = dl_dir / f"{rec['run']}.sra"
        aria2c_verified(rec["sra_url"], sra_path, rec["sra_bytes"], rec["sra_md5"], aria2c, sid, conns=8)
    log(f"[PREFETCH {args.lead}] All {len(targets)} SRA Normalized files verified on disk.")


def run_refresh_audits(args: argparse.Namespace) -> None:
    """Fast checkpoint-only audit refresh (< 20 s):
    - lead1: writes stage3_negctrl_raw_verification.tsv auditing every negative-control >=8 cM ancIBD tract.
    - lead2: refreshes unbiased symmetric-DP stage3_direct_diploid_{roh,king_ibs0,windows,raw_gl_tracts}.tsv.
    """
    targets = targets_for_lead(args.lead)
    sids = [r["sample_id"] for r in targets]
    focal_set = {r["sample_id"] for r in targets if r["role"].startswith("focal")}
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"
    pil_dir = args.work / "pileups"
    h5_dir = args.work / "ancibd_h5"
    pils = {s: np.load(str(pil_dir / f"{s}.npz")) for s in sids}

    global h5py
    import h5py as _h5
    h5py = _h5
    from collections import defaultdict
    ibd_path = args.out / "stage3_ibd_tracts.tsv"
    anc_by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with ibd_path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["engine"] != "ancIBD_v0.8":
                continue
            a, b = [x.strip() for x in r["pair"].split(" x ")]
            pk = tuple(sorted((a, b)))
            anc_by_pair[pk].append(dict(
                chrom=r["chrom"], start_cm=float(r["start_cm"]), end_cm=float(r["end_cm"]),
                len_cm=float(r["len_cm"]), n_snps=int(r["n_snps"]),
                snps_per_cm=float(r["snps_per_cm"]), state=r["state"],
            ))

    if args.lead == "lead2":
        log("[REFRESH lead2] Recomputing unbiased symmetric-DP direct diploid WGS audits...")
        dir_roh, king_rows, win_rows, raw_gl_tracts = run_lead2_direct_diploid_wgs_audit(sids, pils, haproh_ref, anc_by_pair)
        write_tsv(args.out / "stage3_direct_diploid_roh.tsv", dir_roh)
        write_tsv(args.out / "stage3_direct_diploid_king_ibs0.tsv", king_rows)
        write_tsv(args.out / "stage3_direct_diploid_windows.tsv", win_rows)
        write_tsv(args.out / "stage3_direct_diploid_raw_gl_tracts.tsv", raw_gl_tracts, [
            "pair", "engine", "chrom", "start_bp", "end_bp", "start_cm", "end_cm",
            "len_cm", "n_snps", "state", "mean_post_ibd", "tract_llr",
        ])
        log(f"[REFRESH lead2] Wrote {len(dir_roh)} ROH, {len(king_rows)} KING/IBS0, {len(win_rows)} window rows.")
        return

    log("[REFRESH lead1] Verifying negative-control ancIBD >=8 cM tracts directly on raw BAM pileups & GP99...")
    chr_meta = {}
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            cm = rf["variants/MAP"][:].astype(np.float64) * 100.0
            ref = decode_allele_arr(rf["variants/REF"][:])
            alt = decode_allele_arr(rf["variants/ALT"][:])
            af = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float64)
        tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
            gp = hf["calldata/GP"][:]
            h5_cm = hf["variants/MAP"][:].astype(np.float64) * 100.0
            h_samples = [x.decode() if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        sidx = {s: i for i, s in enumerate(h_samples)}
        chr_meta[ch] = (cm, tv, af, gp, h5_cm, sidx)

    # Precompute genome-wide raw R_tv and >=2x IBS0 for any pair with negctrl >=8 cM tracts
    neg_pairs = sorted([
        pk for pk, tlist in anc_by_pair.items()
        if (not (pk[0] in focal_set and pk[1] in focal_set))
        and any(t["chrom"] != "X" and t["len_cm"] >= 8.0 and t["snps_per_cm"] >= 220.0 for t in tlist)
    ])
    rows = []
    for a, b in neg_pairs:
        gw_num_tv = gw_den_tv = 0.0
        gw_2x_n = gw_2x_oh = 0
        for ch in AUTOSOMES:
            cm, tv, af, gp, h5_cm, sidx = chr_meta[ch]
            ra, aa = pils[a][f"rc_{ch}"].astype(np.float64), pils[a][f"ac_{ch}"].astype(np.float64)
            rb, ab = pils[b][f"rc_{ch}"].astype(np.float64), pils[b][f"ac_{ch}"].astype(np.float64)
            da, db = ra + aa, rb + ab
            m = (da > 0) & (db > 0) & tv
            if m.any():
                pa, pb = aa[m] / da[m], ab[m] / db[m]
                p0 = pa * (1.0 - pb) + pb * (1.0 - pa)
                h_exp = 2.0 * af[m] * (1.0 - af[m])
                gw_num_tv += float(p0.sum()); gw_den_tv += float(h_exp.sum())
            m2 = (da >= 2) & (db >= 2)
            if m2.any():
                ha_r = (ra[m2] >= 2) & (aa[m2] == 0); ha_a = (aa[m2] >= 2) & (ra[m2] == 0)
                hb_r = (rb[m2] >= 2) & (ab[m2] == 0); hb_a = (ab[m2] >= 2) & (rb[m2] == 0)
                bh = (ha_r | ha_a) & (hb_r | hb_a)
                gw_2x_n += int(bh.sum())
                gw_2x_oh += int(((ha_r & hb_a) | (ha_a & hb_r)).sum())
        gw_R_tv = gw_num_tv / max(1e-9, gw_den_tv)
        gw_2x_pct = 100.0 * gw_2x_oh / max(1, gw_2x_n)

        tracts = [
            t for t in anc_by_pair[(a, b)]
            if t["chrom"] != "X" and t["len_cm"] >= 8.0 and t["snps_per_cm"] >= 220.0
        ]
        tracts.sort(key=lambda x: (int(x["chrom"]), x["start_cm"]))
        for t in tracts:
            ch = int(t["chrom"])
            cm, tv, af, gp, h5_cm, sidx = chr_meta[ch]
            wm_gp = (h5_cm >= t["start_cm"]) & (h5_cm <= t["end_cm"])
            wm = (cm >= t["start_cm"]) & (cm <= t["end_cm"])
            ga, gb = gp[wm_gp, sidx[a], :], gp[wm_gp, sidx[b], :]
            hom_a0, hom_a2 = ga[:, 0] >= 0.99, ga[:, 2] >= 0.99
            hom_b0, hom_b2 = gb[:, 0] >= 0.99, gb[:, 2] >= 0.99
            bh_gp = (hom_a0 | hom_a2) & (hom_b0 | hom_b2)
            oh_gp = (hom_a0 & hom_b2) | (hom_a2 & hom_b0)

            ra, aa = pils[a][f"rc_{ch}"][wm].astype(np.float64), pils[a][f"ac_{ch}"][wm].astype(np.float64)
            rb, ab = pils[b][f"rc_{ch}"][wm].astype(np.float64), pils[b][f"ac_{ch}"][wm].astype(np.float64)
            da, db = ra + aa, rb + ab
            mt = (da > 0) & (db > 0) & tv[wm]
            if mt.any():
                pa, pb = aa[mt] / da[mt], ab[mt] / db[mt]
                p0 = pa * (1.0 - pb) + pb * (1.0 - pa)
                r_tv = float(p0.sum()) / max(1e-9, float((2.0 * af[wm][mt] * (1.0 - af[wm][mt])).sum()))
            else:
                r_tv = float("nan")
            m2 = (da >= 2) & (db >= 2)
            n2 = oh2 = 0
            if m2.any():
                ha_r = (ra[m2] >= 2) & (aa[m2] == 0); ha_a = (aa[m2] >= 2) & (ra[m2] == 0)
                hb_r = (rb[m2] >= 2) & (ab[m2] == 0); hb_a = (ab[m2] >= 2) & (rb[m2] == 0)
                n2 = int(((ha_r | ha_a) & (hb_r | hb_a)).sum())
                oh2 = int(((ha_r & hb_a) | (ha_a & hb_r)).sum())
            rows.append(dict(
                pair=f"{a} x {b}", chrom=ch, start_cm=round(t["start_cm"], 2), end_cm=round(t["end_cm"], 2),
                len_cm=round(t["len_cm"], 2), n_snps=t["n_snps"], snps_per_cm=round(t["snps_per_cm"], 1),
                gp99_both_hom=int(bh_gp.sum()), gp99_oh=int(oh_gp.sum()),
                gp99_oh_pct=round(100.0 * int(oh_gp.sum()) / max(1, int(bh_gp.sum())), 4),
                raw_n_tv=int(mt.sum()), raw_R_tv=round(r_tv, 4) if not math.isnan(r_tv) else "NA",
                gw_R_tv=round(gw_R_tv, 4),
                raw_2x_n=n2, raw_2x_ibs0=oh2,
                raw_2x_ibs0_pct=round(100.0 * oh2 / max(1, n2), 3),
                gw_2x_ibs0_pct=round(gw_2x_pct, 3),
            ))
    write_tsv(args.out / "stage3_negctrl_raw_verification.tsv", rows)
    log(f"[REFRESH lead1] Wrote {len(rows)} negative-control >=8 cM tract verification rows.")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lead", choices=["lead1", "lead2"], required=True)
    ap.add_argument("--mode", choices=["prefetch_sra", "stage3", "haproh_raw", "refresh_audits"], default="stage3")
    ap.add_argument("--cohort-dir", type=Path, required=True)
    ap.add_argument("--ref-root", type=Path, required=True)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--bio-bin", type=Path, required=True)
    ap.add_argument("--sam-dump", type=str, required=True)
    ap.add_argument("--haplogrep3", type=str, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()

    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    if args.mode == "prefetch_sra":
        run_prefetch_sra(args)
        return 0
    if args.mode == "haproh_raw":
        run_haproh_raw(args)
        return 0
    if args.mode == "refresh_audits":
        run_refresh_audits(args)
        return 0

    global h5py, pd, pysam, VCF
    import h5py as _h5
    import pandas as _pd
    import pysam as _ps
    from cyvcf2 import VCF as _VCF
    h5py, pd, pysam, VCF = _h5, _pd, _ps, _VCF

    targets = targets_for_lead(args.lead)
    panel_dir = args.ref_root / "refs" / "1000g_phase3_b37"
    hs37_fa = args.ref_root / "refs" / "hs37d5" / "hs37d5.fa"
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"
    aria2c = str(args.bio_bin / "aria2c")
    samtools = str(args.bio_bin / "samtools")
    bcftools = str(args.bio_bin / "bcftools")

    aadr_ref = ensure_aadr_ref_from_cohort(targets, args.cohort_dir, args.work / "aadr_ref.npz")
    keep_x = get_chrx_grid(panel_dir)

    dl_dir = args.work / "downloads"
    per_chr_root = args.work / "per_chr_bams"
    pil_dir = args.work / "pileups"
    mt_dir = args.work / "mt"
    y_dir = args.work / "chrY"
    qc_dir = args.work / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)

    prov_rows, qc_rows, mt_rows = [], [], []
    for rec in targets:
        sid = rec["sample_id"]
        pil_npz = pil_dir / f"{sid}.npz"
        ckpt = args.work / "checkpoints" / f"{sid}.npz"
        qc_json = qc_dir / f"{sid}.full_qc.json"
        mt_json = mt_dir / sid / f"{sid}.mt.json"
        prov_json = dl_dir / f"{sid}.prov.json"
        y_done = (rec["sex"] != "M") or (y_dir / f"{sid}.chrY.npz").exists()

        if qc_json.exists() and prov_json.exists() and pil_npz.exists() and ckpt.exists() and mt_json.exists() and y_done:
            log(f"[SKIP {sid}] All checkpoints exist.")
            prov_rows.append(json.loads(prov_json.read_text()))
            qc_rows.append(json.loads(qc_json.read_text()))
            mt_rows.append(json.loads(mt_json.read_text()))
            continue

        chr_dir, prov, bam_qc = acquire_per_chr_masked_bams(
            rec, dl_dir, per_chr_root, hs37_fa, panel_dir, aria2c, args.sam_dump, samtools, args.workers,
        )
        prov_rows.append(prov)

        mt_res = call_mt_haplogrep3_and_consensus(sid, chr_dir / "MT.bam", mt_dir, bcftools, args.haplogrep3, hs37_fa)
        mt_rows.append(mt_res)

        if rec["sex"] == "M":
            extract_male_chry_vcf(sid, chr_dir / "chrY.bam", y_dir, bcftools, hs37_fa)

        extract_raw_pileups(sid, chr_dir, haproh_ref, keep_x, pil_npz, args.workers)
        imp_qc = impute_one_genome(sid, rec["sex"], chr_dir, args.work, args.glimpse_bin, panel_dir, haproh_ref, keep_x, bcftools, args.workers)
        # Immediately delete heavy per-chromosome BAMs after compact .npz checkpoints are safely written!
        shutil.rmtree(chr_dir, ignore_errors=True)
        log(f"[CLEANUP {sid}] Removed temporary per-chr BAMs.")

        conc = check_aadr_concordance(sid, rec["non_udg"], aadr_ref, pil_npz, ckpt, haproh_ref)
        full_qc = {**bam_qc, **imp_qc, **conc}
        qc_json.write_text(json.dumps(full_qc, indent=2))
        qc_rows.append(full_qc)

    write_tsv(args.out / "stage3_provenance.tsv", prov_rows)
    write_tsv(args.out / "stage3_bam_imputation_qc.tsv", qc_rows)
    write_tsv(args.out / "stage3_mt_haplogrep3.tsv", mt_rows)

    sids = [r["sample_id"] for r in targets]
    sex_map = {r["sample_id"]: r["sex"] for r in targets}
    focal_set = {r["sample_id"] for r in targets if r["role"].startswith("focal_")}
    h5_dir = build_joint_h5(sids, args.work, haproh_ref, panel_dir, keep_x)

    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy
    all_pairs = [(sids[i], sids[j]) for i in range(len(sids)) for j in range(i + 1, len(sids))]
    log(f"[ancIBD {args.lead}] Running official ancIBD v0.8 (min_cm=4.0, IBD2=True) across all {len(all_pairs)} pairs...")
    anc_by_pair: dict[tuple[str, str], list[dict]] = {tuple(sorted(p)): [] for p in all_pairs}
    for ch in AUTOSOMES:
        df = hapBLOCK_chroms(
            folder_in=str(h5_dir / "ch"), iids=sids, run_iids=all_pairs, ch=ch,
            folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
            h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
            p_col="variants/AF_ALL", min_cm=4.0, IBD2=True,
        )
        if df is not None and len(df) > 0:
            for _, r in df.iterrows():
                pk = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
                lcm = float(r["lengthM"]) * 100.0
                anc_by_pair[pk].append(dict(
                    pair=f"{pk[0]} x {pk[1]}", engine="ancIBD_v0.8", chrom=ch,
                    start_bp=int(r["StartBP"]), end_bp=int(r["EndBP"]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2), end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(lcm, 2), n_snps=int(r["length"]),
                    snps_per_cm=round(int(r["length"]) / max(lcm, 1e-6), 1),
                    state="IBD2" if str(r.get("segment_type", "")).upper() == "IBD2" else "IBD1",
                    mean_post_ibd=1.0, tract_llr=0.0,
                ))

    chrx_ge8 = {}
    for a, b in all_pairs:
        pk = tuple(sorted((a, b)))
        pl = (1 if sex_map[a] == "M" else 2, 1 if sex_map[b] == "M" else 2)
        try:
            dfx = hapBLOCK_chroms_mixedPloidy(
                folder_in=str(h5_dir / "ch"), iids=sids, ploidy=pl, run_iids=[(a, b)],
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=4.0,
            )
        except Exception as exc:
            log(f"  [chrX {a}x{b}] fallback ({exc})")
            dfx = hapBLOCK_chroms(
                folder_in=str(h5_dir / "ch"), iids=sids, run_iids=[(a, b)],
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=4.0, IBD2=False,
            )
        x8 = 0.0
        if dfx is not None and len(dfx) > 0:
            for _, r in dfx.iterrows():
                lcm = float(r["lengthM"]) * 100.0
                if lcm >= 8.0:
                    x8 += lcm
                anc_by_pair[pk].append(dict(
                    pair=f"{pk[0]} x {pk[1]}", engine="ancIBD_chrX", chrom="X",
                    start_bp=int(r["StartBP"]), end_bp=int(r["EndBP"]),
                    start_cm=round(float(r["StartM"]) * 100.0, 2), end_cm=round(float(r["EndM"]) * 100.0, 2),
                    len_cm=round(lcm, 2), n_snps=int(r["length"]),
                    snps_per_cm=round(int(r["length"]) / max(lcm, 1e-6), 1),
                    state="chrX_IBD", mean_post_ibd=1.0, tract_llr=0.0,
                ))
        chrx_ge8[pk] = round(x8, 2)

    gproh_sum, gproh_seg, roh_by_sid = compute_diploid_gp_roh(sids, h5_dir)
    write_tsv(args.out / "stage3_gp_roh_summary.tsv", gproh_sum)
    write_tsv(args.out / "stage3_gp_roh_segments.tsv", gproh_seg, ["sample_id", "chrom", "start_cm", "end_cm", "len_cm"])

    all_tracts, pair_summary, ped_rows = [], [], []
    for a, b in all_pairs:
        pk = tuple(sorted((a, b)))
        plbl = f"{pk[0]} x {pk[1]}"
        is_focal = (pk[0] in focal_set and pk[1] in focal_set)
        tlist = anc_by_pair[pk]
        aut_all = [t for t in tlist if t["chrom"] != "X" and t["snps_per_cm"] >= 220.0]
        s4 = sum(t["len_cm"] for t in aut_all if t["len_cm"] >= 4.0)
        s8 = sum(t["len_cm"] for t in aut_all if t["len_cm"] >= 8.0)
        s12 = sum(t["len_cm"] for t in aut_all if t["len_cm"] >= 12.0)
        s16 = sum(t["len_cm"] for t in aut_all if t["len_cm"] >= 16.0)
        s20 = sum(t["len_cm"] for t in aut_all if t["len_cm"] >= 20.0)
        ibd2_8 = sum(t["len_cm"] for t in aut_all if t["len_cm"] >= 8.0 and t["state"] == "IBD2")
        n8 = sum(1 for t in aut_all if t["len_cm"] >= 8.0)
        n12 = sum(1 for t in aut_all if t["len_cm"] >= 12.0)
        nchr8 = len({t["chrom"] for t in aut_all if t["len_cm"] >= 8.0})
        max_cm = max((t["len_cm"] for t in aut_all), default=0.0)
        # Non-ROH sum >= 12 cM
        non_roh_12 = sum(
            max(0.0, t["len_cm"] - _interval_overlap_cm(
                t["start_cm"], t["end_cm"],
                roh_by_sid.get(pk[0], {}).get(int(t["chrom"]), []) + roh_by_sid.get(pk[1], {}).get(int(t["chrom"]), [])
            ))
            for t in aut_all if t["len_cm"] >= 12.0
        )

        uhmm_sum = dict(uhmm_total_ibd_ge8_cm=0.0, uhmm_total_ibd_ge12_cm=0.0, uhmm_n_tracts_ge8=0, uhmm_max_tract_cm=0.0, uhmm_total_llr=0.0)
        if is_focal:
            utr, uhmm_sum = run_unphased_gp_cotterman_pair(h5_dir, sids.index(pk[0]), sids.index(pk[1]), plbl)
            all_tracts.extend(tlist + utr)
            ped = simulate_degree_posterior(plbl, s8, s12, n12, max_cm)
            ped_rows.extend(ped)
            best_deg = max(ped, key=lambda x: x["posterior"])
            best_deg_str = f"{best_deg['degree']}({best_deg['posterior']:.3f})"
        else:
            all_tracts.extend(tlist)
            best_deg_str = "negctrl"

        pair_summary.append(dict(
            pair=plbl, category=("focal" if is_focal else "negctrl"),
            ancibd_sum4_cm=round(s4, 2), ancibd_sum8_cm=round(s8, 2), ancibd_sum12_cm=round(s12, 2),
            ancibd_sum12_nonroh_cm=round(non_roh_12, 2),
            ancibd_sum16_cm=round(s16, 2), ancibd_sum20_cm=round(s20, 2), ancibd_ibd2_ge8_cm=round(ibd2_8, 2),
            ancibd_n_ge8=n8, ancibd_n_ge12=n12, ancibd_n_chr_ge8=nchr8, ancibd_max_cm=round(max_cm, 2),
            ancibd_chrX_ge8_cm=chrx_ge8[pk],
            uhmm_ge8_cm=uhmm_sum["uhmm_total_ibd_ge8_cm"], uhmm_ge12_cm=uhmm_sum["uhmm_total_ibd_ge12_cm"],
            uhmm_n_ge8=uhmm_sum["uhmm_n_tracts_ge8"], uhmm_max_cm=uhmm_sum["uhmm_max_tract_cm"],
            uhmm_llr=uhmm_sum["uhmm_total_llr"], best_degree_posterior=best_deg_str,
        ))

    write_tsv(args.out / "stage3_pair_summary.tsv", pair_summary)
    write_tsv(args.out / "stage3_ibd_tracts.tsv", all_tracts, [
        "pair", "engine", "chrom", "start_bp", "end_bp", "start_cm", "end_cm",
        "len_cm", "n_snps", "snps_per_cm", "state", "mean_post_ibd", "tract_llr",
    ])
    write_tsv(args.out / "stage3_pedigree_posterior.tsv", ped_rows)

    pils = {s: np.load(str(pil_dir / f"{s}.npz")) for s in sids}
    tract_aud, raw_aud = audit_tracts_roh_transitive_and_raw_bam(sids, focal_set, anc_by_pair, h5_dir, pils, haproh_ref, roh_by_sid)
    write_tsv(args.out / "stage3_tract_roh_transitive_audit.tsv", tract_aud, [
        "pair", "chrom", "start_cm", "end_cm", "len_cm", "n_snps", "snps_per_cm", "state",
        "roh_a_cm", "roh_b_cm", "roh_either_cm", "non_roh_cm",
        "gp99_both_hom", "gp99_oh", "gp99_oh_pct", "raw_R_all", "raw_R_tv", "raw_2x_n", "raw_2x_ibs0",
        "best_hap_pair", "best_hap_id", "opp_hap_id", "transitive_sharing",
    ])
    write_tsv(args.out / "stage3_raw_bam_verification.tsv", raw_aud)

    male_sids = [r["sample_id"] for r in targets if r["sex"] == "M"]
    chrx_raw, chrx_wins = audit_hemizygous_chrx_raw(male_sids, pils, keep_x, panel_dir)
    write_tsv(args.out / "stage3_chrx_raw_hemizygous.tsv", chrx_raw)
    write_tsv(args.out / "stage3_chrx_raw_windows.tsv", chrx_wins)

    mt_diff, y_diff = audit_pairwise_mt_and_y(sids, male_sids, mt_dir, y_dir)
    write_tsv(args.out / "stage3_mt_pairwise_diffs.tsv", mt_diff)
    write_tsv(args.out / "stage3_chry_pairwise_audit.tsv", y_diff)

    if args.lead == "lead2":
        log("[LEAD2-DIRECT-DIPLOID] Running imputation-free WGS diploid genotyping, KING-robust, IBS0 windows, and raw-GL uHMM...")
        dir_roh, king_rows, win_rows, raw_gl_tracts = run_lead2_direct_diploid_wgs_audit(sids, pils, haproh_ref, anc_by_pair)
        write_tsv(args.out / "stage3_direct_diploid_roh.tsv", dir_roh)
        write_tsv(args.out / "stage3_direct_diploid_king_ibs0.tsv", king_rows)
        write_tsv(args.out / "stage3_direct_diploid_windows.tsv", win_rows)
        write_tsv(args.out / "stage3_direct_diploid_raw_gl_tracts.tsv", raw_gl_tracts, [
            "pair", "engine", "chrom", "start_bp", "end_bp", "start_cm", "end_cm",
            "len_cm", "n_snps", "state", "mean_post_ibd", "tract_llr",
        ])

    log(f"Study 65 ({args.lead}) Stage 3 COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
