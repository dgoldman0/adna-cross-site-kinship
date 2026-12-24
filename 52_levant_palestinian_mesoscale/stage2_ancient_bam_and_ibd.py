#!/usr/bin/env python3
"""Study 52 Stage 2B: Download & reconstruct 9 post-0 CE Levantine/Arabian/Nubian
aligned nuclear BAMs from AWS S3 SRA Normalized (2.51 GB wire, ENA HTTP fallback),
run BAM QC + terminal quality masking + raw 1240K pileups + GLIMPSE2_phase_avx512
diploid imputation, merge with the 161 Beagle-phased modern .DG genomes into joint
170-genome ancIBD HDF5s, run ancIBD (4-12+ cM, >=220 SNPs/cM), diploid GP-ROH,
imputation-free raw-BAM tract auditing, and phased haploid African tract dissection.

All file paths are passed via CLI flags; zero private or host-specific paths exist.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
import math
from math import comb
from pathlib import Path
import shutil
import subprocess
import time
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np

h5py = None
pd = None
pysam = None
VCF = None

AUTOSOMES = list(range(1, 23))

TARGETS: list[dict] = [
    dict(
        sample_id="I11095", genetic_id="I11095.AG",
        era="Ottoman_Palestine_1550CE", site="Tell_el-Hesi_Israel",
        study="PRJEB53219", run="ERR9806460",
        filename="S11095.E1.L1.1240k_plus.hg19.v1.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR980/ERR9806460/S11095.E1.L1.1240k_plus.hg19.v1.bam",
        ena_bytes=498300000, ena_md5="", non_udg=False,
        note="Ottoman Tell el-Hesi sister A (2.69x 1240k ds.half, Ullinger 2022)",
    ),
    dict(
        sample_id="I11094", genetic_id="I11094.AG",
        era="Ottoman_Palestine_1550CE", site="Tell_el-Hesi_Israel",
        study="PRJEB53219", run="ERR9806461",
        filename="S11094.E1.L1.1240k_plus.hg19.v1.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR980/ERR9806461/S11094.E1.L1.1240k_plus.hg19.v1.bam",
        ena_bytes=212600000, ena_md5="", non_udg=False,
        note="Ottoman Tell el-Hesi sister B (0.58x 1240k ds.half, Ullinger 2022)",
    ),
    dict(
        sample_id="R3361", genetic_id="R3361.SG",
        era="Medieval_Syria_1222CE", site="Tell_Masaikh_Syria",
        study="PRJEB53564", run="ERR9856986",
        filename="3361.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR985/ERR9856986/3361.bam",
        ena_bytes=2499100000, ena_md5="", non_udg=False,
        note="Tell Masaikh Syria_Medieval-oAfrica (1.12x SG ds.half, Antonio 2024)",
    ),
    dict(
        sample_id="R3359", genetic_id="R3359.SG",
        era="Byzantine_Syria_741CE", site="Tell_Masaikh_Syria",
        study="PRJEB53564", run="ERR9856820",
        filename="3359.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR985/ERR9856820/3359.bam",
        ena_bytes=2008300000, ena_md5="", non_udg=False,
        note="Byzantine Syria (0.85x SG ds.half, Antonio 2024)",
    ),
    dict(
        sample_id="R12229", genetic_id="R12229.SG",
        era="Medieval_Lebanon", site="Lebanon_Medieval",
        study="PRJEB53564", run="ERR9856972",
        filename="12229.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR985/ERR9856972/12229.bam",
        ena_bytes=3495400000, ena_md5="", non_udg=False,
        note="Medieval Lebanon (1.63x SG ds.half, Antonio 2024)",
    ),
    dict(
        sample_id="R3473", genetic_id="R3473.SG",
        era="EarlyMed_Lebanon_671CE", site="Chhim_Lebanon",
        study="PRJEB53564", run="ERR9856844",
        filename="3473.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR985/ERR9856844/3473.bam",
        ena_bytes=2058100000, ena_md5="", non_udg=False,
        note="Chhim Lebanon 671 CE (0.82x SG ds.half, Antonio 2024)",
    ),
    dict(
        sample_id="I20705", genetic_id="I20705.AG",
        era="Medieval_Yemen_Soqotra", site="Soqotra_Yemen",
        study="PRJEB66485", run="ERR12657911",
        filename="I20705_hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR126/ERR12657911/I20705_hg19.bam",
        ena_bytes=746827581, ena_md5="5595b89eb44629dcd6ea2a6d80e0ab4e", non_udg=False, skip_aws_sra=True,
        note="Medieval Soqotra Yemen (3.36x 1240k ds.half, Sirak 2024)",
    ),
    dict(
        sample_id="I20703", genetic_id="I20703.AG",
        era="Medieval_Yemen_Soqotra", site="Soqotra_Yemen",
        study="PRJEB66485", run="ERR12657907",
        filename="I20703_hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR126/ERR12657907/I20703_hg19.bam",
        ena_bytes=513712599, ena_md5="a703df3601fceb44d3d5f76a923ea847", non_udg=False, skip_aws_sra=True,
        note="Medieval Soqotra Yemen (1.10x 1240k ds.half, Sirak 2024)",
    ),
    dict(
        sample_id="I6326", genetic_id="I6326.AG",
        era="Christian_Nubia_Kulubnarti", site="Kulubnarti_Sudan",
        study="PRJEB42975", run="ERR7198469",
        filename="I6326.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198469/I6326.hg19.bam",
        ena_bytes=416401401, ena_md5="1bc31fff3cc14aaafa88bc289bc0e305", non_udg=False,
        note="Christian Kulubnarti Nubia Sudan (1.67x 1240k ds.half, Sirak 2021)",
    ),
    dict(
        sample_id="syr013", genetic_id="syr013.SG",
        era="Umayyad_Syria_715CE", site="Tell_Qarassa_Syria",
        study="PRJEB38008", run="ERR4337738",
        filename="syr013_90perc_libr_170822.merge.hs37d5.fa.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR433/ERR4337738/syr013_90perc_libr_170822.merge.hs37d5.fa.bam",
        ena_bytes=14382571570, ena_md5="1fbb46f3255197be5465491fcb243a0b", non_udg=False,
        note="Umayyad Tell Qarassa Syria 665-766 calCE (7.10x SG, Srigyan 2022)",
    ),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def decode_allele_arr(arr) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim > 1:
        a = a[:, 0]
    return np.char.upper(a.astype(str))


def file_hashes(path: Path) -> tuple[str, str, int]:
    md5, sha = hashlib.md5(), hashlib.sha256()
    n = 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            md5.update(chunk)
            sha.update(chunk)
            n += len(chunk)
    return md5.hexdigest(), sha.hexdigest(), n


def fetch_ncbi_sra_catalog(run_accessions: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=" + ",".join(run_accessions) + "&retmode=xml"
    with urllib.request.urlopen(url, timeout=30) as resp:
        root = ET.fromstring(resp.read())
    for run in root.findall(".//RUN"):
        acc = run.attrib.get("accession", "")
        tables = {t.attrib.get("name", "") for t in run.findall(".//Table")}
        has_align = "PRIMARY_ALIGNMENT" in tables
        direct_bam, sra_norm = None, None
        for sf in run.findall(".//SRAFile"):
            sem = sf.attrib.get("semantic_name", "")
            sz = int(sf.attrib.get("size", "0") or "0")
            md5 = sf.attrib.get("md5", "")
            for alt in sf.findall("Alternatives"):
                if alt.attrib.get("org") == "AWS" and alt.attrib.get("free_egress") == "worldwide":
                    alt_url = alt.attrib.get("url", "")
                    if alt_url.startswith("https://"):
                        if sem == "bam" and direct_bam is None:
                            direct_bam = dict(size_bytes=sz, md5=md5, url=alt_url)
                        elif sem == "SRA Normalized" and sra_norm is None:
                            sra_norm = dict(size_bytes=sz, md5=md5, url=alt_url)
        if acc:
            out[acc] = dict(has_alignment=has_align, direct_bam=direct_bam, sra_norm=sra_norm)
    return out


def _aria2c_verified_download(url: str, dst: Path, exp_bytes: int, exp_md5: str, aria2c: str, sid: str, max_attempts: int = 15) -> tuple[str, str, int, float]:
    tmp = dst.with_name(dst.name + ".part")
    aria_ctl = dst.with_name(dst.name + ".part.aria2")
    t0 = time.time()
    for attempt in range(1, max_attempts + 1):
        cmd = [
            aria2c, "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
            "--max-tries=20", "--retry-wait=5", "--timeout=90", "--connect-timeout=20",
            "--lowest-speed-limit=10K", "--continue=true",
            "--summary-interval=120", "--console-log-level=warn",
            "-d", str(tmp.parent), "-o", tmp.name, url,
        ]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if res.returncode == 0 and tmp.exists() and not aria_ctl.exists():
            got_md5, got_sha, got_bytes = file_hashes(tmp)
            if (exp_bytes <= 0 or got_bytes == exp_bytes) and (not exp_md5 or got_md5 == exp_md5):
                tmp.replace(dst)
                return got_md5, got_sha, got_bytes, max(0.1, time.time() - t0)
            tmp.replace(tmp.with_name(tmp.name + f".corrupt_try{attempt}"))
            log(f"[DL {sid}] Checksum mismatch attempt {attempt}; retrying...")
            time.sleep(5)
            continue
        log(f"[DL {sid}] Attempt {attempt}/{max_attempts} rc={res.returncode}; retrying in 5s...")
        time.sleep(5)
    raise RuntimeError(f"Download failed for {sid} (resumable .part preserved)")


def download_and_reconstruct_bam(rec: dict, dl_dir: Path, aria2c: str, sam_dump: str, samtools: str, ncbi_meta: dict, recon_workers: int = 8) -> dict:
    dl_dir.mkdir(parents=True, exist_ok=True)
    sid = rec["sample_id"]
    dst = dl_dir / rec["filename"]
    prov_json = dl_dir / f"{sid}.download.json"
    if prov_json.exists() and dst.exists() and dst.stat().st_size > 1_000_000:
        log(f"[DL {sid}] Reusing verified {dst.name}")
        return json.loads(prov_json.read_text())

    if not rec.get("skip_aws_sra") and ncbi_meta and ncbi_meta.get("has_alignment") and ncbi_meta.get("sra_norm"):
        sn_info = ncbi_meta["sra_norm"]
        sra_path = dl_dir / f"{rec['run']}.sra"
        recon_dir = dl_dir / f"recon_{sid}"
        try:
            if sra_path.exists() and sra_path.stat().st_size == sn_info["size_bytes"]:
                got_md5, got_sha, got_bytes = file_hashes(sra_path)
                dt_dl = 0.1 if got_md5 == sn_info["md5"] else -1.0
            else:
                dt_dl = -1.0
            if dt_dl < 0:
                got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified_download(
                    sn_info["url"], sra_path, sn_info["size_bytes"], sn_info["md5"], aria2c, sid
                )
            mb_s = (got_bytes / 1e6) / max(dt_dl, 0.1)
            log(f"[AWS SRA {sid}] Verified {sra_path.name} ({got_bytes/1e6:.1f} MB in {dt_dl:.1f}s, {mb_s:.1f} MB/s); reconstructing BAM...")

            t_rec = time.time()
            hdr_txt = ""
            for probe in ("1:1-1", "chr1:1-1", "MT:1-1", "chrM:1-1", "22:1-1", "chr22:1-1"):
                p = subprocess.run([sam_dump, "--header", "--aligned-region", probe, str(sra_path)],
                                   stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
                if "@SQ\t" in p.stdout:
                    hdr_txt = p.stdout
                    break
            main_names = set([str(i) for i in range(1, 23)] + ["X", "MT"] + [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrM", "chrMT"])
            contigs = []
            for ln in hdr_txt.splitlines():
                if ln.startswith("@SQ\t"):
                    kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
                    if kv.get("SN") in main_names:
                        contigs.append((kv["SN"], int(kv["LN"])))
            if len(contigs) < 22:
                raise RuntimeError(f"{sid}: expected >=22 contigs, found {len(contigs)}")

            if recon_dir.exists():
                shutil.rmtree(recon_dir)
            recon_dir.mkdir(parents=True, exist_ok=True)

            def _dump_one(item: tuple[int, str, int]) -> str:
                idx_c, cname, clen = item
                out_c = str(recon_dir / f"c_{idx_c:02d}_{cname}.bam")
                p1 = subprocess.Popen([sam_dump, "--header", "--aligned-region", f"{cname}:1-{clen}", str(sra_path)],
                                      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
                p2 = subprocess.Popen([samtools, "view", "-bS", "-o", out_c, "-"],
                                      stdin=p1.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                assert p1.stdout is not None
                p1.stdout.close()
                _, err2 = p2.communicate()
                rc1 = p1.wait()
                if rc1 != 0 or p2.returncode != 0:
                    raise RuntimeError(f"sam-dump failed {sid} {cname}: {err2.decode('utf-8','ignore')[-200:]}")
                return out_c

            with ThreadPoolExecutor(max_workers=recon_workers) as rex:
                chr_bams = list(rex.map(_dump_one, [(i, c, l) for i, (c, l) in enumerate(contigs)]))

            tmp_bam = dl_dir / f"{rec['filename']}.aws_tmp"
            subprocess.run([samtools, "cat", "-o", str(tmp_bam)] + chr_bams, check=True)
            subprocess.run([samtools, "index", "-@", "4", str(tmp_bam)], check=True)
            tmp_bam.replace(dst)
            Path(str(tmp_bam) + ".bai").replace(Path(str(dst) + ".bai"))
            shutil.rmtree(recon_dir, ignore_errors=True)
            sra_path.unlink(missing_ok=True)
            dt_rec = time.time() - t_rec
            meta = dict(
                sample_id=sid, genetic_id=rec["genetic_id"], era=rec["era"], site=rec["site"],
                study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
                source="aws_sra_normalized", url=sn_info["url"], size_bytes=got_bytes,
                md5=got_md5, sha256=got_sha, reconstructed_bam_bytes=dst.stat().st_size,
                download_sec=round(dt_dl, 1), reconstruct_sec=round(dt_rec, 1), avg_mb_s=round(mb_s, 2),
            )
            prov_json.write_text(json.dumps(meta, indent=2))
            log(f"[AWS SRA {sid}] Reconstructed {dst.name} ({dst.stat().st_size/1e9:.2f} GB in {dt_rec:.1f}s)")
            return meta
        except Exception as exc:
            shutil.rmtree(recon_dir, ignore_errors=True)
            log(f"[AWS SRA {sid}] AWS SRA path failed ({exc}); falling back to ENA plain HTTP...")

    got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified_download(
        rec["ena_url"], dst, rec["ena_bytes"], rec["ena_md5"], aria2c, sid, max_attempts=30
    )
    mb_s = (got_bytes / 1e6) / max(dt_dl, 0.1)
    meta = dict(
        sample_id=sid, genetic_id=rec["genetic_id"], era=rec["era"], site=rec["site"],
        study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
        source="ena_http", url=rec["ena_url"], size_bytes=got_bytes,
        md5=got_md5, sha256=got_sha, reconstructed_bam_bytes=got_bytes,
        download_sec=round(dt_dl, 1), reconstruct_sec=0.0, avg_mb_s=round(mb_s, 2),
    )
    prov_json.write_text(json.dumps(meta, indent=2))
    log(f"[ENA HTTP {sid}] Verified {dst.name} ({got_bytes/1e6:.1f} MB in {dt_dl:.1f}s, {mb_s:.2f} MB/s)")
    return meta


def _mask_one_contig(args_t: tuple) -> str:
    import pysam as _pysam
    raw_bam_str, out_bam_str, contig_src, out_hdr, trim_bp = args_t
    with _pysam.AlignmentFile(raw_bam_str, "rb") as fin, _pysam.AlignmentFile(out_bam_str, "wb", header=out_hdr) as fout:
        for aln in fin.fetch(contig_src):
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            q = aln.query_qualities
            if q is not None:
                L = len(q)
                if L <= 2 * trim_bp:
                    continue
                q_arr = bytearray(q)
                for k in range(trim_bp):
                    q_arr[k] = 2
                    q_arr[L - 1 - k] = 2
                aln.query_qualities = q_arr
            fout.write(aln)
    return out_bam_str


def audit_and_mask_bam(rec: dict, raw_bam: Path, masked_bam: Path, hs37_fa: Path, samtools: str, workers: int) -> dict:
    sid = rec["sample_id"]
    if not Path(str(raw_bam) + ".bai").exists():
        subprocess.run([samtools, "index", "-@", "4", str(raw_bam)], check=True)
    with pysam.AlignmentFile(str(raw_bam), "rb") as bam:
        has_chr = ("chr1" in bam.references) and ("1" not in bam.references)
        c1 = "chr1" if has_chr else "1"
        ln1 = bam.get_reference_length(c1)
        if ln1 != 249250621:
            raise RuntimeError(f"{sid}: expected GRCh37 chr1=249250621, got {ln1}")
        c22 = "chr22" if has_chr else "22"
        cx = "chrX" if has_chr else "X"
        c22_len = bam.get_reference_length(c22)
        cx_len = bam.get_reference_length(cx)
        b22, bx, rlens = 0, 0, []
        for aln in bam.fetch(c22):
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.mapping_quality < 25:
                continue
            b22 += aln.query_alignment_length
            if len(rlens) < 50000:
                rlens.append(aln.query_length)
        for aln in bam.fetch(cx):
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.mapping_quality < 25:
                continue
            bx += aln.query_alignment_length
        cov22 = b22 / c22_len
        covx = bx / cx_len
        x_ratio = covx / max(cov22, 1e-6)
        inferred_sex = "F" if x_ratio >= 0.72 else "M"
        mean_len = float(np.mean(rlens)) if rlens else 0.0

        fa = pysam.FastaFile(str(hs37_fa))
        ref22 = fa.fetch("22").upper()
        c5, ct5 = np.zeros(5, dtype=np.int64), np.zeros(5, dtype=np.int64)
        g3, ga3 = np.zeros(5, dtype=np.int64), np.zeros(5, dtype=np.int64)
        checked = 0
        for aln in bam.fetch(c22):
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.mapping_quality < 30:
                continue
            seq, quals = aln.query_sequence, aln.query_qualities
            if seq is None or quals is None:
                continue
            L, rev = len(seq), aln.is_reverse
            for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                if quals[qpos] < 25 or rpos >= len(ref22):
                    continue
                d5 = (L - 1 - qpos) if rev else qpos
                d3 = qpos if rev else (L - 1 - qpos)
                rb, qb = ref22[rpos], seq[qpos].upper()
                if d5 < 5:
                    if (not rev and rb == "C") or (rev and rb == "G"):
                        c5[d5] += 1
                        if (not rev and qb == "T") or (rev and qb == "A"):
                            ct5[d5] += 1
                if d3 < 5:
                    if (not rev and rb == "G") or (rev and rb == "C"):
                        g3[d3] += 1
                        if (not rev and qb == "A") or (rev and qb == "T"):
                            ga3[d3] += 1
            checked += 1
            if checked >= 60000:
                break
        fa.close()

        out_hdr = bam.header.to_dict()
        if has_chr:
            for sq in out_hdr.get("SQ", []):
                sn = sq["SN"]
                if sn in ("chrM", "chrMT"):
                    sq["SN"] = "MT"
                elif sn.startswith("chr"):
                    sq["SN"] = sn[3:]
        keep_set = set([str(i) for i in range(1, 23)] + ["X", "MT"] + [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrM", "chrMT"])
        main_src_contigs = [r for r in bam.references if r in keep_set]

    ct1, ct2 = float(ct5[0] / max(c5[0], 1)), float(ct5[1] / max(c5[1], 1))
    ga1, ga2 = float(ga3[0] / max(g3[0], 1)), float(ga3[1] / max(g3[1], 1))
    trim_bp = 7 if (rec.get("non_udg") or ct2 >= 0.02 or ga2 >= 0.02) else 2

    masked_bam.parent.mkdir(parents=True, exist_ok=True)
    m_tmp_dir = masked_bam.parent / f"mask_tmp_{sid}"
    if m_tmp_dir.exists():
        shutil.rmtree(m_tmp_dir)
    m_tmp_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(str(raw_bam), str(m_tmp_dir / f"m_{i:02d}_{c}.bam"), c, out_hdr, trim_bp) for i, c in enumerate(main_src_contigs)]
    with ProcessPoolExecutor(max_workers=min(workers, 12)) as ex:
        part_bams = list(ex.map(_mask_one_contig, jobs))
    tmp_out = masked_bam.with_name(masked_bam.name + ".tmp")
    subprocess.run([samtools, "cat", "-o", str(tmp_out)] + part_bams, check=True)
    subprocess.run([samtools, "index", "-@", "4", str(tmp_out)], check=True)
    tmp_out.replace(masked_bam)
    Path(str(tmp_out) + ".bai").replace(Path(str(masked_bam) + ".bai"))
    shutil.rmtree(m_tmp_dir, ignore_errors=True)
    log(f"[QC {sid}] sex={inferred_sex} cov22={cov22:.2f}x x/aut={x_ratio:.3f} len={mean_len:.1f} C>T1={ct1*100:.1f}% C>T2={ct2*100:.1f}% trim={trim_bp}bp chr_strip={has_chr}")
    return dict(
        sample_id=sid, genetic_id=rec["genetic_id"], era=rec["era"], site=rec["site"],
        inferred_sex=inferred_sex, build="GRCh37", chr_prefix_stripped=int(has_chr),
        cov_chr22=round(cov22, 4), cov_chrX=round(covx, 4), x_to_aut_ratio=round(x_ratio, 3),
        mean_read_len=round(mean_len, 1), ct_5p_pos1_pct=round(ct1 * 100, 2),
        ct_5p_pos2_pct=round(ct2 * 100, 2), ga_3p_pos1_pct=round(ga1 * 100, 2),
        ga_3p_pos2_pct=round(ga2 * 100, 2), trim_bp=trim_bp,
    )


def _pileup_one_chr(args_t: tuple) -> tuple[int, np.ndarray, np.ndarray]:
    import h5py as _h5py
    import pysam as _pysam
    ch, bam_str, haproh_ref_str = args_t
    with _h5py.File(f"{haproh_ref_str}/chr{ch}.hdf5", "r") as hf:
        pos = hf["variants/POS"][:]
        ref = decode_allele_arr(hf["variants/REF"][:])
        alt = decode_allele_arr(hf["variants/ALT"][:])
    n = len(pos)
    rc_arr = np.zeros(n, dtype=np.uint16)
    ac_arr = np.zeros(n, dtype=np.uint16)
    pos_map = {int(p): i for i, p in enumerate(pos)}
    with _pysam.AlignmentFile(bam_str, "rb") as bam:
        cname = str(ch) if str(ch) in bam.references else f"chr{ch}"
        for col in bam.pileup(cname, stepper="nofilter", min_base_quality=30, min_mapping_quality=30):
            idx = pos_map.get(col.reference_pos + 1)
            if idx is None:
                continue
            r, a = ref[idx], alt[idx]
            rc, ac = 0, 0
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b == r:
                    rc += 1
                elif b == a:
                    ac += 1
            rc_arr[idx] = min(rc, 65535)
            ac_arr[idx] = min(ac, 65535)
    return ch, rc_arr, ac_arr


def extract_raw_pileups(sid: str, masked_bam: Path, haproh_ref: Path, out_npz: Path, workers: int) -> None:
    if out_npz.exists():
        return
    t0 = time.time()
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    kw = {}
    with ProcessPoolExecutor(max_workers=min(workers, 11)) as ex:
        for ch, rc, ac in ex.map(_pileup_one_chr, [(ch, str(masked_bam), str(haproh_ref)) for ch in AUTOSOMES]):
            kw[f"rc_{ch}"] = rc
            kw[f"ac_{ch}"] = ac
    np.savez_compressed(out_npz, **kw)
    cov = sum(int(((kw[f"rc_{c}"] + kw[f"ac_{c}"]) > 0).sum()) for c in AUTOSOMES)
    log(f"[Pileup {sid}] Covered {cov:,} / ~1.15M 1240k sites (MQ>=30,BQ>=30) in {time.time()-t0:.1f}s")


def _ligate_and_extract_one_chr(args_t: tuple) -> tuple[int, np.ndarray, np.ndarray, int, int, int, int]:
    import h5py as _h5py
    from cyvcf2 import VCF as _VCF
    ch, chunk_bcfs, lig_bcf_str, lst_str, glimpse_ligate, bcftools, haproh_ref_str = args_t
    lig_bcf = Path(lig_bcf_str)
    if not (lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists()):
        Path(lst_str).write_text("\n".join(chunk_bcfs) + "\n")
        tmp_lig = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        res = subprocess.run([glimpse_ligate, "--input", lst_str, "--output", str(tmp_lig), "--threads", "1"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if res.returncode != 0:
            raise RuntimeError(f"GLIMPSE2_ligate failed chr{ch}: {res.stderr.decode('utf-8','ignore')[-400:]}")
        tmp_lig.replace(lig_bcf)
        subprocess.run([bcftools, "index", "-f", str(lig_bcf)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with _h5py.File(f"{haproh_ref_str}/chr{ch}.hdf5", "r") as hf:
        pos = hf["variants/POS"][:]
        ref = decode_allele_arr(hf["variants/REF"][:])
        alt = decode_allele_arr(hf["variants/ALT"][:])
    n = len(pos)
    pos_map = {int(p): i for i, p in enumerate(pos)}
    gp_arr = np.full((n, 3), np.nan, dtype=np.float32)
    gt_arr = np.full((n, 2), -1, dtype=np.int8)
    for v in _VCF(str(lig_bcf)):
        idx = pos_map.get(v.POS)
        if idx is None or len(v.ALT) != 1:
            continue
        r_v, a_v = v.REF.upper(), v.ALT[0].upper()
        gp = v.format("GP")[0]
        g = v.genotypes[0]
        if r_v == ref[idx] and a_v == alt[idx]:
            gp_arr[idx] = gp[:3]
            gt_arr[idx, 0], gt_arr[idx, 1] = g[0], g[1]
        elif r_v == alt[idx] and a_v == ref[idx]:
            gp_arr[idx] = gp[:3][::-1]
            gt_arr[idx, 0], gt_arr[idx, 1] = (1 - g[0] if g[0] >= 0 else -1), (1 - g[1] if g[1] >= 0 else -1)
    valid = np.isfinite(gp_arr[:, 0])
    mx = np.where(valid, np.nanmax(np.where(valid[:, None], gp_arr, 0.0), axis=1), 0.0)
    return ch, gp_arr, gt_arr, int((valid & (mx >= 0.99)).sum()), int((valid & (mx >= 0.90)).sum()), int(valid.sum()), n


def impute_one_genome(sid: str, sex: str, masked_bam: Path, work_dir: Path, glimpse_bin: Path, panel_dir: Path, haproh_ref: Path, bcftools: str, workers: int) -> dict:
    ckpt_dir = work_dir / "checkpoints"
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    ckpt_npz = ckpt_dir / f"{sid}.npz"
    qc_json = ckpt_dir / f"{sid}.imp_qc.json"
    if ckpt_npz.exists() and qc_json.exists():
        log(f"[GLIMPSE2 {sid}] Reusing existing checkpoint {ckpt_npz.name}")
        return json.loads(qc_json.read_text())

    t0 = time.time()
    avx = glimpse_bin / "GLIMPSE2_phase_avx512"
    glimpse_phase = str(avx if avx.exists() else (glimpse_bin / "GLIMPSE2_phase_static"))
    glimpse_ligate = str(glimpse_bin / "GLIMPSE2_ligate_static")
    chunks_dir = panel_dir / "glimpse2_chunks"
    ref_bin_dir = panel_dir / "glimpse2_ref"
    chunk_root = work_dir / "glimpse2_tmp" / sid
    lig_dir = work_dir / "ligated_tmp" / sid
    chunk_root.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    jobs, chr_bcfs = [], {}
    for ch in AUTOSOMES:
        lig_bcf = lig_dir / f"chr{ch}.ligated.bcf"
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
        chr_bcfs[ch] = bcfs

    if jobs:
        log(f"[GLIMPSE2 {sid}] Phasing {len(jobs)} chunks via {Path(glimpse_phase).name} ({workers} workers x --threads 1)...")

        def _run_chunk(job: tuple[int, Path, Path]) -> int:
            ch, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [glimpse_phase, "--bam-file", str(masked_bam), "--ind-name", sid,
                   "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1"]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if res.returncode != 0:
                raise RuntimeError(f"GLIMPSE2 failed chr{ch} {obcf.name}: {res.stderr.decode('utf-8','ignore')[-400:]}")
            tmp.replace(obcf)
            subprocess.run([bcftools, "index", "-f", str(obcf)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for fut in as_completed([ex.submit(_run_chunk, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 350 == 0 or done == len(jobs):
                    log(f"  [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

    lig_jobs = [
        (ch, [str(p) for p in chr_bcfs.get(ch, [])], str(lig_dir / f"chr{ch}.ligated.bcf"),
         str(lig_dir / f"chr{ch}.list"), glimpse_ligate, bcftools, str(haproh_ref))
        for ch in AUTOSOMES
    ]
    ckpt_kw = {}
    aut_gp99, aut_gp90, aut_val, aut_tot, chr3_gp99 = 0, 0, 0, 0, 0.0
    with ProcessPoolExecutor(max_workers=min(workers, 11)) as lex:
        for ch, gp_arr, gt_arr, g99, g90, nv, na in lex.map(_ligate_and_extract_one_chr, lig_jobs):
            aut_gp99 += g99; aut_gp90 += g90; aut_val += nv; aut_tot += na
            if ch == 3:
                chr3_gp99 = g99 / max(nv, 1)
            ckpt_kw[f"gp_{ch}"] = gp_arr
            ckpt_kw[f"gt_{ch}"] = gt_arr
    shutil.rmtree(chunk_root, ignore_errors=True)
    shutil.rmtree(lig_dir, ignore_errors=True)
    np.savez_compressed(ckpt_npz, **ckpt_kw)
    dt_min = (time.time() - t0) / 60.0
    res_qc = dict(
        sex=sex, glimpse_binary=Path(glimpse_phase).name, n_1240k_snps=aut_val,
        chr3_gp99_frac=round(chr3_gp99, 4), aut_gp99_frac=round(aut_gp99 / max(aut_val, 1), 4),
        aut_gp90_frac=round(aut_gp90 / max(aut_val, 1), 4),
        passes_ancibd_chr3_70pct=bool(chr3_gp99 >= 0.70), glimpse2_min=round(dt_min, 2),
    )
    qc_json.write_text(json.dumps(res_qc, indent=2))
    log(f"[GLIMPSE2 {sid}] Done in {dt_min:.1f} min | aut_GP99={res_qc['aut_gp99_frac']:.4f} chr3_GP99={res_qc['chr3_gp99_frac']:.4f}")
    return res_qc


def ensure_raw_aadr_ancient(aadr_dir: Path, recs: list[dict], dst: Path) -> None:
    if dst.exists():
        return
    aadr_snp = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = aadr_dir / "2M.geno.zst"
    chroms, bps, a1s, a2s, is_tv = [], [], [], [], []
    with aadr_snp.open(encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            chroms.append(int(p[1])); bps.append(int(p[3])); a1s.append(p[4]); a2s.append(p[5])
            is_tv.append((p[4] + p[5]) not in ("AG", "GA", "CT", "TC"))
    n_snp = len(chroms)
    size = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    ind_list = [ln.split()[0] for ln in aadr_ind.open(encoding="utf-8") if ln.strip()]
    imap = {x: i for i, x in enumerate(ind_list)}
    row_to_sid = {imap[r["genetic_id"]]: r["sample_id"] for r in recs}
    raw = {}
    with subprocess.Popen(["zstd", "-dc", str(aadr_geno)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert hdr[0] == b"TGENO" and int(hdr[2]) == n_snp
        for i in range(max(row_to_sid) + 1):
            buf = proc.stdout.read(size)
            if i in row_to_sid:
                raw[row_to_sid[i]] = lut[np.frombuffer(buf, dtype=np.uint8)].reshape(-1)[:n_snp].copy()
        proc.terminate()
        proc.wait()
    kw = dict(chrom=np.array(chroms, np.int16), bp=np.array(bps, np.int32),
              a1=np.array(a1s, "U1"), a2=np.array(a2s, "U1"), is_tv=np.array(is_tv, bool))
    for r in recs:
        kw[f"g_{r['sample_id']}"] = raw[r["sample_id"]]
    np.savez_compressed(dst, **kw)


def check_aadr_concordance(sid: str, raw_npz, pil_npz: Path, ckpt_npz: Path, haproh_ref: Path) -> dict:
    a_chr, a_bp, a_a1, a_a2, a_tv = raw_npz["chrom"], raw_npz["bp"], raw_npz["a1"], raw_npz["a2"], raw_npz["is_tv"]
    a_g = raw_npz[f"g_{sid}"]
    ckpt = np.load(str(ckpt_npz))
    pil = np.load(str(pil_npz))
    n_all = m_all = n_tv = m_tv = dp2_n = 0
    dp2_het = 0.0
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        gp = ckpt[f"gp_{ch}"]
        rc, ac = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
        is_tv_h = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        dp = rc.astype(np.int32) + ac.astype(np.int32)
        m2 = is_tv_h & (dp >= 2)
        dp2_n += int(m2.sum())
        if m2.any():
            r2, a2, d2 = rc[m2].astype(np.float64), ac[m2].astype(np.float64), dp[m2].astype(np.float64)
            dp2_het += float(np.sum(2.0 * r2 * a2 / (d2 * (d2 - 1.0))))
        cm = a_chr == ch
        pos_map = {int(p): i for i, p in enumerate(pos)}
        for bp, r_a1, r_a2, tv, g in zip(a_bp[cm], a_a1[cm], a_a2[cm], a_tv[cm], a_g[cm]):
            if g > 2:
                continue
            idx = pos_map.get(int(bp))
            if idx is None:
                continue
            g0, g1, g2 = gp[idx]
            if not np.isfinite(g0):
                continue
            if r_a1 == ref[idx] and r_a2 == alt[idx]:
                ga = 2 - int(g)
            elif r_a1 == alt[idx] and r_a2 == ref[idx]:
                ga = int(g)
            else:
                continue
            if g0 >= 0.99 or g2 >= 0.99:
                ok = int((0 if g0 >= 0.99 else 2) == ga)
                n_all += 1; m_all += ok
                if tv:
                    n_tv += 1; m_tv += ok
    res = dict(
        aadr_gp99_all_n=n_all, aadr_gp99_all_conc=round(m_all / max(n_all, 1), 5),
        aadr_gp99_tv_n=n_tv, aadr_gp99_tv_conc=round(m_tv / max(n_tv, 1), 5),
        raw_bam_dp2_tv_sites=dp2_n, raw_bam_dp2_tv_het=round(dp2_het / max(dp2_n, 1), 5),
    )
    log(f"[Conc {sid}] AADR GP99_TV={res['aadr_gp99_tv_conc']:.4f} (n={n_tv:,}) raw_dp2_het={res['raw_bam_dp2_tv_het']:.4f}")
    return res


def build_joint_hdf5(template_h5_dir: Path, recs: list[dict], ckpt_dir: Path, mod_ckpt_dir: Path, haproh_ref: Path, out_h5_dir: Path) -> list[str]:
    out_h5_dir.mkdir(parents=True, exist_ok=True)
    anc_gids = [r["genetic_id"] for r in recs]
    anc_ckpts = {r["genetic_id"]: np.load(str(ckpt_dir / f"{r['sample_id']}.npz")) for r in recs}
    z1 = np.load(str(mod_ckpt_dir / "modern_chr1.npz"))
    mod_gids = [str(x) for x in z1["gids"]]
    all_gids = anc_gids + mod_gids
    n_anc, n_mod = len(anc_gids), len(mod_gids)

    log(f"[HDF5] Building 22 joint ancIBD HDF5s ({n_anc} ancient + {n_mod} modern = {len(all_gids)} genomes)...")
    for ch in AUTOSOMES:
        dst = out_h5_dir / f"ch{ch}.h5"
        mz = np.load(str(mod_ckpt_dir / f"modern_chr{ch}.npz"))
        m_gp = mz["gp"]  # (n_ref, n_mod, 3)
        m_gt = mz["gt"]  # (n_ref, n_mod, 2)
        with h5py.File(str(template_h5_dir / f"ch{ch}.h5"), "r") as f_tpl, h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            t_pos = f_tpl["variants/POS"][:]
            t_ref = decode_allele_arr(f_tpl["variants/REF"][:])
            t_alt = decode_allele_arr(f_tpl["variants/ALT"][:])
            af_all = f_tpl["variants/AF_ALL"][:]
            v_map = f_tpl["variants/MAP"][:]

            ref_pos = hf["variants/POS"][:]
            ref_r = decode_allele_arr(hf["variants/REF"][:])
            ref_a = decode_allele_arr(hf["variants/ALT"][:])
            rmap = {int(p): i for i, p in enumerate(ref_pos)}

            n = len(t_pos)
            gp_out = np.full((n, len(all_gids), 3), np.nan, dtype=np.float32)
            gt_out = np.full((n, len(all_gids), 2), -1, dtype=np.int8)

            src_idx = np.full(n, -1, dtype=np.int64)
            flip_pol = np.zeros(n, dtype=bool)
            for i in range(n):
                ri = rmap.get(int(t_pos[i]))
                if ri is None:
                    continue
                if ref_r[ri] == t_ref[i] and ref_a[ri] == t_alt[i]:
                    src_idx[i] = ri
                elif ref_r[ri] == t_alt[i] and ref_a[ri] == t_ref[i]:
                    src_idx[i] = ri
                    flip_pol[i] = True
            same_m = (src_idx >= 0) & (~flip_pol)
            flip_m = (src_idx >= 0) & flip_pol

            # Ancient columns 0..n_anc-1
            for j, gid in enumerate(anc_gids):
                gp_s, gt_s = anc_ckpts[gid][f"gp_{ch}"], anc_ckpts[gid][f"gt_{ch}"]
                if same_m.any():
                    gp_out[same_m, j, :] = gp_s[src_idx[same_m]]
                    gt_out[same_m, j, :] = gt_s[src_idx[same_m]]
                if flip_m.any():
                    gp_out[flip_m, j, :] = gp_s[src_idx[flip_m]][:, ::-1]
                    g_fl = gt_s[src_idx[flip_m]]
                    gt_out[flip_m, j, :] = np.where(g_fl >= 0, 1 - g_fl, -1)

            # Modern columns n_anc..len-1 (vectorized!)
            if same_m.any():
                gp_out[same_m, n_anc:, :] = m_gp[src_idx[same_m]]
                gt_out[same_m, n_anc:, :] = m_gt[src_idx[same_m]]
            if flip_m.any():
                gp_out[flip_m, n_anc:, :] = m_gp[src_idx[flip_m]][:, :, ::-1]
                g_fl = m_gt[src_idx[flip_m]]
                gt_out[flip_m, n_anc:, :] = np.where(g_fl >= 0, 1 - g_fl, -1)

            # Fill any rare missing site with HWE prior
            na = ~np.isfinite(gp_out[:, :, 0])
            if na.any():
                p_na = np.clip(af_all, 1e-4, 1.0 - 1e-4)[:, None]
                p_b = np.broadcast_to(p_na, (n, len(all_gids)))
                gp_out[:, :, 0] = np.where(na, (1.0 - p_b) ** 2, gp_out[:, :, 0])
                gp_out[:, :, 1] = np.where(na, 2.0 * p_b * (1.0 - p_b), gp_out[:, :, 1])
                gp_out[:, :, 2] = np.where(na, p_b ** 2, gp_out[:, :, 2])
                gt_out = np.where(na[:, :, None], 0, gt_out)

            with h5py.File(str(dst), "w") as fout:
                fout.create_dataset("samples", data=np.array(all_gids, dtype="S"))
                cg = fout.create_group("calldata")
                cg.create_dataset("GP", data=gp_out, compression="gzip", compression_opts=4)
                cg.create_dataset("GT", data=gt_out, compression="gzip", compression_opts=4)
                vg = fout.create_group("variants")
                vg.create_dataset("POS", data=t_pos)
                vg.create_dataset("MAP", data=v_map)
                vg.create_dataset("AF_ALL", data=af_all)
                vg.create_dataset("REF", data=f_tpl["variants/REF"][:])
                vg.create_dataset("ALT", data=f_tpl["variants/ALT"][:])
    return all_gids


def call_diploid_gp_roh(h5_dir: Path, sample_gids: list[str]) -> tuple[dict[str, dict], list[dict]]:
    tracts_all: list[dict] = []
    per_ind: dict[str, list[float]] = {g: [] for g in sample_gids}
    eps, r_in, r_out = 0.005, 1.0, 10.0

    for ch in AUTOSOMES:
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as f:
            pos = f["variants/POS"][:]
            v_map = f["variants/MAP"][:]
            af = np.clip(f["variants/AF_ALL"][:], 0.01, 0.99)
            gp_all = f["calldata/GP"][:]
        keep, last_m = [], -1.0
        for i in range(len(pos)):
            if v_map[i] - last_m >= 0.0005:
                keep.append(i); last_m = float(v_map[i])
        idx = np.array(keep, dtype=np.int64)
        m_s = v_map[idx]
        p_s = af[idx].astype(np.float64)
        q_s = 1.0 - p_s
        r0 = (1.0 - eps) / q_s + eps
        r1 = np.full_like(p_s, eps)
        r2 = (1.0 - eps) / p_s + eps
        dm = np.maximum(np.diff(m_s), 1e-6)
        lp01 = np.log(np.clip(1.0 - np.exp(-r_in * dm), 1e-9, 0.5))
        lp00 = np.log(1.0 - np.exp(lp01))
        lp10 = np.log(np.clip(1.0 - np.exp(-r_out * dm), 1e-9, 0.5))
        lp11 = np.log(1.0 - np.exp(lp10))
        n = len(idx)

        for j, gid in enumerate(sample_gids):
            gp = gp_all[idx, j, :].astype(np.float64)
            llr = np.log(np.clip(gp[:, 0] * r0 + gp[:, 1] * r1 + gp[:, 2] * r2, 1e-9, 1e6))
            dp0, dp1 = 0.0, math.log(0.05) + llr[0]
            bt = np.zeros((n, 2), dtype=np.int8)
            for t in range(1, n):
                c00, c10 = dp0 + lp00[t - 1], dp1 + lp10[t - 1]
                nd0, bt[t, 0] = (c00, 0) if c00 >= c10 else (c10, 1)
                c01, c11 = dp0 + lp01[t - 1], dp1 + lp11[t - 1]
                nd1, bt[t, 1] = (c01 + llr[t], 0) if c01 >= c11 else (c11 + llr[t], 1)
                dp0, dp1 = nd0, nd1
            path = np.zeros(n, dtype=np.int8)
            st = 1 if dp1 > dp0 else 0
            path[-1] = st
            for t in range(n - 1, 0, -1):
                st = int(bt[t, st])
                path[t - 1] = st
            i0 = 0
            while i0 < n:
                if path[i0] == 1:
                    i1 = i0
                    while i1 + 1 < n and path[i1 + 1] == 1:
                        i1 += 1
                    len_cm = float((m_s[i1] - m_s[i0]) * 100.0)
                    if len_cm >= 4.0 and (i1 - i0 + 1) >= 40:
                        per_ind[gid].append(len_cm)
                        tracts_all.append(dict(
                            genetic_id=gid, chrom=ch,
                            start_bp=int(pos[idx[i0]]), end_bp=int(pos[idx[i1]]),
                            start_cm=round(float(m_s[i0] * 100.0), 2),
                            end_cm=round(float(m_s[i1] * 100.0), 2),
                            len_cm=round(len_cm, 2), n_spaced_snps=int(i1 - i0 + 1),
                        ))
                    i0 = i1 + 1
                else:
                    i0 += 1

    summ = {}
    for gid in sample_gids:
        lens = np.array(per_ind[gid], dtype=np.float64)
        summ[gid] = dict(
            roh_n_ge4=int((lens >= 4.0).sum()),
            roh_sum_ge4_cm=round(float(lens[lens >= 4.0].sum()), 2) if len(lens) else 0.0,
            roh_n_ge8=int((lens >= 8.0).sum()),
            roh_sum_ge8_cm=round(float(lens[lens >= 8.0].sum()), 2) if len(lens) else 0.0,
            roh_n_ge12=int((lens >= 12.0).sum()),
            roh_sum_ge12_cm=round(float(lens[lens >= 12.0].sum()), 2) if len(lens) else 0.0,
            roh_max_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
        )
    return summ, tracts_all


def _ancibd_chr_worker(args_t: tuple) -> tuple[int, list[dict]]:
    ch, h5_prefix, all_samples, run_pairs, min_cm = args_t
    from ancIBD.run import hapBLOCK_chroms
    df = hapBLOCK_chroms(
        folder_in=h5_prefix, iids=all_samples, run_iids=run_pairs, ch=ch,
        folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
        h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
        p_col="variants/AF_ALL", min_cm=min_cm, IBD2=True,
    )
    if df is None or len(df) == 0:
        return ch, []
    return ch, df.to_dict(orient="records")


def audit_ancibd_tracts(tdf, h5_dir: Path, pil_dir: Path, haproh_ref: Path, recs: list[dict], all_gids: list[str], pop_map: dict[str, str]) -> list[dict]:
    """Audit every density-filtered (>=220 SNPs/cM) >=4 cM ancIBD tract involving an ancient genome:
    GP>=0.99 IBS0 (in vs out), phase-free GP-Cotterman LLR, and imputation-free raw BAM TV mismatch!"""
    if len(tdf) == 0:
        return []
    anc_set = {r["genetic_id"] for r in recs}
    sid_by_gid = {r["genetic_id"]: r["sample_id"] for r in recs}
    s2idx = {g: i for i, g in enumerate(all_gids)}
    pils = {r["genetic_id"]: np.load(str(pil_dir / f"{r['sample_id']}.npz")) for r in recs}

    sub_df = tdf[(tdf["passes_snp_cm_220"] == 1) & (tdf["iid1"].isin(anc_set) | tdf["iid2"].isin(anc_set))].copy()
    if len(sub_df) == 0:
        return []

    rows = []
    for ch, grp in sub_df.groupby("ch"):
        ch = int(ch)
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as f_h5, h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = f_h5["variants/POS"][:]
            af = np.clip(f_h5["variants/AF_ALL"][:], 1e-3, 1.0 - 1e-3)
            ref = decode_allele_arr(f_h5["variants/REF"][:])
            alt = decode_allele_arr(f_h5["variants/ALT"][:])
            is_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
            gp_all = f_h5["calldata/GP"][:]

            rpos = hf["variants/POS"][:]
            rmap = {int(p): i for i, p in enumerate(rpos)}
            h5_to_ref = np.array([rmap.get(int(p), -1) for p in pos], dtype=np.int64)
            has_ref = h5_to_ref >= 0

            q, p = 1.0 - af, af
            hwe = np.stack([q * q, 2 * p * q, p * p], axis=-1)
            P0 = hwe[:, :, None] * hwe[:, None, :]
            P1 = np.zeros((len(pos), 3, 3), dtype=np.float64)
            P1[:, 0, 0] = q ** 3; P1[:, 0, 1] = P1[:, 1, 0] = p * (q ** 2)
            P1[:, 1, 1] = p * q; P1[:, 1, 2] = P1[:, 2, 1] = (p ** 2) * q; P1[:, 2, 2] = p ** 3
            eps = 1e-3
            R1 = ((1.0 - eps) * P1 + eps * P0) / np.maximum(P0, 1e-12)

            for _, tr in grp.iterrows():
                id1, id2 = str(tr["iid1"]), str(tr["iid2"])
                ia, ib = s2idx[id1], s2idx[id2]
                s_bp, e_bp = int(tr["StartBP"]), int(tr["EndBP"])
                in_m = (pos >= s_bp) & (pos <= e_bp)
                out_m = ~in_m

                ga, gb = gp_all[:, ia, :], gp_all[:, ib, :]
                hom_both = ((ga[:, 0] >= 0.99) | (ga[:, 2] >= 0.99)) & ((gb[:, 0] >= 0.99) | (gb[:, 2] >= 0.99))
                oh = ((ga[:, 0] >= 0.99) & (gb[:, 2] >= 0.99)) | ((ga[:, 2] >= 0.99) & (gb[:, 0] >= 0.99))
                in_hom = int((in_m & hom_both).sum()); in_oh = int((in_m & oh).sum())
                out_hom = int((out_m & hom_both).sum()); out_oh = int((out_m & oh).sum())
                in_tv_hom = int((in_m & is_tv & hom_both).sum()); in_tv_oh = int((in_m & is_tv & oh).sum())
                out_tv_hom = int((out_m & is_tv & hom_both).sum()); out_tv_oh = int((out_m & is_tv & oh).sum())

                # Phase-free GP-Cotterman LLR inside window (every 4th SNP to curb LD)
                in_idx = np.flatnonzero(in_m)[::4]
                if len(in_idx) >= 20:
                    w_ab = ga[in_idx, :, None] * gb[in_idx, None, :]
                    lik1 = np.clip(np.sum(w_ab * R1[in_idx], axis=(1, 2)), 1e-9, 1e6)
                    gp_llr = float(np.sum(np.log(lik1)))
                else:
                    gp_llr = 0.0

                # Imputation-free raw BAM TV mismatch (for ancient x modern: raw BAM allele freq vs modern GP>=0.99 alt/2;
                # for ancient x ancient: raw BAM x raw BAM!)
                def _raw_alt_freq(gid: str) -> tuple[np.ndarray, np.ndarray]:
                    if gid in anc_set:
                        rc = np.zeros(len(pos), dtype=np.float64)
                        ac = np.zeros(len(pos), dtype=np.float64)
                        rc[has_ref] = pils[gid][f"rc_{ch}"][h5_to_ref[has_ref]]
                        ac[has_ref] = pils[gid][f"ac_{ch}"][h5_to_ref[has_ref]]
                        dp = rc + ac
                        ok = dp >= 1
                        x = np.where(ok, ac / np.maximum(dp, 1.0), 0.0)
                        return ok, x
                    else:
                        gj = gp_all[:, s2idx[gid], :]
                        ok = gj.max(axis=1) >= 0.99
                        x = np.where(gj[:, 2] >= 0.99, 1.0, np.where(gj[:, 1] >= 0.99, 0.5, 0.0))
                        return ok, x

                oka, xa = _raw_alt_freq(id1)
                okb, xb = _raw_alt_freq(id2)
                mm_mask = is_tv & oka & okb
                mi, mo = mm_mask & in_m, mm_mask & out_m
                in_raw_n, out_raw_n = int(mi.sum()), int(mo.sum())
                in_mm = float(np.mean(xa[mi] * (1.0 - xb[mi]) + (1.0 - xa[mi]) * xb[mi])) if in_raw_n >= 10 else float("nan")
                out_mm = float(np.mean(xa[mo] * (1.0 - xb[mo]) + (1.0 - xa[mo]) * xb[mo])) if out_raw_n >= 50 else float("nan")
                mm_ratio = round(in_mm / out_mm, 3) if (np.isfinite(in_mm) and np.isfinite(out_mm) and out_mm > 0) else "NA"

                rows.append(dict(
                    id1=id1, pop1=pop_map.get(id1, "?"), id2=id2, pop2=pop_map.get(id2, "?"),
                    chrom=ch, start_bp=s_bp, end_bp=e_bp,
                    len_cm=round(float(tr["lengthM"]) * 100.0, 2),
                    n_snps=int(tr["length"]), snp_per_cm=round(float(tr["snp_per_cm"]), 1),
                    in_gp99_hom=in_hom, in_gp99_oh=in_oh,
                    in_gp99_oh_pct=round(100.0 * in_oh / max(in_hom, 1), 3),
                    out_gp99_oh_pct=round(100.0 * out_oh / max(out_hom, 1), 3),
                    in_gp99_tv_oh_pct=round(100.0 * in_tv_oh / max(in_tv_hom, 1), 3),
                    out_gp99_tv_oh_pct=round(100.0 * out_tv_oh / max(out_tv_hom, 1), 3),
                    gp_cotterman_llr=round(gp_llr, 2),
                    raw_bam_tv_in_n=in_raw_n,
                    raw_bam_tv_in_mm=round(in_mm, 4) if np.isfinite(in_mm) else "NA",
                    raw_bam_tv_out_mm=round(out_mm, 4) if np.isfinite(out_mm) else "NA",
                    raw_bam_tv_ratio=mm_ratio,
                ))
    rows.sort(key=lambda r: -r["len_cm"])
    return rows


def run_phased_african_tract_dissection(
    h5_dir: Path, aadr_dir: Path, all_gids: list[str], pop_map: dict[str, str], anc_gids: list[str]
) -> tuple[list[dict], list[dict]]:
    """Scan individual PHASED chromosomes (hap 0 & hap 1 separately!) across the 9 imputed ancient
    burials and 161 modern genomes on archaic-excluded human-derived SSA 1240K sites, using our
    exact N=4-matched carried-only East/Nilotic vs West African polarity classifier."""
    log("[Phased-SSA] Streaming archaic + African/Eurasian reference freqs from AADR 2M for 1240K phased scan...")
    aadr_snp = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_anno = aadr_dir / "v66.p1_1240K.aadr.PUB.anno"
    aadr_geno = aadr_dir / "2M.geno.zst"

    ind_ids = [ln.split()[0] for ln in aadr_ind.open(encoding="utf-8") if ln.strip()]
    imap = {g: i for i, g in enumerate(ind_ids)}
    refs = {k: [] for k in ["Chimp", "Altai", "Vind", "Den", "EUR", "EAS", "WestCal", "EastPure4", "HornMota"]}
    refs["Chimp"] = ["Chimp.REF"]; refs["Altai"] = ["AltaiNeanderthal.DG"]
    refs["Vind"] = ["Vindija.DG"]; refs["Den"] = ["Denisova3.DG"]
    refs["EastPure4"] = ["mota.DG"]; refs["HornMota"] = ["mota.DG"]
    with aadr_anno.open(encoding="utf-8", errors="replace") as f:
        f.readline()
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= 47:
                continue
            g, bp, grp = c[0].strip(), c[10].strip(), c[14].strip()
            if bp in ("0", "0.0") and g.endswith(".DG") and g in imap:
                if grp in ("CEU", "GBR") and len(refs["EUR"]) < 50: refs["EUR"].append(g)
                elif grp in ("CHB", "Han") and len(refs["EAS"]) < 50: refs["EAS"].append(g)
                elif grp in ("GWD", "MSL") and len(refs["WestCal"]) < 60: refs["WestCal"].append(g)
                elif grp in ("Dinka", "Luo"): refs["EastPure4"].append(g)
                elif grp in ("Masai", "Kenya_Somali"): refs["HornMota"].append(g)

    chrs_a, bps_a, a1_a, a2_a = [], [], [], []
    with aadr_snp.open(encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            chrs_a.append(int(p[1])); bps_a.append(int(p[3])); a1_a.append(p[4]); a2_a.append(p[5])
    chrs_a = np.array(chrs_a, np.int16); bps_a = np.array(bps_a, np.int32)
    a1_a = np.array(a1_a, "U1"); a2_a = np.array(a2_a, "U1")
    n_snp = len(chrs_a)
    rlen = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    want = {imap[g]: g for lst in refs.values() for g in lst}
    raw = {}
    with subprocess.Popen(["zstd", "-dc", str(aadr_geno)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        proc.stdout.read(48)
        for i in range(max(want) + 1):
            buf = proc.stdout.read(rlen)
            if i in want:
                raw[want[i]] = lut[np.frombuffer(buf, dtype=np.uint8)].reshape(-1)[:n_snp].copy()
        proc.terminate()
        proc.wait()

    # Polarize on AADR 2M
    gc = raw["Chimp.REF"]
    arch = np.stack([raw["AltaiNeanderthal.DG"], raw["Vindija.DG"], raw["Denisova3.DG"]], axis=0)
    a_cal = (arch != 3).sum(0)
    anc0 = (a_cal >= 2) & ((arch == 0).sum(0) == a_cal) & ((gc == 0) | (gc == 3))
    anc2 = (a_cal >= 2) & ((arch == 2).sum(0) == a_cal) & ((gc == 2) | (gc == 3))
    anc_ok = anc0 | anc2

    def raw_daf(gids_l: list[str]) -> tuple[np.ndarray, np.ndarray]:
        G = np.stack([raw[g] for g in gids_l])
        ok = G != 3; nc = ok.sum(0).astype(np.float64)
        k = np.where(ok, G, 0).sum(0).astype(np.float64)
        f = np.where(nc > 0, k / (2.0 * np.maximum(nc, 1.0)), np.nan)
        return np.where(anc2, 1.0 - f, f), nc

    de, _ = raw_daf(refs["EUR"])
    da, _ = raw_daf(refs["EAS"])
    dw, _ = raw_daf(refs["WestCal"])
    dep, nep = raw_daf(refs["EastPure4"])
    dhm, _ = raw_daf(refs["HornMota"])
    dmax = np.maximum.reduce([np.nan_to_num(dw), np.nan_to_num(dep), np.nan_to_num(dhm)])
    ssa_2m = anc_ok & (de <= 0.01) & (da <= 0.01) & (dmax >= 0.15)

    ks8 = np.arange(9)
    log_q8 = np.log((ks8 + 1.0) / 10.0)
    binom8 = np.array([comb(8, k) for k in ks8], dtype=np.float64)
    pw_c = np.clip(np.nan_to_num(dw, nan=0.0), 0.0, 1.0)[:, None]
    lw_n4 = (binom8[None, :] * (pw_c ** ks8[None, :]) * ((1.0 - pw_c) ** (8 - ks8[None, :])) * log_q8[None, :]).sum(axis=1)
    k_ep = np.round(np.nan_to_num(dep, nan=0.0) * 2.0 * np.maximum(nep, 1.0))
    le_n4 = np.log((k_ep + 1.0) / (2.0 * np.maximum(nep, 1.0) + 2.0))

    # Build lookup of (chrom, bp) -> (derived_allele_base, ll_diff_e_minus_w, is_tv)
    ssa_lookup: dict[int, dict[int, tuple[str, float, bool]]] = defaultdict(dict)
    for idx in np.flatnonzero(ssa_2m):
        ch = int(chrs_a[idx]); bp = int(bps_a[idx])
        # AADR code 0 = hom A2, code 2 = hom A1; if anc2 then A1 is ancestral => derived is A2; if anc0 then A2 is ancestral => derived is A1
        der_base = str(a2_a[idx]) if anc2[idx] else str(a1_a[idx])
        tv_b = (str(a1_a[idx]) + str(a2_a[idx])) not in ("AG", "GA", "CT", "TC")
        ssa_lookup[ch][bp] = (der_base, float(le_n4[idx] - lw_n4[idx]), tv_b)

    anc_set = set(anc_gids)
    tracts_rows = []
    per_ind_stats = {g: dict(tot_mb=0.0, n_tracts=0, n_ge4=0, n_ge8=0, max_mb=0.0, n_e=0, n_w=0, n_sh=0, der_sum=0, der_n=0) for g in all_gids}

    for ch in AUTOSOMES:
        lkp = ssa_lookup[ch]
        if not lkp:
            continue
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as fh:
            pos = fh["variants/POS"][:]
            ref = decode_allele_arr(fh["variants/REF"][:])
            alt = decode_allele_arr(fh["variants/ALT"][:])
            gt = fh["calldata/GT"][:]  # (n_snps, n_samps, 2)
        h_idx, der_is_alt, ll_vec, tv_vec = [], [], [], []
        for i in range(len(pos)):
            hit = lkp.get(int(pos[i]))
            if hit is None:
                continue
            db, lld, tvb = hit
            if db == alt[i]:
                h_idx.append(i); der_is_alt.append(1); ll_vec.append(lld); tv_vec.append(tvb)
            elif db == ref[i]:
                h_idx.append(i); der_is_alt.append(0); ll_vec.append(lld); tv_vec.append(tvb)
        if len(h_idx) < 20:
            continue
        h_idx = np.array(h_idx, np.int64)
        der_is_alt = np.array(der_is_alt, np.int8)
        ll_vec = np.array(ll_vec, np.float64)
        tv_vec = np.array(tv_vec, bool)
        s_pos = pos[h_idx]
        gt_sub = gt[h_idx]  # (n_ssa_chr, n_samps, 2)

        # Build 2 Mb non-overlapping windows on s_pos (>=8 SSA sites)
        max_bp = int(s_pos.max())
        wins = []
        for st in range(0, max_bp, 2_000_000):
            en = st + 2_000_000
            wi = np.flatnonzero((s_pos >= st) & (s_pos < en))
            if len(wi) >= 8:
                wins.append((st, en, wi))

        for j, gid in enumerate(all_gids):
            for hap in (0, 1):
                alleles = gt_sub[:, j, hap]
                is_der = (alleles == der_is_alt)
                per_ind_stats[gid]["der_sum"] += int(is_der.sum())
                per_ind_stats[gid]["der_n"] += len(is_der)
                # On a single phased haploid chromosome, a true African segment has ~16-22% derived carriage!
                # Threshold: >= 0.10 derived fraction AND >= 3 derived sites per 2 Mb window!
                hits = []
                for st, en, wi in wins:
                    nd = int(is_der[wi].sum())
                    frac = nd / len(wi)
                    if frac >= 0.10 and nd >= 3:
                        hits.append((st, en))
                # Merge adjacent/<=2 Mb gap windows on the same haplotype!
                merged = []
                for st, en in hits:
                    if merged and st - merged[-1][1] <= 2_000_000:
                        merged[-1] = (merged[-1][0], en)
                    else:
                        merged.append((st, en))
                for st, en in merged:
                    len_mb = (en - st) / 1e6
                    ti = np.flatnonzero((s_pos >= st) & (s_pos < en))
                    nd = int(is_der[ti].sum())
                    frac = nd / max(len(ti), 1)
                    pos_t = ti[is_der[ti]]
                    ll_ew = float(ll_vec[pos_t].sum()) if len(pos_t) >= 4 else 0.0
                    pol = "East_Nilotic_Mota" if ll_ew >= 1.5 else ("West_African" if ll_ew <= -1.5 else "Shared_SSA")
                    ps = per_ind_stats[gid]
                    ps["tot_mb"] += len_mb; ps["n_tracts"] += 1
                    ps["max_mb"] = max(ps["max_mb"], len_mb)
                    if len_mb >= 4.0: ps["n_ge4"] += 1
                    if len_mb >= 8.0: ps["n_ge8"] += 1
                    if pol == "East_Nilotic_Mota": ps["n_e"] += 1
                    elif pol == "West_African": ps["n_w"] += 1
                    else: ps["n_sh"] += 1
                    if gid in anc_set or len_mb >= 8.0:
                        tracts_rows.append(dict(
                            genetic_id=gid, group=pop_map.get(gid, "?"), hap=hap, chrom=ch,
                            start_mb=round(st / 1e6, 2), end_mb=round(en / 1e6, 2), len_mb=round(len_mb, 1),
                            n_ssa_sites=len(ti), n_der=nd, der_frac=round(frac, 4),
                            ll_east_vs_west=round(ll_ew, 2), corridor_call=pol,
                        ))

    summ_rows = []
    for gid in all_gids:
        ps = per_ind_stats[gid]
        e, w = ps["n_e"], ps["n_w"]
        summ_rows.append(dict(
            genetic_id=gid, group=pop_map.get(gid, "?"),
            phased_ssa_der_frac=round(ps["der_sum"] / max(ps["der_n"], 1), 5),
            n_phased_tracts=ps["n_tracts"], total_phased_mb=round(ps["tot_mb"], 1),
            n_ge4_mb=ps["n_ge4"], n_ge8_mb=ps["n_ge8"], max_tract_mb=round(ps["max_mb"], 1),
            east_tracts=e, west_tracts=w, shared_tracts=ps["n_sh"],
            east_pct=round(100.0 * e / (e + w), 1) if (e + w) > 0 else "NA",
        ))
    tracts_rows.sort(key=lambda r: (0 if r["genetic_id"] in anc_set else 1, -r["len_mb"]))
    return summ_rows, tracts_rows


def main() -> None:
    global h5py, pd, pysam, VCF
    import h5py as _h5py
    import pandas as _pd
    import pysam as _pysam
    from cyvcf2 import VCF as _VCF
    h5py, pd, pysam, VCF = _h5py, _pd, _pysam, _VCF

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--hs37-fa", type=Path, required=True)
    ap.add_argument("--haproh-ref", type=Path, required=True)
    ap.add_argument("--template-h5", type=Path, required=True)
    ap.add_argument("--aria2c", type=str, required=True)
    ap.add_argument("--sam-dump", type=str, required=True)
    ap.add_argument("--samtools", type=str, required=True)
    ap.add_argument("--bcftools", type=str, required=True)
    ap.add_argument("--within-pairs-tsv", type=Path, required=True, help="Study 52 Stage-1 within_palestinian_pairs.tsv")
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    t0 = time.time()
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    # Verify modern Beagle checkpoints exist
    mod_ckpt_dir = args.work / "modern_ckpts"
    if not all((mod_ckpt_dir / f"modern_chr{c}.npz").exists() for c in AUTOSOMES):
        raise RuntimeError("Missing modern Beagle checkpoints; run stage2_phase_moderns.py first.")

    raw_anc_npz_path = args.work / "raw_ancient_10.npz"
    ensure_raw_aadr_ancient(args.aadr_dir, TARGETS, raw_anc_npz_path)
    raw_npz = np.load(str(raw_anc_npz_path))

    log("Querying NCBI efetch XML for 10 Stage-2 AWS S3 SRA Normalized runs...")
    ncbi_cat = fetch_ncbi_sra_catalog([r["run"] for r in TARGETS])

    dl_dir = args.work / "bams_raw"
    mask_dir = args.work / "bams_masked"
    pil_dir = args.work / "pileups"
    ckpt_dir = args.work / "checkpoints"
    for _d in (dl_dir, mask_dir, pil_dir, ckpt_dir):
        _d.mkdir(parents=True, exist_ok=True)

    prov_rows, qc_rows = [], []

    def _is_done(r: dict) -> bool:
        s = r["sample_id"]
        return (
            (ckpt_dir / f"{s}.npz").exists()
            and (ckpt_dir / f"{s}.bam_qc.json").exists()
            and (ckpt_dir / f"{s}.imp_qc.json").exists()
            and (pil_dir / f"{s}.npz").exists()
            and (dl_dir / f"{s}.download.json").exists()
        )

    pending = [r for r in TARGETS if not _is_done(r)]
    for r in TARGETS:
        if _is_done(r):
            sid = r["sample_id"]
            log(f"[RESUME {sid}] Reusing completed checkpoint, pileup, QC, and provenance.")
            prov_rows.append(json.loads((dl_dir / f"{sid}.download.json").read_text()))
            bqc = json.loads((ckpt_dir / f"{sid}.bam_qc.json").read_text())
            iqc = json.loads((ckpt_dir / f"{sid}.imp_qc.json").read_text())
            conc = check_aadr_concordance(sid, raw_npz, pil_dir / f"{sid}.npz", ckpt_dir / f"{sid}.npz", args.haproh_ref)
            qc_rows.append({**bqc, **iqc, **conc})

    # Overlap downloading genome i+1 while running QC/pileup/GLIMPSE2 on genome i for pending genomes!
    if pending:
        with ThreadPoolExecutor(max_workers=1) as dl_ex:
            next_fut = dl_ex.submit(
                download_and_reconstruct_bam, pending[0], dl_dir, args.aria2c, args.sam_dump, args.samtools,
                ncbi_cat.get(pending[0]["run"]), 8,
            )
            for i, rec in enumerate(pending):
                sid = rec["sample_id"]
                pmeta = next_fut.result()
                prov_rows.append(pmeta)
                if i + 1 < len(pending):
                    nxt = pending[i + 1]
                    next_fut = dl_ex.submit(
                        download_and_reconstruct_bam, nxt, dl_dir, args.aria2c, args.sam_dump, args.samtools,
                        ncbi_cat.get(nxt["run"]), 6,
                    )
                qc_cache = ckpt_dir / f"{sid}.bam_qc.json"
                raw_bam = dl_dir / rec["filename"]
                masked_bam = mask_dir / f"{sid}.masked.bam"
                bqc = audit_and_mask_bam(rec, raw_bam, masked_bam, args.hs37_fa, args.samtools, args.workers)
                qc_cache.write_text(json.dumps(bqc, indent=2))
                raw_bam.unlink(missing_ok=True)
                Path(str(raw_bam) + ".bai").unlink(missing_ok=True)
                extract_raw_pileups(sid, masked_bam, args.haproh_ref, pil_dir / f"{sid}.npz", args.workers)
                iqc = impute_one_genome(sid, bqc["inferred_sex"], masked_bam, args.work, args.glimpse_bin,
                                        args.panel_dir, args.haproh_ref, args.bcftools, args.workers)
                masked_bam.unlink(missing_ok=True)
                Path(str(masked_bam) + ".bai").unlink(missing_ok=True)
                conc = check_aadr_concordance(sid, raw_npz, pil_dir / f"{sid}.npz", ckpt_dir / f"{sid}.npz", args.haproh_ref)
                qc_rows.append({**bqc, **iqc, **conc})

    write_tsv(args.out / "stage2_provenance.tsv", prov_rows, list(prov_rows[0].keys()))

    # Build joint 170-genome HDF5 (9 ancient + 161 modern)
    h5_dir = args.work / "ancibd_h5"
    all_gids = build_joint_hdf5(args.template_h5, TARGETS, ckpt_dir, mod_ckpt_dir, args.haproh_ref, h5_dir)
    anc_gids = [r["genetic_id"] for r in TARGETS]
    mod_gids = all_gids[len(anc_gids):]

    # Build population map
    pop_map = {r["genetic_id"]: r["era"] for r in TARGETS}
    with (args.work / "modern_161_roster.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pop_map[r["genetic_id"]] = f"Mod_{r['pop']}"

    # Diploid GP-ROH across all 171 genomes
    log(f"[GP-ROH] Calling diploid GP-ROH (>=4 cM) across all {len(all_gids)} genomes...")
    roh_summ, roh_tracts = call_diploid_gp_roh(h5_dir, all_gids)
    for r in qc_rows:
        r.update(roh_summ[r["genetic_id"]])
    write_tsv(args.out / "stage2_qc_and_roh.tsv", qc_rows, list(qc_rows[0].keys()))

    mod_roh_rows = [dict(genetic_id=g, group=pop_map[g], **roh_summ[g]) for g in all_gids]
    write_tsv(args.out / "stage2_all_gp_roh_summary.tsv", mod_roh_rows, list(mod_roh_rows[0].keys()))
    anc_roh_tracts = [rt for rt in roh_tracts if rt["genetic_id"] in set(anc_gids)]
    if anc_roh_tracts:
        write_tsv(args.out / "stage2_ancient_gp_roh_tracts.tsv", anc_roh_tracts, list(anc_roh_tracts[0].keys()))

    # Build ancIBD pair list: 36 ancient x ancient + 1,449 ancient x modern + 8 HGDP Palestinian kin controls + 15 unrelated Palestinian pairs
    run_pairs = []
    for i in range(len(anc_gids)):
        for j in range(i + 1, len(anc_gids)):
            run_pairs.append((anc_gids[i], anc_gids[j]))
    for a in anc_gids:
        for m in mod_gids:
            run_pairs.append((a, m))
    pal_kin_pairs = []
    with args.within_pairs_tsv.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["is_close_rel"] == "1":
                pal_kin_pairs.append((r["id1"], r["id2"]))
                run_pairs.append((r["id1"], r["id2"]))
    # Add 15 unrelated Palestinian pairs as modern baseline
    pal_list = [g for g in mod_gids if pop_map[g] == "Mod_Palestinian"]
    kin_set = {tuple(sorted(p)) for p in pal_kin_pairs}
    unrel_added = 0
    for i in range(0, len(pal_list) - 1, 2):
        pk = tuple(sorted((pal_list[i], pal_list[i + 1])))
        if pk not in kin_set:
            run_pairs.append(pk)
            unrel_added += 1
            if unrel_added >= 15:
                break

    log(f"[ancIBD] Running hapBLOCK_chroms (min_cm=4.0, IBD2=True) on {len(run_pairs)} pairs across 22 chromosomes...")
    t_ibd = time.time()
    h5_prefix = str(h5_dir / "ch")
    all_tracts = []
    with ProcessPoolExecutor(max_workers=min(args.workers, 11)) as ex:
        jobs = [(ch, h5_prefix, all_gids, run_pairs, 4.0) for ch in AUTOSOMES]
        for ch, recs_ch in ex.map(_ancibd_chr_worker, jobs):
            all_tracts.extend(recs_ch)
    log(f"[ancIBD] Done in {time.time()-t_ibd:.1f}s | raw >=4 cM segments = {len(all_tracts)}")

    tdf = pd.DataFrame(all_tracts)
    if len(tdf):
        tdf["len_cm"] = tdf["lengthM"] * 100.0
        tdf["snp_per_cm"] = tdf["length"] / np.maximum(tdf["len_cm"], 1e-6)
        tdf["passes_snp_cm_220"] = (tdf["snp_per_cm"] >= 220.0).astype(int)
        tdf["pop1"] = tdf["iid1"].map(pop_map)
        tdf["pop2"] = tdf["iid2"].map(pop_map)
        tdf.to_csv(args.out / "stage2_ancibd_tracts_ge4cm.tsv", sep="\t", index=False)

    # Summarize ancient x modern & ancient x ancient sharing rates per (ancient, modern_group) stratum!
    clean = tdf[tdf["passes_snp_cm_220"] == 1].copy() if len(tdf) else pd.DataFrame()
    anc_set = set(anc_gids)
    # Pair-level summary for all ancient x ancient, all pal_kin controls, and any ancient x modern pair with >=1 tract!
    pair_rows = []
    by_pk = defaultdict(list)
    if len(clean):
        for _, r in clean.iterrows():
            by_pk[tuple(sorted((str(r["iid1"]), str(r["iid2"]))))].append(r)

    stratum_acc = defaultdict(lambda: dict(n_pairs=0, pairs_ge4=0, pairs_ge6=0, pairs_ge8=0, sum_cm_ge4=0.0, sum_cm_ge6=0.0, sum_cm_ge8=0.0, max_cm=0.0, n_segs_ge4=0, n_segs_ge6=0, n_segs_ge8=0))
    for a, b in run_pairs:
        pk = tuple(sorted((a, b)))
        segs = by_pk.get(pk, [])
        lens = [float(s["len_cm"]) for s in segs]
        s4 = sum(lens); s6 = sum(x for x in lens if x >= 6.0); s8 = sum(x for x in lens if x >= 8.0); s12 = sum(x for x in lens if x >= 12.0)
        mx = max(lens) if lens else 0.0
        # Identify pair class
        if a in anc_set and b in anc_set:
            pcls = "ancient_x_ancient"
        elif pk in kin_set:
            pcls = "ctrl_hgdp_pal_kin"
        elif a not in anc_set and b not in anc_set:
            pcls = "ctrl_hgdp_pal_unrel"
        else:
            pcls = "ancient_x_modern"
            anc_id, mod_id = (a, b) if a in anc_set else (b, a)
            sk = (anc_id, pop_map[anc_id], pop_map[mod_id])
            st = stratum_acc[sk]
            st["n_pairs"] += 1
            st["sum_cm_ge4"] += s4; st["sum_cm_ge6"] += s6; st["sum_cm_ge8"] += s8
            st["max_cm"] = max(st["max_cm"], mx)
            st["n_segs_ge4"] += len(lens)
            st["n_segs_ge6"] += sum(x >= 6.0 for x in lens)
            st["n_segs_ge8"] += sum(x >= 8.0 for x in lens)
            if s4 > 0: st["pairs_ge4"] += 1
            if s6 > 0: st["pairs_ge6"] += 1
            if s8 > 0: st["pairs_ge8"] += 1

        if pcls != "ancient_x_modern" or len(lens) > 0:
            pair_rows.append(dict(
                pair_class=pcls, id1=a, pop1=pop_map[a], id2=b, pop2=pop_map[b],
                n_ge4=len(lens), sum_ge4_cm=round(s4, 2),
                n_ge6=sum(x >= 6.0 for x in lens), sum_ge6_cm=round(s6, 2),
                n_ge8=sum(x >= 8.0 for x in lens), sum_ge8_cm=round(s8, 2),
                sum_ge12_cm=round(s12, 2), max_cm=round(mx, 2),
            ))
    pair_rows.sort(key=lambda r: (r["pair_class"], -r["max_cm"], -r["sum_ge4_cm"]))
    write_tsv(args.out / "stage2_ancibd_pair_summary.tsv", pair_rows, list(pair_rows[0].keys()))

    strat_rows = []
    for (anc_id, anc_era, mod_pop), st in sorted(stratum_acc.items()):
        np_c = max(st["n_pairs"], 1)
        strat_rows.append(dict(
            ancient_id=anc_id, ancient_era=anc_era, modern_pop=mod_pop, n_pairs=st["n_pairs"],
            pairs_with_ge4=st["pairs_ge4"], pct_pairs_ge4=round(100.0 * st["pairs_ge4"] / np_c, 2),
            mean_cm_ge4_per_pair=round(st["sum_cm_ge4"] / np_c, 3),
            pairs_with_ge6=st["pairs_ge6"], mean_cm_ge6_per_pair=round(st["sum_cm_ge6"] / np_c, 3),
            pairs_with_ge8=st["pairs_ge8"], max_cm=round(st["max_cm"], 2),
        ))
    write_tsv(args.out / "stage2_ancibd_stratum_rates.tsv", strat_rows, list(strat_rows[0].keys()))

    # Independent audit (GP99 IBS0 + GP-Cotterman LLR + raw BAM TV mismatch) on all ancient >=4 cM tracts
    log("[Audit] Running independent GP99 IBS0, Cotterman LLR, and raw-BAM TV mismatch on all ancient >=4 cM tracts...")
    audit_rows = audit_ancibd_tracts(tdf, h5_dir, pil_dir, args.haproh_ref, TARGETS, all_gids, pop_map)
    if audit_rows:
        write_tsv(args.out / "stage2_tract_audit.tsv", audit_rows, list(audit_rows[0].keys()))

    # Phased haploid African tract dissection across all 9 ancient + 161 modern genomes!
    ph_summ, ph_tracts = run_phased_african_tract_dissection(h5_dir, args.aadr_dir, all_gids, pop_map, anc_gids)
    write_tsv(args.out / "stage2_phased_african_summary.tsv", ph_summ, list(ph_summ[0].keys()))
    if ph_tracts:
        write_tsv(args.out / "stage2_phased_african_tracts.tsv", ph_tracts, list(ph_tracts[0].keys()))

    log(f"Study 52 Stage 2B COMPLETE in {(time.time()-t0)/60:.1f} min.")


if __name__ == "__main__":
    main()
