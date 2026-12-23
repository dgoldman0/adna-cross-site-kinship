#!/usr/bin/env python3
"""Study 43 Phase 2: Targeted raw-BAM GLIMPSE2 diploid imputation and ancIBD (4-12+ cM)
screen of the 8 shortlisted PRJEB53564 Mediterranean & Roman-frontier genomes (Tier 1A + 1B,
17.93 GB total) against the public 34-genome medieval Jewish diploid archive (te32 + Norwich).

Pipeline per genome (resumable checkpoints, pipelined 1 acquisition thread + 12 compute workers):
  1. Fast US-East AWS S3 acquisition (NCBI batch efetch XML -> direct worldwide AWS BAM or
     aligned SRA Normalized verified against NCBI MD5 + parallel per-contig sam-dump/samtools cat)
     with automatic fallback to 4-connection plain-HTTP ENA aria2c + ENA MD5 verification.
  2. BAM QC (GRCh37 build, chr22/chrX coverage, molecular sex, C>T/G>A damage, male chrX
     contamination), automatic terminal-base damage masking (2 bp ds.half / 5 bp otherwise),
     and immediate removal of unmasked raw BAM.
  3. Imputation-free MQ>=30, BQ>=30 pileups at 1240k autosomal sites.
  4. Full-genome GLIMPSE2 diploid imputation across 1,073 1000G Phase 3 chunks (chr1-22) with
     per-chromosome ligation, AADR v66.p1 GP>=0.99 TV concordance check, and removal of masked
     BAM + intermediate BCFs while keeping compact checkpoints.
  5. Site-aligned 42-genome joint HDF5 (34 public te32+Norwich + 8 PRJEB53564) and official
     ancIBD v0.8 (min_cm=4.0, IBD2=True) across all 272 PRJEB53564 x medieval-Jewish pairs,
     all 28 PRJEB53564 x PRJEB53564 cross-site background pairs, and 3 built-in medieval
     Jewish positive controls (I14850xI14853, I14852xROQ7, SB605xSB676).
  6. Independent unphased GP-Cotterman uHMM + imputation-free raw-BAM vs GP>=0.99 verification
     on every >=6.0 cM candidate tract (plus summary down to 4.0 cM).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np

# Lazy-imported heavy packages for Stage 2 compute (so --extract-aadr-only works in minimal venv)
h5py = None
pd = None
pysam = None
VCF = None

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"

# Tier 1A (5 Italian/Med lineage + drift) + Tier 1B (2 frontier -oLevant + #1 drift), smallest-first
DEFAULT_TARGETS = [
    ("R1557", "Tier1A", "Urbino IT 125CE mt=K1a1"),
    ("R11109", "Tier1A", "IsolaSacra Rome 200CE Y=J-Y15222"),
    ("R1291", "Tier1A", "PalazzoCancelleria Rome 950CE mt=K1a"),
    ("R3481", "Tier1B", "Doclea ME 251CE oAegean mt=U6a2 #1drift"),
    ("R11563", "Tier1B", "PonsSaravi FR 208CE oLevant"),
    ("R9919", "Tier1A", "Doclea ME 990CE exact mt=U4a2->ROQ2"),
    ("R11832", "Tier1A", "SantImbenia Sardinia 297CE basal mt=K2a2a"),
    ("R10668", "Tier1B", "Ovilava AT 215CE oLevant Y=J-Z39726"),
]

POSITIVE_CONTROLS = [
    ("I14850.AG", "I14853.AG", "Erfurt_1st_deg"),
    ("I14852.AG.TW", "ROQ7", "Erfurt_Tarrega_2nd_deg"),
    ("SB605.SG", "SB676.SG", "Norwich_distant_74cM"),
]

GLIMPSE_SPLITS = {
    1: 93, 2: 92, 3: 75, 4: 68, 5: 67, 6: 64, 7: 62, 8: 55, 9: 55, 10: 55, 11: 53,
    12: 53, 13: 39, 14: 38, 15: 36, 16: 39, 17: 38, 18: 34, 19: 27, 20: 29, 21: 18, 22: 20,
}

AUTOSOMES = list(range(1, 23))


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def decode_allele_arr(arr) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim > 1:
        a = a[:, 0]
    out = a.astype(str)
    if len(out) > 0:
        sample = out[:20]
        if any(len(s) > 1 and ("[" in s or "b'" in s) for s in sample):
            raise RuntimeError(f"Malformed allele strings in HDF5: {sample[:5]}")
    return np.char.upper(out)


def file_hashes(path: Path) -> tuple[str, str, int]:
    md5, sha = hashlib.md5(), hashlib.sha256()
    n = 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            md5.update(chunk)
            sha.update(chunk)
            n += len(chunk)
    return md5.hexdigest(), sha.hexdigest(), n


def load_target_records(prov_tsv: Path, target_specs: list[tuple[str, str, str]]) -> list[dict]:
    by_mid = {}
    with prov_tsv.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            by_mid[r["master_id"]] = r
    recs = []
    for mid, tier, note in target_specs:
        r = by_mid[mid]
        url = r["bam_url"].replace("https://", "http://")
        fname = url.rsplit("/", 1)[-1]
        recs.append(dict(
            sample_id=mid,
            genetic_id=r["genetic_id"],
            tier=tier,
            note=note,
            study="PRJEB53564",
            run=r["run_accession"],
            filename=fname,
            url=url,
            size_bytes=int(r["bam_bytes"]),
            md5=r["bam_md5"],
            aadr_sex=r["sex"],
        ))
    recs.sort(key=lambda x: x["size_bytes"])
    return recs


def ensure_aadr_npz(archive_dir: Path, recs: list[dict], dst: Path) -> None:
    """Stream exact AADR v66.p1 2M calls for the 8 targets (strictly public AADR v66.p1)."""
    if dst.exists():
        log(f"[AADR] Reusing {dst.name}")
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    log(f"[AADR] Extracting {len(recs)} target genomes from public AADR v66.p1 2M archive...")
    aadr_snp = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = archive_dir / "2M.geno.zst"

    chroms, bps, a1s, a2s, is_tv = [], [], [], [], []
    with aadr_snp.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            c = int(p[1])
            chroms.append(c)
            bps.append(int(p[3]))
            a1s.append(p[4])
            a2s.append(p[5])
            is_tv.append((p[4] + p[5]) not in ("AG", "GA", "CT", "TC"))
    chroms_a = np.array(chroms, dtype=np.int16)
    bps_a = np.array(bps, dtype=np.int32)
    a1_a = np.array(a1s, dtype="U1")
    a2_a = np.array(a2s, dtype="U1")
    tv_a = np.array(is_tv, dtype=bool)
    n_snp = len(chroms_a)

    ind_list = [l.split()[0] for l in aadr_ind.open(encoding="utf-8") if l.strip()]
    imap = {x: i for i, x in enumerate(ind_list)}
    row_to_sid = {imap[r["genetic_id"]]: r["sample_id"] for r in recs}

    size = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    raw = {}
    with subprocess.Popen(["zstdcat", str(aadr_geno)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert hdr[0] == b"TGENO" and int(hdr[2]) == n_snp, f"Bad TGENO header: {hdr}"
        for i in range(max(row_to_sid) + 1):
            buf = proc.stdout.read(size)
            if i in row_to_sid:
                raw[row_to_sid[i]] = lut[np.frombuffer(buf, dtype=np.uint8)].reshape(-1)[:n_snp].copy()
        proc.terminate()
        proc.wait()

    aut = (chroms_a >= 1) & (chroms_a <= 22)
    save_kw = dict(chrom=chroms_a[aut], bp=bps_a[aut], a1=a1_a[aut], a2=a2_a[aut], is_tv=tv_a[aut])
    for r in recs:
        save_kw[f"g_{r['sample_id']}"] = raw[r["sample_id"]][aut]
    np.savez_compressed(dst, **save_kw)
    log(f"[AADR] Saved {dst.name} ({int(aut.sum()):,} autosomal SNPs x {len(recs)} genomes)")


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
    max_attempts = 60
    for attempt in range(1, max_attempts + 1):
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
            log(f"[DL {rec['sample_id']}] MD5 mismatch on attempt {attempt} (got {got_md5}, expected {rec['md5']}); retrying...")
            time.sleep(15)
            continue
        log(f"[DL {rec['sample_id']}] Attempt {attempt}/{max_attempts} exited {res.returncode}, retrying in 12s...")
        time.sleep(12)

    if not ok:
        raise RuntimeError(f"aria2c failed for {rec['sample_id']} after {max_attempts} attempts (resumable .part preserved)")

    tmp.replace(dst)
    dt = max(0.1, time.time() - t0)
    mb_s = (got_bytes / 1e6) / dt
    meta = dict(
        sample_id=rec["sample_id"],
        genetic_id=rec["genetic_id"],
        tier=rec["tier"],
        note=rec["note"],
        study_accession=rec["study"],
        run_accession=rec["run"],
        filename=rec["filename"],
        source="ena_http",
        url=http_url,
        size_bytes=got_bytes,
        md5=got_md5,
        sha256=got_sha,
        download_sec=round(dt, 1),
        reconstruct_sec=0.0,
        avg_mb_s=round(mb_s, 2),
    )
    prov_json.write_text(json.dumps(meta, indent=2))
    log(f"[DL {rec['sample_id']}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.0f}s, {mb_s:.1f} MB/s)")
    return meta


def fetch_ncbi_sra_catalog(run_accessions: list[str]) -> dict[str, dict]:
    """Single batch NCBI efetch XML lookup for AWS S3 worldwide BAM / SRA Normalized mirrors."""
    out: dict[str, dict] = {}
    if not run_accessions:
        return out
    # Batch up to 80 accessions per request to stay well under NCBI's 3 req/s rate limit.
    for i in range(0, len(run_accessions), 80):
        batch = run_accessions[i:i + 80]
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=" + ",".join(batch) + "&retmode=xml"
        try:
            with urllib.request.urlopen(url, timeout=30) as resp:
                root = ET.fromstring(resp.read())
        except Exception as exc:
            log(f"[NCBI] Batch efetch failed ({exc}); will fall back to ENA HTTP.")
            return out
        for run in root.findall(".//RUN"):
            acc = run.attrib.get("accession", "")
            tables = {t.attrib.get("name", "") for t in run.findall(".//Table")}
            has_align = "PRIMARY_ALIGNMENT" in tables
            direct_bam = None
            sra_norm = None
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
        if i + 80 < len(run_accessions):
            time.sleep(0.5)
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
            bad = tmp.with_name(tmp.name + f".corrupt_try{attempt}")
            tmp.replace(bad)
            log(f"[AWS {sid}] Checksum mismatch on attempt {attempt} (got {got_md5}/{got_bytes}, expected {exp_md5}/{exp_bytes}); retrying...")
            time.sleep(5)
            continue
        log(f"[AWS {sid}] Attempt {attempt}/{max_attempts} exited {res.returncode}, retrying in 5s...")
        time.sleep(5)
    raise RuntimeError(f"AWS download failed for {sid} after {max_attempts} attempts (resumable .part preserved)")


def download_and_prepare_bam(
    rec: dict,
    dl_dir: Path,
    aria2c: str,
    sam_dump: str | None,
    samtools: str,
    ncbi_meta: dict | None,
    recon_workers: int = 6,
) -> dict:
    """Acquire coordinate-sorted BAM via AWS S3 (direct BAM or aligned SRA Normalized + parallel sam-dump),
    falling back seamlessly to plain-HTTP ENA aria2c."""
    dl_dir.mkdir(parents=True, exist_ok=True)
    sid = rec["sample_id"]
    dst = dl_dir / rec["filename"]
    prov_json = dl_dir / f"{sid}.download.json"
    if prov_json.exists() and dst.exists():
        meta = json.loads(prov_json.read_text())
        if meta.get("source") == "aws_sra_normalized" and dst.stat().st_size > 1_000_000:
            log(f"[AWS {sid}] Reusing verified reconstructed {dst.name}")
            return meta
        if meta.get("md5") == rec["md5"] and dst.stat().st_size == rec["size_bytes"]:
            meta.setdefault("source", "ena_http")
            meta.setdefault("reconstruct_sec", 0.0)
            log(f"[DL {sid}] Reusing verified {dst.name}")
            return meta

    # Priority 1: Direct free worldwide AWS BAM (sra-pub-src-*)
    if ncbi_meta and ncbi_meta.get("direct_bam"):
        db = ncbi_meta["direct_bam"]
        try:
            got_md5, got_sha, got_bytes, dt = _aria2c_verified_download(
                db["url"], dst, db["size_bytes"], db["md5"], aria2c, sid, max_attempts=15
            )
            mb_s = (got_bytes / 1e6) / dt
            meta = dict(
                sample_id=sid, genetic_id=rec["genetic_id"], tier=rec["tier"], note=rec["note"],
                study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
                source="aws_direct_bam", url=db["url"], size_bytes=got_bytes, md5=got_md5,
                sha256=got_sha, download_sec=round(dt, 1), reconstruct_sec=0.0, avg_mb_s=round(mb_s, 2),
            )
            prov_json.write_text(json.dumps(meta, indent=2))
            log(f"[AWS BAM {sid}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.0f}s, {mb_s:.1f} MB/s)")
            return meta
        except Exception as exc:
            log(f"[AWS BAM {sid}] Direct AWS BAM failed ({exc}); trying SRA Normalized / ENA...")

    # Priority 2: Aligned SRA Normalized on AWS S3 (sra-pub-run-odp) + parallel per-contig sam-dump
    if sam_dump and ncbi_meta and ncbi_meta.get("has_alignment") and ncbi_meta.get("sra_norm"):
        sn_info = ncbi_meta["sra_norm"]
        sra_path = dl_dir / f"{rec['run']}.sra"
        recon_dir = dl_dir / f"recon_{sid}"
        try:
            if sra_path.exists() and sra_path.stat().st_size == sn_info["size_bytes"]:
                got_md5, got_sha, got_bytes = file_hashes(sra_path)
                if got_md5 == sn_info["md5"]:
                    dt_dl = 0.1
                    log(f"[AWS SRA {sid}] Reusing verified {sra_path.name}")
                else:
                    sra_path.unlink()
                    got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified_download(
                        sn_info["url"], sra_path, sn_info["size_bytes"], sn_info["md5"], aria2c, sid, max_attempts=15
                    )
            else:
                got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified_download(
                    sn_info["url"], sra_path, sn_info["size_bytes"], sn_info["md5"], aria2c, sid, max_attempts=15
                )
            mb_s = (got_bytes / 1e6) / max(dt_dl, 0.1)
            log(f"[AWS SRA {sid}] Verified {sra_path.name} ({got_bytes/1e6:.1f} MB in {dt_dl:.1f}s, {mb_s:.1f} MB/s); reconstructing BAM...")

            t_rec = time.time()
            # Query 1-bp slice to read @SQ contig names and lengths without dumping whole file
            hdr_txt = ""
            for probe in ("MT:1-1", "1:1-1", "chr1:1-1"):
                p = subprocess.run(
                    [sam_dump, "--header", "--aligned-region", probe, str(sra_path)],
                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                )
                if "@SQ\t" in p.stdout:
                    hdr_txt = p.stdout
                    break
            main_names = set([str(i) for i in range(1, 23)] + ["X", "MT"] + [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrM", "chrMT"])
            contigs: list[tuple[str, int]] = []
            for ln in hdr_txt.splitlines():
                if ln.startswith("@SQ\t"):
                    kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
                    if kv.get("SN") in main_names:
                        contigs.append((kv["SN"], int(kv["LN"])))
            if len(contigs) < 22:
                raise RuntimeError(f"Expected >=22 main contigs in {sra_path.name}, found {len(contigs)}")

            if recon_dir.exists():
                shutil.rmtree(recon_dir)
            recon_dir.mkdir(parents=True, exist_ok=True)

            def _dump_one(item: tuple[int, str, int]) -> str:
                idx_c, cname, clen = item
                out_c = str(recon_dir / f"c_{idx_c:02d}_{cname}.bam")
                p1 = subprocess.Popen(
                    [sam_dump, "--header", "--aligned-region", f"{cname}:1-{clen}", str(sra_path)],
                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                )
                p2 = subprocess.Popen(
                    [samtools, "view", "-bS", "-o", out_c, "-"],
                    stdin=p1.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                )
                assert p1.stdout is not None
                p1.stdout.close()
                _, err2 = p2.communicate()
                rc1 = p1.wait()
                if rc1 != 0 or p2.returncode != 0:
                    raise RuntimeError(f"sam-dump/samtools failed on {cname} (rc1={rc1}, rc2={p2.returncode}): {err2.decode('utf-8','ignore')[-200:]}")
                return out_c

            with ThreadPoolExecutor(max_workers=recon_workers) as rex:
                chr_bams = list(rex.map(_dump_one, [(i, c, l) for i, (c, l) in enumerate(contigs)]))

            tmp_bam = dl_dir / f"{rec['filename']}.aws_tmp"
            subprocess.run([samtools, "cat", "-o", str(tmp_bam)] + chr_bams, check=True)
            subprocess.run([samtools, "index", "-@", "4", str(tmp_bam)], check=True)
            tmp_bam.replace(dst)
            Path(str(tmp_bam) + ".bai").replace(Path(str(dst) + ".bai"))
            shutil.rmtree(recon_dir, ignore_errors=True)
            if sra_path.exists():
                sra_path.unlink()
            dt_rec = time.time() - t_rec
            meta = dict(
                sample_id=sid, genetic_id=rec["genetic_id"], tier=rec["tier"], note=rec["note"],
                study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
                source="aws_sra_normalized", url=sn_info["url"], size_bytes=got_bytes,
                md5=got_md5, sha256=got_sha,
                reconstructed_bam_bytes=dst.stat().st_size,
                ena_bam_bytes=rec["size_bytes"], ena_bam_md5=rec["md5"],
                download_sec=round(dt_dl, 1), reconstruct_sec=round(dt_rec, 1), avg_mb_s=round(mb_s, 2),
            )
            prov_json.write_text(json.dumps(meta, indent=2))
            log(f"[AWS SRA {sid}] Reconstructed {dst.name} ({dst.stat().st_size/1e9:.2f} GB in {dt_rec:.1f}s; total {dt_dl+dt_rec:.1f}s)")
            return meta
        except Exception as exc:
            shutil.rmtree(recon_dir, ignore_errors=True)
            log(f"[AWS SRA {sid}] AWS SRA path failed ({exc}); falling back to ENA HTTP...")

    return download_ena_file(rec, dl_dir, aria2c)


def audit_and_mask_bam(
    sid: str,
    raw_bam: Path,
    masked_bam: Path,
    hs37_fa: Path,
    panel_dir: Path,
    samtools: str,
) -> dict:
    if not Path(str(raw_bam) + ".bai").exists():
        subprocess.run([samtools, "index", "-@", "4", str(raw_bam)], check=True)

    with pysam.AlignmentFile(str(raw_bam), "rb") as bam:
        ln1 = bam.get_reference_length("1") if "1" in bam.references else bam.get_reference_length("chr1")
        has_chr = "chr1" in bam.references
        build = "GRCh37" if ln1 == 249250621 else ("GRCh38" if ln1 == 248956422 else f"unknown({ln1})")
        if build != "GRCh37":
            raise RuntimeError(f"{sid}: unexpected build {build}")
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
            seq = aln.query_sequence
            quals = aln.query_qualities
            if seq is None or quals is None:
                continue
            pairs = aln.get_aligned_pairs(matches_only=True)
            L = len(seq)
            rev = aln.is_reverse
            for qpos, rpos in pairs:
                if quals[qpos] < 25 or rpos >= len(ref22):
                    continue
                d5 = (L - 1 - qpos) if rev else qpos
                d3 = qpos if rev else (L - 1 - qpos)
                rb = ref22[rpos]
                qb = seq[qpos].upper()
                if d5 < 5:
                    if not rev and rb == "C":
                        c5[d5] += 1
                        if qb == "T":
                            ct5[d5] += 1
                    elif rev and rb == "G":
                        c5[d5] += 1
                        if qb == "A":
                            ct5[d5] += 1
                if d3 < 5:
                    if not rev and rb == "G":
                        g3[d3] += 1
                        if qb == "A":
                            ga3[d3] += 1
                    elif rev and rb == "C":
                        g3[d3] += 1
                        if qb == "T":
                            ga3[d3] += 1
            checked += 1
            if checked >= 60000:
                break
        fa.close()

    ct1 = float(ct5[0] / max(c5[0], 1))
    ct2 = float(ct5[1] / max(c5[1], 1))
    ga1 = float(ga3[0] / max(g3[0], 1))
    ga2 = float(ga3[1] / max(g3[1], 1))
    trim_bp = 2 if (ct2 < 0.02 and ga2 < 0.02) else 5

    # Male chrX contamination check on transversions
    x_contam_est = None
    x_tv_sites = 0
    if inferred_sex == "M":
        x_vcf = panel_dir / "ALL.chrX.phase3_shapeit2_mvncall_integrated_v1b.20130502.genotypes.sites.vcf.gz"
        if not x_vcf.exists():
            cands = list(panel_dir.glob("*chrX*sites*.vcf.gz")) + list(panel_dir.glob("*chrX*.bcf"))
            x_vcf = cands[0] if cands else x_vcf
        if x_vcf.exists():
            tv_pos = {}
            for v in VCF(str(x_vcf)):
                if v.POS < 2700000 or v.POS > 154900000:
                    continue
                r, a = v.REF.upper(), (v.ALT[0].upper() if v.ALT else "")
                if len(r) == 1 and len(a) == 1 and (r + a) not in ("AG", "GA", "CT", "TC"):
                    tv_pos[v.POS] = (r, a)
            discord, tot_pairs = 0, 0
            with pysam.AlignmentFile(str(raw_bam), "rb") as bam:
                for col in bam.pileup(cx, 2700000, 154900000, truncate=True, stepper="nofilter", min_base_quality=30, min_mapping_quality=30):
                    p1 = col.reference_pos + 1
                    if p1 not in tv_pos:
                        continue
                    r, a = tv_pos[p1]
                    rc, ac = 0, 0
                    for pr in col.pileups:
                        if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                            continue
                        b = pr.alignment.query_sequence[pr.query_position].upper()
                        if b == r:
                            rc += 1
                        elif b == a:
                            ac += 1
                    dp = rc + ac
                    if dp >= 2:
                        x_tv_sites += 1
                        tot_pairs += dp * (dp - 1) // 2
                        discord += rc * ac
            if tot_pairs > 0:
                x_contam_est = round(min(1.0, (discord / tot_pairs) / 0.25) * 100.0, 2)

    # Damage-mask terminal bases
    masked_bam.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(raw_bam), "rb") as fin, pysam.AlignmentFile(str(masked_bam), "wb", template=fin) as fout:
        for aln in fin.fetch(until_eof=True):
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
    subprocess.run([samtools, "index", "-@", "4", str(masked_bam)], check=True)

    log(f"[QC {sid}] sex={inferred_sex} cov22={cov22:.2f}x x/aut={x_ratio:.3f} len={mean_len:.1f} C>T1={ct1*100:.1f}% C>T2={ct2*100:.1f}% trim={trim_bp}bp chrX_contam={x_contam_est}%")
    return dict(
        sample_id=sid,
        inferred_sex=inferred_sex,
        build=build,
        cov_chr22=round(cov22, 4),
        cov_chrX=round(covx, 4),
        x_to_aut_ratio=round(x_ratio, 3),
        mean_read_len=round(mean_len, 1),
        ct_5p_pos1_pct=round(ct1 * 100, 2),
        ct_5p_pos2_pct=round(ct2 * 100, 2),
        ga_3p_pos1_pct=round(ga1 * 100, 2),
        ga_3p_pos2_pct=round(ga2 * 100, 2),
        trim_bp=trim_bp,
        male_chrX_tv_sites_2x=x_tv_sites,
        male_chrX_contam_est_pct="NA" if x_contam_est is None else x_contam_est,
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
        cname = f"chr{ch}" if f"chr{ch}" in bam.references else str(ch)
        for col in bam.pileup(cname, stepper="nofilter", min_base_quality=30, min_mapping_quality=30):
            p1 = col.reference_pos + 1
            idx = pos_map.get(p1)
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
    log(f"[Pileup {sid}] Covered {cov:,} / ~1.10M 1240k sites (MQ>=30,BQ>=30) in {time.time()-t0:.1f}s")


def impute_one_genome(
    sid: str,
    sex: str,
    masked_bam: Path,
    work_dir: Path,
    glimpse_bin: Path,
    panel_dir: Path,
    haproh_ref: Path,
    bcftools: str,
    workers: int,
) -> dict:
    ckpt_dir = work_dir / "checkpoints"
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    ckpt_npz = ckpt_dir / f"{sid}.npz"
    qc_json = ckpt_dir / f"{sid}.imp_qc.json"
    if ckpt_npz.exists() and qc_json.exists():
        log(f"[GLIMPSE2 {sid}] Reusing existing checkpoint {ckpt_npz.name}")
        return json.loads(qc_json.read_text())

    t0 = time.time()
    glimpse_phase = str(glimpse_bin / "GLIMPSE2_phase_static")
    glimpse_ligate = str(glimpse_bin / "GLIMPSE2_ligate_static")
    chunks_dir = panel_dir / "glimpse2_chunks"
    ref_bin_dir = panel_dir / "glimpse2_ref"
    chunk_root = work_dir / "glimpse2_tmp" / sid
    lig_dir = work_dir / "ligated_tmp" / sid
    chunk_root.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    jobs: list[tuple[int, Path, Path]] = []
    chr_bcfs: dict[int, list[Path]] = {}
    for ch in AUTOSOMES:
        lig_bcf = lig_dir / f"chr{ch}.ligated.bcf"
        if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
            continue
        chunk_file = chunks_dir / f"chunks_chr{ch}.txt"
        lines = [ln.strip().split("\t") for ln in chunk_file.read_text().splitlines() if ln.strip()]
        if not lines:
            raise RuntimeError(f"Missing or empty GLIMPSE2 chunk manifest: {chunk_file}")
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs: list[Path] = []
        for idx, parts in enumerate(lines):
            irg = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = ref_bin_dir / f"chr{ch}" / f"1000G_chr{ch}_{irg}.bin"
            if not bin_ref.exists():
                raise RuntimeError(f"Missing GLIMPSE2 reference bin: {bin_ref}")
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bin_ref, obcf))
        chr_bcfs[ch] = bcfs

    if jobs:
        log(f"[GLIMPSE2 {sid}] Phasing {len(jobs)} chunks ({workers} workers x --threads 1)...")

        def _run_chunk(job: tuple[int, Path, Path]) -> int:
            ch, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [
                glimpse_phase, "--bam-file", str(masked_bam), "--ind-name", sid,
                "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1",
            ]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if res.returncode != 0:
                raise RuntimeError(f"GLIMPSE2_phase failed chr{ch} {obcf.name}: {res.stderr.decode('utf-8','ignore')[-400:]}")
            tmp.replace(obcf)
            subprocess.run([bcftools, "index", "-f", str(obcf)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for fut in as_completed([ex.submit(_run_chunk, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 250 == 0 or done == len(jobs):
                    log(f"  [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

    # Ligate chr1-22
    lig_bcfs = {}
    for ch in AUTOSOMES:
        lig_bcf = lig_dir / f"chr{ch}.ligated.bcf"
        if not (lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists()):
            lst_file = lig_dir / f"chr{ch}.list"
            lst_file.write_text("\n".join(str(p) for p in chr_bcfs[ch]) + "\n")
            tmp_lig = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
            res = subprocess.run([glimpse_ligate, "--input", str(lst_file), "--output", str(tmp_lig), "--threads", "4"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if res.returncode != 0:
                raise RuntimeError(f"GLIMPSE2_ligate failed chr{ch}: {res.stderr.decode('utf-8','ignore')[-400:]}")
            tmp_lig.replace(lig_bcf)
            subprocess.run([bcftools, "index", "-f", str(lig_bcf)], check=True)
            shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
        lig_bcfs[ch] = lig_bcf
    shutil.rmtree(chunk_root, ignore_errors=True)

    # Extract 1240k GP + GT onto haproh_ref coordinates
    ckpt_kw = {}
    aut_gp99_num, aut_gp90_num, aut_valid_num, aut_tot = 0, 0, 0, 0
    chr3_gp99 = 0.0
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        n = len(pos)
        pos_map = {int(p): i for i, p in enumerate(pos)}
        gp_arr = np.full((n, 3), np.nan, dtype=np.float32)
        gt_arr = np.full((n, 2), -1, dtype=np.int8)
        for v in VCF(str(lig_bcfs[ch])):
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
        gp99 = int((valid & (mx >= 0.99)).sum())
        gp90 = int((valid & (mx >= 0.90)).sum())
        n_val = int(valid.sum())
        aut_gp99_num += gp99
        aut_gp90_num += gp90
        aut_valid_num += n_val
        aut_tot += n
        if ch == 3:
            chr3_gp99 = gp99 / max(n_val, 1)
        ckpt_kw[f"gp_{ch}"] = gp_arr
        ckpt_kw[f"gt_{ch}"] = gt_arr

    if aut_valid_num < int(0.85 * aut_tot) or aut_gp99_num < int(0.30 * max(aut_valid_num, 1)):
        raise RuntimeError(
            f"[GLIMPSE2 {sid}] Extraction guard failed: valid={aut_valid_num}/{aut_tot}, gp99={aut_gp99_num} (ligated BCFs preserved in {lig_dir})"
        )

    shutil.rmtree(lig_dir, ignore_errors=True)
    np.savez_compressed(ckpt_npz, **ckpt_kw)
    dt_min = (time.time() - t0) / 60.0
    res_qc = dict(
        sex=sex,
        n_1240k_snps=aut_valid_num,
        chr3_gp99_frac=round(chr3_gp99, 4),
        aut_gp99_frac=round(aut_gp99_num / max(aut_valid_num, 1), 4),
        aut_gp90_frac=round(aut_gp90_num / max(aut_valid_num, 1), 4),
        passes_ancibd_chr3_70pct=bool(chr3_gp99 >= 0.70),
        glimpse2_min=round(dt_min, 2),
    )
    qc_json.write_text(json.dumps(res_qc, indent=2))
    log(f"[GLIMPSE2 {sid}] Done in {dt_min:.1f} min | aut_GP99={res_qc['aut_gp99_frac']:.4f} chr3_GP99={res_qc['chr3_gp99_frac']:.4f}")
    return res_qc


def check_aadr_concordance(sid: str, aadr_npz, pil_npz_path: Path, ckpt_npz_path: Path, haproh_ref: Path) -> dict:
    a_chr, a_bp, a_a1, a_a2, a_tv = aadr_npz["chrom"], aadr_npz["bp"], aadr_npz["a1"], aadr_npz["a2"], aadr_npz["is_tv"]
    a_g = aadr_npz[f"g_{sid}"]
    ckpt = np.load(str(ckpt_npz_path))
    pil = np.load(str(pil_npz_path))

    n_all, m_all, n_tv, m_tv = 0, 0, 0, 0
    raw_tv_n, raw_tv_ok = 0, 0
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        gp = ckpt[f"gp_{ch}"]
        rc, ac = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
        cm = a_chr == ch
        bp_c, a1_c, a2_c, tv_c, g_c = a_bp[cm], a_a1[cm], a_a2[cm], a_tv[cm], a_g[cm]
        pos_map = {int(p): i for i, p in enumerate(pos)}
        for bp, r_a1, r_a2, tv, g in zip(bp_c, a1_c, a2_c, tv_c, g_c):
            if g > 2:
                continue
            idx = pos_map.get(int(bp))
            if idx is None:
                continue
            g0, g1, g2 = gp[idx]
            if not np.isfinite(g0):
                continue
            if r_a1 == ref[idx] and r_a2 == alt[idx]:
                g_aadr_alt = 2 - int(g)
            elif r_a1 == alt[idx] and r_a2 == ref[idx]:
                g_aadr_alt = int(g)
            else:
                continue
            if g0 >= 0.99 or g2 >= 0.99:
                imp_alt = 0 if g0 >= 0.99 else 2
                ok = int(imp_alt == g_aadr_alt)
                n_all += 1
                m_all += ok
                if tv:
                    n_tv += 1
                    m_tv += ok
            if tv and (rc[idx] + ac[idx]) >= 2:
                raw_tv_n += 1
                if (g_aadr_alt == 0 and rc[idx] > 0) or (g_aadr_alt == 2 and ac[idx] > 0):
                    raw_tv_ok += 1

    if n_tv < 10000:
        raise RuntimeError(f"[AADR Conc {sid}] Too few matched GP>=0.99 TV sites ({n_tv}); check allele decoding.")
    res = dict(
        aadr_imp_gp99_all_n=n_all,
        aadr_imp_gp99_all_conc=round(m_all / max(n_all, 1), 5),
        aadr_imp_gp99_tv_n=n_tv,
        aadr_imp_gp99_tv_conc=round(m_tv / max(n_tv, 1), 5),
        aadr_raw_bam_dp2_tv_n=raw_tv_n,
        aadr_raw_bam_dp2_tv_support=round(raw_tv_ok / max(raw_tv_n, 1), 5),
    )
    log(f"[AADR Conc {sid}] GP>=0.99 TV={res['aadr_imp_gp99_tv_conc']:.4f} (n={n_tv:,}), all={res['aadr_imp_gp99_all_conc']:.4f}, raw_dp2_TV={res['aadr_raw_bam_dp2_tv_support']:.4f}")
    return res


def build_merged_42_hdf5(
    te_h5_dir: Path,
    recs: list[dict],
    ckpt_dir: Path,
    haproh_ref: Path,
    out_h5_dir: Path,
) -> tuple[list[str], list[str], list[str]]:
    """Align the 8 PRJEB53564 checkpoints directly onto ancibd_h5_38/ch{1..22}.h5 exact coordinates."""
    out_h5_dir.mkdir(parents=True, exist_ok=True)
    with h5py.File(str(te_h5_dir / "ch22.h5"), "r") as f0:
        te_samples = [s.decode() if isinstance(s, bytes) else str(s) for s in f0["samples"][:]]
    new_samples = [r["genetic_id"] for r in recs]
    all_samples = te_samples + new_samples
    ckpts = {r["genetic_id"]: np.load(str(ckpt_dir / f"{r['sample_id']}.npz")) for r in recs}

    for ch in AUTOSOMES:
        dst = out_h5_dir / f"ch{ch}.h5"
        with h5py.File(str(te_h5_dir / f"ch{ch}.h5"), "r") as f_te, h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            te_pos = f_te["variants/POS"][:]
            te_ref = decode_allele_arr(f_te["variants/REF"][:])
            te_alt = decode_allele_arr(f_te["variants/ALT"][:])
            te_gp = f_te["calldata/GP"][:]  # (n, 34, 3)
            te_gt = f_te["calldata/GT"][:]  # (n, 34, 2)
            af_all = f_te["variants/AF_ALL"][:]
            v_map = f_te["variants/MAP"][:]

            ref_pos = hf["variants/POS"][:]
            ref_r = decode_allele_arr(hf["variants/REF"][:])
            ref_a = decode_allele_arr(hf["variants/ALT"][:])
            rmap = {int(p): i for i, p in enumerate(ref_pos)}

            n = len(te_pos)
            add_gp = np.full((n, len(new_samples), 3), np.nan, dtype=np.float32)
            add_gt = np.full((n, len(new_samples), 2), -1, dtype=np.int8)

            # Build exact index & polarity map once per chromosome
            src_idx = np.full(n, -1, dtype=np.int64)
            flip_pol = np.zeros(n, dtype=bool)
            for i in range(n):
                ri = rmap.get(int(te_pos[i]))
                if ri is None:
                    continue
                if ref_r[ri] == te_ref[i] and ref_a[ri] == te_alt[i]:
                    src_idx[i] = ri
                elif ref_r[ri] == te_alt[i] and ref_a[ri] == te_ref[i]:
                    src_idx[i] = ri
                    flip_pol[i] = True
            matched = src_idx >= 0
            same_m = matched & (~flip_pol)
            flip_m = matched & flip_pol
            if int(matched.sum()) < int(0.99 * n):
                raise RuntimeError(f"chr{ch}: only {int(matched.sum())}/{n} sites aligned to haproh_ref!")

            for j, gid in enumerate(new_samples):
                gp_s = ckpts[gid][f"gp_{ch}"]
                gt_s = ckpts[gid][f"gt_{ch}"]
                if same_m.any():
                    add_gp[same_m, j, :] = gp_s[src_idx[same_m]]
                    add_gt[same_m, j, :] = gt_s[src_idx[same_m]]
                if flip_m.any():
                    add_gp[flip_m, j, :] = gp_s[src_idx[flip_m]][:, ::-1]
                    g_fl = gt_s[src_idx[flip_m]]
                    add_gt[flip_m, j, :] = np.where(g_fl >= 0, 1 - g_fl, -1)
                # Fill any remaining missing GP with HWE prior from AF_ALL so ancIBD never sees NaN
                na = ~np.isfinite(add_gp[:, j, 0])
                if na.any():
                    p_na = np.clip(af_all[na], 1e-4, 1.0 - 1e-4)
                    add_gp[na, j, 0] = (1.0 - p_na) ** 2
                    add_gp[na, j, 1] = 2.0 * p_na * (1.0 - p_na)
                    add_gp[na, j, 2] = p_na ** 2
                    add_gt[na, j, :] = 0

            comb_gp = np.concatenate([te_gp, add_gp], axis=1)
            comb_gt = np.concatenate([te_gt, add_gt], axis=1)

            with h5py.File(str(dst), "w") as fout:
                fout.create_dataset("samples", data=np.array(all_samples, dtype="S"))
                cg = fout.create_group("calldata")
                cg.create_dataset("GP", data=comb_gp, compression="gzip", compression_opts=4)
                cg.create_dataset("GT", data=comb_gt, compression="gzip", compression_opts=4)
                vg = fout.create_group("variants")
                vg.create_dataset("POS", data=te_pos)
                vg.create_dataset("MAP", data=v_map)
                vg.create_dataset("AF_ALL", data=af_all)
                vg.create_dataset("REF", data=f_te["variants/REF"][:])
                vg.create_dataset("ALT", data=f_te["variants/ALT"][:])

    log(f"[HDF5] Built site-aligned 42-genome joint ancIBD HDF5s ({len(te_samples)} te32+Norwich + {len(new_samples)} PRJEB53564) across chr1-22")
    return all_samples, te_samples, new_samples


def _ancibd_chr_worker(args_t: tuple) -> tuple[int, list[dict]]:
    ch, h5_prefix, all_samples, run_pairs, min_cm = args_t
    from ancIBD.run import hapBLOCK_chroms
    df = hapBLOCK_chroms(
        folder_in=h5_prefix,
        iids=all_samples,
        run_iids=run_pairs,
        ch=ch,
        folder_out="",
        output=False,
        l_model="h5",
        e_model="haploid_gl2",
        h_model="FiveStateScaled",
        t_model="standard",
        p_model="hapROH",
        p_col="variants/AF_ALL",
        min_cm=min_cm,
        IBD2=True,
    )
    if df is None or len(df) == 0:
        return ch, []
    return ch, df.to_dict(orient="records")


def verify_tracts_phase_free_and_raw(
    tracts_df,
    h5_dir: Path,
    pil_dir: Path,
    haproh_ref: Path,
    all_samples: list[str],
    recs_by_gid: dict[str, dict],
) -> list[dict]:
    """For every clean (snp_per_cm >= 220) >=5.5 cM tract (target x Jewish OR target x target_bg), run:
      1. Phase-free GP-Cotterman log-likelihood ratio (LLR) inside the exact ancIBD interval.
      2. Imputation-free raw-BAM pileup check (target raw BAM vs Jewish GP>=0.99, or raw BAM x raw BAM
         when both genomes are in recs_by_gid).
    """
    s2idx = {s: i for i, s in enumerate(all_samples)}
    sub = tracts_df[
        (tracts_df["pair_class"].isin(["target_x_jewish", "target_x_target_bg"]))
        & (tracts_df["passes_snp_cm_220"] == 1)
        & (tracts_df["len_cm"] >= 5.5)
    ].copy()
    if len(sub) == 0:
        return []

    pil_cache = {}
    def get_pil(gid: str):
        if gid not in pil_cache:
            sid = recs_by_gid[gid]["sample_id"]
            pil_cache[gid] = np.load(str(pil_dir / f"{sid}.npz"))
        return pil_cache[gid]

    audits = []
    for ch, grp in sub.groupby("ch"):
        ch = int(ch)
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as f_h5, h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = f_h5["variants/POS"][:]
            v_map = f_h5["variants/MAP"][:] * 100.0
            af = np.clip(f_h5["variants/AF_ALL"][:], 1e-4, 1.0 - 1e-4)
            ref = decode_allele_arr(f_h5["variants/REF"][:])
            alt = decode_allele_arr(f_h5["variants/ALT"][:])
            is_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
            gp_all = f_h5["calldata/GP"][:]

            rpos = hf["variants/POS"][:]
            rmap = {int(p): i for i, p in enumerate(rpos)}
            h5_to_ref = np.array([rmap.get(int(p), -1) for p in pos], dtype=np.int64)
            has_ref = h5_to_ref >= 0

            q = 1.0 - af
            p = af
            hwe = np.stack([q * q, 2 * p * q, p * p], axis=-1)
            P0 = hwe[:, :, None] * hwe[:, None, :]
            P1 = np.zeros((len(pos), 3, 3), dtype=np.float64)
            P1[:, 0, 0] = q ** 3
            P1[:, 0, 1] = p * (q ** 2)
            P1[:, 1, 0] = p * (q ** 2)
            P1[:, 1, 1] = p * q
            P1[:, 1, 2] = (p ** 2) * q
            P1[:, 2, 1] = (p ** 2) * q
            P1[:, 2, 2] = p ** 3
            eps = 1e-3
            P1_e = (1.0 - eps) * P1 + eps * P0

            for _, tr in grp.iterrows():
                id1, id2 = str(tr["iid1"]), str(tr["iid2"])
                pc = str(tr["pair_class"])
                both_targets = (id1 in recs_by_gid) and (id2 in recs_by_gid)
                tgid, jgid = (id1, id2) if id1 in recs_by_gid else (id2, id1)
                i_t, i_j = s2idx[tgid], s2idx[jgid]
                s_cm, e_cm = float(tr["StartM"]) * 100.0, float(tr["EndM"]) * 100.0
                s_bp, e_bp = int(tr["StartBP"]), int(tr["EndBP"])
                in_m = (pos >= s_bp) & (pos <= e_bp)
                out_m = ~in_m

                gp_t = gp_all[:, i_t, :]
                gp_j = gp_all[:, i_j, :]

                in_idx = np.flatnonzero(in_m)
                spaced = []
                last_c = -1e9
                for k in in_idx:
                    if v_map[k] - last_c >= 0.05:
                        spaced.append(k)
                        last_c = v_map[k]
                spaced = np.array(spaced, dtype=np.int64)
                if len(spaced) >= 10:
                    w0 = np.einsum("ij,ijk,ik->i", gp_t[spaced], P0[spaced], gp_j[spaced])
                    w1 = np.einsum("ij,ijk,ik->i", gp_t[spaced], P1_e[spaced], gp_j[spaced])
                    llr_gp = float(np.sum(np.log(np.maximum(w1, 1e-12) / np.maximum(w0, 1e-12))))
                    t_hom0 = gp_t[in_m, 0] >= 0.99
                    t_hom2 = gp_t[in_m, 2] >= 0.99
                    j_hom0 = gp_j[in_m, 0] >= 0.99
                    j_hom2 = gp_j[in_m, 2] >= 0.99
                    n_hom_both = int(((t_hom0 | t_hom2) & (j_hom0 | j_hom2)).sum())
                    n_gp99_oh = int(((t_hom0 & j_hom2) | (t_hom2 & j_hom0)).sum())
                else:
                    llr_gp, n_hom_both, n_gp99_oh = 0.0, 0, 0

                pil = get_pil(tgid)
                rc_ref, ac_ref = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
                rc_h = np.zeros(len(pos), dtype=np.int32)
                ac_h = np.zeros(len(pos), dtype=np.int32)
                rc_h[has_ref] = rc_ref[h5_to_ref[has_ref]]
                ac_h[has_ref] = ac_ref[h5_to_ref[has_ref]]
                dp_h = rc_h + ac_h

                if both_targets:
                    pil2 = get_pil(jgid)
                    rc_h2 = np.zeros(len(pos), dtype=np.int32)
                    ac_h2 = np.zeros(len(pos), dtype=np.int32)
                    rc_h2[has_ref] = pil2[f"rc_{ch}"][h5_to_ref[has_ref]]
                    ac_h2[has_ref] = pil2[f"ac_{ch}"][h5_to_ref[has_ref]]
                    dp_h2 = rc_h2 + ac_h2
                    raw_mode = "raw_bam_x_raw_bam"
                else:
                    rc_h2 = ac_h2 = dp_h2 = None
                    raw_mode = "raw_bam_x_gp99"

                def raw_stats(mask_reg):
                    if both_targets:
                        mj = mask_reg & is_tv & (dp_h >= 1) & (dp_h2 >= 1)
                        if not mj.any():
                            return 0, float("nan"), 0, float("nan")
                        xt = ac_h[mj] / dp_h[mj]
                        xj = ac_h2[mj] / dp_h2[mj]
                        obs_mm = float(np.sum(xt * (1.0 - xj) + (1.0 - xt) * xj))
                        exp_mm = float(np.sum(2.0 * af[mj] * (1.0 - af[mj])))
                        r_tv = obs_mm / max(exp_mm, 1e-6)
                        m2 = mask_reg & (dp_h >= 2) & (dp_h2 >= 2)
                        t_only_r = (rc_h[m2] >= 2) & (ac_h[m2] == 0)
                        t_only_a = (ac_h[m2] >= 2) & (rc_h[m2] == 0)
                        j_only_r = (rc_h2[m2] >= 2) & (ac_h2[m2] == 0)
                        j_only_a = (ac_h2[m2] >= 2) & (rc_h2[m2] == 0)
                        n2_hom = int(((t_only_r | t_only_a) & (j_only_r | j_only_a)).sum())
                        oh2 = int(((t_only_r & j_only_a) | (t_only_a & j_only_r)).sum())
                        return int(mj.sum()), round(r_tv, 4), n2_hom, round(oh2 / max(n2_hom, 1), 5)
                    mj = mask_reg & is_tv & (dp_h >= 1)
                    if not mj.any():
                        return 0, float("nan"), 0, float("nan")
                    xt = ac_h[mj] / dp_h[mj]
                    xj = 0.5 * gp_j[mj, 1] + gp_j[mj, 2]
                    obs_mm = float(np.sum(xt * (1.0 - xj) + (1.0 - xt) * xj))
                    exp_mm = float(np.sum(2.0 * af[mj] * (1.0 - af[mj])))
                    r_tv = obs_mm / max(exp_mm, 1e-6)
                    m2 = mask_reg & (dp_h >= 2) & ((gp_j[:, 0] >= 0.99) | (gp_j[:, 2] >= 0.99))
                    t_only_r = (rc_h[m2] >= 2) & (ac_h[m2] == 0)
                    t_only_a = (ac_h[m2] >= 2) & (rc_h[m2] == 0)
                    j_h0 = gp_j[m2, 0] >= 0.99
                    j_h2 = gp_j[m2, 2] >= 0.99
                    n2_hom = int((t_only_r | t_only_a).sum())
                    oh2 = int(((t_only_r & j_h2) | (t_only_a & j_h0)).sum())
                    return int(mj.sum()), round(r_tv, 4), n2_hom, round(oh2 / max(n2_hom, 1), 5)

                n_in_tv, r_in_tv, n2_in, oh_in = raw_stats(in_m)
                n_out_tv, r_out_tv, n2_out, oh_out = raw_stats(out_m)

                in_mhc = int(ch == 6 and s_bp <= 35000000 and e_bp >= 25000000)
                audits.append(dict(
                    pair_class=pc,
                    raw_mode=raw_mode,
                    target_id=tgid,
                    partner_id=jgid,
                    tier=recs_by_gid[tgid]["tier"],
                    note=recs_by_gid[tgid]["note"],
                    chrom=ch,
                    start_bp=s_bp,
                    end_bp=e_bp,
                    start_cm=round(s_cm, 2),
                    end_cm=round(e_cm, 2),
                    len_cm=round(float(tr["len_cm"]), 2),
                    n_snps_ancibd=int(tr["length"]),
                    snp_per_cm=round(float(tr["snp_per_cm"]), 1),
                    in_mhc=in_mhc,
                    phase_free_gp_llr=round(llr_gp, 2),
                    gp99_both_hom_n=n_hom_both,
                    gp99_oh_count=n_gp99_oh,
                    raw_in_tv_n=n_in_tv,
                    raw_in_R_tv=r_in_tv,
                    raw_out_R_tv=r_out_tv,
                    raw_2x_in_n=n2_in,
                    raw_2x_in_oh=oh_in,
                    raw_2x_out_oh=oh_out,
                ))
    audits.sort(key=lambda r: (-r["len_cm"], -r["phase_free_gp_llr"]))
    return audits


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="AADR v66.p1 directory")
    ap.add_argument("--prov-tsv", type=Path, default=OUT / "phase1_mt_provenance.tsv")
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--bio-bin", type=Path, default=None)
    ap.add_argument("--sam-dump", type=Path, default=None, help="Path to sra-tools sam-dump binary (enables fast AWS S3 SRA Normalized path)")
    ap.add_argument("--glimpse-bin", type=Path, default=None)
    ap.add_argument("--ref-root", type=Path, default=None)
    ap.add_argument("--te-h5-dir", type=Path, default=None, help="Public 34-genome te32+Norwich ancIBD HDF5 directory")
    ap.add_argument("--neg-ctrl-ckpt-dir", type=Path, default=None, help="Optional checkpoint directory of unrelated non-Jewish negative controls (e.g. Study 42 Scandinavian genomes)")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--recon-workers", type=int, default=6, help="Parallel per-contig sam-dump workers")
    ap.add_argument("--extract-aadr-only", action="store_true")
    args = ap.parse_args()

    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)

    recs = load_target_records(args.prov_tsv, DEFAULT_TARGETS)
    aadr_path = work / "aadr_8targets.npz"
    ensure_aadr_npz(args.archive, recs, aadr_path)
    if args.extract_aadr_only:
        return

    global h5py, pd, pysam, VCF
    import h5py as _h5py
    import pandas as _pd
    import pysam as _pysam
    from cyvcf2 import VCF as _VCF
    h5py, pd, pysam, VCF = _h5py, _pd, _pysam, _VCF

    t0 = time.time()
    dl_dir = work / "downloads"
    bam_dir = work / "bams_masked"
    pil_dir = work / "pileups"
    qc_dir = work / "qc"
    for d in (dl_dir, bam_dir, pil_dir, qc_dir):
        d.mkdir(parents=True, exist_ok=True)

    aria2c = str(args.bio_bin / "aria2c")
    samtools = str(args.bio_bin / "samtools")
    bcftools = str(args.bio_bin / "bcftools")
    sam_dump = str(args.sam_dump) if args.sam_dump else None
    panel_dir = args.ref_root / "refs" / "1000g_phase3_b37"
    hs37_fa = args.ref_root / "refs" / "hs37d5" / "hs37d5.fa"
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"

    ncbi_cat = fetch_ncbi_sra_catalog([r["run"] for r in recs]) if sam_dump else {}
    if sam_dump:
        n_aws = sum(1 for r in recs if ncbi_cat.get(r["run"], {}).get("has_alignment") and ncbi_cat.get(r["run"], {}).get("sra_norm"))
        tot_sra_gb = sum(ncbi_cat[r["run"]]["sra_norm"]["size_bytes"] for r in recs if ncbi_cat.get(r["run"], {}).get("sra_norm")) / 1e9
        log(f"[NCBI] AWS S3 aligned SRA Normalized available for {n_aws}/{len(recs)} targets ({tot_sra_gb:.2f} GB vs {sum(r['size_bytes'] for r in recs)/1e9:.2f} GB ENA)")

    aadr_npz = np.load(str(aadr_path))
    log(f"Starting Study 43 Phase 2 across {len(recs)} targets ({sum(r['size_bytes'] for r in recs)/1e9:.2f} GB ENA equiv): {[r['sample_id'] for r in recs]}")

    prov_rows, qc_rows = [], []
    with ThreadPoolExecutor(max_workers=1) as dl_ex:
        dl_futs = {}
        g0 = recs[0]
        if not ((work / "checkpoints" / f"{g0['sample_id']}.npz").exists() and (pil_dir / f"{g0['sample_id']}.npz").exists() and (qc_dir / f"{g0['sample_id']}.json").exists()):
            dl_futs[g0["sample_id"]] = dl_ex.submit(
                download_and_prepare_bam, g0, dl_dir, aria2c, sam_dump, samtools, ncbi_cat.get(g0["run"]), args.recon_workers
            )

        for idx, rec in enumerate(recs):
            sid = rec["sample_id"]
            ckpt = work / "checkpoints" / f"{sid}.npz"
            pil_npz = pil_dir / f"{sid}.npz"
            qc_json = qc_dir / f"{sid}.json"
            prov_json = dl_dir / f"{sid}.download.json"

            if sid in dl_futs:
                prov = dl_futs[sid].result()
            elif prov_json.exists():
                prov = json.loads(prov_json.read_text())
                prov.setdefault("source", "ena_http")
                prov.setdefault("reconstruct_sec", 0.0)
            else:
                prov = download_and_prepare_bam(rec, dl_dir, aria2c, sam_dump, samtools, ncbi_cat.get(rec["run"]), args.recon_workers)
            prov_rows.append(prov)

            if idx + 1 < len(recs):
                nxt = recs[idx + 1]
                nsid = nxt["sample_id"]
                if not ((work / "checkpoints" / f"{nsid}.npz").exists() and (pil_dir / f"{nsid}.npz").exists() and (qc_dir / f"{nsid}.json").exists()):
                    dl_futs[nsid] = dl_ex.submit(
                        download_and_prepare_bam, nxt, dl_dir, aria2c, sam_dump, samtools, ncbi_cat.get(nxt["run"]), args.recon_workers
                    )

            if ckpt.exists() and pil_npz.exists() and qc_json.exists():
                qc_rows.append(json.loads(qc_json.read_text()))
                log(f"[{sid}] Complete checkpoint + pileup + QC already present; skipping compute.")
                continue

            raw_bam = dl_dir / rec["filename"]
            masked_bam = bam_dir / f"{sid}.masked.bam"
            bam_qc_json = qc_dir / f"{sid}.bam_qc.json"

            if bam_qc_json.exists() and masked_bam.exists() and Path(str(masked_bam) + ".bai").exists():
                bam_qc = json.loads(bam_qc_json.read_text())
                log(f"[QC {sid}] Reusing existing masked BAM and {bam_qc_json.name}")
            else:
                bam_qc = audit_and_mask_bam(sid, raw_bam, masked_bam, hs37_fa, panel_dir, samtools)
                bam_qc_json.write_text(json.dumps(bam_qc, indent=2))
            for p_rm in (raw_bam, raw_bam.with_name(raw_bam.name + ".bai")):
                if p_rm.exists():
                    p_rm.unlink()

            extract_raw_pileups(sid, masked_bam, haproh_ref, pil_npz, args.workers)
            imp_qc = impute_one_genome(sid, bam_qc["inferred_sex"], masked_bam, work, args.glimpse_bin, panel_dir, haproh_ref, bcftools, args.workers)

            for p_rm in (masked_bam, masked_bam.with_name(masked_bam.name + ".bai")):
                if p_rm.exists():
                    p_rm.unlink()

            conc = check_aadr_concordance(sid, aadr_npz, pil_npz, ckpt, haproh_ref)
            full_qc = {**dict(tier=rec["tier"], note=rec["note"]), **bam_qc, **imp_qc, **conc}
            qc_json.write_text(json.dumps(full_qc, indent=2))
            qc_rows.append(full_qc)

    pd.DataFrame(prov_rows).to_csv(OUT / "phase2_ena_provenance.tsv", sep="\t", index=False)
    pd.DataFrame(qc_rows).to_csv(OUT / "phase2_bam_imputation_qc.tsv", sep="\t", index=False)

    # Build merged 42-genome HDF5 & run official ancIBD v0.8 (min_cm=4.0, IBD2=True)
    h5_42_dir = work / "ancibd_h5_42"
    all_samples, te_samples, new_samples = build_merged_42_hdf5(args.te_h5_dir, recs, work / "checkpoints", haproh_ref, h5_42_dir)

    pair_class_map: dict[tuple[str, str], str] = {}
    run_pairs: list[tuple[str, str]] = []
    # 1. All 272 target x medieval Jewish pairs
    for ns in new_samples:
        for ts in te_samples:
            run_pairs.append((ns, ts))
            pair_class_map[tuple(sorted((ns, ts)))] = "target_x_jewish"
    # 2. All 28 internal PRJEB53564 x PRJEB53564 cross-site background pairs
    for i in range(len(new_samples)):
        for j in range(i + 1, len(new_samples)):
            run_pairs.append((new_samples[i], new_samples[j]))
            pair_class_map[tuple(sorted((new_samples[i], new_samples[j])))] = "target_x_target_bg"
    # 3. 3 built-in medieval Jewish positive controls
    for a, b, lbl in POSITIVE_CONTROLS:
        if a in all_samples and b in all_samples:
            run_pairs.append((a, b))
            pair_class_map[tuple(sorted((a, b)))] = f"positive_control:{lbl}"

    log(f"[ancIBD] Running official ancIBD v0.8 (min_cm=4.0, IBD2=True) across {len(run_pairs)} pairs (272 target x Jewish + 28 target-bg + 3 controls)...")
    all_tracts = []
    with ProcessPoolExecutor(max_workers=min(args.workers, 11)) as ex:
        for ch, rows_c in ex.map(_ancibd_chr_worker, [(c, str(h5_42_dir / "ch"), all_samples, run_pairs, 4.0) for c in AUTOSOMES]):
            all_tracts.extend(rows_c)

    if all_tracts:
        tdf = pd.DataFrame(all_tracts)
        tdf["pair_class"] = [pair_class_map.get(tuple(sorted((str(a), str(b)))), "other") for a, b in zip(tdf["iid1"], tdf["iid2"])]
        tdf["len_cm"] = (tdf["lengthM"] * 100.0).round(2)
        tdf["start_cm"] = (tdf["StartM"] * 100.0).round(2)
        tdf["end_cm"] = (tdf["EndM"] * 100.0).round(2)
        tdf["snp_per_cm"] = (tdf["length"] / (tdf["lengthM"] * 100.0)).round(1)
        tdf["passes_snp_cm_220"] = (tdf["snp_per_cm"] >= 220.0).astype(int)
        tdf = tdf.sort_values(by=["passes_snp_cm_220", "pair_class", "len_cm"], ascending=[False, True, False])
    else:
        tdf = pd.DataFrame(columns=["iid1", "iid2", "ch", "Start", "End", "length", "StartBP", "EndBP", "StartM", "EndM", "lengthM", "pair_class", "len_cm", "start_cm", "end_cm", "snp_per_cm", "passes_snp_cm_220"])
    tdf.to_csv(OUT / "phase2_ancibd_tracts_ge4cm.tsv", sep="\t", index=False)

    # All primary summaries use ancIBD's standard >=220 SNPs/cM density filter (removes chr1 centromere deserts)
    tdf_clean = tdf[tdf["passes_snp_cm_220"] == 1].copy()

    # Pair-level summary across all 303 pairs (density-filtered >=220 SNPs/cM)
    recs_by_gid = {r["genetic_id"]: r for r in recs}
    pair_rows = []
    for a, b in run_pairs:
        pk = tuple(sorted((a, b)))
        pc = pair_class_map[pk]
        sub = tdf_clean[((tdf_clean["iid1"] == a) & (tdf_clean["iid2"] == b)) | ((tdf_clean["iid1"] == b) & (tdf_clean["iid2"] == a))] if len(tdf_clean) else tdf_clean
        lens = sub["len_cm"].values if len(sub) else np.array([])
        pair_rows.append(dict(
            pair_class=pc,
            id1=a,
            id2=b,
            tier=recs_by_gid[a]["tier"] if a in recs_by_gid else "control",
            n_ge4=int((lens >= 4.0).sum()),
            sum_ge4_cm=round(float(lens[lens >= 4.0].sum()), 2) if len(lens) else 0.0,
            n_ge6=int((lens >= 6.0).sum()),
            sum_ge6_cm=round(float(lens[lens >= 6.0].sum()), 2) if len(lens) else 0.0,
            n_ge8=int((lens >= 8.0).sum()),
            sum_ge8_cm=round(float(lens[lens >= 8.0].sum()), 2) if len(lens) else 0.0,
            n_ge12=int((lens >= 12.0).sum()),
            sum_ge12_cm=round(float(lens[lens >= 12.0].sum()), 2) if len(lens) else 0.0,
            max_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
        ))
    pdf = pd.DataFrame(pair_rows).sort_values(by=["pair_class", "sum_ge6_cm", "max_cm"], ascending=[True, False, False])
    pdf.to_csv(OUT / "phase2_ancibd_pair_summary.tsv", sep="\t", index=False)

    def _unique_loci(sub_df):
        if len(sub_df) == 0:
            return 0, 0.0
        n_loc, tot_cm = 0, 0.0
        for _ch, g in sub_df.groupby("ch"):
            iv = sorted(zip(g["StartM"] * 100.0, g["EndM"] * 100.0))
            merged = []
            for s, e in iv:
                if not merged or s > merged[-1][1]:
                    merged.append([s, e])
                else:
                    merged[-1][1] = max(merged[-1][1], e)
            n_loc += len(merged)
            tot_cm += sum(e - s for s, e in merged)
        return n_loc, round(tot_cm, 2)

    # Per-target summary (density-filtered >=220 SNPs/cM, with deduplicated loci & community breakdown)
    targ_rows = []
    for r in recs:
        gid = r["genetic_id"]
        sub_j = pdf[(pdf["pair_class"] == "target_x_jewish") & (pdf["id1"] == gid)]
        sub_b = pdf[(pdf["pair_class"] == "target_x_target_bg") & ((pdf["id1"] == gid) | (pdf["id2"] == gid))]
        tr_j = tdf_clean[(tdf_clean["pair_class"] == "target_x_jewish") & ((tdf_clean["iid1"] == gid) | (tdf_clean["iid2"] == gid))]
        u4_n, u4_cm = _unique_loci(tr_j)
        other_j = np.where(tr_j["iid1"] == gid, tr_j["iid2"], tr_j["iid1"]) if len(tr_j) else np.array([])
        erf_cm = round(float(tr_j[[x.startswith("I") for x in other_j]]["len_cm"].sum()) / 25.0, 2) if len(tr_j) else 0.0
        tar_cm = round(float(tr_j[[x.startswith("ROQ") for x in other_j]]["len_cm"].sum()) / 7.0, 2) if len(tr_j) else 0.0
        nor_cm = round(float(tr_j[[x.startswith("SB") for x in other_j]]["len_cm"].sum()) / 2.0, 2) if len(tr_j) else 0.0
        best_j = sub_j.iloc[0] if len(sub_j) else None
        targ_rows.append(dict(
            master_id=r["sample_id"],
            genetic_id=gid,
            tier=r["tier"],
            note=r["note"],
            pairs_jewish_ge4=int((sub_j["n_ge4"] > 0).sum()),
            tracts_jewish_ge4=int(sub_j["n_ge4"].sum()),
            pairs_jewish_ge6=int((sub_j["n_ge6"] > 0).sum()),
            tracts_jewish_ge6=int(sub_j["n_ge6"].sum()),
            pairs_jewish_ge8=int((sub_j["n_ge8"] > 0).sum()),
            pairs_jewish_ge12=int((sub_j["n_ge12"] > 0).sum()),
            tot_jewish_ge4_cm=round(float(sub_j["sum_ge4_cm"].sum()), 2),
            cm_per_jewish_pair_ge4=round(float(sub_j["sum_ge4_cm"].sum()) / 34.0, 2),
            uniq_jewish_ge4_loci=u4_n,
            uniq_jewish_ge4_cm=u4_cm,
            erfurt_cm_per_pair=erf_cm,
            tarrega_cm_per_pair=tar_cm,
            norwich_cm_per_pair=nor_cm,
            tot_jewish_ge6_cm=round(float(sub_j["sum_ge6_cm"].sum()), 2),
            tot_jewish_ge8_cm=round(float(sub_j["sum_ge8_cm"].sum()), 2),
            max_jewish_cm=round(float(sub_j["max_cm"].max()), 2) if len(sub_j) else 0.0,
            best_jewish_partner=str(best_j["id2"]) if best_j is not None and float(best_j["max_cm"]) > 0 else "none",
            bg_pairs_ge4=int((sub_b["n_ge4"] > 0).sum()),
            bg_pairs_ge6=int((sub_b["n_ge6"] > 0).sum()),
            bg_pairs_ge8=int((sub_b["n_ge8"] > 0).sum()),
            bg_max_cm=round(float(sub_b["max_cm"].max()), 2) if len(sub_b) else 0.0,
        ))
    t_summ = pd.DataFrame(targ_rows)
    t_summ.to_csv(OUT / "phase2_target_summary.tsv", sep="\t", index=False)

    # Independent phase-free GP-Cotterman + imputation-free raw-BAM audit on all clean >=5.5 cM tracts!
    log("[Audit] Running phase-free GP-Cotterman + imputation-free raw-BAM verification on clean (>=220 SNPs/cM) >=5.5 cM tracts...")
    audits = verify_tracts_phase_free_and_raw(tdf, h5_42_dir, pil_dir, haproh_ref, all_samples, recs_by_gid)
    if audits:
        pd.DataFrame(audits).to_csv(OUT / "phase2_tract_raw_bam_audit.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=[
            "pair_class", "raw_mode", "target_id", "partner_id", "tier", "note", "chrom", "start_bp", "end_bp", "start_cm", "end_cm",
            "len_cm", "n_snps_ancibd", "snp_per_cm", "in_mhc", "phase_free_gp_llr", "gp99_both_hom_n", "gp99_oh_count",
            "raw_in_tv_n", "raw_in_R_tv", "raw_out_R_tv", "raw_2x_in_n", "raw_2x_in_oh", "raw_2x_out_oh",
        ]).to_csv(OUT / "phase2_tract_raw_bam_audit.tsv", sep="\t", index=False)

    # Optional non-Jewish negative-control calibration (same 34-genome te32+Norwich archive, >=220 SNPs/cM)
    if args.neg_ctrl_ckpt_dir and args.neg_ctrl_ckpt_dir.exists():
        nc_ids = sorted(p.stem for p in args.neg_ctrl_ckpt_dir.glob("*.npz"))
        if nc_ids:
            log(f"[NegCtrl] Running empirical background calibration on {len(nc_ids)} negative controls vs 34 medieval Jewish genomes...")
            nc_recs = [dict(sample_id=s, genetic_id=f"{s}.SG") for s in nc_ids]
            h5_nc_dir = work / "ancibd_h5_negctrl"
            nc_all, nc_te, nc_new = build_merged_42_hdf5(args.te_h5_dir, nc_recs, args.neg_ctrl_ckpt_dir, haproh_ref, h5_nc_dir)
            nc_pairs = [(ns, ts) for ns in nc_new for ts in nc_te]
            nc_tracts = []
            with ProcessPoolExecutor(max_workers=min(args.workers, 11)) as ex:
                for _ch, rows_c in ex.map(_ancibd_chr_worker, [(c, str(h5_nc_dir / "ch"), nc_all, nc_pairs, 4.0) for c in AUTOSOMES]):
                    nc_tracts.extend(rows_c)
            nc_df = pd.DataFrame(nc_tracts) if nc_tracts else pd.DataFrame(columns=["iid1", "iid2", "ch", "Start", "End", "length", "StartBP", "EndBP", "StartM", "EndM", "lengthM"])
            if len(nc_df):
                nc_df["len_cm"] = (nc_df["lengthM"] * 100.0).round(2)
                nc_df["snp_per_cm"] = (nc_df["length"] / (nc_df["lengthM"] * 100.0)).round(1)
                nc_df = nc_df[nc_df["snp_per_cm"] >= 220.0].copy()
            nc_rows = []
            for gid in nc_new:
                st = nc_df[(nc_df["iid1"] == gid) | (nc_df["iid2"] == gid)] if len(nc_df) else nc_df
                u4_n, u4_cm = _unique_loci(st)
                other_j = np.where(st["iid1"] == gid, st["iid2"], st["iid1"]) if len(st) else np.array([])
                erf_cm = round(float(st[[x.startswith("I") for x in other_j]]["len_cm"].sum()) / 25.0, 2) if len(st) else 0.0
                tar_cm = round(float(st[[x.startswith("ROQ") for x in other_j]]["len_cm"].sum()) / 7.0, 2) if len(st) else 0.0
                nor_cm = round(float(st[[x.startswith("SB") for x in other_j]]["len_cm"].sum()) / 2.0, 2) if len(st) else 0.0
                nc_rows.append(dict(
                    control_id=gid,
                    cohort="IronAge_Scandinavia_PRJEB87274",
                    tracts_jewish_ge4=len(st),
                    tracts_jewish_ge6=int((st["len_cm"] >= 6.0).sum()) if len(st) else 0,
                    tracts_jewish_ge8=int((st["len_cm"] >= 8.0).sum()) if len(st) else 0,
                    tot_jewish_ge4_cm=round(float(st["len_cm"].sum()), 2) if len(st) else 0.0,
                    cm_per_jewish_pair_ge4=round(float(st["len_cm"].sum()) / 34.0, 2) if len(st) else 0.0,
                    uniq_jewish_ge4_loci=u4_n,
                    uniq_jewish_ge4_cm=u4_cm,
                    erfurt_cm_per_pair=erf_cm,
                    tarrega_cm_per_pair=tar_cm,
                    norwich_cm_per_pair=nor_cm,
                    max_jewish_cm=round(float(st["len_cm"].max()), 2) if len(st) else 0.0,
                ))
            pd.DataFrame(nc_rows).to_csv(OUT / "phase2_negative_control_calibration.tsv", sep="\t", index=False)
            shutil.rmtree(h5_nc_dir, ignore_errors=True)

    log(f"=== STUDY 43 PHASE 2 COMPLETE IN {(time.time()-t0)/60:.1f} min ===")
    print(t_summ.to_string(index=False))
    print("\n--- Positive Controls ---")
    print(pdf[pdf["pair_class"].str.startswith("positive_control")].to_string(index=False))
    if audits:
        print(f"\n--- >=5.5 cM Target x Jewish Tracts Audited ({len(audits)}) ---")
        print(pd.DataFrame(audits).head(25).to_string(index=False))


if __name__ == "__main__":
    main()
