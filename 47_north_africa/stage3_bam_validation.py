#!/usr/bin/env python3
"""Study 47 Stage 3: Raw-BAM GLIMPSE2 diploid imputation, ancIBD (4-12+ cM),
diploid GP-ROH, phase-free GP-Cotterman, and imputation-free raw-BAM validation
across 14 public-ENA/SRA genomes in three North/Northeast African cohorts:

  - 1A_canaries   (PRJEB86458, shotgun): gun005.SG, gun008.SG (Gran Canaria lead),
                  gun011.SG (Tenerife negative control)
  - 1C_kulubnarti (PRJEB42975, 1240k UDG): I6336.AG, I6324.AG, I18521.AG, I18522.AG,
                  I18518.AG (unannotated 21-S-46 leads) + I18525.AG, I18509.AG,
                  I18507.AG (archive positive controls)
  - 1D_taforalt   (PRJNA422662/SRP132033, 1240k ss.minus): TAF014.AG, TAF012.AG
                  (Pleistocene lead), TAF009.AG (Pass negative control)

All file paths (AADR v66.p1 archive, tools, 1000G Phase 3 reference chunks, template
1240k coordinate/AF HDF5s, working directory) are passed via CLI flags; no private or
host-specific paths are hardcoded.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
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

h5py = None
pd = None
pysam = None
VCF = None

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
AUTOSOMES = list(range(1, 23))

# Verified ENA/NCBI metadata (ordered by module, smallest-first inside each module)
TARGETS: list[dict] = [
    # Module 1A: Canary Islands Amazigh (PRJEB86458, ds.minus shotgun)
    dict(
        group="1A_canaries", sample_id="gun008", genetic_id="gun008.SG",
        role="lead_canaries", study="PRJEB86458", run="ERR2185282",
        filename="gun008_merged.170227.hs37d5.fa.cons.90perc.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR218/ERR2185282/gun008_merged.170227.hs37d5.fa.cons.90perc.bam",
        ena_bytes=979468658, ena_md5="acf693a61a1d2f2903a6b5558384e1bd",
        non_udg=True, note="Gran Canaria 884-994 calCE 0.34x shotgun",
    ),
    dict(
        group="1A_canaries", sample_id="gun005", genetic_id="gun005.SG",
        role="lead_canaries", study="PRJEB86458", run="ERR2185281",
        filename="gun005_merged.170227.hs37d5.fa.cons.90perc.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR218/ERR2185281/gun005_merged.170227.hs37d5.fa.cons.90perc.bam",
        ena_bytes=1779904011, ena_md5="d3ce8a1d689c17e58878744ac48a6532",
        non_udg=True, note="Gran Canaria 892-1022 calCE 0.54x shotgun",
    ),
    dict(
        group="1A_canaries", sample_id="gun011", genetic_id="gun011.SG",
        role="neg_ctrl_canaries", study="PRJEB86458", run="ERR2185283",
        filename="gun011_merged.170227.hs37d5.fa.cons.90perc.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR218/ERR2185283/gun011_merged.170227.hs37d5.fa.cons.90perc.bam",
        ena_bytes=9577083786, ena_md5="835e1c694a402e0a42ed84bc228a5a97",
        non_udg=True, note="Tenerife 704-887 calCE 4.58x shotgun neg ctrl",
    ),
    # Module 1C: Kulubnarti Christian Nubia (PRJEB42975, 1240k UDG-treated)
    dict(
        group="1C_kulubnarti", sample_id="I18507", genetic_id="I18507.AG",
        role="pos_ctrl_kulubnarti", study="PRJEB42975", run="ERR7198433",
        filename="I18507.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198433/I18507.hg19.bam",
        ena_bytes=110845963, ena_md5="06f21870a927bcdd591270d7fa450c3c",
        non_udg=False, note="21-S-46 S114 2.5d ctrl to I18522 (ss.USER)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I18518", genetic_id="I18518.AG",
        role="lead_kulubnarti", study="PRJEB42975", run="ERR7198449",
        filename="I18518.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198449/I18518.hg19.bam",
        ena_bytes=124864463, ena_md5="15b484c5843f4a6391c4fd92edefe0d4",
        non_udg=False, note="21-S-46 S201 lead to I6336 (0.33x ss.USER)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I18509", genetic_id="I18509.AG",
        role="pos_ctrl_kulubnarti", study="PRJEB42975", run="ERR7198435",
        filename="I18509.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198435/I18509.hg19.bam",
        ena_bytes=132915288, ena_md5="205e255ff1276114f70830acda2604a7",
        non_udg=False, note="21-S-46 S132 1.0d sister ctrl to I6324 (ss.USER)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I18522", genetic_id="I18522.AG",
        role="lead_kulubnarti", study="PRJEB42975", run="ERR7198453",
        filename="I18522.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198453/I18522.hg19.bam",
        ena_bytes=145655288, ena_md5="a01d4e368971bf76b7a7b981f30881ec",
        non_udg=False, note="21-S-46 S235 lead to I18521 (0.35x ss.USER)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I18521", genetic_id="I18521.AG",
        role="lead_kulubnarti", study="PRJEB42975", run="ERR7198452",
        filename="I18521.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198452/I18521.hg19.bam",
        ena_bytes=151840976, ena_md5="b55bd2507885d736e0e14226a60043ac",
        non_udg=False, note="21-S-46 S218 lead to I18522 (0.49x ss.USER)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I18525", genetic_id="I18525.AG",
        role="pos_ctrl_kulubnarti", study="PRJEB42975", run="ERR7198458",
        filename="I18525.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198458/I18525.hg19.bam",
        ena_bytes=160823660, ena_md5="d096fd56f00578043e7a12f1ba2df5e7",
        non_udg=False, note="21-S-46 S37 2.5d ctrl to I6336 (ss.USER)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I6324", genetic_id="I6324.AG",
        role="lead_kulubnarti", study="PRJEB42975", run="ERR7198436",
        filename="I6324.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198436/I6324.hg19.bam",
        ena_bytes=189376289, ena_md5="de23ab2ebe973846bab53b78f6bd2bba",
        non_udg=False, note="21-S-46 S133 lead to I6336 (0.71x ds.half)",
    ),
    dict(
        group="1C_kulubnarti", sample_id="I6336", genetic_id="I6336.AG",
        role="lead_kulubnarti", study="PRJEB42975", run="ERR7198455",
        filename="I6336.hg19.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR719/ERR7198455/I6336.hg19.bam",
        ena_bytes=308566471, ena_md5="ec934b80b7f717266d145b1707cfdc4f",
        non_udg=False, note="21-S-46 S27 lead hub (1.00x ds.half)",
    ),
    # Module 1D: Taforalt Cave Pleistocene Morocco (SRP132033 / PRJNA422662, 1240k ss.minus)
    dict(
        group="1D_taforalt", sample_id="TAF012", genetic_id="TAF012.AG",
        role="lead_taforalt", study="SRP132033", run="SRR6664772",
        filename="TAF012_1240k_mapQ30_merged.bam",
        ena_url="", ena_bytes=391000000, ena_md5="",
        non_udg=True, note="Taforalt 12888-12175 calBCE 0.51x 1240k ss.minus",
    ),
    dict(
        group="1D_taforalt", sample_id="TAF009", genetic_id="TAF009.AG",
        role="neg_ctrl_taforalt", study="SRP132033", run="SRR6664777",
        filename="TAF009_1240k_mapQ30_merged.bam",
        ena_url="", ena_bytes=399000000, ena_md5="",
        non_udg=True, note="Taforalt 12849-12097 calBCE 0.32x 1240k neg ctrl",
    ),
    dict(
        group="1D_taforalt", sample_id="TAF014", genetic_id="TAF014.AG",
        role="lead_taforalt", study="SRP132033", run="SRR6664770",
        filename="TAF014_1240k_mapQ30_merged.bam",
        ena_url="", ena_bytes=1219000000, ena_md5="",
        non_udg=True, note="Taforalt 13200-11900 BCE 3.79x 1240k ss.minus",
    ),
]

PAIR_LABELS: dict[tuple[str, str], str] = {
    ("gun005.SG", "gun008.SG"): "focal_lead:canaries_gran_canaria",
    ("gun005.SG", "gun011.SG"): "neg_ctrl:canaries_inter_island",
    ("gun008.SG", "gun011.SG"): "neg_ctrl:canaries_inter_island",
    ("I18509.AG", "I6324.AG"): "pos_ctrl:kulubnarti_1d_sisters",
    ("I18525.AG", "I6336.AG"): "pos_ctrl:kulubnarti_2.5d",
    ("I18507.AG", "I18522.AG"): "pos_ctrl:kulubnarti_2.5d",
    ("I18521.AG", "I18522.AG"): "focal_lead:kulubnarti_chr17_trio",
    ("I18518.AG", "I6336.AG"): "focal_lead:kulubnarti_chr10",
    ("I6324.AG", "I6336.AG"): "focal_lead:kulubnarti_chr2_allmarker",
    ("TAF012.AG", "TAF014.AG"): "focal_lead:taforalt_pleistocene",
    ("TAF009.AG", "TAF012.AG"): "neg_ctrl:taforalt_same_cave",
    ("TAF009.AG", "TAF014.AG"): "neg_ctrl:taforalt_same_cave",
}


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def decode_allele_arr(arr) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim > 1:
        a = a[:, 0]
    out = a.astype(str)
    if len(out) > 0 and any(len(s) > 1 and ("[" in s or "b'" in s) for s in out[:20]):
        raise RuntimeError(f"Malformed allele strings in HDF5: {out[:5]}")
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


def ensure_aadr_npz(archive_dir: Path, recs: list[dict], dst: Path) -> None:
    if dst.exists():
        z = np.load(str(dst))
        if all(f"g_{r['sample_id']}" in z.files for r in recs):
            log(f"[AADR] Reusing {dst.name}")
            return
    dst.parent.mkdir(parents=True, exist_ok=True)
    log(f"[AADR] Extracting {len(recs)} genomes from public AADR v66.p1 2M archive...")
    aadr_snp = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = archive_dir / "2M.geno.zst"

    chroms, bps, a1s, a2s, is_tv = [], [], [], [], []
    with aadr_snp.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chroms.append(int(p[1]))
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

    ind_list = [ln.split()[0] for ln in aadr_ind.open(encoding="utf-8") if ln.strip()]
    imap = {x: i for i, x in enumerate(ind_list)}
    row_to_sid = {}
    for r in recs:
        gid = r["genetic_id"]
        if gid not in imap:
            raise RuntimeError(f"Missing {gid} in {aadr_ind}")
        row_to_sid[imap[gid]] = r["sample_id"]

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


def fetch_ncbi_sra_catalog(run_accessions: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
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


def _aria2c_verified_download(url: str, dst: Path, exp_bytes: int, exp_md5: str, aria2c: str, sid: str, max_attempts: int = 20) -> tuple[str, str, int, float]:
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
            log(f"[DL {sid}] Checksum mismatch on attempt {attempt} (got {got_md5}/{got_bytes}, exp {exp_md5}/{exp_bytes}); retrying...")
            time.sleep(5)
            continue
        log(f"[DL {sid}] Attempt {attempt}/{max_attempts} exited {res.returncode}, retrying in 5s...")
        time.sleep(5)
    raise RuntimeError(f"Download failed for {sid} after {max_attempts} attempts (resumable .part preserved)")


def download_and_prepare_bam(
    rec: dict,
    dl_dir: Path,
    aria2c: str,
    sam_dump: str | None,
    samtools: str,
    ncbi_meta: dict | None,
    recon_workers: int = 6,
) -> dict:
    dl_dir.mkdir(parents=True, exist_ok=True)
    sid = rec["sample_id"]
    dst = dl_dir / rec["filename"]
    prov_json = dl_dir / f"{sid}.download.json"
    if prov_json.exists() and dst.exists() and dst.stat().st_size > 1_000_000:
        meta = json.loads(prov_json.read_text())
        log(f"[DL {sid}] Reusing verified {dst.name}")
        return meta

    # Priority 1: Direct free worldwide AWS BAM
    if ncbi_meta and ncbi_meta.get("direct_bam"):
        db = ncbi_meta["direct_bam"]
        try:
            got_md5, got_sha, got_bytes, dt = _aria2c_verified_download(
                db["url"], dst, db["size_bytes"], db["md5"], aria2c, sid, max_attempts=15
            )
            mb_s = (got_bytes / 1e6) / dt
            meta = dict(
                group=rec["group"], sample_id=sid, genetic_id=rec["genetic_id"], role=rec["role"],
                study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
                source="aws_direct_bam", url=db["url"], size_bytes=got_bytes, md5=got_md5,
                sha256=got_sha, download_sec=round(dt, 1), reconstruct_sec=0.0, avg_mb_s=round(mb_s, 2),
            )
            prov_json.write_text(json.dumps(meta, indent=2))
            log(f"[AWS BAM {sid}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.0f}s, {mb_s:.1f} MB/s)")
            return meta
        except Exception as exc:
            log(f"[AWS BAM {sid}] Failed ({exc}); trying SRA Normalized / ENA...")

    # Priority 2: Aligned SRA Normalized on AWS S3 + parallel per-contig sam-dump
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
            hdr_txt = ""
            for probe in ("1:1-1", "chr1:1-1", "MT:1-1", "chrM:1-1", "22:1-1", "chr22:1-1"):
                p = subprocess.run(
                    [sam_dump, "--header", "--aligned-region", probe, str(sra_path)],
                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                )
                if "@SQ\t" in p.stdout:
                    hdr_txt = p.stdout
                    break
            main_names = set(
                [str(i) for i in range(1, 23)] + ["X", "MT"]
                + [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrM", "chrMT"]
            )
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
                group=rec["group"], sample_id=sid, genetic_id=rec["genetic_id"], role=rec["role"],
                study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
                source="aws_sra_normalized", url=sn_info["url"], size_bytes=got_bytes,
                md5=got_md5, sha256=got_sha, reconstructed_bam_bytes=dst.stat().st_size,
                ena_bam_bytes=rec["ena_bytes"], ena_bam_md5=rec["ena_md5"],
                download_sec=round(dt_dl, 1), reconstruct_sec=round(dt_rec, 1), avg_mb_s=round(mb_s, 2),
            )
            prov_json.write_text(json.dumps(meta, indent=2))
            log(f"[AWS SRA {sid}] Reconstructed {dst.name} ({dst.stat().st_size/1e9:.2f} GB in {dt_rec:.1f}s)")
            return meta
        except Exception as exc:
            shutil.rmtree(recon_dir, ignore_errors=True)
            log(f"[AWS SRA {sid}] AWS SRA path failed ({exc}); falling back to ENA HTTP...")

    if not rec.get("ena_url"):
        raise RuntimeError(f"No ENA fallback URL available for {sid} ({rec['run']})")
    got_md5, got_sha, got_bytes, dt = _aria2c_verified_download(
        rec["ena_url"], dst, rec["ena_bytes"], rec["ena_md5"], aria2c, sid, max_attempts=40
    )
    mb_s = (got_bytes / 1e6) / dt
    meta = dict(
        group=rec["group"], sample_id=sid, genetic_id=rec["genetic_id"], role=rec["role"],
        study_accession=rec["study"], run_accession=rec["run"], filename=rec["filename"],
        source="ena_http", url=rec["ena_url"], size_bytes=got_bytes, md5=got_md5,
        sha256=got_sha, download_sec=round(dt, 1), reconstruct_sec=0.0, avg_mb_s=round(mb_s, 2),
    )
    prov_json.write_text(json.dumps(meta, indent=2))
    log(f"[ENA {sid}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.0f}s, {mb_s:.1f} MB/s)")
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


def audit_and_mask_bam(
    rec: dict,
    raw_bam: Path,
    masked_bam: Path,
    hs37_fa: Path,
    panel_dir: Path,
    samtools: str,
    workers: int,
) -> dict:
    sid = rec["sample_id"]
    if not Path(str(raw_bam) + ".bai").exists():
        subprocess.run([samtools, "index", "-@", "4", str(raw_bam)], check=True)

    with pysam.AlignmentFile(str(raw_bam), "rb") as bam:
        has_chr = ("chr1" in bam.references) and ("1" not in bam.references)
        c1 = "chr1" if has_chr else "1"
        ln1 = bam.get_reference_length(c1)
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

        # Build normalized bare-contig header (1..22, X, MT) so GLIMPSE2 matches 1000G bins cleanly
        out_hdr = bam.header.to_dict()
        if has_chr:
            for sq in out_hdr.get("SQ", []):
                sn = sq["SN"]
                if sn in ("chrM", "chrMT"):
                    sq["SN"] = "MT"
                elif sn.startswith("chr"):
                    sq["SN"] = sn[3:]
        main_src_contigs = []
        keep_set = set([str(i) for i in range(1, 23)] + ["X", "MT"] + [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrM", "chrMT"])
        for ref_name in bam.references:
            if ref_name in keep_set:
                main_src_contigs.append(ref_name)

    ct1 = float(ct5[0] / max(c5[0], 1))
    ct2 = float(ct5[1] / max(c5[1], 1))
    ga1 = float(ga3[0] / max(g3[0], 1))
    ga2 = float(ga3[1] / max(g3[1], 1))
    trim_bp = 7 if (rec.get("non_udg") or ct2 >= 0.02 or ga2 >= 0.02) else 2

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

    # Parallel per-contig terminal BQ masking + chr-prefix normalization + samtools cat
    t_m = time.time()
    masked_bam.parent.mkdir(parents=True, exist_ok=True)
    m_tmp_dir = masked_bam.parent / f"mask_tmp_{sid}"
    if m_tmp_dir.exists():
        shutil.rmtree(m_tmp_dir)
    m_tmp_dir.mkdir(parents=True, exist_ok=True)
    jobs = [
        (str(raw_bam), str(m_tmp_dir / f"m_{i:02d}_{c}.bam"), c, out_hdr, trim_bp)
        for i, c in enumerate(main_src_contigs)
    ]
    with ProcessPoolExecutor(max_workers=min(workers, 12)) as ex:
        part_bams = list(ex.map(_mask_one_contig, jobs))
    tmp_out = masked_bam.with_name(masked_bam.name + ".tmp")
    subprocess.run([samtools, "cat", "-o", str(tmp_out)] + part_bams, check=True)
    subprocess.run([samtools, "index", "-@", "4", str(tmp_out)], check=True)
    tmp_out.replace(masked_bam)
    Path(str(tmp_out) + ".bai").replace(Path(str(masked_bam) + ".bai"))
    shutil.rmtree(m_tmp_dir, ignore_errors=True)

    log(f"[QC {sid}] sex={inferred_sex} cov22={cov22:.2f}x x/aut={x_ratio:.3f} len={mean_len:.1f} C>T1={ct1*100:.1f}% C>T2={ct2*100:.1f}% trim={trim_bp}bp chr_strip={has_chr} mask={time.time()-t_m:.1f}s chrX_contam={x_contam_est}%")
    return dict(
        group=rec["group"],
        sample_id=sid,
        genetic_id=rec["genetic_id"],
        role=rec["role"],
        inferred_sex=inferred_sex,
        build=build,
        chr_prefix_stripped=int(has_chr),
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
        cname = str(ch) if str(ch) in bam.references else f"chr{ch}"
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
    avx = glimpse_bin / "GLIMPSE2_phase_avx512"
    glimpse_phase = str(avx if avx.exists() else (glimpse_bin / "GLIMPSE2_phase_static"))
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
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs: list[Path] = []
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
                if done % 300 == 0 or done == len(jobs):
                    log(f"  [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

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

    if aut_valid_num < int(0.85 * aut_tot) or aut_gp99_num < int(0.20 * max(aut_valid_num, 1)):
        raise RuntimeError(
            f"[GLIMPSE2 {sid}] Extraction guard failed: valid={aut_valid_num}/{aut_tot}, gp99={aut_gp99_num} (ligated BCFs preserved in {lig_dir})"
        )

    shutil.rmtree(lig_dir, ignore_errors=True)
    np.savez_compressed(ckpt_npz, **ckpt_kw)
    dt_min = (time.time() - t0) / 60.0
    res_qc = dict(
        sex=sex,
        glimpse_binary=Path(glimpse_phase).name,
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


def check_aadr_and_raw_het(sid: str, aadr_npz, pil_npz_path: Path, ckpt_npz_path: Path, haproh_ref: Path) -> dict:
    a_chr, a_bp, a_a1, a_a2, a_tv = aadr_npz["chrom"], aadr_npz["bp"], aadr_npz["a1"], aadr_npz["a2"], aadr_npz["is_tv"]
    a_g = aadr_npz[f"g_{sid}"]
    ckpt = np.load(str(ckpt_npz_path))
    pil = np.load(str(pil_npz_path))

    n_all, m_all, n_tv, m_tv = 0, 0, 0, 0
    raw_tv_n, raw_tv_ok = 0, 0
    dp2_tv_n, dp2_tv_het = 0, 0
    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        gp = ckpt[f"gp_{ch}"]
        rc, ac = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
        is_tv_h = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        dp = rc.astype(np.int32) + ac.astype(np.int32)
        m2_tv = is_tv_h & (dp >= 2)
        dp2_tv_n += int(m2_tv.sum())
        # Imputation-free unbiased diploid heterozygosity estimator on >=2x transversions: 2*rc*ac / (dp*(dp-1))
        if m2_tv.any():
            r2 = rc[m2_tv].astype(np.float64)
            a2 = ac[m2_tv].astype(np.float64)
            d2 = dp[m2_tv].astype(np.float64)
            dp2_tv_het += float(np.sum(2.0 * r2 * a2 / (d2 * (d2 - 1.0))))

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

    if n_tv < 5000:
        raise RuntimeError(f"[AADR Conc {sid}] Too few matched GP>=0.99 TV sites ({n_tv}); check allele/chr alignment.")
    res = dict(
        aadr_imp_gp99_all_n=n_all,
        aadr_imp_gp99_all_conc=round(m_all / max(n_all, 1), 5),
        aadr_imp_gp99_tv_n=n_tv,
        aadr_imp_gp99_tv_conc=round(m_tv / max(n_tv, 1), 5),
        aadr_raw_bam_dp2_tv_n=raw_tv_n,
        aadr_raw_bam_dp2_tv_support=round(raw_tv_ok / max(raw_tv_n, 1), 5),
        raw_bam_dp2_tv_sites=dp2_tv_n,
        raw_bam_dp2_tv_het_rate=round(dp2_tv_het / max(dp2_tv_n, 1), 5),
    )
    log(f"[AADR+Het {sid}] GP99_TV={res['aadr_imp_gp99_tv_conc']:.4f} (n={n_tv:,}), raw_dp2_TV_het={res['raw_bam_dp2_tv_het_rate']:.4f} (n={dp2_tv_n:,})")
    return res


def build_cohort_hdf5(
    template_h5_dir: Path,
    recs: list[dict],
    ckpt_dir: Path,
    haproh_ref: Path,
    out_h5_dir: Path,
) -> list[str]:
    """Build standalone public-cohort ancIBD HDF5s using only public 1000G variant coordinates/MAP/AF_ALL."""
    out_h5_dir.mkdir(parents=True, exist_ok=True)
    sample_gids = [r["genetic_id"] for r in recs]
    ckpts = {r["genetic_id"]: np.load(str(ckpt_dir / f"{r['sample_id']}.npz")) for r in recs}

    for ch in AUTOSOMES:
        dst = out_h5_dir / f"ch{ch}.h5"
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
            gp_out = np.full((n, len(sample_gids), 3), np.nan, dtype=np.float32)
            gt_out = np.full((n, len(sample_gids), 2), -1, dtype=np.int8)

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
            matched = src_idx >= 0
            same_m = matched & (~flip_pol)
            flip_m = matched & flip_pol
            if int(matched.sum()) < int(0.99 * n):
                raise RuntimeError(f"chr{ch}: only {int(matched.sum())}/{n} sites aligned to haproh_ref!")

            for j, gid in enumerate(sample_gids):
                gp_s = ckpts[gid][f"gp_{ch}"]
                gt_s = ckpts[gid][f"gt_{ch}"]
                if same_m.any():
                    gp_out[same_m, j, :] = gp_s[src_idx[same_m]]
                    gt_out[same_m, j, :] = gt_s[src_idx[same_m]]
                if flip_m.any():
                    gp_out[flip_m, j, :] = gp_s[src_idx[flip_m]][:, ::-1]
                    g_fl = gt_s[src_idx[flip_m]]
                    gt_out[flip_m, j, :] = np.where(g_fl >= 0, 1 - g_fl, -1)
                na = ~np.isfinite(gp_out[:, j, 0])
                if na.any():
                    p_na = np.clip(af_all[na], 1e-4, 1.0 - 1e-4)
                    gp_out[na, j, 0] = (1.0 - p_na) ** 2
                    gp_out[na, j, 1] = 2.0 * p_na * (1.0 - p_na)
                    gp_out[na, j, 2] = p_na ** 2
                    gt_out[na, j, :] = 0

            with h5py.File(str(dst), "w") as fout:
                fout.create_dataset("samples", data=np.array(sample_gids, dtype="S"))
                cg = fout.create_group("calldata")
                cg.create_dataset("GP", data=gp_out, compression="gzip", compression_opts=4)
                cg.create_dataset("GT", data=gt_out, compression="gzip", compression_opts=4)
                vg = fout.create_group("variants")
                vg.create_dataset("POS", data=t_pos)
                vg.create_dataset("MAP", data=v_map)
                vg.create_dataset("AF_ALL", data=af_all)
                vg.create_dataset("REF", data=f_tpl["variants/REF"][:])
                vg.create_dataset("ALT", data=f_tpl["variants/ALT"][:])
    return sample_gids


def call_diploid_gp_roh(h5_dir: Path, sample_gids: list[str]) -> tuple[dict[str, dict], list[dict]]:
    """Bayes-ratio 2-state Viterbi HMM calling diploid ROH (>=4 cM and >=8 cM) on spaced 1240k SNPs."""
    tracts_all: list[dict] = []
    per_ind: dict[str, list[float]] = {g: [] for g in sample_gids}
    eps = 0.005
    r_in, r_out = 1.0, 10.0  # per Morgan

    for ch in AUTOSOMES:
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as f:
            pos = f["variants/POS"][:]
            v_map = f["variants/MAP"][:]  # Morgans
            af = np.clip(f["variants/AF_ALL"][:], 0.01, 0.99)
            gp_all = f["calldata/GP"][:]

        # Space sites >= 0.05 cM (0.0005 M) for approximate LD independence
        keep = []
        last_m = -1.0
        for i in range(len(pos)):
            if v_map[i] - last_m >= 0.0005:
                keep.append(i)
                last_m = float(v_map[i])
        idx = np.array(keep, dtype=np.int64)
        m_s = v_map[idx]
        p_s = af[idx].astype(np.float64)
        q_s = 1.0 - p_s
        # Exact Bayes ratio P_ROH(g)/P_HWE(g) for g in {0, 1, 2}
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
            # Emission log-likelihood ratio for state 1 vs state 0
            llr = np.log(np.clip(gp[:, 0] * r0 + gp[:, 1] * r1 + gp[:, 2] * r2, 1e-9, 1e6))
            # 2-state Viterbi
            dp0 = 0.0
            dp1 = math.log(0.05) + llr[0]
            bt = np.zeros((n, 2), dtype=np.int8)
            for t in range(1, n):
                c00 = dp0 + lp00[t - 1]
                c10 = dp1 + lp10[t - 1]
                if c00 >= c10:
                    nd0, bt[t, 0] = c00, 0
                else:
                    nd0, bt[t, 0] = c10, 1
                c01 = dp0 + lp01[t - 1]
                c11 = dp1 + lp11[t - 1]
                if c01 >= c11:
                    nd1, bt[t, 1] = c01 + llr[t], 0
                else:
                    nd1, bt[t, 1] = c11 + llr[t], 1
                dp0, dp1 = nd0, nd1
            path = np.zeros(n, dtype=np.int8)
            st = 1 if dp1 > dp0 else 0
            path[-1] = st
            for t in range(n - 1, 0, -1):
                st = int(bt[t, st])
                path[t - 1] = st
            # Extract runs of state 1 >= 4.0 cM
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
                            len_cm=round(len_cm, 2),
                            n_spaced_snps=int(i1 - i0 + 1),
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


def audit_pairs_and_tracts(
    tdf,
    h5_dir: Path,
    pil_dir: Path,
    haproh_ref: Path,
    recs: list[dict],
    run_pairs: list[tuple[str, str]],
) -> tuple[list[dict], list[dict]]:
    """Run genome-wide raw-BAM R_tv/IBS0 + exact Bayes-ratio GP-Cotterman (IBD1 & IBD2)
    per pair AND per clean (>=220 SNPs/cM) ancIBD tract >=4.0 cM."""
    recs_by_gid = {r["genetic_id"]: r for r in recs}
    sample_gids = [r["genetic_id"] for r in recs]
    s2idx = {g: i for i, g in enumerate(sample_gids)}
    pils = {r["genetic_id"]: np.load(str(pil_dir / f"{r['sample_id']}.npz")) for r in recs}

    # Accumulators for genome-wide pair-level raw-BAM stats
    gw = {tuple(sorted(p)): dict(tv_n=0, obs_mm=0.0, exp_mm=0.0, n2_hom=0, oh2=0, gp99_hom=0, gp99_oh=0) for p in run_pairs}
    clean_tdf = tdf[tdf["passes_snp_cm_220"] == 1].copy() if len(tdf) else tdf
    tr_by_ch = {int(c): g for c, g in clean_tdf.groupby("ch")} if len(clean_tdf) else {}
    tract_audits = []

    for ch in AUTOSOMES:
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as f_h5, h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = f_h5["variants/POS"][:]
            v_map = f_h5["variants/MAP"][:] * 100.0
            af = np.clip(f_h5["variants/AF_ALL"][:], 1e-3, 1.0 - 1e-3)
            ref = decode_allele_arr(f_h5["variants/REF"][:])
            alt = decode_allele_arr(f_h5["variants/ALT"][:])
            is_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
            gp_all = f_h5["calldata/GP"][:]

            rpos = hf["variants/POS"][:]
            rmap = {int(p): i for i, p in enumerate(rpos)}
            h5_to_ref = np.array([rmap.get(int(p), -1) for p in pos], dtype=np.int64)
            has_ref = h5_to_ref >= 0

            # Pre-align raw pileups onto HDF5 coordinates
            rc_m = np.zeros((len(pos), len(sample_gids)), dtype=np.int32)
            ac_m = np.zeros((len(pos), len(sample_gids)), dtype=np.int32)
            for j, gid in enumerate(sample_gids):
                rc_m[has_ref, j] = pils[gid][f"rc_{ch}"][h5_to_ref[has_ref]]
                ac_m[has_ref, j] = pils[gid][f"ac_{ch}"][h5_to_ref[has_ref]]
            dp_m = rc_m + ac_m

            # Exact Bayes ratios P_k(g1,g2)/P_0(g1,g2) for IBD1 and IBD2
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
            P2 = np.zeros((len(pos), 3, 3), dtype=np.float64)
            P2[:, 0, 0] = q * q
            P2[:, 1, 1] = 2 * p * q
            P2[:, 2, 2] = p * p
            eps = 1e-3
            R1 = ((1.0 - eps) * P1 + eps * P0) / np.maximum(P0, 1e-12)
            R2 = ((1.0 - eps) * P2 + eps * P0) / np.maximum(P0, 1e-12)

            # Genome-wide accumulation per pair
            for a, b in run_pairs:
                pk = tuple(sorted((a, b)))
                ia, ib = s2idx[a], s2idx[b]
                mj = is_tv & (dp_m[:, ia] >= 1) & (dp_m[:, ib] >= 1)
                if mj.any():
                    xa = ac_m[mj, ia] / dp_m[mj, ia]
                    xb = ac_m[mj, ib] / dp_m[mj, ib]
                    gw[pk]["tv_n"] += int(mj.sum())
                    gw[pk]["obs_mm"] += float(np.sum(xa * (1.0 - xb) + (1.0 - xa) * xb))
                    gw[pk]["exp_mm"] += float(np.sum(2.0 * af[mj] * (1.0 - af[mj])))
                m2 = (dp_m[:, ia] >= 2) & (dp_m[:, ib] >= 2)
                if m2.any():
                    ar = (rc_m[m2, ia] >= 2) & (ac_m[m2, ia] == 0)
                    aa = (ac_m[m2, ia] >= 2) & (rc_m[m2, ia] == 0)
                    br = (rc_m[m2, ib] >= 2) & (ac_m[m2, ib] == 0)
                    ba = (ac_m[m2, ib] >= 2) & (rc_m[m2, ib] == 0)
                    gw[pk]["n2_hom"] += int(((ar | aa) & (br | ba)).sum())
                    gw[pk]["oh2"] += int(((ar & ba) | (aa & br)).sum())
                ga0, ga2 = gp_all[:, ia, 0] >= 0.99, gp_all[:, ia, 2] >= 0.99
                gb0, gb2 = gp_all[:, ib, 0] >= 0.99, gp_all[:, ib, 2] >= 0.99
                gw[pk]["gp99_hom"] += int(((ga0 | ga2) & (gb0 | gb2)).sum())
                gw[pk]["gp99_oh"] += int(((ga0 & gb2) | (ga2 & gb0)).sum())

            # Per-tract audit
            if ch in tr_by_ch:
                for _, tr in tr_by_ch[ch].iterrows():
                    id1, id2 = str(tr["iid1"]), str(tr["iid2"])
                    pk = tuple(sorted((id1, id2)))
                    ia, ib = s2idx[id1], s2idx[id2]
                    s_bp, e_bp = int(tr["StartBP"]), int(tr["EndBP"])
                    in_m = (pos >= s_bp) & (pos <= e_bp)
                    out_m = ~in_m
                    in_idx = np.flatnonzero(in_m)
                    spaced = []
                    last_c = -1e9
                    for k in in_idx:
                        if v_map[k] - last_c >= 0.05:
                            spaced.append(k)
                            last_c = float(v_map[k])
                    spaced_a = np.array(spaced, dtype=np.int64)
                    if len(spaced_a) >= 10:
                        lr1 = np.einsum("ij,ijk,ik->i", gp_all[spaced_a, ia, :], R1[spaced_a], gp_all[spaced_a, ib, :])
                        lr2 = np.einsum("ij,ijk,ik->i", gp_all[spaced_a, ia, :], R2[spaced_a], gp_all[spaced_a, ib, :])
                        llr_ibd1 = float(np.sum(np.log(np.clip(lr1, 1e-12, 1e6))))
                        llr_ibd2 = float(np.sum(np.log(np.clip(lr2, 1e-12, 1e6))))
                        a0, a2 = gp_all[in_m, ia, 0] >= 0.99, gp_all[in_m, ia, 2] >= 0.99
                        b0, b2 = gp_all[in_m, ib, 0] >= 0.99, gp_all[in_m, ib, 2] >= 0.99
                        n_hom = int(((a0 | a2) & (b0 | b2)).sum())
                        n_oh = int(((a0 & b2) | (a2 & b0)).sum())
                    else:
                        llr_ibd1 = llr_ibd2 = 0.0
                        n_hom = n_oh = 0

                    def _raw(mreg):
                        mj = mreg & is_tv & (dp_m[:, ia] >= 1) & (dp_m[:, ib] >= 1)
                        if not mj.any():
                            return 0, float("nan"), 0, float("nan")
                        xa = ac_m[mj, ia] / dp_m[mj, ia]
                        xb = ac_m[mj, ib] / dp_m[mj, ib]
                        r_tv = float(np.sum(xa * (1.0 - xb) + (1.0 - xa) * xb)) / max(float(np.sum(2.0 * af[mj] * (1.0 - af[mj]))), 1e-6)
                        m2 = mreg & (dp_m[:, ia] >= 2) & (dp_m[:, ib] >= 2)
                        ar = (rc_m[m2, ia] >= 2) & (ac_m[m2, ia] == 0)
                        aa = (ac_m[m2, ia] >= 2) & (rc_m[m2, ia] == 0)
                        br = (rc_m[m2, ib] >= 2) & (ac_m[m2, ib] == 0)
                        ba = (ac_m[m2, ib] >= 2) & (rc_m[m2, ib] == 0)
                        nh = int(((ar | aa) & (br | ba)).sum())
                        oh = int(((ar & ba) | (aa & br)).sum())
                        return int(mj.sum()), round(r_tv, 4), nh, round(oh / max(nh, 1), 5)

                    n_in_tv, r_in_tv, n2_in, oh_in = _raw(in_m)
                    _, r_out_tv, _, oh_out = _raw(out_m)
                    tract_audits.append(dict(
                        pair_label=PAIR_LABELS.get(pk, f"{recs_by_gid[pk[0]]['group']}_x_{recs_by_gid[pk[1]]['group']}"),
                        id1=pk[0], id2=pk[1], chrom=ch,
                        start_bp=s_bp, end_bp=e_bp,
                        start_cm=round(float(tr["StartM"]) * 100.0, 2),
                        end_cm=round(float(tr["EndM"]) * 100.0, 2),
                        len_cm=round(float(tr["len_cm"]), 2),
                        ibd_type=str(tr.get("IBD_type", "IBD1")),
                        n_snps_ancibd=int(tr["length"]),
                        snp_per_cm=round(float(tr["snp_per_cm"]), 1),
                        in_mhc=int(ch == 6 and s_bp <= 35000000 and e_bp >= 25000000),
                        gp_cotterman_ibd1_llr=round(llr_ibd1, 2),
                        gp_cotterman_ibd2_llr=round(llr_ibd2, 2),
                        gp99_both_hom_n=n_hom,
                        gp99_oh_count=n_oh,
                        raw_in_tv_n=n_in_tv,
                        raw_in_R_tv=r_in_tv,
                        raw_out_R_tv=r_out_tv,
                        raw_2x_in_n=n2_in,
                        raw_2x_in_oh=oh_in,
                        raw_2x_out_oh=oh_out,
                    ))

    # Build pair summary rows
    pair_rows = []
    for a, b in run_pairs:
        pk = tuple(sorted((a, b)))
        ga, gb = recs_by_gid[pk[0]]["group"], recs_by_gid[pk[1]]["group"]
        lbl = PAIR_LABELS.get(pk, f"within:{ga}" if ga == gb else f"cross_neg:{ga}_x_{gb}")
        sub = clean_tdf[((clean_tdf["iid1"] == pk[0]) & (clean_tdf["iid2"] == pk[1])) | ((clean_tdf["iid1"] == pk[1]) & (clean_tdf["iid2"] == pk[0]))] if len(clean_tdf) else clean_tdf
        lens = sub["len_cm"].values if len(sub) else np.array([])
        st = gw[pk]
        pair_rows.append(dict(
            pair_label=lbl,
            id1=pk[0], id2=pk[1],
            group1=ga, group2=gb,
            n_ge4=int((lens >= 4.0).sum()),
            sum_ge4_cm=round(float(lens[lens >= 4.0].sum()), 2) if len(lens) else 0.0,
            n_ge8=int((lens >= 8.0).sum()),
            sum_ge8_cm=round(float(lens[lens >= 8.0].sum()), 2) if len(lens) else 0.0,
            n_ge12=int((lens >= 12.0).sum()),
            sum_ge12_cm=round(float(lens[lens >= 12.0].sum()), 2) if len(lens) else 0.0,
            max_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
            gw_raw_tv_n=st["tv_n"],
            gw_raw_R_tv=round(st["obs_mm"] / max(st["exp_mm"], 1e-6), 4),
            gw_raw_2x_hom_n=st["n2_hom"],
            gw_raw_2x_ibs0=round(st["oh2"] / max(st["n2_hom"], 1), 5),
            gw_gp99_hom_n=st["gp99_hom"],
            gw_gp99_ibs0=round(st["gp99_oh"] / max(st["gp99_hom"], 1), 5),
        ))
    pair_rows.sort(key=lambda r: (-r["sum_ge8_cm"], -r["sum_ge4_cm"], r["gw_raw_R_tv"]))
    tract_audits.sort(key=lambda r: (-r["len_cm"], -r["gp_cotterman_ibd1_llr"]))
    return pair_rows, tract_audits


def score_subset(
    tag: str,
    recs_sub: list[dict],
    work: Path,
    template_h5_dir: Path,
    haproh_ref: Path,
    workers: int,
    out_prefix: Path,
) -> tuple[dict[str, dict], list[dict], list[dict]]:
    h5_dir = work / f"ancibd_h5_{tag}"
    sample_gids = build_cohort_hdf5(template_h5_dir, recs_sub, work / "checkpoints", haproh_ref, h5_dir)
    roh_summ, roh_tracts = call_diploid_gp_roh(h5_dir, sample_gids)

    run_pairs = [(sample_gids[i], sample_gids[j]) for i in range(len(sample_gids)) for j in range(i + 1, len(sample_gids))]
    log(f"[ancIBD {tag}] Running official ancIBD v0.8 (min_cm=4.0, IBD2=True) across {len(run_pairs)} pairs...")
    all_tracts = []
    with ProcessPoolExecutor(max_workers=min(workers, 11)) as ex:
        for _ch, rows_c in ex.map(_ancibd_chr_worker, [(c, str(h5_dir / "ch"), sample_gids, run_pairs, 4.0) for c in AUTOSOMES]):
            all_tracts.extend(rows_c)

    if all_tracts:
        tdf = pd.DataFrame(all_tracts)
        tdf["len_cm"] = (tdf["lengthM"] * 100.0).round(2)
        tdf["start_cm"] = (tdf["StartM"] * 100.0).round(2)
        tdf["end_cm"] = (tdf["EndM"] * 100.0).round(2)
        tdf["snp_per_cm"] = (tdf["length"] / (tdf["lengthM"] * 100.0)).round(1)
        tdf["passes_snp_cm_220"] = (tdf["snp_per_cm"] >= 220.0).astype(int)
        tdf = tdf.sort_values(by=["passes_snp_cm_220", "len_cm"], ascending=[False, False])
    else:
        tdf = pd.DataFrame(columns=["iid1", "iid2", "ch", "Start", "End", "length", "StartBP", "EndBP", "StartM", "EndM", "lengthM", "len_cm", "start_cm", "end_cm", "snp_per_cm", "passes_snp_cm_220"])

    pair_rows, tract_audits = audit_pairs_and_tracts(tdf, h5_dir, work / "pileups", haproh_ref, recs_sub, run_pairs)

    tdf.to_csv(Path(f"{out_prefix}_ancibd_tracts_ge4cm.tsv"), sep="\t", index=False)
    pd.DataFrame(pair_rows).to_csv(Path(f"{out_prefix}_pair_summary.tsv"), sep="\t", index=False)
    pd.DataFrame(tract_audits if tract_audits else []).to_csv(Path(f"{out_prefix}_tract_audit.tsv"), sep="\t", index=False)
    pd.DataFrame(roh_tracts if roh_tracts else []).to_csv(Path(f"{out_prefix}_roh_tracts.tsv"), sep="\t", index=False)

    log(f"=== MILESTONE [{tag}] RESULTS ===")
    for gid in sample_gids:
        rs = roh_summ[gid]
        log(f"  ROH {gid:11s}: >=4cM={rs['roh_n_ge4']} ({rs['roh_sum_ge4_cm']:.1f} cM), >=8cM={rs['roh_n_ge8']} ({rs['roh_sum_ge8_cm']:.1f} cM), max={rs['roh_max_cm']:.1f} cM")
    for pr in pair_rows:
        if pr["group1"] == pr["group2"] or pr["sum_ge8_cm"] > 0:
            log(f"  PAIR {pr['pair_label']:38s} {pr['id1']} x {pr['id2']}: >=4cM={pr['n_ge4']}({pr['sum_ge4_cm']:.1f}cM) >=8cM={pr['n_ge8']}({pr['sum_ge8_cm']:.1f}cM) >=12cM={pr['n_ge12']}({pr['sum_ge12_cm']:.1f}cM) max={pr['max_cm']:.1f}cM R_tv={pr['gw_raw_R_tv']:.4f} IBS0_2x={pr['gw_raw_2x_ibs0']:.5f}")
    shutil.rmtree(h5_dir, ignore_errors=True)
    return roh_summ, pair_rows, tract_audits


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Public AADR v66.p1 directory")
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--bio-bin", type=Path, required=True)
    ap.add_argument("--sam-dump", type=Path, default=None)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--ref-root", type=Path, required=True)
    ap.add_argument("--template-h5-dir", type=Path, required=True, help="Directory with public 1000G 1240k ch{1..22}.h5 variant coordinates/MAP/AF_ALL")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--recon-workers", type=int, default=6)
    ap.add_argument("--groups", type=str, default="1A_canaries,1C_kulubnarti,1D_taforalt")
    args = ap.parse_args()

    global h5py, pd, pysam, VCF
    import h5py as _h5py
    import pandas as _pd
    import pysam as _pysam
    from cyvcf2 import VCF as _VCF
    h5py, pd, pysam, VCF = _h5py, _pd, _pysam, _VCF

    wanted_groups = [g.strip() for g in args.groups.split(",") if g.strip()]
    recs = [r for r in TARGETS if r["group"] in wanted_groups]
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    aadr_path = work / "aadr_study47_targets.npz"
    ensure_aadr_npz(args.archive, recs, aadr_path)
    aadr_npz = np.load(str(aadr_path))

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
    n_aws = sum(1 for r in recs if ncbi_cat.get(r["run"], {}).get("has_alignment") and ncbi_cat.get(r["run"], {}).get("sra_norm"))
    tot_sra_gb = sum(ncbi_cat[r["run"]]["sra_norm"]["size_bytes"] for r in recs if ncbi_cat.get(r["run"], {}).get("sra_norm")) / 1e9
    log(f"[Study 47 Stage 3] {len(recs)} targets | AWS S3 SRA Normalized for {n_aws}/{len(recs)} ({tot_sra_gb:.2f} GB)")

    prov_rows, qc_rows = [], []
    done_by_group: dict[str, list[dict]] = {g: [] for g in wanted_groups}
    group_counts = {g: sum(1 for r in recs if r["group"] == g) for g in wanted_groups}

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
                log(f"[{sid}] Complete checkpoint + pileup + QC already present.")
            else:
                raw_bam = dl_dir / rec["filename"]
                masked_bam = bam_dir / f"{sid}.masked.bam"
                bam_qc_json = qc_dir / f"{sid}.bam_qc.json"
                if bam_qc_json.exists() and masked_bam.exists() and Path(str(masked_bam) + ".bai").exists():
                    bam_qc = json.loads(bam_qc_json.read_text())
                else:
                    bam_qc = audit_and_mask_bam(rec, raw_bam, masked_bam, hs37_fa, panel_dir, samtools, args.workers)
                    bam_qc_json.write_text(json.dumps(bam_qc, indent=2))
                for p_rm in (raw_bam, raw_bam.with_name(raw_bam.name + ".bai")):
                    if p_rm.exists():
                        p_rm.unlink()

                extract_raw_pileups(sid, masked_bam, haproh_ref, pil_npz, args.workers)
                imp_qc = impute_one_genome(sid, bam_qc["inferred_sex"], masked_bam, work, args.glimpse_bin, panel_dir, haproh_ref, bcftools, args.workers)
                for p_rm in (masked_bam, masked_bam.with_name(masked_bam.name + ".bai")):
                    if p_rm.exists():
                        p_rm.unlink()

                conc = check_aadr_and_raw_het(sid, aadr_npz, pil_npz, ckpt, haproh_ref)
                full_qc = {**bam_qc, **imp_qc, **conc}
                qc_json.write_text(json.dumps(full_qc, indent=2))
                qc_rows.append(full_qc)

            grp = rec["group"]
            done_by_group[grp].append(rec)
            # Incremental milestone scoring immediately upon group completion!
            if len(done_by_group[grp]) == group_counts[grp]:
                score_subset(grp, done_by_group[grp], work, args.template_h5_dir, haproh_ref, args.workers, work / f"milestone_{grp}")

    # Final unified 14-genome scoring (includes cross-region negative baselines!)
    roh_all, _pairs_all, _tracts_all = score_subset(
        "all14", recs, work, args.template_h5_dir, haproh_ref, args.workers, OUT / "stage3"
    )
    for r in qc_rows:
        r.update(roh_all[r["genetic_id"]])
    pd.DataFrame(prov_rows).to_csv(OUT / "stage3_provenance.tsv", sep="\t", index=False)
    pd.DataFrame(qc_rows).to_csv(OUT / "stage3_qc_and_roh.tsv", sep="\t", index=False)
    log(f"=== STUDY 47 STAGE 3 COMPLETE IN {(time.time()-t0)/60:.1f} min ===")


if __name__ == "__main__":
    main()
