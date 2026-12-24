#!/usr/bin/env python3
"""Study 51 Stage 3: Raw-BAM GLIMPSE2 diploid imputation, ancIBD (4-12+ cM),
diploid GP-ROH, phase-free GP-Cotterman, and imputation-free raw-BAM validation
across public ENA/SRA genomes in modular groups:

  - 1A_steppe_elite (3 genomes, 828 MB AWS S3):
      SHI008 (PRJEB108948/ERR17205037, Shilikty K16 non-UDG 0.74x 1240k),
      AKB001.AG (PRJEB42930/ERR5693772, Akbeit-1 Karaganda 1240k),
      NUR002.AG (PRJEB42930/ERR5693869, Nurken-2 Karaganda 1240k)
      + direct diploid GP>=0.99 vs. raw AADR C4255.AG.SG chr1:44.5-57.8 Mb IBS0 & ROH audit.
  - 1B_berel (5 genomes, 1.11 GB AWS S3):
      BRE027, BRE016 (PRJEB108948), I0562.AG (PRJEB18686), BRE024.AG, BRE026.AG (PRJEB79921).
  - 2A_sarmatian (2 genomes, 659 MB AWS S3 + 4.51 GB ENA):
      CGG_2_021922.SG (PRJEB87274/ERR14752107), KDS-138_MNT (PRJEB80732/ERR14893236).

All file paths are passed via CLI flags; no private or host-specific paths are hardcoded.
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

TARGETS: list[dict] = [
    # Group 1A: Kazakhstan-Xinjiang Saka Elite Core (all 100% AWS S3 SRA Normalized)
    dict(
        group="1A_steppe_elite", sample_id="SHI008", genetic_id="SHI008",
        source_panel="poseidon:ghalichi", role="lead_shilikty_elite",
        study="PRJEB108948", run="ERR17205037",
        filename="SHI008_A0101_TF1_SE.mapped.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR172/ERR17205037/SHI008_A0101_TF1_SE.mapped.bam",
        ena_bytes=759853244, ena_md5="bd1a2f63e550f6c2cc13f26283b4e6e0",
        non_udg=True, note="Shilikty K16 elite male 0.74x 1240k (non-UDG, Ghalichi 2026)",
    ),
    dict(
        group="1A_steppe_elite", sample_id="AKB001", genetic_id="AKB001.AG",
        source_panel="aadr", role="anchor_tasmola_elite",
        study="PRJEB42930", run="ERR5693772",
        filename="AKB001.A0101.merged.rmdup.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR569/ERR5693772/AKB001.A0101.merged.rmdup.bam",
        ena_bytes=1718925725, ena_md5="f1f3e421a82492aeb09d842231b239a2",
        non_udg=False, note="Akbeit-1 Karaganda elite male R-YP1548 (Gnecchi-Ruscone 2021)",
    ),
    dict(
        group="1A_steppe_elite", sample_id="NUR002", genetic_id="NUR002.AG",
        source_panel="aadr", role="anchor_tasmola_elite",
        study="PRJEB42930", run="ERR5693869",
        filename="NUR002.A0101.merged.rmdup.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR569/ERR5693869/NUR002.A0101.merged.rmdup.bam",
        ena_bytes=465874746, ena_md5="858476976a62a66487c77ff55d1230bc",
        non_udg=False, note="Nurken-2 Karaganda elite male R-YP1548 (Gnecchi-Ruscone 2021)",
    ),
    # Group 1B: Berel 3-study Pazyryk Cluster (fast AWS S3 first, PRJEB108948 ENA cleanly queued)
    dict(
        group="1B_berel", sample_id="I0562", genetic_id="I0562.AG",
        source_panel="aadr", role="lead_berel_unterlander",
        study="PRJEB18686", run="ERR1766300",
        filename="I0562.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR176/ERR1766300/I0562.bam",
        ena_bytes=1039104123, ena_md5="ef2814f66cf66d21461d3cfc37cc206f",
        non_udg=False, note="Berel Be9 Pazyryk 400-300 BCE (Unterlander 2017)",
    ),
    dict(
        group="1B_berel", sample_id="BRE024", genetic_id="BRE024.AG",
        source_panel="aadr", role="lead_berel_pnas2025",
        study="PRJEB79921", run="ERR14216096",
        filename="BRE024.A0101_rmdup.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR142/ERR14216096/BRE024.A0101_rmdup.bam",
        ena_bytes=77494210, ena_md5="a8c6bf7a7ec7eee86b6c52d12670bee4",
        non_udg=False, note="Berel PNAS 2025 (misdated 100-500 CE in AADR)",
    ),
    dict(
        group="1B_berel", sample_id="BRE026", genetic_id="BRE026.AG",
        source_panel="aadr", role="lead_berel_pnas2025",
        study="PRJEB79921", run="ERR14216098",
        filename="BRE026.A0101_rmdup.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR142/ERR14216098/BRE026.A0101_rmdup.bam",
        ena_bytes=141523244, ena_md5="5a929bd62ab05378d36d067e50618091",
        non_udg=False, note="Berel PNAS 2025 (misdated 100-500 CE in AADR)",
    ),
    dict(
        group="1B_berel", sample_id="BRE027", genetic_id="BRE027",
        source_panel="poseidon:ghalichi", role="lead_berel_ghalichi",
        study="PRJEB108948", run="ERR17205006",
        filename="BRE027_A0101_TF1_SE.mapped.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR172/ERR17205006/BRE027_A0101_TF1_SE.mapped.bam",
        ena_bytes=736096008, ena_md5="f2b493e3c20ebd75c30ed52bb8809433",
        non_udg=False, skip_aws_sra=True, note="Berel 9 Pazyryk 0.80x 1240k (Ghalichi 2026)",
    ),
    dict(
        group="1B_berel", sample_id="BRE016", genetic_id="BRE016",
        source_panel="poseidon:ghalichi", role="lead_berel_ghalichi",
        study="PRJEB108948", run="ERR17205005",
        filename="BRE016_A0101_TF1_SE.mapped.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR172/ERR17205005/BRE016_A0101_TF1_SE.mapped.bam",
        ena_bytes=689600704, ena_md5="2c926f7a45e3ff4890100ba7982a7521",
        non_udg=False, skip_aws_sra=True, note="Berel K16 Pazyryk 0.41x 1240k (Ghalichi 2026)",
    ),
    # Group 2A: Cross-archive Carpathian Sarmatian Patrilineal Pair
    dict(
        group="2A_sarmatian", sample_id="CGG021922", genetic_id="CGG_2_021922.SG",
        source_panel="aadr", role="lead_sarmatian_mccoll",
        study="PRJEB87274", run="ERR14752107",
        filename="CGG021922.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14752107/CGG021922.bam",
        ena_bytes=3640598020, ena_md5="b9ff395ca428357e0aa2735308e60741",
        non_udg=False, note="Kiskundorozsma_1617 Sarmatian R-YP1269 (McColl 2025)",
    ),
    dict(
        group="2A_sarmatian", sample_id="KDS138", genetic_id="KDS-138_MNT",
        source_panel="poseidon:schuetz", role="lead_sarmatian_schuetz",
        study="PRJEB80732", run="ERR14893236",
        filename="KDS-138.bam",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR148/ERR14893236/KDS-138.bam",
        ena_bytes=4508444089, ena_md5="020f3e197bb466e3dc59cb7f7f4f0930",
        non_udg=False, skip_aws_sra=True, note="Subasa 26/79 Sarmatian R-YP1270 1.26x shotgun (Schuetz 2025)",
    ),
]

PAIR_LABELS: dict[tuple[str, str], str] = {
    ("AKB001.AG", "NUR002.AG"): "ctrl_published:tasmola_brothers",
    ("AKB001.AG", "SHI008"): "focal_steppe:akbeit_x_shilikty",
    ("NUR002.AG", "SHI008"): "focal_steppe:nurken_x_shilikty",
    ("BRE027", "I0562.AG"): "focal_berel:ghalichi_x_unterlander",
    ("BRE016", "BRE026.AG"): "focal_berel:ghalichi_x_pnas2025",
    ("BRE024.AG", "BRE027"): "focal_berel:pnas2025_x_ghalichi",
    ("BRE024.AG", "I0562.AG"): "ctrl_study48:berel_pazyryk",
    ("BRE026.AG", "I0562.AG"): "ctrl_study48:berel_pazyryk",
    ("CGG_2_021922.SG", "KDS-138_MNT"): "focal_lead:sarmatian_kiskundorozsma",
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


def ensure_raw_panel_npz(archive_dir: Path, poseidon_work: Path, recs: list[dict], dst: Path) -> None:
    """Extract raw pseudo-haploid 2M-aligned genotypes for all BAM targets (from AADR 2M.geno.zst
    or pack_panel.py packed_<stem>/panel.npz) PLUS C4255.AG.SG for direct chr1 IBS0 auditing."""
    extra_aadr = [dict(sample_id="C4255", genetic_id="C4255.AG.SG", source_panel="aadr")]
    need_sids = [r["sample_id"] for r in recs] + ["C4255"]
    if dst.exists():
        z = np.load(str(dst))
        if all(f"g_{sid}" in z.files for sid in need_sids):
            log(f"[RAW-GENO] Reusing {dst.name}")
            return
    dst.parent.mkdir(parents=True, exist_ok=True)
    log(f"[RAW-GENO] Extracting raw 2M-aligned calls for {len(need_sids)} genomes (AADR + Poseidon)...")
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
    size = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)

    raw = {}
    # 1. Stream AADR targets (including C4255.AG.SG)
    aadr_recs = [r for r in recs if r["source_panel"] == "aadr"] + extra_aadr
    ind_list = [ln.split()[0] for ln in aadr_ind.open(encoding="utf-8") if ln.strip()]
    imap = {x: i for i, x in enumerate(ind_list)}
    row_to_sid = {}
    for r in aadr_recs:
        gid = r["genetic_id"]
        if gid not in imap:
            raise RuntimeError(f"Missing {gid} in {aadr_ind}")
        row_to_sid[imap[gid]] = r["sample_id"]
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

    # 2. Load Poseidon pack_panel.py targets directly from packed_<stem>/panel.npz
    pos_cache = {}
    for r in recs:
        if r["source_panel"].startswith("poseidon:"):
            stem = r["source_panel"].split(":", 1)[1]
            if stem not in pos_cache:
                z = np.load(str(poseidon_work / f"packed_{stem}" / "panel.npz"))
                pos_cache[stem] = ({str(g): i for i, g in enumerate(z["genetic_id"])}, z["packed_mat"])
            gmap, pmat = pos_cache[stem]
            idx_p = gmap[r["genetic_id"]]
            raw[r["sample_id"]] = lut[pmat[idx_p]].reshape(-1)[:n_snp].copy()

    aut = (chroms_a >= 1) & (chroms_a <= 22)
    save_kw = dict(chrom=chroms_a[aut], bp=bps_a[aut], a1=a1_a[aut], a2=a2_a[aut], is_tv=tv_a[aut])
    for sid in need_sids:
        save_kw[f"g_{sid}"] = raw[sid][aut]
    np.savez_compressed(dst, **save_kw)
    log(f"[RAW-GENO] Saved {dst.name} ({int(aut.sum()):,} autosomal SNPs x {len(need_sids)} genomes)")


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
            log(f"[DL {sid}] Checksum mismatch on attempt {attempt}; retrying...")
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
            log(f"[AWS BAM {sid}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.1f}s, {mb_s:.1f} MB/s)")
            return meta
        except Exception as exc:
            log(f"[AWS BAM {sid}] Failed ({exc}); trying SRA Normalized / ENA...")

    if not rec.get("skip_aws_sra") and sam_dump and ncbi_meta and ncbi_meta.get("has_alignment") and ncbi_meta.get("sra_norm"):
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
    log(f"[ENA {sid}] Verified {dst.name} ({got_bytes/1e9:.2f} GB in {dt:.1f}s, {mb_s:.1f} MB/s)")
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
    with pysam.AlignmentFile(str(raw_bam), "rb") as _chk:
        need_bam_conv = bool(_chk.is_sam)
    if need_bam_conv:
        log(f"[QC {sid}] Detected plain/BGZF-SAM uploaded with .bam extension; converting to binary BAM...")
        conv_bam = raw_bam.with_name(raw_bam.name + ".conv.bam")
        subprocess.run([samtools, "view", "-@", str(min(workers, 12)), "-b", "-o", str(conv_bam), str(raw_bam)], check=True)
        conv_bam.replace(raw_bam)
        bai_old = Path(str(raw_bam) + ".bai")
        if bai_old.exists():
            bai_old.unlink()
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

    ct1 = float(ct5[0] / max(c5[0], 1))
    ct2 = float(ct5[1] / max(c5[1], 1))
    ga1 = float(ga3[0] / max(g3[0], 1))
    ga2 = float(ga3[1] / max(g3[1], 1))
    trim_bp = 7 if (rec.get("non_udg") or ct2 >= 0.02 or ga2 >= 0.02) else 2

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

    t_m = time.time()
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

    log(f"[QC {sid}] sex={inferred_sex} cov22={cov22:.2f}x x/aut={x_ratio:.3f} len={mean_len:.1f} C>T1={ct1*100:.1f}% C>T2={ct2*100:.1f}% trim={trim_bp}bp chr_strip={has_chr} mask={time.time()-t_m:.1f}s chrX_contam={x_contam_est}%")
    return dict(
        group=rec["group"], sample_id=sid, genetic_id=rec["genetic_id"], role=rec["role"],
        inferred_sex=inferred_sex, build=build, chr_prefix_stripped=int(has_chr),
        cov_chr22=round(cov22, 4), cov_chrX=round(covx, 4), x_to_aut_ratio=round(x_ratio, 3),
        mean_read_len=round(mean_len, 1), ct_5p_pos1_pct=round(ct1 * 100, 2),
        ct_5p_pos2_pct=round(ct2 * 100, 2), ga_3p_pos1_pct=round(ga1 * 100, 2),
        ga_3p_pos2_pct=round(ga2 * 100, 2), trim_bp=trim_bp,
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


def _ligate_and_extract_one_chr(args_t: tuple) -> tuple[int, np.ndarray, np.ndarray, int, int, int, int]:
    import h5py as _h5py
    from cyvcf2 import VCF as _VCF
    ch, chunk_bcfs, lig_bcf_str, lst_str, glimpse_ligate, bcftools, haproh_ref_str = args_t
    lig_bcf = Path(lig_bcf_str)
    if not (lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists()):
        Path(lst_str).write_text("\n".join(chunk_bcfs) + "\n")
        tmp_lig = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        res = subprocess.run([glimpse_ligate, "--input", lst_str, "--output", str(tmp_lig), "--threads", "1"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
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
    gp99 = int((valid & (mx >= 0.99)).sum())
    gp90 = int((valid & (mx >= 0.90)).sum())
    return ch, gp_arr, gt_arr, gp99, gp90, int(valid.sum()), n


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

    lig_jobs = [
        (ch, [str(p) for p in chr_bcfs.get(ch, [])], str(lig_dir / f"chr{ch}.ligated.bcf"),
         str(lig_dir / f"chr{ch}.list"), glimpse_ligate, bcftools, str(haproh_ref))
        for ch in AUTOSOMES
    ]
    ckpt_kw = {}
    aut_gp99_num, aut_gp90_num, aut_valid_num, aut_tot = 0, 0, 0, 0
    chr3_gp99 = 0.0
    with ProcessPoolExecutor(max_workers=min(workers, 11)) as lex:
        for ch, gp_arr, gt_arr, gp99, gp90, n_val, n_all in lex.map(_ligate_and_extract_one_chr, lig_jobs):
            aut_gp99_num += gp99
            aut_gp90_num += gp90
            aut_valid_num += n_val
            aut_tot += n_all
            if ch == 3:
                chr3_gp99 = gp99 / max(n_val, 1)
            ckpt_kw[f"gp_{ch}"] = gp_arr
            ckpt_kw[f"gt_{ch}"] = gt_arr
    shutil.rmtree(chunk_root, ignore_errors=True)

    if aut_valid_num < int(0.85 * aut_tot) or aut_gp99_num < int(0.20 * max(aut_valid_num, 1)):
        raise RuntimeError(
            f"[GLIMPSE2 {sid}] Extraction guard failed: valid={aut_valid_num}/{aut_tot}, gp99={aut_gp99_num}"
        )

    shutil.rmtree(lig_dir, ignore_errors=True)
    np.savez_compressed(ckpt_npz, **ckpt_kw)
    dt_min = (time.time() - t0) / 60.0
    res_qc = dict(
        sex=sex, glimpse_binary=Path(glimpse_phase).name, n_1240k_snps=aut_valid_num,
        chr3_gp99_frac=round(chr3_gp99, 4), aut_gp99_frac=round(aut_gp99_num / max(aut_valid_num, 1), 4),
        aut_gp90_frac=round(aut_gp90_num / max(aut_valid_num, 1), 4),
        passes_ancibd_chr3_70pct=bool(chr3_gp99 >= 0.70), glimpse2_min=round(dt_min, 2),
    )
    qc_json.write_text(json.dumps(res_qc, indent=2))
    log(f"[GLIMPSE2 {sid}] Done in {dt_min:.1f} min | aut_GP99={res_qc['aut_gp99_frac']:.4f} chr3_GP99={res_qc['chr3_gp99_frac']:.4f}")
    return res_qc


def check_panel_and_raw_het(sid: str, raw_npz, pil_npz_path: Path, ckpt_npz_path: Path, haproh_ref: Path) -> dict:
    a_chr, a_bp, a_a1, a_a2, a_tv = raw_npz["chrom"], raw_npz["bp"], raw_npz["a1"], raw_npz["a2"], raw_npz["is_tv"]
    a_g = raw_npz[f"g_{sid}"]
    ckpt = np.load(str(ckpt_npz_path))
    pil = np.load(str(pil_npz_path))

    n_all, m_all, n_tv, m_tv = 0, 0, 0, 0
    raw_tv_n, raw_tv_ok = 0, 0
    dp2_tv_n, dp2_tv_het = 0, 0.0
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
        raise RuntimeError(f"[Panel Conc {sid}] Too few matched GP>=0.99 TV sites ({n_tv}); check alignment.")
    res = dict(
        panel_imp_gp99_all_n=n_all,
        panel_imp_gp99_all_conc=round(m_all / max(n_all, 1), 5),
        panel_imp_gp99_tv_n=n_tv,
        panel_imp_gp99_tv_conc=round(m_tv / max(n_tv, 1), 5),
        panel_raw_bam_dp2_tv_n=raw_tv_n,
        panel_raw_bam_dp2_tv_support=round(raw_tv_ok / max(raw_tv_n, 1), 5),
        raw_bam_dp2_tv_sites=dp2_tv_n,
        raw_bam_dp2_tv_het_rate=round(dp2_tv_het / max(dp2_tv_n, 1), 5),
    )
    log(f"[Conc+Het {sid}] GP99_TV={res['panel_imp_gp99_tv_conc']:.4f} (n={n_tv:,}), raw_dp2_TV_het={res['raw_bam_dp2_tv_het_rate']:.4f} (n={dp2_tv_n:,})")
    return res


def audit_diploid_vs_raw_c4255(recs: list[dict], raw_npz, work: Path, haproh_ref: Path, roh_tracts: list[dict]) -> list[dict]:
    """Direct diploid-vs-raw-AADR audit comparing imputed GP>=0.99 genotypes & raw BAM heterozygosity
    of Steppe targets (SHI008, AKB001.AG, NUR002.AG) against raw AADR C4255.AG.SG (GSA-Human) inside:
      - chr1:44,508,975-57,771,899 (Study 51 SHI008 x C4255 12 cM window)
      - chr10:64,000,000-115,000,000 & chr11:45,000,000-95,000,000 (Study 48 AKB001/NUR002 x C4255)
      - Genome-wide background (all other autosomes)
    """
    a_chr, a_bp, a_a1, a_a2, a_tv = raw_npz["chrom"], raw_npz["bp"], raw_npz["a1"], raw_npz["a2"], raw_npz["is_tv"]
    c4_g = raw_npz["g_C4255"]
    roh_by_gid = {}
    for rt in roh_tracts:
        roh_by_gid.setdefault(rt["genetic_id"], []).append(rt)

    regions = [
        ("chr1_shi008_win_44.5_57.8Mb", 1, 44508975, 57771899),
        ("chr1_flank_30_44.5Mb", 1, 30000000, 44508974),
        ("chr1_flank_57.8_72Mb", 1, 57771900, 72000000),
        ("genome_wide_autosomes", 0, 0, 0),
    ]

    rows = []
    for rec in recs:
        if rec["group"] != "1A_steppe_elite":
            continue
        sid, gid = rec["sample_id"], rec["genetic_id"]
        ckpt = np.load(str(work / "checkpoints" / f"{sid}.npz"))
        pil = np.load(str(work / "pileups" / f"{sid}.npz"))

        # Accumulate per-region stats
        acc = {name: dict(gp_n=0, gp_het_sum=0.0, raw_dp2_tv_n=0, raw_dp2_tv_het=0.0,
                          c4_all_hom_n=0, c4_all_ibs0=0, c4_tv_hom_n=0, c4_tv_ibs0=0,
                          c4_raw_tv_n=0, c4_raw_tv_mm=0.0) for name, _, _, _ in regions}

        for ch in AUTOSOMES:
            with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
                pos = hf["variants/POS"][:]
                ref = decode_allele_arr(hf["variants/REF"][:])
                alt = decode_allele_arr(hf["variants/ALT"][:])
            gp = ckpt[f"gp_{ch}"]
            rc, ac = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
            dp = rc.astype(np.int32) + ac.astype(np.int32)
            is_tv_h = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
            pos_map = {int(p): i for i, p in enumerate(pos)}

            # Map C4255 raw calls onto haproh positions for this chrom
            cm = a_chr == ch
            c4_alt = np.full(len(pos), -1, dtype=np.int8)
            for bp, r_a1, r_a2, g in zip(a_bp[cm], a_a1[cm], a_a2[cm], c4_g[cm]):
                if g > 2:
                    continue
                idx = pos_map.get(int(bp))
                if idx is None:
                    continue
                if r_a1 == ref[idx] and r_a2 == alt[idx]:
                    c4_alt[idx] = 2 - int(g)
                elif r_a1 == alt[idx] and r_a2 == ref[idx]:
                    c4_alt[idx] = int(g)

            for rname, rch, rlo, rhi in regions:
                if rch == 0:
                    rmask = np.ones(len(pos), dtype=bool)
                elif rch == ch:
                    rmask = (pos >= rlo) & (pos <= rhi)
                else:
                    continue
                if not rmask.any():
                    continue
                valid_gp = rmask & np.isfinite(gp[:, 1])
                acc[rname]["gp_n"] += int(valid_gp.sum())
                acc[rname]["gp_het_sum"] += float(gp[valid_gp, 1].sum())

                m2 = rmask & is_tv_h & (dp >= 2)
                acc[rname]["raw_dp2_tv_n"] += int(m2.sum())
                if m2.any():
                    r2, a2, d2 = rc[m2].astype(np.float64), ac[m2].astype(np.float64), dp[m2].astype(np.float64)
                    acc[rname]["raw_dp2_tv_het"] += float(np.sum(2.0 * r2 * a2 / (d2 * (d2 - 1.0))))

                # Diploid GP>=0.99 homozygotes of target vs raw AADR pseudo-haploid C4255 (0 or 2)
                c4_ok = rmask & (c4_alt >= 0) & np.isfinite(gp[:, 0])
                gp_hom0 = c4_ok & (gp[:, 0] >= 0.99)
                gp_hom2 = c4_ok & (gp[:, 2] >= 0.99)
                gp_hom = gp_hom0 | gp_hom2
                ibs0 = (gp_hom0 & (c4_alt == 2)) | (gp_hom2 & (c4_alt == 0))
                acc[rname]["c4_all_hom_n"] += int(gp_hom.sum())
                acc[rname]["c4_all_ibs0"] += int(ibs0.sum())
                acc[rname]["c4_tv_hom_n"] += int((gp_hom & is_tv_h).sum())
                acc[rname]["c4_tv_ibs0"] += int((ibs0 & is_tv_h).sum())

                # Imputation-free raw BAM TV mismatch vs raw AADR C4255
                mr = rmask & is_tv_h & (c4_alt >= 0) & (dp >= 1)
                if mr.any():
                    xa = ac[mr].astype(np.float64) / dp[mr].astype(np.float64)
                    xb = (c4_alt[mr] == 2).astype(np.float64)
                    acc[rname]["c4_raw_tv_n"] += int(mr.sum())
                    acc[rname]["c4_raw_tv_mm"] += float(np.sum(xa * (1.0 - xb) + (1.0 - xa) * xb))

        for rname, rch, rlo, rhi in regions:
            st = acc[rname]
            roh_ov_mb = 0.0
            if rch > 0:
                for rt in roh_by_gid.get(gid, []):
                    if int(rt["chrom"]) == rch:
                        ov = min(int(rt["end_bp"]), rhi) - max(int(rt["start_bp"]), rlo)
                        if ov > 0:
                            roh_ov_mb += ov / 1e6
            row = dict(
                target_id=gid, region=rname,
                roh_overlap_mb=round(roh_ov_mb, 2),
                gp_mean_het=round(st["gp_het_sum"] / max(st["gp_n"], 1), 5),
                raw_dp2_tv_sites=st["raw_dp2_tv_n"],
                raw_dp2_tv_het=round(st["raw_dp2_tv_het"] / max(st["raw_dp2_tv_n"], 1), 5),
                gp99_hom_vs_c4255_all_n=st["c4_all_hom_n"],
                gp99_ibs0_vs_c4255_all=st["c4_all_ibs0"],
                gp99_ibs0_rate_all=round(st["c4_all_ibs0"] / max(st["c4_all_hom_n"], 1), 5),
                gp99_hom_vs_c4255_tv_n=st["c4_tv_hom_n"],
                gp99_ibs0_vs_c4255_tv=st["c4_tv_ibs0"],
                gp99_ibs0_rate_tv=round(st["c4_tv_ibs0"] / max(st["c4_tv_hom_n"], 1), 5),
                raw_bam_vs_c4255_tv_n=st["c4_raw_tv_n"],
                raw_bam_vs_c4255_tv_p0=round(st["c4_raw_tv_mm"] / max(st["c4_raw_tv_n"], 1), 5),
            )
            rows.append(row)
            log(
                f"  [C4255-AUDIT {gid:10s} | {rname:27s}] ROH_ov={row['roh_overlap_mb']:5.2f}Mb "
                f"GP_het={row['gp_mean_het']:.4f} raw2x_TV_het={row['raw_dp2_tv_het']:.4f} | "
                f"IBS0_all={row['gp99_ibs0_vs_c4255_all']}/{row['gp99_hom_vs_c4255_all_n']}({row['gp99_ibs0_rate_all']:.4f}) "
                f"IBS0_tv={row['gp99_ibs0_vs_c4255_tv']}/{row['gp99_hom_vs_c4255_tv_n']}({row['gp99_ibs0_rate_tv']:.4f}) "
                f"raw_p0_tv={row['raw_bam_vs_c4255_tv_p0']:.4f}(n={row['raw_bam_vs_c4255_tv_n']})"
            )
    return rows


def build_cohort_hdf5(template_h5_dir: Path, recs: list[dict], ckpt_dir: Path, haproh_ref: Path, out_h5_dir: Path) -> list[str]:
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
    tracts_all: list[dict] = []
    per_ind: dict[str, list[float]] = {g: [] for g in sample_gids}
    eps = 0.005
    r_in, r_out = 1.0, 10.0

    for ch in AUTOSOMES:
        with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as f:
            pos = f["variants/POS"][:]
            v_map = f["variants/MAP"][:]
            af = np.clip(f["variants/AF_ALL"][:], 0.01, 0.99)
            gp_all = f["calldata/GP"][:]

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


def audit_pairs_and_tracts(tdf, h5_dir: Path, pil_dir: Path, haproh_ref: Path, recs: list[dict], run_pairs: list[tuple[str, str]]) -> tuple[list[dict], list[dict]]:
    recs_by_gid = {r["genetic_id"]: r for r in recs}
    sample_gids = [r["genetic_id"] for r in recs]
    s2idx = {g: i for i, g in enumerate(sample_gids)}
    pils = {r["genetic_id"]: np.load(str(pil_dir / f"{r['sample_id']}.npz")) for r in recs}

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

            rc_m = np.zeros((len(pos), len(sample_gids)), dtype=np.int32)
            ac_m = np.zeros((len(pos), len(sample_gids)), dtype=np.int32)
            for j, gid in enumerate(sample_gids):
                rc_m[has_ref, j] = pils[gid][f"rc_{ch}"][h5_to_ref[has_ref]]
                ac_m[has_ref, j] = pils[gid][f"ac_{ch}"][h5_to_ref[has_ref]]
            dp_m = rc_m + ac_m

            q, p = 1.0 - af, af
            hwe = np.stack([q * q, 2 * p * q, p * p], axis=-1)
            P0 = hwe[:, :, None] * hwe[:, None, :]
            P1 = np.zeros((len(pos), 3, 3), dtype=np.float64)
            P1[:, 0, 0] = q ** 3
            P1[:, 0, 1] = P1[:, 1, 0] = p * (q ** 2)
            P1[:, 1, 1] = p * q
            P1[:, 1, 2] = P1[:, 2, 1] = (p ** 2) * q
            P1[:, 2, 2] = p ** 3
            P2 = np.zeros((len(pos), 3, 3), dtype=np.float64)
            P2[:, 0, 0], P2[:, 1, 1], P2[:, 2, 2] = q * q, 2 * p * q, p * p
            eps = 1e-3
            R1 = ((1.0 - eps) * P1 + eps * P0) / np.maximum(P0, 1e-12)
            R2 = ((1.0 - eps) * P2 + eps * P0) / np.maximum(P0, 1e-12)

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
                        id1=pk[0], id2=pk[1], chrom=ch, start_bp=s_bp, end_bp=e_bp,
                        start_cm=round(float(tr["StartM"]) * 100.0, 2),
                        end_cm=round(float(tr["EndM"]) * 100.0, 2),
                        len_cm=round(float(tr["len_cm"]), 2),
                        ibd_type=str(tr.get("IBD_type", "IBD1")),
                        n_snps_ancibd=int(tr["length"]),
                        snp_per_cm=round(float(tr["snp_per_cm"]), 1),
                        in_mhc=int(ch == 6 and s_bp <= 35000000 and e_bp >= 25000000),
                        gp_cotterman_ibd1_llr=round(llr_ibd1, 2),
                        gp_cotterman_ibd2_llr=round(llr_ibd2, 2),
                        gp99_both_hom_n=n_hom, gp99_oh_count=n_oh,
                        raw_in_tv_n=n_in_tv, raw_in_R_tv=r_in_tv, raw_out_R_tv=r_out_tv,
                        raw_2x_in_n=n2_in, raw_2x_in_oh=oh_in, raw_2x_out_oh=oh_out,
                    ))

    pair_rows = []
    for a, b in run_pairs:
        pk = tuple(sorted((a, b)))
        ga, gb = recs_by_gid[pk[0]]["group"], recs_by_gid[pk[1]]["group"]
        lbl = PAIR_LABELS.get(pk, f"within:{ga}" if ga == gb else f"cross_neg:{ga}_x_{gb}")
        sub = clean_tdf[((clean_tdf["iid1"] == pk[0]) & (clean_tdf["iid2"] == pk[1])) | ((clean_tdf["iid1"] == pk[1]) & (clean_tdf["iid2"] == pk[0]))] if len(clean_tdf) else clean_tdf
        lens = sub["len_cm"].values if len(sub) else np.array([])
        st = gw[pk]
        pair_rows.append(dict(
            pair_label=lbl, id1=pk[0], id2=pk[1], group1=ga, group2=gb,
            n_ge4=int((lens >= 4.0).sum()), sum_ge4_cm=round(float(lens[lens >= 4.0].sum()), 2) if len(lens) else 0.0,
            n_ge8=int((lens >= 8.0).sum()), sum_ge8_cm=round(float(lens[lens >= 8.0].sum()), 2) if len(lens) else 0.0,
            n_ge12=int((lens >= 12.0).sum()), sum_ge12_cm=round(float(lens[lens >= 12.0].sum()), 2) if len(lens) else 0.0,
            max_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
            gw_raw_tv_n=st["tv_n"], gw_raw_R_tv=round(st["obs_mm"] / max(st["exp_mm"], 1e-6), 4),
            gw_raw_2x_hom_n=st["n2_hom"], gw_raw_2x_ibs0=round(st["oh2"] / max(st["n2_hom"], 1), 5),
            gw_gp99_hom_n=st["gp99_hom"], gw_gp99_ibs0=round(st["gp99_oh"] / max(st["gp99_hom"], 1), 5),
        ))
    pair_rows.sort(key=lambda r: (-r["sum_ge8_cm"], -r["sum_ge4_cm"], r["gw_raw_R_tv"]))
    tract_audits.sort(key=lambda r: (-r["len_cm"], -r["gp_cotterman_ibd1_llr"]))
    return pair_rows, tract_audits


def score_subset(tag: str, recs_sub: list[dict], work: Path, template_h5_dir: Path, haproh_ref: Path, workers: int, out_prefix: Path) -> tuple[dict[str, dict], list[dict], list[dict], list[dict]]:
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
        log(f"  ROH {gid:15s}: >=4cM={rs['roh_n_ge4']} ({rs['roh_sum_ge4_cm']:.1f} cM), >=8cM={rs['roh_n_ge8']} ({rs['roh_sum_ge8_cm']:.1f} cM), max={rs['roh_max_cm']:.1f} cM")
    for pr in pair_rows:
        log(f"  PAIR {pr['pair_label']:38s} {pr['id1']} x {pr['id2']}: >=4cM={pr['n_ge4']}({pr['sum_ge4_cm']:.1f}cM) >=8cM={pr['n_ge8']}({pr['sum_ge8_cm']:.1f}cM) >=12cM={pr['n_ge12']}({pr['sum_ge12_cm']:.1f}cM) max={pr['max_cm']:.1f}cM R_tv={pr['gw_raw_R_tv']:.4f} IBS0_2x={pr['gw_raw_2x_ibs0']:.5f}")
    shutil.rmtree(h5_dir, ignore_errors=True)
    return roh_summ, pair_rows, tract_audits, roh_tracts


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--poseidon-work", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--bio-bin", type=Path, required=True)
    ap.add_argument("--sam-dump", type=Path, default=None)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--ref-root", type=Path, required=True)
    ap.add_argument("--template-h5-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--recon-workers", type=int, default=6)
    ap.add_argument("--groups", type=str, default="1A_steppe_elite")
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
    raw_path = work / "raw_study51_targets.npz"
    ensure_raw_panel_npz(args.archive, args.poseidon_work, recs, raw_path)
    raw_npz = np.load(str(raw_path))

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
    log(f"[Study 51 Stage 3] Groups={wanted_groups} ({len(recs)} targets) | AWS S3 SRA Normalized for {n_aws}/{len(recs)} ({tot_sra_gb:.2f} GB)")

    prov_rows, qc_rows = [], []
    done_by_group: dict[str, list[dict]] = {g: [] for g in wanted_groups}
    group_counts = {g: sum(1 for r in recs if r["group"] == g) for g in wanted_groups}

    # Dual-channel prefetch: single-stream ENA pool (never >1 concurrent ENA transfer!) runs
    # continuously from t=0 alongside AWS S3 prefetch, hiding ENA downloads inside GLIMPSE2 compute.
    def _needs_dl(r: dict) -> bool:
        s = r["sample_id"]
        return not ((work / "checkpoints" / f"{s}.npz").exists() and (pil_dir / f"{s}.npz").exists() and (qc_dir / f"{s}.json").exists())

    def _is_ena_only(r: dict) -> bool:
        if r.get("skip_aws_sra"):
            return True
        nm = ncbi_cat.get(r["run"])
        return not (nm and (nm.get("direct_bam") or (nm.get("has_alignment") and nm.get("sra_norm"))))

    with ThreadPoolExecutor(max_workers=1) as s3_ex, ThreadPoolExecutor(max_workers=1) as ena_ex:
        dl_futs = {}
        # Kick off all ENA-bound targets sequentially in single-stream ena_ex right at t=0!
        for r in recs:
            if _needs_dl(r) and _is_ena_only(r):
                dl_futs[r["sample_id"]] = ena_ex.submit(
                    download_and_prepare_bam, r, dl_dir, aria2c, sam_dump, samtools, ncbi_cat.get(r["run"]), args.recon_workers
                )
        # Kick off the first S3 target immediately
        s3_queue = [r for r in recs if _needs_dl(r) and not _is_ena_only(r)]
        s3_pos = 0
        if s3_queue:
            r0 = s3_queue[0]
            dl_futs[r0["sample_id"]] = s3_ex.submit(
                download_and_prepare_bam, r0, dl_dir, aria2c, sam_dump, samtools, ncbi_cat.get(r0["run"]), args.recon_workers
            )
            s3_pos = 1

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

            if not _is_ena_only(rec) and s3_pos < len(s3_queue):
                nxt = s3_queue[s3_pos]
                s3_pos += 1
                dl_futs[nxt["sample_id"]] = s3_ex.submit(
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

                conc = check_panel_and_raw_het(sid, raw_npz, pil_npz, ckpt, haproh_ref)
                full_qc = {**bam_qc, **imp_qc, **conc}
                qc_json.write_text(json.dumps(full_qc, indent=2))
                qc_rows.append(full_qc)

            grp = rec["group"]
            done_by_group[grp].append(rec)
            if len(done_by_group[grp]) == group_counts[grp]:
                score_subset(grp, done_by_group[grp], work, args.template_h5_dir, haproh_ref, args.workers, work / f"milestone_{grp}")

    roh_all, _pairs_all, _tracts_all, roh_tracts = score_subset(
        "all", recs, work, args.template_h5_dir, haproh_ref, args.workers, OUT / "stage3"
    )
    for r in qc_rows:
        r.update(roh_all[r["genetic_id"]])
    pd.DataFrame(prov_rows).to_csv(OUT / "stage3_provenance.tsv", sep="\t", index=False)
    pd.DataFrame(qc_rows).to_csv(OUT / "stage3_qc_and_roh.tsv", sep="\t", index=False)

    if "1A_steppe_elite" in wanted_groups:
        log("=== Direct diploid-vs-raw-AADR C4255.AG.SG chr1:44.5-57.8 Mb & ROH audit ===")
        c4_rows = audit_diploid_vs_raw_c4255(recs, raw_npz, work, haproh_ref, roh_tracts)
        pd.DataFrame(c4_rows).to_csv(OUT / "stage3_shi008_c4255_audit.tsv", sep="\t", index=False)

    log(f"=== STUDY 51 STAGE 3 ({','.join(wanted_groups)}) COMPLETE IN {(time.time()-t0)/60:.1f} min ===")


if __name__ == "__main__":
    main()
