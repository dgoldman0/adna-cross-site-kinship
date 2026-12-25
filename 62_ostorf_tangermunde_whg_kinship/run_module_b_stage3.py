#!/usr/bin/env python3
"""Study 62 Module B: Stage-3 Raw-BAM GLIMPSE2 (chr1-22 + chrX), Official ancIBD v0.8 + ancIBD_chrX,
Unphased GP-Cotterman uHMM, Imputation-Free Raw-BAM IBS0/R_tv & Hemizygous chrX Audit,
Phased-Haplotype WHG-vs-EEF Local Ancestry & Transitive 3-Way Haplotype Overlap,
HaploGrep 3 NUMT-Gap-Aware MT Re-Calling (resolving TGM009 JT & OST001), Raw-BAM hapROH,
and Diploid Mendelian Degree Posteriors.

Targets (7 public genomes, ~594 MB total AWS S3 SRA Normalized):
  Focal (5): OST003 (ERR10693237 + MT ERR10693381), TGM009 (ERR3813826),
             OST002 (ERR10693165 [ENA alias-swap resolved] + MT ERR10693380),
             OST001 (ERR10693235 + MT ERR10693379), TGM008 (ERR3813825, raw-BAM/MT only).
  WHG-rich German Negative Controls (2):
             I1565 (Blatterhohle MN-oWHG, ERR2181094 + MT ERR2181231),
             DRI001 (Drigge Mesolithic Mecklenburg, ERR10693149 + MT ERR10693329).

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
import time
import urllib.request
import xml.etree.ElementTree as ET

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

TARGETS: list[dict] = [
    dict(
        sample_id="OST003", genetic_id="OST003.AG", role="focal_bridge_hub",
        study="PRJEB51862", run="ERR10693237", mt_run="ERR10693381",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693237/OST003.A0101.bam",
        ena_bytes=269690265, ena_md5="2fd195ae2bb221ba45d23b646ce2c407",
        mt_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693381/OST003_ds_halfUDG.bam",
        mt_bytes=1193481, mt_md5="33db6cc8f1634126c183afce36856dda",
        non_udg=False, impute=True, sex="M", note="Ostorf LN-oOberkassel1 M ds.half (Posth 2023)",
    ),
    dict(
        sample_id="TGM009", genetic_id="TGM009.AG", role="focal_bridge_endpoint",
        study="PRJEB36208", run="ERR3813826", mt_run="",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR381/ERR3813826/TGM009.bam",
        ena_bytes=223359225, ena_md5="0e074d307d1625d85ec486547edf44c8",
        mt_url="", mt_bytes=0, mt_md5="",
        non_udg=False, impute=True, sex="M", note="Tangermunde LN-oWHG M ds.half (Rivollat 2020)",
    ),
    dict(
        sample_id="OST002", genetic_id="OST002.AG", role="focal_same_site_kinsman",
        study="PRJEB51862", run="ERR10693165", mt_run="ERR10693380",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693165/OST002.C0201.bam",
        ena_bytes=727364223, ena_md5="18fd68f4456e2dbe95903e759603a5ff",
        mt_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693380/OST002_ss_nonUDG.bam",
        mt_bytes=214807, mt_md5="cfe1552d418eaaabbb257548beba426c",
        non_udg=True, impute=True, sex="M", note="Ostorf LN M ss.minus (ENA alias=GFW009 swap -> OST002.C0201.bam)",
    ),
    dict(
        sample_id="OST001", genetic_id="OST001.AG", role="focal_earlier_ostorf",
        study="PRJEB51862", run="ERR10693235", mt_run="ERR10693379",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693235/OST001.A0101.bam",
        ena_bytes=40143256, ena_md5="cc9eeb8708ed15d029ed87e21c756400",
        mt_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693379/OST001_ds_halfUDG.bam",
        mt_bytes=79299, mt_md5="71312ec804f93204fb5f9e8a07e17149",
        non_udg=False, impute=True, sex="F", note="Ostorf LN-oOberkassel1 F 161k ds.half (Posth 2023)",
    ),
    dict(
        sample_id="TGM008", genetic_id="TGM008.AG", role="focal_lowcov_tangermunde",
        study="PRJEB36208", run="ERR3813825", mt_run="",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR381/ERR3813825/TGM008.bam",
        ena_bytes=2285024, ena_md5="e9c8a964c5f532641880cab6fef837b5",
        mt_url="", mt_bytes=0, mt_md5="",
        non_udg=False, impute=False, sex="M", note="Tangermunde LN M 14k ds.half (raw-BAM/MT only, unimputed)",
    ),
    dict(
        sample_id="I1565", genetic_id="I1565.AG", role="negctrl_whg_ln_blatterhohle",
        study="PRJEB22629", run="ERR2181094", mt_run="ERR2181231",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR218/ERR2181094/I1565.1240k.bam",
        ena_bytes=631535687, ena_md5="",
        mt_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR218/ERR2181231/I1565.mt.bam",
        mt_bytes=11516438, mt_md5="",
        non_udg=False, impute=True, sex="M", note="Blatterhohle Cave MN-oWHG M ds.half (Lipson 2017)",
    ),
    dict(
        sample_id="DRI001", genetic_id="DRI001.AG", role="negctrl_mesolithic_mecklenburg",
        study="PRJEB51862", run="ERR10693149", mt_run="ERR10693329",
        ena_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693149/DRI001.A0101.bam",
        ena_bytes=624984562, ena_md5="",
        mt_url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR106/ERR10693329/DRI001_ds_halfUDG.bam",
        mt_bytes=229334, mt_md5="",
        non_udg=False, impute=True, sex="M", note="Drigge Mesolithic Mecklenburg M ds.half (Posth 2023)",
    ),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_cmd(cmd: list[str]) -> None:
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr.decode('utf-8','ignore')[-500:]}")


def file_hashes(path: Path) -> tuple[str, str, int]:
    md5, sha, n = hashlib.md5(), hashlib.sha256(), 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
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


def ensure_aadr_ref_npz(archive_dir: Path, dst: Path) -> None:
    """Extract AADR v66.p1 autosomal calls for all 7 targets + GFW009.AG (swap guard) + WHG/EEF ref AFs."""
    need = [r["genetic_id"] for r in TARGETS] + ["GFW009.AG"]
    if dst.exists():
        z = np.load(str(dst))
        if all(f"g_{r['sample_id']}" in z.files for r in TARGETS) and "p_whg" in z.files:
            log(f"[AADR-REF] Reusing {dst.name}")
            return
    dst.parent.mkdir(parents=True, exist_ok=True)
    anno_path = archive_dir / "v66.p1_1240K.aadr.PUB.anno"
    snp_path = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = archive_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_path = archive_dir / "2M.geno.zst"

    ind_list = [ln.split()[0] for ln in ind_path.open(encoding="utf-8") if ln.strip()]
    imap = {x: i for i, x in enumerate(ind_list)}

    # Collect pure WHG and Turkey_N EEF references (same rules as Module A)
    whg_cands, eef_cands = [], []
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        rd = csv.DictReader(f, delimiter="\t")
        cols = rd.fieldnames or []
        date_col = [c for c in cols if "Date mean in BP" in c][0]
        snps_col = [c for c in cols if "SNPs hit on autosomal" in c][0]
        for r in rd:
            gid = r[cols[0]].strip()
            if gid not in imap:
                continue
            try:
                ce = 1950.0 - float(r[date_col])
                snps = int(r[snps_col])
            except Exception:
                continue
            ctry, grp, assess = r.get("Political Entity", "").strip(), r.get("Group ID", "").strip(), r.get("ASSESSMENT", "").strip()
            if ctry in ("Turkey", "Türkiye") and grp == "Turkey_N" and assess == "Pass" and snps >= 600000:
                eef_cands.append((snps, r[cols[1]].strip(), gid))
            if (
                ctry in ("Luxembourg", "Switzerland", "Italy", "France", "Germany", "Belgium", "Spain", "Hungary")
                and -12500 <= ce <= -5500 and assess == "Pass" and snps >= 500000
                and gid not in need
                and any(k in grp for k in ("WHG", "Mesolithic", "Villabruna", "Oberkassel", "Bichon", "Loschbour", "HG"))
                and not any(bad in grp for bad in ("Magdalenian", "Gravettian", "Neolithic", "_N", "_EN", "_MN"))
            ):
                whg_cands.append((snps, r[cols[1]].strip(), gid))

    def dedup(cands, lim):
        seen, out = set(), []
        for _, mid, g in sorted(cands, reverse=True):
            if mid not in seen:
                seen.add(mid)
                out.append(g)
                if len(out) >= lim:
                    break
        return out

    whg_ids = dedup(whg_cands, 16)
    eef_ids = dedup(eef_cands, 24)
    all_need = list(dict.fromkeys([g for g in need if g in imap] + whg_ids + eef_ids))
    row_to_gid = {imap[g]: g for g in all_need}
    max_row = max(row_to_gid)

    chroms, bps, a1s, a2s, is_tv = [], [], [], [], []
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            chroms.append(int(p[1]))
            bps.append(int(p[3]))
            a1s.append(p[4])
            a2s.append(p[5])
            is_tv.append((p[4] + p[5]) not in ("AG", "GA", "CT", "TC"))
    chrom_a = np.array(chroms, dtype=np.int16)
    bp_a = np.array(bps, dtype=np.int32)
    a1_a = np.array(a1s, dtype="U1")
    a2_a = np.array(a2s, dtype="U1")
    tv_a = np.array(is_tv, dtype=bool)
    n_snp = len(chrom_a)
    aut = (chrom_a >= 1) & (chrom_a <= 22)
    size = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)

    raw = {}
    with subprocess.Popen(["zstdcat", str(geno_path)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        assert hdr[0] == b"TGENO" and int(hdr[2]) == n_snp
        for i in range(max_row + 1):
            buf = proc.stdout.read(size)
            g = row_to_gid.get(i)
            if g is not None:
                raw[g] = lut[np.frombuffer(buf, dtype=np.uint8)].reshape(-1)[:n_snp][aut].copy()
        proc.terminate()
        proc.wait()

    def ref_af(gids):
        mat = np.vstack([raw[g] for g in gids])
        ok = mat != 3
        n = ok.sum(axis=0).astype(np.int16)
        s = np.where(ok, mat.astype(np.float32) * 0.5, 0.0).sum(axis=0)
        p = np.full(mat.shape[1], np.nan, dtype=np.float32)
        m = n > 0
        p[m] = s[m] / n[m]
        return p, n

    p_whg, n_whg = ref_af(whg_ids)
    p_eef, n_eef = ref_af(eef_ids)
    kw = dict(
        chrom=chrom_a[aut], bp=bp_a[aut], a1=a1_a[aut], a2=a2_a[aut], is_tv=tv_a[aut],
        p_whg=p_whg, n_whg=n_whg, p_eef=p_eef, n_eef=n_eef,
    )
    for r in TARGETS:
        kw[f"g_{r['sample_id']}"] = raw[r["genetic_id"]]
    if "GFW009.AG" in raw:
        kw["g_GFW009"] = raw["GFW009.AG"]
    np.savez_compressed(dst, **kw)
    log(f"[AADR-REF] Saved {dst.name} (targets + WHG[{len(whg_ids)}]/EEF[{len(eef_ids)}] AFs)")


def fetch_ncbi_sra_catalog(run_accessions: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    accs = [a for a in run_accessions if a]
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=" + ",".join(accs) + "&retmode=xml"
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
                    u = alt.attrib.get("url", "")
                    if u.startswith("https://"):
                        if sem == "bam" and direct_bam is None:
                            direct_bam = dict(size_bytes=sz, md5=md5, url=u)
                        elif sem == "SRA Normalized" and sra_norm is None:
                            sra_norm = dict(size_bytes=sz, md5=md5, url=u)
        if acc:
            out[acc] = dict(has_alignment=has_align, direct_bam=direct_bam, sra_norm=sra_norm)
    return out


def _aria2c_verified(url: str, dst: Path, exp_bytes: int, exp_md5: str, aria2c: str, tag: str) -> tuple[str, str, int, float]:
    tmp = dst.with_name(dst.name + ".part")
    aria_ctl = dst.with_name(dst.name + ".part.aria2")
    t0 = time.time()
    for attempt in range(1, 21):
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
            log(f"[DL {tag}] Checksum mismatch on attempt {attempt}; retrying...")
            time.sleep(5)
            continue
        log(f"[DL {tag}] Attempt {attempt} failed (rc={res.returncode}); retrying...")
        time.sleep(5)
    raise RuntimeError(f"Download failed for {tag}")


def acquire_bam_from_sra_or_ena(
    tag: str, run_acc: str, ena_url: str, ena_bytes: int, ena_md5: str,
    dst_bam: Path, dl_dir: Path, aria2c: str, sam_dump: str, samtools: str,
    ncbi_info: dict | None, contigs_want: set[str], recon_workers: int = 8,
) -> dict:
    dl_dir.mkdir(parents=True, exist_ok=True)
    prov_json = dl_dir / f"{tag}.download.json"
    if prov_json.exists() and dst_bam.exists() and dst_bam.stat().st_size > 10_000:
        return json.loads(prov_json.read_text())

    if ncbi_info and ncbi_info.get("has_alignment") and ncbi_info.get("sra_norm"):
        sn = ncbi_info["sra_norm"]
        sra_path = dl_dir / f"{run_acc}.sra"
        if sra_path.exists() and sra_path.stat().st_size == sn["size_bytes"]:
            got_md5, got_sha, got_bytes = file_hashes(sra_path)
            dt_dl = 0.1
            if got_md5 != sn["md5"]:
                sra_path.unlink()
                got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified(sn["url"], sra_path, sn["size_bytes"], sn["md5"], aria2c, tag)
        else:
            got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified(sn["url"], sra_path, sn["size_bytes"], sn["md5"], aria2c, tag)
        t_rec = time.time()
        hdr_txt = ""
        for probe in ("1:1-1", "chr1:1-1", "MT:1-1", "chrM:1-1", "chrMT:1-1"):
            p = subprocess.run([sam_dump, "--header", "--aligned-region", probe, str(sra_path)],
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            if "@SQ\t" in p.stdout:
                hdr_txt = p.stdout
                break
        contigs = []
        for ln in hdr_txt.splitlines():
            if ln.startswith("@SQ\t"):
                kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
                if kv.get("SN") in contigs_want:
                    contigs.append((kv["SN"], int(kv["LN"])))
        if not contigs:
            raise RuntimeError(f"No matching contigs in {sra_path.name}")
        recon_dir = dl_dir / f"recon_{tag}"
        if recon_dir.exists():
            shutil.rmtree(recon_dir)
        recon_dir.mkdir(parents=True, exist_ok=True)

        def _dump_one(item):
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
                raise RuntimeError(f"sam-dump failed on {tag} {cname}: {err2.decode('utf-8','ignore')[-200:]}")
            return out_c

        with ThreadPoolExecutor(max_workers=min(recon_workers, len(contigs))) as ex:
            parts = list(ex.map(_dump_one, [(i, c, l) for i, (c, l) in enumerate(contigs)]))
        tmp_bam = dst_bam.with_name(dst_bam.name + ".tmp.bam")
        if len(parts) == 1:
            Path(parts[0]).replace(tmp_bam)
        else:
            run_cmd([samtools, "cat", "-o", str(tmp_bam)] + parts)
        tmp_bam.replace(dst_bam)
        run_cmd([samtools, "index", "-@", "4", str(dst_bam)])
        shutil.rmtree(recon_dir, ignore_errors=True)
        sra_path.unlink(missing_ok=True)
        dt_rec = time.time() - t_rec
        meta = dict(
            tag=tag, run_accession=run_acc, source="aws_sra_normalized", url=sn["url"],
            size_bytes=got_bytes, md5=got_md5, sha256=got_sha,
            download_sec=round(dt_dl, 1), reconstruct_sec=round(dt_rec, 1),
            n_contigs=len(contigs),
        )
        prov_json.write_text(json.dumps(meta, indent=2))
        log(f"[AWS SRA {tag}] {got_bytes/1e6:.1f} MB in {dt_dl:.1f}s + recon {dt_rec:.1f}s ({len(contigs)} contigs)")
        return meta

    # ENA plain-HTTP fallback
    got_md5, got_sha, got_bytes, dt_dl = _aria2c_verified(ena_url, dst_bam, ena_bytes, ena_md5, aria2c, tag)
    run_cmd([samtools, "index", "-@", "4", str(dst_bam)])
    meta = dict(
        tag=tag, run_accession=run_acc, source="ena_http_bam", url=ena_url,
        size_bytes=got_bytes, md5=got_md5, sha256=got_sha,
        download_sec=round(dt_dl, 1), reconstruct_sec=0.0, n_contigs=0,
    )
    prov_json.write_text(json.dumps(meta, indent=2))
    return meta


def audit_and_mask_bam(sid: str, non_udg: bool, raw_bam: Path, masked_bam: Path, hs37_fa: Path, panel_dir: Path, samtools: str) -> dict:
    with pysam.AlignmentFile(str(raw_bam), "rb") as af:
        refs = dict(zip(af.references, af.lengths))
        has_chr = "chr1" in refs and "1" not in refs
        c1, c22, cx = ("chr1", "chr22", "chrX") if has_chr else ("1", "22", "X")
        assert refs.get(c1) == 249_250_621, f"Unexpected GRCh37 build for {sid}: {c1}={refs.get(c1)}"

        fa = pysam.FastaFile(str(hs37_fa))
        seq1 = fa.fetch("1")
        ct_tot, ct_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
        ga_tot, ga_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
        rlens, n_sc = [], 0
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
                        if qpos < 7 and seq1[rpos].upper() == "C":
                            ct_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ct_sub[qpos] += 1
                    for qpos, rpos in pairs[-7:]:
                        d3 = ql - 1 - qpos
                        if 0 <= d3 < 7 and seq1[rpos].upper() == "G":
                            ga_tot[d3] += 1
                            if qs[qpos].upper() == "A":
                                ga_sub[d3] += 1
                else:
                    for qpos, rpos in pairs[-7:]:
                        d5 = ql - 1 - qpos
                        if 0 <= d5 < 7 and seq1[rpos].upper() == "G":
                            ct_tot[d5] += 1
                            if qs[qpos].upper() == "A":
                                ct_sub[d5] += 1
                    for qpos, rpos in pairs[:7]:
                        if qpos < 7 and seq1[rpos].upper() == "C":
                            ga_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ga_sub[qpos] += 1
            n_sc += 1
            if n_sc >= 120_000:
                break
        fa.close()

        b22 = sum(a.query_alignment_length for a in af.fetch(c22, 16_000_000, 51_000_000)
                  if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30))
        bx = sum(a.query_alignment_length for a in af.fetch(cx, 5_000_000, 150_000_000)
                 if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30)) if cx in refs else 0
        cov22 = b22 / 35_000_000.0
        covx = bx / 145_000_000.0
        x_rat = covx / max(1e-6, cov22)
        # Note: <0.72 applies to shotgun WGS; on 1240K in-solution capture, males sit near
        # x/aut ~0.21-0.33 and females (e.g. OST001 at 0.411) sit near ~0.40-0.55. Downstream
        # QC cross-checks AADR genetic sex before interpreting male_chrX_contam_est_pct.
        # Shotgun cutoff (< 0.72); 1240K capture females sit near ~0.40 vs. males at ~0.21-0.33.
        inferred_sex = "M" if x_rat < 0.72 else "F"

        x_2x, x_contam_pct = 0, "NA"
        if inferred_sex == "M" and cx in refs:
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
            for col in af.pileup(cx, 5_000_000, 150_000_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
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
            if het_exp > 5:
                x_contam_pct = round(100.0 * 0.5 * (het_obs / het_exp), 2)

    ct1 = float(100.0 * ct_sub[0] / max(1, ct_tot[0]))
    ct2 = float(100.0 * ct_sub[1] / max(1, ct_tot[1]))
    ga1 = float(100.0 * ga_sub[0] / max(1, ga_tot[0]))
    ga2 = float(100.0 * ga_sub[1] / max(1, ga_tot[1]))
    trim_bp = 7 if (non_udg or max(ct2, ga2) >= 5.0) else (0 if max(ct1, ga1) <= 1.5 else 2)

    masked_bam.parent.mkdir(parents=True, exist_ok=True)
    tmp = masked_bam.with_name(masked_bam.name + ".tmp.bam")
    with pysam.AlignmentFile(str(raw_bam), "rb") as fin:
        hdr = fin.header.to_dict()
        if has_chr:
            for sq in hdr.get("SQ", []):
                if sq["SN"].startswith("chr"):
                    sq["SN"] = sq["SN"][3:]
        with pysam.AlignmentFile(str(tmp), "wb", header=hdr) as fout:
            for c_in in [f"chr{c}" if has_chr else str(c) for c in list(range(1, 23)) + ["X", "Y"]]:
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
    run_cmd([samtools, "index", "-@", "4", str(masked_bam)])
    qc = dict(
        sample_id=sid, inferred_sex=inferred_sex, build="GRCh37",
        cov_chr22=round(cov22, 4), cov_chrX=round(covx, 4), x_to_aut_ratio=round(x_rat, 3),
        mean_read_len=round(float(np.mean(rlens)), 1) if rlens else 0.0,
        ct_5p_pos1_pct=round(ct1, 2), ct_5p_pos2_pct=round(ct2, 2),
        ga_3p_pos1_pct=round(ga1, 2), ga_3p_pos2_pct=round(ga2, 2),
        trim_bp=trim_bp, male_chrX_tv_sites_2x=x_2x, male_chrX_contam_est_pct=x_contam_pct,
    )
    log(f"[QC {sid}] sex={inferred_sex} cov22={cov22:.2f}x x/aut={x_rat:.3f} C>T1={ct1:.1f}% C>T2={ct2:.1f}% trim={trim_bp}bp chrX_contam={x_contam_pct}%")
    return qc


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
            r_c, a_c = 0, 0
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b == rb:
                    r_c += 1
                elif b == ab:
                    a_c += 1
            rc[idx] = min(65535, r_c)
            ac[idx] = min(65535, a_c)
    return ch, rc, ac


def extract_raw_pileups(sid: str, masked_bam: Path, haproh_ref: Path, panel_dir: Path, pil_npz: Path, workers: int) -> None:
    if pil_npz.exists():
        z = np.load(str(pil_npz))
        if "rc_X" in z.files:
            log(f"[PILEUP {sid}] Reusing {pil_npz.name}")
            return
    pil_npz.parent.mkdir(parents=True, exist_ok=True)
    jobs = [(ch, str(masked_bam), str(haproh_ref / f"chr{ch}.hdf5")) for ch in AUTOSOMES]
    kw = {}
    with ProcessPoolExecutor(max_workers=min(workers, 11)) as ex:
        for ch, rc, ac in ex.map(_pileup_one_chr, jobs):
            kw[f"rc_{ch}"] = rc
            kw[f"ac_{ch}"] = ac
    # Also pileup chrX on 1000G biallelic chrX thinned 2.5kb grid (MAF 0.05-0.95) for direct hemizygous male chrX audit!
    ref_x = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x = []
    last_p = -10_000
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
    nx = len(keep_x)
    x_map = {p - 1: (i, r, a) for i, (p, r, a, _) in enumerate(keep_x)}
    rc_x = np.zeros(nx, dtype=np.uint16)
    ac_x = np.zeros(nx, dtype=np.uint16)
    with pysam.AlignmentFile(str(masked_bam), "rb") as af:
        if "X" in af.references:
            for col in af.pileup("X", 2_700_000, 154_930_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                info = x_map.get(col.reference_pos)
                if info is None:
                    continue
                idx, rb, ab = info
                r_c, a_c = 0, 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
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
    np.savez_compressed(str(pil_npz), **kw)
    n_aut = sum(int(((kw[f"rc_{c}"] + kw[f"ac_{c}"]) > 0).sum()) for c in AUTOSOMES)
    n_x = int(((rc_x + ac_x) > 0).sum())
    log(f"[PILEUP {sid}] Covered {n_aut:,} autosomal 1240K sites + {n_x:,} chrX sites.")


def call_mt_haplogrep3(
    sid: str, mt_bam_in: Path, out_dir: Path,
    samtools: str, bcftools: str, haplogrep3: str, hs37_fa: Path,
) -> dict:
    """NUMT-gap-aware HaploGrep 3 (phylotree-rcrs@17.3) MT haplogroup call from MT capture or nuclear BAM."""
    sdir = out_dir / sid
    sdir.mkdir(parents=True, exist_ok=True)
    done_json = sdir / f"{sid}.mt.json"
    if done_json.exists():
        return json.loads(done_json.read_text())

    with pysam.AlignmentFile(str(mt_bam_in), "rb") as af:
        refs = dict(zip(af.references, af.lengths))
        mt_name = next((c for c in ("MT", "chrM", "chrMT", "rCRS", "NC_012920.1") if c in refs), None)
        if mt_name is None:
            res = dict(sample_id=sid, mt_reads=0, mt_mean_depth=0.0, mt_cov_ge2_pct=0.0, hg3_haplogroup="NO_MT_CONTIG", hg3_quality=0.0, mt_polys="")
            done_json.write_text(json.dumps(res, indent=2))
            return res

        # Extract MQ>=20 primary non-dup reads onto bare "MT" header (aligned to hs37d5 MT)
        mt_only = sdir / f"{sid}.MT.bam"
        hdr = af.header.to_dict()
        for sq in hdr.get("SQ", []):
            if sq["SN"] == mt_name:
                sq["SN"] = "MT"
        n_reads = 0
        with pysam.AlignmentFile(str(mt_only), "wb", header=hdr) as fout:
            for aln in af.fetch(mt_name):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 20:
                    continue
                fout.write(aln)
                n_reads += 1
    run_cmd([samtools, "index", str(mt_only)])
    if n_reads < 20:
        res = dict(sample_id=sid, mt_reads=n_reads, mt_mean_depth=0.0, mt_cov_ge2_pct=0.0, hg3_haplogroup="LOW_READS", hg3_quality=0.0, mt_polys="")
        done_json.write_text(json.dumps(res, indent=2))
        return res

    # Compute per-base depth across MT (1..16569) for NUMT-gap-aware HSD range
    depths = np.zeros(16569, dtype=np.int32)
    with pysam.AlignmentFile(str(mt_only), "rb") as af:
        for col in af.pileup("MT", 0, 16569, truncate=True, min_mapping_quality=20, min_base_quality=20, stepper="samtools"):
            if 0 <= col.reference_pos < 16569:
                depths[col.reference_pos] = col.nsegments
    cov2 = depths >= 2
    mean_dp = float(depths.mean())
    cov2_pct = float(100.0 * cov2.mean())
    # Build HSD covered ranges (1-based inclusive)
    ranges = []
    in_r, rs = False, 0
    for i in range(16569):
        if cov2[i] and not in_r:
            in_r, rs = True, i + 1
        elif (not cov2[i]) and in_r:
            in_r = False
            ranges.append(f"{rs}-{i}")
    if in_r:
        ranges.append(f"{rs}-16569")
    hsd_range = ";".join(ranges) if ranges else "1-16569"

    # Call haploid variants with bcftools mpileup + call (depth>=2, consensus majority)
    vcf_filt = sdir / f"{sid}.MT.vcf.gz"
    p1 = subprocess.Popen(
        [bcftools, "mpileup", "-f", str(hs37_fa), "-r", "MT", "-q", "20", "-Q", "20", "-d", "2000", "-a", "DP,AD", "-Ou", str(mt_only)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen(
        [bcftools, "call", "--ploidy", "1", "-mv", "-Ou"],
        stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p3 = subprocess.Popen(
        [bcftools, "view", "-i", "FMT/DP>=2 && QUAL>=20", "-Oz", "-o", str(vcf_filt)],
        stdin=p2.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
    )
    assert p1.stdout and p2.stdout
    p1.stdout.close()
    p2.stdout.close()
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
        sample_id=sid, mt_reads=n_reads, mt_mean_depth=round(mean_dp, 1),
        mt_cov_ge2_pct=round(cov2_pct, 2),
        hg3_raw_haplogroup=raw_r.get("Haplogroup", "").strip(),
        hg3_raw_quality=round(float(raw_r.get("Quality", "0") or 0.0), 4),
        hg3_haplogroup=nr.get("Haplogroup", "").strip(),
        hg3_quality=round(float(nr.get("Quality", "0") or 0.0), 4),
        n_polys=len(polys),
        mt_polys=" ".join(polys),
        not_found_polys=nr.get("Not_Found_Polys", "").strip(),
        remaining_polys=nr.get("Remaining_Polys", "").strip(),
    )
    done_json.write_text(json.dumps(res, indent=2))
    log(f"[MT {sid}] reads={n_reads:,} depth={mean_dp:.1f}x cov>=2x={cov2_pct:.1f}% -> HaploGrep3={res['hg3_haplogroup']} (Q={res['hg3_quality']:.4f})")
    return res


def check_aadr_concordance(sid: str, aadr_npz, pil_npz_path: Path, ckpt_path: Path | None, haproh_ref: Path) -> dict:
    a_chr, a_bp, a_a1, a_a2, a_tv = aadr_npz["chrom"], aadr_npz["bp"], aadr_npz["a1"], aadr_npz["a2"], aadr_npz["is_tv"]
    a_g = aadr_npz[f"g_{sid}"]
    pil = np.load(str(pil_npz_path))
    ckpt = np.load(str(ckpt_path)) if ckpt_path and ckpt_path.exists() else None

    def run_conc(target_g: np.ndarray) -> dict:
        raw_tv_n = raw_tv_ok = gp_all_n = gp_all_ok = gp_tv_n = gp_tv_ok = 0
        for ch in AUTOSOMES:
            with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
                pos = hf["variants/POS"][:]
                ref = decode_allele_arr(hf["variants/REF"][:])
                alt = decode_allele_arr(hf["variants/ALT"][:])
            rc, ac = pil[f"rc_{ch}"], pil[f"ac_{ch}"]
            gp = ckpt[f"gp_{ch}"] if ckpt is not None else None
            pos_map = {int(p): i for i, p in enumerate(pos)}
            cm = a_chr == ch
            for bp, r_a1, r_a2, tv, g in zip(a_bp[cm], a_a1[cm], a_a2[cm], a_tv[cm], target_g[cm]):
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
                    obs_alt = 1 if a_c > 0 else 0
                    raw_tv_ok += int(obs_alt == exp_alt)
                if gp is not None and np.isfinite(gp[idx, 0]):
                    if gp[idx, 0] >= 0.99 or gp[idx, 2] >= 0.99:
                        imp_alt = 0 if gp[idx, 0] >= 0.99 else 1
                        gp_all_n += 1
                        gp_all_ok += int(imp_alt == exp_alt)
                        if tv:
                            gp_tv_n += 1
                            gp_tv_ok += int(imp_alt == exp_alt)
        return dict(
            raw_bam_tv_sites=raw_tv_n,
            raw_bam_tv_conc=round(raw_tv_ok / max(1, raw_tv_n), 5),
            gp99_aadr_all_sites=gp_all_n,
            gp99_aadr_all_conc=round(gp_all_ok / max(1, gp_all_n), 5) if gp_all_n else 0.0,
            gp99_aadr_tv_sites=gp_tv_n,
            gp99_aadr_tv_conc=round(gp_tv_ok / max(1, gp_tv_n), 5) if gp_tv_n else 0.0,
        )

    res = run_conc(a_g)
    # Fail-closed identity guard (especially critical for OST002 ENA alias=GFW009 swap!)
    if res["raw_bam_tv_sites"] >= 500 and res["raw_bam_tv_conc"] < 0.95:
        raise RuntimeError(f"IDENTITY GUARD FAILED for {sid}: raw_bam_tv_conc={res['raw_bam_tv_conc']} ({res['raw_bam_tv_sites']} sites)")
    if sid == "OST002" and "g_GFW009" in aadr_npz.files:
        gfw = run_conc(aadr_npz["g_GFW009"])
        res["gfw009_swap_guard_tv_conc"] = gfw["raw_bam_tv_conc"]
        log(f"[SWAP GUARD OST002] vs OST002.AG raw_tv={res['raw_bam_tv_conc']:.5f} | vs GFW009.AG raw_tv={gfw['raw_bam_tv_conc']:.5f}")
    else:
        res["gfw009_swap_guard_tv_conc"] = "NA"
    log(f"[CONC {sid}] raw_tv={res['raw_bam_tv_conc']:.5f} ({res['raw_bam_tv_sites']:,}) | gp99_tv={res['gp99_aadr_tv_conc']:.5f} ({res['gp99_aadr_tv_sites']:,})")
    return res


def impute_one_genome(
    sid: str, sex: str, masked_bam: Path, work_dir: Path,
    glimpse_bin: Path, panel_dir: Path, haproh_ref: Path, bcftools: str, workers: int,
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

    t0 = time.time()
    if jobs:
        log(f"[GLIMPSE2 {sid}] Phasing {len(jobs)} chunks via {Path(g_phase).name} ({workers} workers x --threads 1)...")

        def run_one(job):
            ch, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [
                g_phase, "--bam-file", str(masked_bam), "--ind-name", sid,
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

    # Extract chrX on 2.5kb thinned 1000G grid
    ref_vcf = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x, last_p = [], -10_000
    for v in ref_vcf:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac_v, an_v = v.INFO.get("AC"), v.INFO.get("AN")
        if ac_v is None or an_v is None or an_v == 0:
            continue
        afv = float(ac_v[0] if isinstance(ac_v, (tuple, list)) else ac_v) / float(an_v)
        if 0.05 <= afv <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], afv))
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


def build_joint_h5(sample_ids: list[str], work: Path, haproh_ref: Path, panel_dir: Path) -> Path:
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
                gm_pos.append(int(p[0]))
                gm_cm.append(float(p[2]))
    gm_pos_a = np.array(gm_pos, dtype=np.float64)
    gm_m_a = np.array(gm_cm, dtype=np.float64) / 100.0

    ref_vcf = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x, last_p = [], -10_000
    for v in ref_vcf:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac_v, an_v = v.INFO.get("AC"), v.INFO.get("AN")
        if ac_v is None or an_v is None or an_v == 0:
            continue
        afv = float(ac_v[0] if isinstance(ac_v, (tuple, list)) else ac_v) / float(an_v)
        if 0.05 <= afv <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], afv))
            last_p = int(v.POS)
    ref_vcf.close()
    pos_x = np.array([x[0] for x in keep_x], dtype=np.int32)
    ref_x = np.array([x[1] for x in keep_x], dtype="S4")
    alt_x = np.array([x[2] for x in keep_x], dtype="S4")
    af_x = np.array([x[3] for x in keep_x], dtype=np.float32)
    map_x = np.interp(pos_x.astype(np.float64), gm_pos_a, gm_m_a)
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
                len_cm=round(length, 2), n_snps=int(re - rs + 1), state=st_lbl,
                mean_post_ibd=round(float(p_ibd[rs:re + 1].mean()), 4), tract_llr=round(t_llr, 2),
            ))
    return tracts, dict(
        uhmm_total_ibd1_ge6_cm=round(tot_ibd1, 2), uhmm_total_ibd2_ge6_cm=round(tot_ibd2, 2),
        uhmm_total_ibd_ge8_cm=round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 8.0), 2),
        uhmm_total_ibd_ge12_cm=round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 12.0), 2),
        uhmm_n_tracts_ge8=sum(1 for t in tracts if t["len_cm"] >= 8.0),
        uhmm_max_tract_cm=round(max((t["len_cm"] for t in tracts), default=0.0), 2),
        uhmm_total_llr=round(tot_llr, 2),
    )


def audit_phased_tracts_ancestry_and_raw_bam(
    sample_ids: list[str], anc_by_pair: dict, h5_dir: Path, pils: dict, aadr_npz, haproh_ref: Path,
) -> tuple[list[dict], list[dict]]:
    """For every >= 8 cM autosomal ancIBD tract across focal pairs:
      1. Identify exact matching phased haplotype copy (ha, hb) on GP>=0.99 sites.
      2. Compute phased haplotype WHG-vs-EEF AIM LLR & implied WHG fraction (all SNPs + TV-only)
         for BOTH the shared haplotype AND each individual's unshared haplotype!
      3. Check transitive 3-way haplotype overlap against all other phased samples (e.g. OST002, OST001).
      4. Compute imputation-free raw-BAM R_all, R_tv, >=2x IBS0 inside vs outside tract!
    """
    a_chr, a_bp, a_a1, a_a2, a_tv = aadr_npz["chrom"], aadr_npz["bp"], aadr_npz["a1"], aadr_npz["a2"], aadr_npz["is_tv"]
    p_whg, n_whg = aadr_npz["p_whg"], aadr_npz["n_whg"]
    p_eef, n_eef = aadr_npz["p_eef"], aadr_npz["n_eef"]
    # Build per-chr lookup: bp -> (a1, a2, p_whg_a1, p_eef_a1, is_tv) where n_whg>=8 & n_eef>=12 & |pw-pe|>=0.25
    aim_by_chr: dict[int, dict[int, tuple[str, str, float, float, bool]]] = {}
    ok_aim = (n_whg >= 8) & (n_eef >= 12) & np.isfinite(p_whg) & np.isfinite(p_eef) & (np.abs(p_whg - p_eef) >= 0.25)
    for idx in np.flatnonzero(ok_aim):
        ch = int(a_chr[idx])
        aim_by_chr.setdefault(ch, {})[int(a_bp[idx])] = (
            str(a_a1[idx]), str(a_a2[idx]), float(p_whg[idx]), float(p_eef[idx]), bool(a_tv[idx])
        )

    focal_set = {"OST001", "OST002", "OST003", "TGM009"}
    tract_audit_rows = []
    raw_pair_rows = []

    # Cache per-chr h5 data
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
        # Align AIM AFs onto h5 ALT allele (0=REF, 1=ALT)
        pw_alt = np.full(len(pos), np.nan, dtype=np.float64)
        pe_alt = np.full(len(pos), np.nan, dtype=np.float64)
        is_tv_h = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        cm_dict = aim_by_chr.get(ch, {})
        for k, bp in enumerate(pos):
            info = cm_dict.get(int(bp))
            if info is None:
                continue
            a1_i, a2_i, pw_a1, pe_a1, _ = info
            if a1_i == alt[k] and a2_i == ref[k]:
                pw_alt[k], pe_alt[k] = pw_a1, pe_a1
            elif a1_i == ref[k] and a2_i == alt[k]:
                pw_alt[k], pe_alt[k] = 1.0 - pw_a1, 1.0 - pe_a1
        h5_cache[ch] = (pos, ref, alt, af, gt, gp, h5_to_pil, pw_alt, pe_alt, is_tv_h)

    eps = 0.02

    def score_hap_anc(hap_alleles: np.ndarray, pw: np.ndarray, pe: np.ndarray, mask: np.ndarray) -> tuple[int, float, float]:
        ok = mask & np.isfinite(pw) & np.isfinite(pe) & ((hap_alleles == 0) | (hap_alleles == 1))
        if not ok.any():
            return 0, float("nan"), float("nan")
        pw_c = np.clip(pw[ok], eps, 1.0 - eps)
        pe_c = np.clip(pe[ok], eps, 1.0 - eps)
        a = hap_alleles[ok]
        l1 = np.log(pw_c / pe_c)
        l0 = np.log((1.0 - pw_c) / (1.0 - pe_c))
        llr = np.where(a == 1, l1, l0)
        ew = float(np.mean(pw_c * l1 + (1.0 - pw_c) * l0))
        ee = float(np.mean(pe_c * l1 + (1.0 - pe_c) * l0))
        obs = float(np.mean(llr))
        imp_w = (obs - ee) / (ew - ee) if abs(ew - ee) > 1e-9 else float("nan")
        return int(ok.sum()), float(llr.sum()), float(imp_w)

    for pk, tlist in sorted(anc_by_pair.items()):
        a, b = pk
        if not (a in focal_set and b in focal_set):
            continue
        ia, ib = sample_ids.index(a), sample_ids.index(b)
        plbl = f"{a} x {b}"
        aut_ge8 = [t for t in tlist if t["chrom"] != "X" and t["len_cm"] >= 8.0 and (t["n_snps"] / max(t["len_cm"], 1e-6)) >= 220.0]

        # Pooled inside vs outside raw-BAM verification
        in_map: dict[int, list[tuple[int, int]]] = {}
        for t in aut_ge8:
            in_map.setdefault(int(t["chrom"]), []).append((int(t["start_bp"]), int(t["end_bp"])))

        acc = {k: dict(n_all=0, mis_all=0.0, exp_all=0.0, n_tv=0, mis_tv=0.0, exp_tv=0.0, n_2x=0, ibs0_2x=0, n_2x_tv=0, ibs0_2x_tv=0)
               for k in ("INSIDE_GE8", "OUTSIDE")}
        for ch in AUTOSOMES:
            pos, ref, alt, af, gt, gp, h5_to_pil, pw_alt, pe_alt, is_tv_h = h5_cache[ch]
            valid_pil = (h5_to_pil >= 0) & (af >= 0.05) & (af <= 0.95)
            idx_h = np.flatnonzero(valid_pil)
            idx_p = h5_to_pil[idx_h]
            rc1, ac1 = pils[a][f"rc_{ch}"][idx_p].astype(np.int32), pils[a][f"ac_{ch}"][idx_p].astype(np.int32)
            rc2, ac2 = pils[b][f"rc_{ch}"][idx_p].astype(np.int32), pils[b][f"ac_{ch}"][idx_p].astype(np.int32)
            n1, n2 = rc1 + ac1, rc2 + ac2
            both = (n1 > 0) & (n2 > 0)
            if not both.any():
                continue
            bp_b = pos[idx_h[both]]
            af_b = af[idx_h[both]]
            tv_b = is_tv_h[idx_h[both]]
            r1, a1_, r2, a2_ = rc1[both], ac1[both], rc2[both], ac2[both]
            x1 = a1_ / (r1 + a1_)
            x2 = a2_ / (r2 + a2_)
            d = x1 + x2 - 2.0 * x1 * x2
            h = 2.0 * af_b * (1.0 - af_b)
            in_m = np.zeros(len(bp_b), dtype=bool)
            for sbp, ebp in in_map.get(ch, []):
                in_m |= (bp_b >= sbp) & (bp_b <= ebp)
            for region_k, rmask in (("INSIDE_GE8", in_m), ("OUTSIDE", ~in_m)):
                if not rmask.any():
                    continue
                ac_d = acc[region_k]
                ac_d["n_all"] += int(rmask.sum())
                ac_d["mis_all"] += float(d[rmask].sum())
                ac_d["exp_all"] += float(h[rmask].sum())
                tm = rmask & tv_b
                ac_d["n_tv"] += int(tm.sum())
                ac_d["mis_tv"] += float(d[tm].sum())
                ac_d["exp_tv"] += float(h[tm].sum())
                m2 = rmask & ((r1 + a1_) >= 2) & ((r2 + a2_) >= 2)
                if m2.any():
                    opp = ((r1[m2] >= 2) & (a1_[m2] == 0) & (a2_[m2] >= 2) & (r2[m2] == 0)) | ((a1_[m2] >= 2) & (r1[m2] == 0) & (r2[m2] >= 2) & (a2_[m2] == 0))
                    ac_d["n_2x"] += int(m2.sum())
                    ac_d["ibs0_2x"] += int(opp.sum())
                    m2t = m2 & tv_b
                    if m2t.any():
                        oppt = ((r1[m2t] >= 2) & (a1_[m2t] == 0) & (a2_[m2t] >= 2) & (r2[m2t] == 0)) | ((a1_[m2t] >= 2) & (r1[m2t] == 0) & (r2[m2t] >= 2) & (a2_[m2t] == 0))
                        ac_d["n_2x_tv"] += int(m2t.sum())
                        ac_d["ibs0_2x_tv"] += int(oppt.sum())

        for region_k in ("INSIDE_GE8", "OUTSIDE"):
            d_ac = acc[region_k]
            raw_pair_rows.append(dict(
                pair=plbl, region=region_k,
                n_all=d_ac["n_all"], raw_R_all=round(d_ac["mis_all"] / max(1e-6, d_ac["exp_all"]), 4),
                n_tv=d_ac["n_tv"], raw_R_tv=round(d_ac["mis_tv"] / max(1e-6, d_ac["exp_tv"]), 4),
                n_2x=d_ac["n_2x"], ibs0_2x=d_ac["ibs0_2x"],
                raw_ibs0_2x_pct=round(100.0 * d_ac["ibs0_2x"] / max(1, d_ac["n_2x"]), 3),
                n_2x_tv=d_ac["n_2x_tv"], ibs0_2x_tv=d_ac["ibs0_2x_tv"],
                raw_ibs0_2x_tv_pct=round(100.0 * d_ac["ibs0_2x_tv"] / max(1, d_ac["n_2x_tv"]), 3),
            ))

        # Per-tract phased haplotype ancestry + GP>=0.99 IBS0 + raw-BAM + 3-way transitive check
        for t in aut_ge8:
            ch = int(t["chrom"])
            sbp, ebp = int(t["start_bp"]), int(t["end_bp"])
            pos, ref, alt, af, gt, gp, h5_to_pil, pw_alt, pe_alt, is_tv_h = h5_cache[ch]
            tm = (pos >= sbp) & (pos <= ebp)
            gp_a, gp_b = gp[tm, ia, :], gp[tm, ib, :]
            gt_a, gt_b = gt[tm, ia, :], gt[tm, ib, :]
            pw_t, pe_t, tv_t = pw_alt[tm], pe_alt[tm], is_tv_h[tm]

            # GP>=0.99 opposing homozygotes inside tract
            hom_a = (gp_a[:, 0] >= 0.99) | (gp_a[:, 2] >= 0.99)
            hom_b = (gp_b[:, 0] >= 0.99) | (gp_b[:, 2] >= 0.99)
            both_h = hom_a & hom_b
            oh_cnt = int(((gp_a[both_h, 0] >= 0.99) & (gp_b[both_h, 2] >= 0.99)).sum() + ((gp_a[both_h, 2] >= 0.99) & (gp_b[both_h, 0] >= 0.99)).sum())

            # Identify best matching phased haplotype pair (ha, hb) on high-GP sites (max GP >= 0.90)
            hi = (np.max(gp_a, axis=1) >= 0.90) & (np.max(gp_b, axis=1) >= 0.90)
            best_pair, best_id = (0, 0), -1.0
            for ha in (0, 1):
                for hb in (0, 1):
                    idm = float((gt_a[hi, ha] == gt_b[hi, hb]).mean()) if hi.any() else 0.0
                    if idm > best_id:
                        best_id = idm
                        best_pair = (ha, hb)
            ha, hb = best_pair
            # Also check opposite haplotype match (IBD2 check!)
            opp_id = float((gt_a[hi, 1 - ha] == gt_b[hi, 1 - hb]).mean()) if hi.any() else 0.0

            # Shared haplotype alleles (use sites where hi & ha==hb)
            sh_mask = hi & (gt_a[:, ha] == gt_b[:, hb])
            n_aim_sh_all, llr_sh_all, whg_sh_all = score_hap_anc(gt_a[:, ha], pw_t, pe_t, sh_mask)
            n_aim_sh_tv, llr_sh_tv, whg_sh_tv = score_hap_anc(gt_a[:, ha], pw_t, pe_t, sh_mask & tv_t)
            # Unshared haplotype of A and B
            _, llr_ua, whg_ua = score_hap_anc(gt_a[:, 1 - ha], pw_t, pe_t, hi)
            _, llr_ub, whg_ub = score_hap_anc(gt_b[:, 1 - hb], pw_t, pe_t, hi)

            # Transitive 3-way haplotype check against other focal samples
            trans_notes = []
            for other in sorted(focal_set - {a, b}):
                io = sample_ids.index(other)
                gt_o = gt[tm, io, :]
                gp_o = gp[tm, io, :]
                hio = sh_mask & (np.max(gp_o, axis=1) >= 0.90)
                if hio.sum() >= 50:
                    m_same = max(float((gt_o[hio, 0] == gt_a[hio, ha]).mean()), float((gt_o[hio, 1] == gt_a[hio, ha]).mean()))
                    m_opp_a = max(float((gt_o[hio, 0] == gt_a[hio, 1 - ha]).mean()), float((gt_o[hio, 1] == gt_a[hio, 1 - ha]).mean()))
                    if m_same >= 0.93 or m_opp_a >= 0.93:
                        trans_notes.append(f"{other}:shared={m_same:.3f}/unshA={m_opp_a:.3f}")

            # Per-tract raw-BAM R_all / R_tv
            idx_h = np.flatnonzero(tm & (h5_to_pil >= 0) & (af >= 0.05) & (af <= 0.95))
            idx_p = h5_to_pil[idx_h]
            rc1, ac1 = pils[a][f"rc_{ch}"][idx_p].astype(np.int32), pils[a][f"ac_{ch}"][idx_p].astype(np.int32)
            rc2, ac2 = pils[b][f"rc_{ch}"][idx_p].astype(np.int32), pils[b][f"ac_{ch}"][idx_p].astype(np.int32)
            bm = ((rc1 + ac1) > 0) & ((rc2 + ac2) > 0)
            if bm.any():
                x1 = ac1[bm] / (rc1[bm] + ac1[bm]); x2 = ac2[bm] / (rc2[bm] + ac2[bm])
                d_v = x1 + x2 - 2.0 * x1 * x2; h_v = 2.0 * af[idx_h[bm]] * (1.0 - af[idx_h[bm]])
                tv_v = is_tv_h[idx_h[bm]]
                r_raw_all = round(float(d_v.sum() / max(1e-6, h_v.sum())), 4)
                r_raw_tv = round(float(d_v[tv_v].sum() / max(1e-6, h_v[tv_v].sum())), 4) if tv_v.any() else float("nan")
            else:
                r_raw_all = r_raw_tv = float("nan")

            anc_call = "WHG" if whg_sh_all >= 0.70 else ("EEF" if whg_sh_all <= 0.30 else "MIXED_OR_RECOMB")
            tract_audit_rows.append(dict(
                pair=plbl, chrom=ch, start_cm=t["start_cm"], end_cm=t["end_cm"], len_cm=t["len_cm"],
                n_snps=t["n_snps"], snps_per_cm=round(t["n_snps"] / max(t["len_cm"], 1e-6), 1),
                state=t["state"], gp99_both_hom=int(both_h.sum()), gp99_oh=oh_cnt,
                gp99_oh_pct=round(100.0 * oh_cnt / max(1, int(both_h.sum())), 3),
                raw_R_all=r_raw_all, raw_R_tv=r_raw_tv,
                best_hap_pair=f"{ha}-{hb}", best_hap_id=round(best_id, 4), opp_hap_id=round(opp_id, 4),
                n_aim_shared_all=n_aim_sh_all, shared_hap_llr_all=round(llr_sh_all, 1), shared_hap_whg_all=round(whg_sh_all, 3),
                n_aim_shared_tv=n_aim_sh_tv, shared_hap_llr_tv=round(llr_sh_tv, 1), shared_hap_whg_tv=round(whg_sh_tv, 3),
                unshared_a_whg=round(whg_ua, 3), unshared_b_whg=round(whg_ub, 3),
                shared_hap_ancestry=anc_call, transitive_3way=";".join(trans_notes) if trans_notes else "none",
            ))
    return tract_audit_rows, raw_pair_rows


def audit_hemizygous_chrx_raw(male_ids: list[str], pils: dict, panel_dir: Path) -> list[dict]:
    """Direct imputation-free hemizygous chrX mismatch & sliding-window IBD check across all male pairs."""
    ref_vcf = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x, last_p = [], -10_000
    for v in ref_vcf:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac_v, an_v = v.INFO.get("AC"), v.INFO.get("AN")
        if ac_v is None or an_v is None or an_v == 0:
            continue
        afv = float(ac_v[0] if isinstance(ac_v, (tuple, list)) else ac_v) / float(an_v)
        if 0.05 <= afv <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], afv))
            last_p = int(v.POS)
    ref_vcf.close()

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

    rows = []
    for i in range(len(male_ids)):
        for j in range(i + 1, len(male_ids)):
            a, b = male_ids[i], male_ids[j]
            r1, a1_ = pils[a]["rc_X"].astype(np.int32), pils[a]["ac_X"].astype(np.int32)
            r2, a2_ = pils[b]["rc_X"].astype(np.int32), pils[b]["ac_X"].astype(np.int32)
            # Hemizygous calls: majority allele when dp>=1
            ok = ((r1 + a1_) > 0) & ((r2 + a2_) > 0)
            n_all = int(ok.sum())
            if n_all < 20:
                continue
            x1 = a1_[ok] / (r1[ok] + a1_[ok])
            x2 = a2_[ok] / (r2[ok] + a2_[ok])
            d = x1 + x2 - 2.0 * x1 * x2
            h = 2.0 * af_x[ok] * (1.0 - af_x[ok])
            tv_o = tv_x[ok]
            cm_o = cm_x[ok]
            # Sliding 12 cM window scan on chrX looking for near-zero hemizygous mismatch (R < 0.25)
            best_win_cm, best_win_loc, best_win_r = 0.0, "none", 1.0
            ws = float(cm_o[0])
            while ws + 12.0 <= float(cm_o[-1]) + 1.0:
                wm = (cm_o >= ws) & (cm_o <= ws + 12.0)
                if wm.sum() >= 15:
                    rw = float(d[wm].sum() / max(1e-6, h[wm].sum()))
                    if rw < best_win_r:
                        best_win_r = rw
                        best_win_loc = f"X:{ws:.1f}-{ws+12.0:.1f}cM(n={int(wm.sum())})"
                ws += 4.0
            # Longest contiguous low-mismatch run (10 cM windows with R < 0.35)
            run_s, max_run, max_loc = None, 0.0, "none"
            ws = float(cm_o[0])
            while ws + 10.0 <= float(cm_o[-1]) + 1.0:
                wm = (cm_o >= ws) & (cm_o <= ws + 10.0)
                if wm.sum() >= 12 and float(d[wm].sum() / max(1e-6, h[wm].sum())) < 0.35:
                    if run_s is None:
                        run_s = ws
                    run_e = ws + 10.0
                    if run_e - run_s > max_run:
                        max_run = run_e - run_s
                        max_loc = f"X:{run_s:.1f}-{run_e:.1f}cM"
                else:
                    run_s = None
                ws += 4.0
            rows.append(dict(
                pair=f"{a} x {b}", n_chrX_all=n_all, n_chrX_tv=int(tv_o.sum()),
                chrX_p0_all=round(float(d.mean()), 4),
                chrX_R_all=round(float(d.sum() / max(1e-6, h.sum())), 4),
                chrX_R_tv=round(float(d[tv_o].sum() / max(1e-6, h[tv_o].sum())), 4) if tv_o.any() else float("nan"),
                min_12cm_R=round(best_win_r, 4), min_12cm_loc=best_win_loc,
                max_lowR_run_cm=round(max_run, 1), max_lowR_run_loc=max_loc,
            ))
    return rows


def audit_tgm008_raw_vs_phased(sample_ids: list[str], pils: dict, h5_dir: Path, haproh_ref: Path) -> list[dict]:
    """Imputation-free raw-BAM comparison of low-cov TGM008 (14k SNPs) against all 6 imputed genomes."""
    rows = []
    for sid in sample_ids:
        n_all = n_tv = n_oh = n_oh_tv = 0
        mis_all = exp_all = mis_tv = exp_tv = 0.0
        idx_s = sample_ids.index(sid)
        for ch in AUTOSOMES:
            with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
                pos = hf["variants/POS"][:]
                ref = decode_allele_arr(hf["variants/REF"][:])
                alt = decode_allele_arr(hf["variants/ALT"][:])
                af = hf["variants/AF_ALL"][:].astype(np.float64)
                gp = hf["calldata/GP"][:, idx_s, :]
            with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
                rpos = rf["variants/POS"][:]
            rmap = {int(p): i for i, p in enumerate(rpos)}
            h2p = np.array([rmap.get(int(p), -1) for p in pos], dtype=np.int64)
            ok = (h2p >= 0) & (af >= 0.05) & (af <= 0.95) & ((gp[:, 0] >= 0.99) | (gp[:, 2] >= 0.99))
            idx_h = np.flatnonzero(ok)
            idx_p = h2p[idx_h]
            r8, a8 = pils["TGM008"][f"rc_{ch}"][idx_p].astype(np.int32), pils["TGM008"][f"ac_{ch}"][idx_p].astype(np.int32)
            cov = (r8 + a8) > 0
            if not cov.any():
                continue
            ih = idx_h[cov]
            x8 = a8[cov] / (r8[cov] + a8[cov])
            xs = np.where(gp[ih, 2] >= 0.99, 1.0, 0.0)
            d = np.abs(x8 - xs)
            h = 2.0 * af[ih] * (1.0 - af[ih])
            tv = np.array([(ref[k] + alt[k]) not in ("AG", "GA", "CT", "TC") for k in ih], dtype=bool)
            n_all += int(cov.sum())
            mis_all += float(d.sum()); exp_all += float(h.sum())
            n_oh += int((d > 0.99).sum())
            if tv.any():
                n_tv += int(tv.sum())
                mis_tv += float(d[tv].sum()); exp_tv += float(h[tv].sum())
                n_oh_tv += int((d[tv] > 0.99).sum())
        rows.append(dict(
            pair=f"TGM008 x {sid}", n_sites_all=n_all, n_sites_tv=n_tv,
            raw_R_all=round(mis_all / max(1e-6, exp_all), 4),
            raw_R_tv=round(mis_tv / max(1e-6, exp_tv), 4),
            oh_pct_all=round(100.0 * n_oh / max(1, n_all), 2),
            oh_pct_tv=round(100.0 * n_oh_tv / max(1, n_tv), 2),
        ))
    return rows


def simulate_degree_posterior(pair_lbl: str, obs_sum8: float, obs_sum12: float, obs_n12: int, obs_max: float) -> list[dict]:
    rng = np.random.default_rng(6202026)
    n_sim = 10_000
    bw = np.array([35.0, 30.0, 1.5, 10.0])
    obs_v = np.array([obs_sum8, obs_sum12, float(obs_n12), obs_max])
    results, raw_liks = [], []
    for deg in [1, 2, 3, 4, 5, 6, 7, 8, 99]:
        s8 = np.zeros(n_sim); s12 = np.zeros(n_sim); n12 = np.zeros(n_sim); mx = np.zeros(n_sim)
        if deg == 1:
            # Parent-child or full sibling ~3500 cM
            s8[:] = rng.normal(3400.0, 120.0, n_sim)
            s12[:] = rng.normal(3350.0, 120.0, n_sim)
            n12[:] = rng.normal(25.0, 4.0, n_sim)
            mx[:] = rng.normal(240.0, 35.0, n_sim)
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
            # Empirical WHG background unrelated (small-pop rare 8-12 cM)
            n_bg = rng.poisson(0.15, size=n_sim)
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
        dist2 = np.sum(diff * diff, axis=1)
        lik = float(np.mean(np.exp(-0.5 * dist2))) + 1e-300
        raw_liks.append(lik)
        results.append(dict(
            pair=pair_lbl, degree=("unrelated" if deg == 99 else f"{deg}th"),
            sim_med_sum8=round(float(np.median(s8)), 1),
            sim_p05_sum8=round(float(np.percentile(s8, 5)), 1),
            sim_p95_sum8=round(float(np.percentile(s8, 95)), 1),
            sim_med_max=round(float(np.median(mx)), 1),
            kde_lik=lik,
        ))
    tot = sum(raw_liks)
    for r, l in zip(results, raw_liks):
        r["posterior"] = round(l / tot, 4)
        del r["kde_lik"]
    return results


def compute_diploid_gp_roh(sample_ids: list[str], h5_dir: Path) -> tuple[list[dict], list[dict]]:
    """Diploid GP-ROH (>= 4 cM contiguous runs of GP(het) < 0.05 with >= 200 SNPs/cM)."""
    sum_rows, seg_rows = [], []
    for s_idx, sid in enumerate(sample_ids):
        lens_all = []
        for ch in AUTOSOMES:
            with h5py.File(str(h5_dir / f"ch{ch}.h5"), "r") as hf:
                cm = hf["variants/MAP"][:].astype(np.float64) * 100.0
                pos = hf["variants/POS"][:]
                gp = hf["calldata/GP"][:, s_idx, :]
            # Windowed 1 cM het rate (< 0.025 = ROH)
            n = len(cm)
            is_het = (gp[:, 1] >= 0.50)
            # Use 0.5 cM bins
            nbins = int(math.ceil(cm[-1] / 0.5)) + 1
            b_idx = np.clip((cm / 0.5).astype(np.int32), 0, nbins - 1)
            b_tot = np.bincount(b_idx, minlength=nbins)
            b_het = np.bincount(b_idx, weights=is_het.astype(np.float64), minlength=nbins)
            roh_b = (b_tot >= 20) & ((b_het / np.maximum(b_tot, 1)) < 0.02)
            # Allow 1-bin bridge (0.5 cM gap)
            in_r, rs = False, 0
            runs = []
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
                    seg_rows.append(dict(sample_id=sid, chrom=ch, start_cm=round(s_cm, 1), end_cm=round(e_cm, 1), len_cm=round(lcm, 1)))
        la = np.array(lens_all, dtype=float)
        sum_rows.append(dict(
            sample_id=sid,
            gp_roh_n_ge4=int((la >= 4.0).sum()), gp_roh_sum_ge4_cm=round(float(la[la >= 4.0].sum()), 1),
            gp_roh_n_ge8=int((la >= 8.0).sum()), gp_roh_sum_ge8_cm=round(float(la[la >= 8.0].sum()), 1),
            gp_roh_n_ge12=int((la >= 12.0).sum()), gp_roh_sum_ge12_cm=round(float(la[la >= 12.0].sum()), 1),
            gp_roh_max_cm=round(float(la.max()), 1) if len(la) else 0.0,
        ))
    return sum_rows, seg_rows


def run_haproh_raw(args: argparse.Namespace) -> None:
    import h5py as _h5
    import pandas as _pd
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

    rng = np.random.default_rng(6202026)
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"
    imp_sids = [r["sample_id"] for r in TARGETS if r["impute"]]
    pils = {sid: np.load(str(args.work / "pileups" / f"{sid}.npz")) for sid in imp_sids}

    chrs_l, cms_l, bps_l, refs_l, alts_l = [], [], [], [], []
    gblocks = {sid: [] for sid in imp_sids}
    for ch in AUTOSOMES:
        with _h5.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as hf:
            pos = hf["variants/POS"][:]
            vmap = hf["variants/MAP"][:]
            ref = decode_allele_arr(hf["variants/REF"][:])
            alt = decode_allele_arr(hf["variants/ALT"][:])
        n = len(pos)
        chrs_l.append(np.full(n, ch, dtype=np.int16))
        cms_l.append(vmap.astype(np.float64))
        bps_l.append(pos.astype(np.int32))
        refs_l.append(ref); alts_l.append(alt)
        for sid in imp_sids:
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
    gmat = np.vstack([np.concatenate(gblocks[sid]) for sid in imp_sids])
    nind, nsnp = gmat.shape
    with es_base.with_suffix(".ind").open("w", encoding="utf-8") as f:
        for sid in imp_sids:
            f.write(f"{sid}\tU\tStudy62\n")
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
    for k, sid in enumerate(imp_sids):
        csv_p = roh_dir / f"{sid}_roh_full.csv"
        if not csv_p.exists():
            hapsb_ind(
                iid=sid, chs=range(1, 23), path_targets=str(es_base),
                h5_path1000g=str(haproh_ref / "chr"), meta_path_ref=str(haproh_ref / "meta_df_all.csv"),
                folder_out=str(roh_dir), prefix_out="", e_model="haploid", p_model="Eigenstrat",
                readcounts=False, delete=False, output=False, save=True,
                logfile=False, combine=True, processes=min(args.workers, 4),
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
                segs.append(dict(sample_id=sid, chrom=int(r["ch"]), start_cm=round(float(r["StartM"]) * 100.0, 2),
                                 end_cm=round(float(r["EndM"]) * 100.0, 2), len_cm=round(lcm, 2), n_snps=int(r["length"])))
    write_tsv(args.out / "stage3_raw_haproh_summary.tsv", rows)
    write_tsv(args.out / "stage3_raw_haproh_segments.tsv", segs, ["sample_id", "chrom", "start_cm", "end_cm", "len_cm", "n_snps"])
    log("[hapROH-RAW] Official raw-BAM hapROH complete.")


def main() -> int:
    global h5py, pd, pysam, VCF
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["stage3", "haproh_raw"], default="stage3")
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--ref-root", type=Path, required=True)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--tools-bin", type=Path, required=True)
    ap.add_argument("--sam-dump", type=str, required=True)
    ap.add_argument("--haplogrep3", type=str, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    if args.mode == "haproh_raw":
        run_haproh_raw(args)
        return 0

    import h5py as _h5
    import pandas as _pd
    import pysam as _ps
    from cyvcf2 import VCF as _VCF
    h5py, pd, pysam, VCF = _h5, _pd, _ps, _VCF

    aria2c = str(args.tools_bin / "aria2c")
    samtools = str(args.tools_bin / "samtools")
    bcftools = str(args.tools_bin / "bcftools")
    panel_dir = args.ref_root / "refs" / "1000g_phase3_b37"
    hs37_fa = args.ref_root / "refs" / "hs37d5" / "hs37d5.fa"
    haproh_ref = args.ref_root / "haproh_ref" / "1000g1240khdf5" / "all1240"

    aadr_npz_path = args.work / "aadr_ref.npz"
    ensure_aadr_ref_npz(args.aadr_dir, aadr_npz_path)
    aadr_npz = np.load(str(aadr_npz_path))

    all_runs = [r["run"] for r in TARGETS] + [r["mt_run"] for r in TARGETS if r["mt_run"]]
    log(f"[NCBI] Querying AWS S3 SRA catalog for {len(all_runs)} runs...")
    ncbi_cat = fetch_ncbi_sra_catalog(all_runs)

    dl_dir = args.work / "downloads"
    bam_dir = args.work / "masked_bams"
    pil_dir = args.work / "pileups"
    qc_dir = args.work / "qc"
    mt_dir = args.work / "mt"
    for d in (dl_dir, bam_dir, pil_dir, qc_dir, mt_dir):
        d.mkdir(parents=True, exist_ok=True)

    nuc_contigs = set([str(i) for i in range(1, 23)] + ["X", "Y", "MT"] + [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM", "chrMT"])
    mt_contigs = {"MT", "chrM", "chrMT", "rCRS", "NC_012920.1"}

    prov_rows, qc_rows, mt_rows = [], [], []
    for rec in TARGETS:
        sid = rec["sample_id"]
        ckpt = args.work / "checkpoints" / f"{sid}.npz"
        pil_npz = pil_dir / f"{sid}.npz"
        qc_json = qc_dir / f"{sid}.json"
        mt_json = mt_dir / sid / f"{sid}.mt.json"
        done_all = qc_json.exists() and pil_npz.exists() and mt_json.exists() and (not rec["impute"] or ckpt.exists())

        if done_all:
            prov_rows.append(json.loads((dl_dir / f"{sid}.download.json").read_text()))
            qc_rows.append(json.loads(qc_json.read_text()))
            mt_rows.append(json.loads(mt_json.read_text()))
            log(f"[{sid}] Reusing completed Stage-3 artifacts.")
            continue

        raw_bam = dl_dir / f"{sid}.raw.bam"
        prov = acquire_bam_from_sra_or_ena(
            sid, rec["run"], rec["ena_url"], rec["ena_bytes"], rec["ena_md5"],
            raw_bam, dl_dir, aria2c, args.sam_dump, samtools, ncbi_cat.get(rec["run"]), nuc_contigs, recon_workers=8,
        )
        prov["sample_id"] = sid
        prov["genetic_id"] = rec["genetic_id"]
        prov["role"] = rec["role"]
        prov["study_accession"] = rec["study"]
        prov_rows.append(prov)

        # MT capture BAM (if separate run) or nuclear BAM
        if rec["mt_run"]:
            mt_bam_in = dl_dir / f"{sid}.mt_cap.bam"
            acquire_bam_from_sra_or_ena(
                f"{sid}_mt", rec["mt_run"], rec["mt_url"], rec["mt_bytes"], rec["mt_md5"],
                mt_bam_in, dl_dir, aria2c, args.sam_dump, samtools, ncbi_cat.get(rec["mt_run"]), mt_contigs, recon_workers=2,
            )
            mt_res = call_mt_haplogrep3(sid, mt_bam_in, mt_dir, samtools, bcftools, args.haplogrep3, hs37_fa)
            mt_bam_in.unlink(missing_ok=True)
            mt_bam_in.with_name(mt_bam_in.name + ".bai").unlink(missing_ok=True)
        else:
            mt_res = call_mt_haplogrep3(sid, raw_bam, mt_dir, samtools, bcftools, args.haplogrep3, hs37_fa)
        mt_rows.append(mt_res)

        masked_bam = bam_dir / f"{sid}.masked.bam"
        bam_qc = audit_and_mask_bam(sid, rec["non_udg"], raw_bam, masked_bam, hs37_fa, panel_dir, samtools)
        raw_bam.unlink(missing_ok=True)
        raw_bam.with_name(raw_bam.name + ".bai").unlink(missing_ok=True)

        extract_raw_pileups(sid, masked_bam, haproh_ref, panel_dir, pil_npz, args.workers)
        if rec["impute"]:
            imp_qc = impute_one_genome(sid, bam_qc["inferred_sex"], masked_bam, args.work, args.glimpse_bin, panel_dir, haproh_ref, bcftools, args.workers)
        else:
            imp_qc = dict(glimpse_binary="unimputed_raw_only", n_1240k_snps=0, chr3_gp99_frac=0.0, aut_gp99_frac=0.0, aut_gp90_frac=0.0, passes_ancibd_chr3_70pct=False, glimpse2_min=0.0)
        masked_bam.unlink(missing_ok=True)
        masked_bam.with_name(masked_bam.name + ".bai").unlink(missing_ok=True)

        conc = check_aadr_concordance(sid, aadr_npz, pil_npz, ckpt if rec["impute"] else None, haproh_ref)
        full_qc = {**bam_qc, **imp_qc, **conc}
        qc_json.write_text(json.dumps(full_qc, indent=2))
        qc_rows.append(full_qc)

    write_tsv(args.out / "stage3_provenance.tsv", prov_rows)
    write_tsv(args.out / "stage3_bam_imputation_qc.tsv", qc_rows)
    write_tsv(args.out / "stage3_mt_haplogrep3.tsv", mt_rows)

    # Joint ancIBD across all 6 imputed genomes (15 pairs = 6 focal + 9 negative controls)
    imp_sids = [r["sample_id"] for r in TARGETS if r["impute"]]
    sex_map = {r["sample_id"]: r["sex"] for r in TARGETS}
    h5_dir = build_joint_h5(imp_sids, args.work, haproh_ref, panel_dir)

    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy
    all_pairs = [(imp_sids[i], imp_sids[j]) for i in range(len(imp_sids)) for j in range(i + 1, len(imp_sids))]
    log(f"[ancIBD] Running official ancIBD v0.8 (min_cm=4.0, IBD2=True) across all {len(all_pairs)} pairs...")
    anc_by_pair: dict[tuple[str, str], list[dict]] = {tuple(sorted(p)): [] for p in all_pairs}
    for ch in AUTOSOMES:
        df = hapBLOCK_chroms(
            folder_in=str(h5_dir / "ch"), iids=imp_sids, run_iids=all_pairs, ch=ch,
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

    # ancIBD_chrX across all 15 pairs!
    chrx_ge8 = {}
    for a, b in all_pairs:
        pk = tuple(sorted((a, b)))
        pl = (1 if sex_map[a] == "M" else 2, 1 if sex_map[b] == "M" else 2)
        try:
            dfx = hapBLOCK_chroms_mixedPloidy(
                folder_in=str(h5_dir / "ch"), iids=imp_sids, ploidy=pl, run_iids=[(a, b)],
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=4.0,
            )
        except Exception as exc:
            log(f"  [chrX {a}x{b}] fallback ({exc})")
            dfx = hapBLOCK_chroms(
                folder_in=str(h5_dir / "ch"), iids=imp_sids, run_iids=[(a, b)],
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

    pils = {r["sample_id"]: np.load(str(pil_dir / f"{r['sample_id']}.npz")) for r in TARGETS}
    focal_set = {"OST001", "OST002", "OST003", "TGM009"}

    all_tracts, pair_summary, ped_rows = [], [], []
    for a, b in all_pairs:
        pk = tuple(sorted((a, b)))
        plbl = f"{pk[0]} x {pk[1]}"
        is_focal = (pk[0] in focal_set and pk[1] in focal_set)
        tlist = anc_by_pair[pk]
        # Density-filtered (>= 220 SNPs/cM) autosomal tracts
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

        uhmm_sum = dict(uhmm_total_ibd_ge8_cm=0.0, uhmm_total_ibd_ge12_cm=0.0, uhmm_n_tracts_ge8=0, uhmm_max_tract_cm=0.0, uhmm_total_llr=0.0)
        if is_focal:
            utr, uhmm_sum = run_unphased_gp_cotterman_pair(h5_dir, imp_sids.index(pk[0]), imp_sids.index(pk[1]), plbl)
            all_tracts.extend(tlist + utr)
            ped = simulate_degree_posterior(plbl, s8, s12, n12, max_cm)
            ped_rows.extend(ped)
            best_deg = max(ped, key=lambda x: x["posterior"])
            best_deg_str = f"{best_deg['degree']}({best_deg['posterior']:.3f})"
        else:
            all_tracts.extend(tlist)
            best_deg_str = "negctrl"

        pair_summary.append(dict(
            pair=plbl, category="focal" if is_focal else "negctrl",
            ancibd_sum4_cm=round(s4, 2), ancibd_sum8_cm=round(s8, 2), ancibd_sum12_cm=round(s12, 2),
            ancibd_sum16_cm=round(s16, 2), ancibd_sum20_cm=round(s20, 2), ancibd_ibd2_ge8_cm=round(ibd2_8, 2),
            ancibd_n_ge8=n8, ancibd_n_ge12=n12, ancibd_n_chr_ge8=nchr8, ancibd_max_cm=round(max_cm, 2),
            ancibd_chrX_ge8_cm=chrx_ge8[pk],
            uhmm_ge8_cm=uhmm_sum["uhmm_total_ibd_ge8_cm"], uhmm_ge12_cm=uhmm_sum["uhmm_total_ibd_ge12_cm"],
            uhmm_n_ge8=uhmm_sum["uhmm_n_tracts_ge8"], uhmm_max_cm=uhmm_sum["uhmm_max_tract_cm"],
            uhmm_llr=uhmm_sum["uhmm_total_llr"],
            best_degree_posterior=best_deg_str,
        ))

    write_tsv(args.out / "stage3_pair_summary.tsv", pair_summary)
    write_tsv(args.out / "stage3_ibd_tracts.tsv", all_tracts)
    write_tsv(args.out / "stage3_pedigree_posterior.tsv", ped_rows)

    log("[PHASED-ANC & RAW-BAM] Auditing phased haplotypes, WHG-vs-EEF ancestry, 3-way overlaps, and raw-BAM IBS0...")
    tract_aud, raw_aud = audit_phased_tracts_ancestry_and_raw_bam(imp_sids, anc_by_pair, h5_dir, pils, aadr_npz, haproh_ref)
    write_tsv(args.out / "stage3_phased_tract_ancestry.tsv", tract_aud)
    write_tsv(args.out / "stage3_raw_bam_verification.tsv", raw_aud)

    log("[CHRX-RAW] Auditing hemizygous male chrX sharing across all 6 males...")
    male_sids = [r["sample_id"] for r in TARGETS if r["sex"] == "M"]
    chrx_raw = audit_hemizygous_chrx_raw(male_sids, pils, panel_dir)
    write_tsv(args.out / "stage3_chrx_raw_hemizygous.tsv", chrx_raw)

    log("[TGM008-RAW] Comparing low-coverage TGM008 directly against GP>=0.99 calls of all 6 imputed genomes...")
    tgm8_rows = audit_tgm008_raw_vs_phased(imp_sids, pils, h5_dir, haproh_ref)
    write_tsv(args.out / "stage3_tgm008_raw_audit.tsv", tgm8_rows)

    log("[GP-ROH] Computing diploid GP-ROH across all 6 imputed genomes...")
    gproh_sum, gproh_seg = compute_diploid_gp_roh(imp_sids, h5_dir)
    write_tsv(args.out / "stage3_gp_roh_summary.tsv", gproh_sum)
    write_tsv(args.out / "stage3_gp_roh_segments.tsv", gproh_seg, ["sample_id", "chrom", "start_cm", "end_cm", "len_cm"])

    log("Study 62 Module B (stage3) COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
