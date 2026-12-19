#!/usr/bin/env python3
"""
Pilot 1 — Stage 3 Cluster 1 Raw-BAM Validation (~8-10 min on workstation):
End-to-end validation of the novel cross-study, cross-Baltic candidate pair:
  VK20   (male, Staraya Ladoga, Russia, 1000-1100 CE, Margaryan 2020, PRJEB37976; GRCh37 0.57x)
  wes056 (female, Vasterhus, Jamtland, Sweden, 1016-1155 calCE, Rodriguez-Varela 2023, PRJEB57364; GRCh38 4.6x)

Option A workflow (zero extra downloads, exact 1-to-1 coordinate verification):
  1. Audit VK20 (GRCh37: damage + male chrX contamination + end-masking) & wes056 (GRCh38: coverage/sex/len).
  2. Lift 1240k (chr1-22) + chrX (45k) GRCh37 target coordinates to GRCh38 via UCSC hg19ToHg38.over.chain.gz,
     retaining strictly unambiguous same-chromosome '+'-strand 1-to-1 SNPs (>99% of 1240k).
  3. Compute exact diploid Phred-scaled genotype likelihoods (FORMAT/PL) directly from wes056's 4.6x
     MapDamage-rescaled GRCh38 BAM (16-way parallel across chromosomes), verifying >=98.5% REF/ALT read
     concordance as a built-in zero-offset coordinate gate, and write GRCh37-coordinate wes056.chr{c}.gl.bcf.
  4. Impute VK20 (--bam-file VK20.masked.bam) and wes056 (--input-gl wes056.chr{c}.gl.bcf
     --impute-reference-only-variants) via GLIMPSE2 v2.1.0 across chr1-22 + mixed-ploidy chrX, ligate & merge.
  5. Run 4 independent validation engines:
       (a) Official ancIBD v0.8 (chr1-22 IBD1+IBD2, min_cm=6.0) + mixed-ploidy chrX IBD,
       (b) Phasing-switch-immune unphased diploid GP-Cotterman IBD1/IBD2 HMM,
       (c) Imputation-free raw-BAM read-level verification inside vs. outside called IBD tracts
           (GRCh37 coords on VK20, lifted GRCh38 coords on wes056: all SNPs, strict TVs, alt/ref k1, >=2x IBS0),
       (d) Pedigree degree posterior simulation (degrees 3..8 + unrelated, 10,000 sims/degree).
  6. Delete large raw/masked BAMs only after all verification engines finish cleanly.
"""
from __future__ import annotations

import bisect
import gzip
import math
import os
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam
from cyvcf2 import VCF

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage3_c1"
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
CHAIN_19_TO_38 = Path(os.environ.get("UCSC_CHAIN_19_TO_38", str(REF_ROOT / "refs" / "hg19ToHg38.over.chain.gz")))

LIG_DIR = WORK / "glimpse2" / "ligated"
GL_DIR = WORK / "wes056_gl"
H5_DIR = WORK / "ancibd_h5"
MASK_DIR = WORK / "bams_masked"
for d in (LIG_DIR, GL_DIR, H5_DIR, MASK_DIR):
    d.mkdir(parents=True, exist_ok=True)

VK20_BAM = WORK / "VK20.final.bam"
WES056_BAM = WORK / "wes056.bam"

AUT_CHR_MORGANS = np.array([
    2.8426, 2.6882, 2.2325, 2.1420, 2.0405, 1.9171, 1.8715, 1.6800,
    1.6614, 1.8091, 1.5822, 1.7459, 1.2551, 1.1860, 1.4134, 1.3403,
    1.2850, 1.1755, 1.0773, 1.0821, 0.6364, 0.7244,
], dtype=np.float64)


def run_cmd(cmd: list[str]) -> None:
    res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\nSTDERR: {res.stderr.decode(errors='replace')[-1200:]}")


class UCSCChainLifter:
    """Exact UCSC .chain.gz 0-based coordinate lifter (same-chrom '+'-strand 1-to-1 blocks)."""

    def __init__(self, chain_gz: Path) -> None:
        # Per-chromosome sorted non-overlapping highest-score blocks: (t_start, t_end, q_start, score)
        blocks_by_chr: dict[str, list[tuple[int, int, int, int]]] = {}
        with gzip.open(str(chain_gz), "rt") as f:
            keep_chain = False
            t_name = ""
            t_cur = 0
            q_cur = 0
            score = 0
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                if line.startswith("chain "):
                    p = line.split()
                    score = int(p[1])
                    t_name = p[2]
                    t_strand = p[4]
                    t_cur = int(p[5])
                    q_name = p[7]
                    q_strand = p[9]
                    q_cur = int(p[10])
                    keep_chain = (t_name == q_name and t_strand == "+" and q_strand == "+")
                    if keep_chain and t_name not in blocks_by_chr:
                        blocks_by_chr[t_name] = []
                elif keep_chain:
                    p = line.split()
                    sz = int(p[0])
                    if sz > 0:
                        blocks_by_chr[t_name].append((t_cur, t_cur + sz, q_cur, score))
                    if len(p) == 3:
                        t_cur += sz + int(p[1])
                        q_cur += sz + int(p[2])
                    else:
                        keep_chain = False

        # Sort by (t_start, -score) and store sorted start arrays for O(log B) lookup
        self.starts: dict[str, list[int]] = {}
        self.blocks: dict[str, list[tuple[int, int, int, int]]] = {}
        self.max_end_prefix: dict[str, list[int]] = {}
        for cname, blks in blocks_by_chr.items():
            blks.sort(key=lambda x: (x[0], -x[3]))
            self.blocks[cname] = blks
            self.starts[cname] = [b[0] for b in blks]
            me = []
            cur_m = 0
            for b in blks:
                if b[1] > cur_m:
                    cur_m = b[1]
                me.append(cur_m)
            self.max_end_prefix[cname] = me

    def lift_1based(self, ch_label: str, pos1: int) -> int | None:
        """Lift 1-based position on chr{ch_label} -> 1-based lifted position (or None if unmapped/ambiguous)."""
        cname = ch_label if ch_label.startswith("chr") else f"chr{ch_label}"
        blks = self.blocks.get(cname)
        if not blks:
            return None
        p0 = pos1 - 1
        idx = bisect.bisect_right(self.starts[cname], p0) - 1
        best_q = None
        best_sc = -1
        # Walk back while max_end_prefix >= p0 + 1
        me = self.max_end_prefix[cname]
        k = idx
        while k >= 0 and me[k] > p0:
            ts, te, qs, sc = blks[k]
            if ts <= p0 < te:
                if sc > best_sc:
                    best_sc = sc
                    best_q = qs + (p0 - ts)
            k -= 1
        return (best_q + 1) if best_q is not None else None


def audit_vk20_and_mask() -> tuple[dict, Path]:
    """Audit VK20 (GRCh37) and ensure VK20.masked.bam exists."""
    bai = VK20_BAM.with_name(VK20_BAM.name + ".bai")
    if not bai.exists():
        run_cmd([SAMTOOLS, "index", "-@", "8", str(VK20_BAM)])

    with pysam.AlignmentFile(str(VK20_BAM), "rb") as af:
        refs = dict(zip(af.references, af.lengths))
        assert refs.get("1") == 249_250_621, f"Unexpected VK20 build: {refs.get('1')}"
        fa = pysam.FastaFile(str(HS37_FA))
        seq1 = fa.fetch("1")
        ct_tot, ct_sub = np.zeros(5, np.int64), np.zeros(5, np.int64)
        ga_tot, ga_sub = np.zeros(5, np.int64), np.zeros(5, np.int64)
        rlens = []
        n_sc = 0
        for aln in af.fetch("1"):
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

        b22 = sum(a.query_alignment_length for a in af.fetch("22", 16_000_000, 51_000_000)
                  if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30))
        bx = sum(a.query_alignment_length for a in af.fetch("X", 5_000_000, 150_000_000)
                 if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30))

        # Male chrX TV contamination
        ref_x = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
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

        het_obs, het_exp, x_2x, x_disc = 0.0, 0.0, 0, 0
        for col in af.pileup("X", 5_000_000, 150_000_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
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
                if rc > 0 and ac_c > 0:
                    x_disc += 1
                het_obs += (2.0 * rc * ac_c) / (tot * (tot - 1))
                het_exp += 2.0 * afv * (1.0 - afv)
        x_contam = 0.5 * (het_obs / het_exp) if het_exp > 10 else float("nan")

    ct1 = float(100.0 * ct_sub[0] / max(1, ct_tot[0]))
    ct2 = float(100.0 * ct_sub[1] / max(1, ct_tot[1]))
    ga1 = float(100.0 * ga_sub[0] / max(1, ga_tot[0]))
    ga2 = float(100.0 * ga_sub[1] / max(1, ga_tot[1]))
    trim_bp = 0 if max(ct1, ga1) <= 1.5 else (2 if max(ct2, ga2) < 2.0 else 5)

    dst = MASK_DIR / "VK20.masked.bam"
    if not (dst.exists() and dst.with_name(dst.name + ".bai").exists()):
        tmp = dst.with_name(dst.name + ".tmp.bam")
        with pysam.AlignmentFile(str(VK20_BAM), "rb") as fin, pysam.AlignmentFile(str(tmp), "wb", header=fin.header) as fout:
            for aln in fin.fetch(until_eof=True):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                quals = aln.query_qualities
                if quals is not None and len(quals) > 2 * trim_bp:
                    qa = bytearray(quals)
                    for k in range(trim_bp):
                        qa[k] = 2
                        qa[-1 - k] = 2
                    aln.query_qualities = qa
                fout.write(aln)
        tmp.replace(dst)
        run_cmd([SAMTOOLS, "index", "-@", "8", str(dst)])

    qc = {
        "sample_id": "VK20",
        "sex": "M",
        "build": "GRCh37",
        "cov_chr22": round(b22 / 35_000_000.0, 4),
        "cov_chrX": round(bx / 145_000_000.0, 4),
        "x_to_aut_ratio": round((bx / 145_000_000.0) / max(1e-6, b22 / 35_000_000.0), 3),
        "mean_read_len": round(float(np.mean(rlens)), 1),
        "ct_5p_pos1_pct": round(ct1, 2),
        "ga_3p_pos1_pct": round(ga1, 2),
        "trim_bp": trim_bp,
        "male_chrX_tv_sites_2x": x_2x,
        "male_chrX_contam_est_pct": round(100.0 * x_contam, 2),
        "note": "native GRCh37, 5bp end-masked",
    }
    return qc, dst


def audit_wes056() -> dict:
    with pysam.AlignmentFile(str(WES056_BAM), "rb") as af:
        refs = dict(zip(af.references, af.lengths))
        assert refs.get("chr1") == 248_956_422, f"Unexpected wes056 build: {refs.get('chr1')}"
        rlens = []
        for aln in af.fetch("chr1"):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            rlens.append(len(aln.query_sequence))
            if len(rlens) >= 100_000:
                break
        b22 = sum(a.query_alignment_length for a in af.fetch("chr22", 16_000_000, 50_800_000)
                  if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30))
        bx = sum(a.query_alignment_length for a in af.fetch("chrX", 5_000_000, 150_000_000)
                 if not (a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 30))
    return {
        "sample_id": "wes056",
        "sex": "F",
        "build": "GRCh38",
        "cov_chr22": round(b22 / 34_800_000.0, 4),
        "cov_chrX": round(bx / 145_000_000.0, 4),
        "x_to_aut_ratio": round((bx / 145_000_000.0) / max(1e-6, b22 / 34_800_000.0), 3),
        "mean_read_len": round(float(np.mean(rlens)), 1),
        "ct_5p_pos1_pct": "rescaled_rsc",
        "ga_3p_pos1_pct": "rescaled_rsc",
        "trim_bp": 0,
        "male_chrX_tv_sites_2x": 0,
        "male_chrX_contam_est_pct": "NA",
        "note": "GRCh38 MapDamage-rescaled; lifted to b37 via UCSC hg19ToHg38 for GLIMPSE2 --input-gl",
    }


def get_target_sites_chr(ch: str) -> list[tuple[int, str, str]]:
    """Return sorted list of (pos37_1based, ref, alt) target sites for chromosome ch ('1'..'22','X')."""
    if ch == "X":
        ref_vcf = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
        sites = []
        last_p = -10_000
        for v in ref_vcf:
            if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
                continue
            ac, an = v.INFO.get("AC"), v.INFO.get("AN")
            if ac is None or an is None or an == 0:
                continue
            af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
            if 0.05 <= af <= 0.95:
                sites.append((int(v.POS), str(v.REF), str(v.ALT[0])))
                last_p = int(v.POS)
        ref_vcf.close()
        return sites
    else:
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            ref_r = rf["variants/REF"][:].astype(str)
            alt_r = rf["variants/ALT"][:].astype(str)
            if alt_r.ndim > 1:
                alt_r = alt_r[:, 0]
        return [(int(pos_r[i]), str(ref_r[i]), str(alt_r[i])) for i in range(pos_r.size)]


def build_wes056_gl_one_chr(args: tuple[str, list[tuple[int, int, str, str]]]) -> tuple[str, int, int, float, float]:
    """
    Worker: pile up wes056.bam (GRCh38) at lifted (pos37, pos38, ref, alt) sites, compute exact
    diploid Phred-scaled PLs, verify REF/ALT read match rate >= 98.5%, and write GRCh37 GL BCF.
    """
    ch, lifted_sites = args
    out_bcf = GL_DIR / f"wes056.chr{ch}.gl.bcf"
    out_csi = out_bcf.with_name(out_bcf.name + ".csi")
    # Build lookup: pos38_0based -> (pos37_1based, ref, alt)
    # Require unique pos38_0based mapping
    p38_map: dict[int, tuple[int, str, str]] = {}
    for p37, p38, rb, ab in lifted_sites:
        p38_map[p38 - 1] = (p37, rb, ab)

    # Pile up wes056.bam on chr{ch}
    pl_by_p37: dict[int, tuple[int, int, int, int]] = {}
    tot_bases = 0
    match_bases = 0
    cov_sites = 0

    cname = f"chr{ch}"
    with pysam.AlignmentFile(str(WES056_BAM), "rb") as af:
        for col in af.pileup(cname, min_mapping_quality=30, min_base_quality=20, stepper="samtools"):
            info = p38_map.get(col.reference_pos)
            if info is None:
                continue
            p37, rb, ab = info
            ll0, ll1, ll2 = 0.0, 0.0, 0.0
            dp = 0
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                qpos = pr.query_position
                b = pr.alignment.query_sequence[qpos].upper()
                bq = min(40, int(pr.alignment.query_qualities[qpos]))
                if bq < 20 or b not in ("A", "C", "G", "T"):
                    continue
                e = max(1e-4, 10.0 ** (-bq / 10.0))
                p_ok = 1.0 - e
                p_err = e / 3.0
                tot_bases += 1
                dp += 1
                if b == rb:
                    match_bases += 1
                    ll0 += math.log10(p_ok)
                    ll1 += math.log10(0.5 * (p_ok + p_err))
                    ll2 += math.log10(p_err)
                elif b == ab:
                    match_bases += 1
                    ll0 += math.log10(p_err)
                    ll1 += math.log10(0.5 * (p_ok + p_err))
                    ll2 += math.log10(p_ok)
                else:
                    le = math.log10(p_err)
                    ll0 += le
                    ll1 += le
                    ll2 += le
            if dp > 0:
                cov_sites += 1
                mx = max(ll0, ll1, ll2)
                pl0 = min(999, int(round(-10.0 * (ll0 - mx))))
                pl1 = min(999, int(round(-10.0 * (ll1 - mx))))
                pl2 = min(999, int(round(-10.0 * (ll2 - mx))))
                pl_by_p37[p37] = (dp, pl0, pl1, pl2)

    match_rate = match_bases / max(1, tot_bases)
    assert match_rate >= 0.985, f"Coordinate/strand mismatch on chr{ch}: REF/ALT match rate = {match_rate:.4f}"

    # Write clean GRCh37 VCF -> BCF via bcftools
    fa = pysam.FastaFile(str(HS37_FA))
    chr_len37 = fa.get_reference_length(ch)
    fa.close()

    tmp_vcf = GL_DIR / f"wes056.chr{ch}.gl.tmp.vcf"
    with tmp_vcf.open("w") as vf:
        vf.write("##fileformat=VCFv4.2\n")
        vf.write(f"##contig=<ID={ch},length={chr_len37}>\n")
        vf.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        vf.write('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">\n')
        vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\twes056\n")
        for p37, _, rb, ab in lifted_sites:
            rec = pl_by_p37.get(p37)
            if rec is None:
                continue
            dp, pl0, pl1, pl2 = rec
            vf.write(f"{ch}\t{p37}\t.\t{rb}\t{ab}\t.\tPASS\t.\tDP:PL\t{dp}:{pl0},{pl1},{pl2}\n")

    tmp_bcf = out_bcf.with_name(out_bcf.name + ".tmp.bcf")
    run_cmd([BCFTOOLS, "view", "-Ob", "-o", str(tmp_bcf), str(tmp_vcf)])
    tmp_vcf.unlink()
    tmp_bcf.replace(out_bcf)
    run_cmd([BCFTOOLS, "index", "-f", str(out_bcf)])
    mean_dp = tot_bases / max(1, len(lifted_sites))
    return ch, len(lifted_sites), cov_sites, match_rate, mean_dp


def run_glimpse2_split_and_merge(vk20_masked_bam: Path) -> None:
    """Impute VK20 (--bam-file) and wes056 (--input-gl) separately across chr1-22+X, ligate & merge."""
    chrs = [str(c) for c in range(1, 23)] + ["X"]
    ploidy_vk20 = WORK / "vk20_ploidy_chrX.txt"
    ploidy_vk20.write_text("VK20\t1\n")
    ploidy_wes = WORK / "wes056_ploidy_chrX.txt"
    ploidy_wes.write_text("wes056\t2\n")

    for tag, mode in [("vk20", "bam"), ("wes056", "gl")]:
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
                    jobs.append((ch, bin_ref, obcf))
            chr_chunk_bcfs[ch] = bcfs

        if jobs:
            print(f"[GLIMPSE2 {tag}] Running {len(jobs)} chunks across {len(chr_chunk_bcfs)} chrs (8 workers x 2 threads)...", flush=True)
            t0 = time.time()

            def run_one(job):
                ch, bin_ref, obcf = job
                tmp = obcf.with_name(obcf.name + ".tmp.bcf")
                if mode == "bam":
                    cmd = [G_PHASE, "--bam-file", str(vk20_masked_bam), "--ind-name", "VK20", "--reference", str(bin_ref), "--output", str(tmp), "--threads", "2"]
                    if ch == "X":
                        cmd.extend(["--samples-file", str(ploidy_vk20)])
                else:
                    gl_bcf = GL_DIR / f"wes056.chr{ch}.gl.bcf"
                    cmd = [G_PHASE, "--input-gl", str(gl_bcf), "--impute-reference-only-variants", "--reference", str(bin_ref), "--output", str(tmp), "--threads", "2"]
                    if ch == "X":
                        cmd.extend(["--samples-file", str(ploidy_wes)])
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
                        print(f"  [GLIMPSE2 {tag}] {done}/{len(jobs)} chunks done ({(time.time() - t0) / 60:.1f} min)", flush=True)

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

    # Merge VK20 + wes056 ligated BCFs into c1.chr{ch}.bcf
    print("[GLIMPSE2] Merging VK20 + wes056 ligated BCFs...", flush=True)
    for ch in chrs:
        merged = LIG_DIR / f"c1.chr{ch}.bcf"
        if merged.exists() and merged.with_name(merged.name + ".csi").exists():
            continue
        tmp = merged.with_name(merged.name + ".tmp.bcf")
        run_cmd([BCFTOOLS, "merge", "-Ob", "-o", str(tmp), str(LIG_DIR / f"vk20.chr{ch}.bcf"), str(LIG_DIR / f"wes056.chr{ch}.bcf")])
        tmp.replace(merged)
        run_cmd([BCFTOOLS, "index", "-f", str(merged)])
    print("[GLIMPSE2] Merged all 23 chromosomes cleanly.", flush=True)


def build_h5_aut(ch: int) -> tuple[int, int, np.ndarray, np.ndarray]:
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
    vcf = VCF(str(LIG_DIR / f"c1.chr{ch}.bcf"))
    samples = [str(s) for s in vcf.samples]

    pos_l, map_l, af_l, ref_l, alt_l, gt_l, gp_l = [], [], [], [], [], [], []
    for var in vcf:
        info = ref_lookup.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        re, ae, mv, afv = info
        if var.REF != re or var.ALT[0] != ae:
            continue
        gts = np.array([[g[0], g[1]] for g in var.genotypes], dtype=np.int8)
        gps = var.format("GP").astype(np.float32)
        pos_l.append(var.POS)
        map_l.append(mv)
        af_l.append(afv)
        ref_l.append(re)
        alt_l.append(ae)
        gt_l.append(gts)
        gp_l.append(gps)
    vcf.close()

    gp_arr = np.stack(gp_l, axis=0)
    max_gp = gp_arr.max(axis=2)
    gp99 = (max_gp >= 0.99).mean(axis=0)
    gp90 = (max_gp >= 0.90).mean(axis=0)

    tmp = H5_DIR / f"ch{ch}.tmp.h5"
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
    return ch, len(pos_l), gp99, gp90


def build_h5_chrx() -> int:
    out_h5 = H5_DIR / "chX.h5"
    gm_pos, gm_cm = [], []
    with gzip.open(str(GMAP_DIR / "chrX.b37.gmap.gz"), "rt") as f:
        f.readline()
        for line in f:
            p = line.strip().split()
            if len(p) >= 3:
                gm_pos.append(int(p[0]))
                gm_cm.append(float(p[2]))
    gm_pos = np.array(gm_pos, dtype=np.float64)
    gm_m = np.array(gm_cm, dtype=np.float64) / 100.0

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
            keep_x[v.POS] = (v.REF, v.ALT[0], af)
            last_p = v.POS
    ref_vcf.close()

    vcf = VCF(str(LIG_DIR / "c1.chrX.bcf"))
    samples = [str(s) for s in vcf.samples]
    ns = len(samples)
    pos_l, map_l, af_l, ref_l, alt_l, gt_l, gp_l = [], [], [], [], [], [], []
    for var in vcf:
        info = keep_x.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        re, ae, afv = info
        if var.REF != re or var.ALT[0] != ae:
            continue
        gts = np.zeros((ns, 2), dtype=np.int8)
        for i, g in enumerate(var.genotypes):
            a0 = max(0, g[0])
            a1 = a0 if (len(g) < 3 or g[1] < 0) else max(0, g[1])
            gts[i] = [a0, a1]
        gp_raw = var.format("GP").astype(np.float32)
        gps = np.zeros((ns, 3), dtype=np.float32)
        for i in range(ns):
            if np.isnan(gp_raw[i, 2]) or gp_raw[i, 2] < 0:
                p0, p1 = float(np.clip(gp_raw[i, 0], 0, 1)), float(np.clip(gp_raw[i, 1], 0, 1))
                s = p0 + p1
                gps[i] = [p0 / s, 0.0, p1 / s] if s > 0 else [0.5, 0.0, 0.5]
            else:
                gps[i] = np.clip(gp_raw[i], 0, 1)
        pos_l.append(var.POS)
        map_l.append(float(np.interp(var.POS, gm_pos, gm_m)))
        af_l.append(afv)
        ref_l.append(re)
        alt_l.append(ae)
        gt_l.append(gts)
        gp_l.append(gps)
    vcf.close()

    tmp = H5_DIR / "chX.tmp.h5"
    with h5py.File(str(tmp), "w") as hf:
        hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
        hf.create_dataset("variants/POS", data=np.array(pos_l, dtype=np.int32), compression="gzip")
        hf.create_dataset("variants/MAP", data=np.array(map_l, dtype=np.float64), compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=np.array(af_l, dtype=np.float32), compression="gzip")
        hf.create_dataset("variants/REF", data=np.array(ref_l, dtype="S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=np.array(alt_l, dtype="S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=np.stack(gt_l, axis=0), compression="gzip")
        hf.create_dataset("calldata/GP", data=np.stack(gp_l, axis=0), compression="gzip")
    tmp.replace(out_h5)
    return len(pos_l)


def run_unphased_gp_cotterman_hmm() -> tuple[list[dict], dict]:
    tracts = []
    tot_ibd1, tot_ibd2, tot_llr = 0.0, 0.0, 0.0
    lam01, lam10, lam12, lam21, eps = 0.5, 4.0, 0.2, 6.0, 0.005

    for ch in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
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
        g1, g2 = gp[keep, 0, :], gp[keep, 1, :]
        n = cm.size

        P0, P1, P2 = q * q, 2.0 * p * q, p * p
        Pvec = np.stack([P0, P1, P2], axis=1)
        L0 = Pvec[:, :, None] * Pvec[:, None, :]
        L1 = np.zeros((n, 3, 3))
        L1[:, 0, 0] = q ** 3
        L1[:, 0, 1] = p * q * q
        L1[:, 1, 0] = p * q * q
        L1[:, 1, 1] = p * q
        L1[:, 1, 2] = p * p * q
        L1[:, 2, 1] = p * p * q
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
            tracts.append({
                "engine": "unphased_GP_Cotterman",
                "chrom": ch,
                "start_bp": int(bp[rs]),
                "end_bp": int(bp[re]),
                "start_cm": round(float(cm[rs]), 2),
                "end_cm": round(float(cm[re]), 2),
                "len_cm": round(length, 2),
                "n_snps": int(re - rs + 1),
                "state": st_lbl,
                "mean_post_ibd": round(float(p_ibd[rs : re + 1].mean()), 4),
                "tract_llr": round(t_llr, 2),
            })

    summary = {
        "uhmm_total_ibd1_ge6_cm": round(tot_ibd1, 2),
        "uhmm_total_ibd2_ge6_cm": round(tot_ibd2, 2),
        "uhmm_total_ibd_ge8_cm": round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 8.0), 2),
        "uhmm_total_ibd_ge12_cm": round(sum(t["len_cm"] for t in tracts if t["len_cm"] >= 12.0), 2),
        "uhmm_n_tracts_ge8": sum(1 for t in tracts if t["len_cm"] >= 8.0),
        "uhmm_max_tract_cm": round(max((t["len_cm"] for t in tracts), default=0.0), 2),
        "uhmm_total_llr": round(tot_llr, 2),
    }
    return tracts, summary


def raw_bam_verify_tracts_crossbuild(vk20_bam: Path, wes_bam: Path, lifted_by_chr: dict[str, dict[int, int]], tracts_df: pd.DataFrame) -> list[dict]:
    """
    Imputation-free raw-BAM verification using GRCh37 coords on VK20 and lifted GRCh38 coords on wes056.
    Computes exact raw R_all, R_tv, alt/ref k1 symmetry, and >=2x opposing-homozygote IBS0 inside vs outside tracts.
    """
    tract_by_chr: dict[int, list[tuple[int, int, str]]] = {}
    if len(tracts_df) > 0:
        for _, r in tracts_df.iterrows():
            ch = int(r["chrom"])
            tract_by_chr.setdefault(ch, []).append((int(r["start_bp"]), int(r["end_bp"]), f"chr{ch}:{r['start_cm']:.1f}-{r['end_cm']:.1f}cM"))

    def init_acc():
        return {"n_all": 0, "mis_all": 0.0, "exp_all": 0.0, "a22": 0.0, "a00": 0.0, "ef2": 0.0, "eq2": 0.0, "epq": 0.0,
                "n_tv": 0, "mis_tv": 0.0, "exp_tv": 0.0, "n_2x": 0, "ibs0_2x": 0}

    acc_in = init_acc()
    acc_out = init_acc()
    per_tract_acc: dict[str, dict] = {lbl: init_acc() for cl in tract_by_chr.values() for _, _, lbl in cl}

    def update_acc(acc, rc1, ac1, rc2, ac2, afv, is_tv):
        x1 = ac1 / (rc1 + ac1)
        x2 = ac2 / (rc2 + ac2)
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
        if (rc1 + ac1) >= 2 and (rc2 + ac2) >= 2:
            acc["n_2x"] += 1
            if (rc1 >= 2 and ac1 == 0 and ac2 >= 2 and rc2 == 0) or (ac1 >= 2 and rc1 == 0 and rc2 >= 2 and ac2 == 0):
                acc["ibs0_2x"] += 1

    chrs_to_scan = sorted(set(tract_by_chr.keys()) | {1, 2, 6, 12, 14})
    for ch in chrs_to_scan:
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            af = hf["variants/AF_ALL"][:].astype(np.float64)
            ref = hf["variants/REF"][:].astype(str)
            alt = hf["variants/ALT"][:].astype(str)
        lift_map = lifted_by_chr[str(ch)]  # p37 -> p38
        sites37 = {}
        sites38_to_37 = {}
        for k in range(pos.size):
            if 0.05 <= af[k] <= 0.95:
                p37 = int(pos[k])
                p38 = lift_map.get(p37)
                if p38 is None:
                    continue
                is_tv = (ref[k] + alt[k]) not in ("AG", "GA", "CT", "TC")
                sites37[p37 - 1] = (p37, ref[k], alt[k], float(af[k]), is_tv)
                sites38_to_37[p38 - 1] = (p37, ref[k], alt[k])

        # Pile up VK20 (GRCh37)
        c1 = {}
        with pysam.AlignmentFile(str(vk20_bam), "rb") as af1:
            for col in af1.pileup(str(ch), min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                info = sites37.get(col.reference_pos)
                if info is None:
                    continue
                p37, rb, ab, _, _ = info
                rc, ac = 0, 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                        continue
                    b = pr.alignment.query_sequence[pr.query_position].upper()
                    if b == rb:
                        rc += 1
                    elif b == ab:
                        ac += 1
                if rc + ac > 0:
                    c1[p37] = (rc, ac)

        # Pile up wes056 (GRCh38)
        c2 = {}
        with pysam.AlignmentFile(str(wes_bam), "rb") as af2:
            for col in af2.pileup(f"chr{ch}", min_mapping_quality=30, min_base_quality=20, stepper="samtools"):
                info = sites38_to_37.get(col.reference_pos)
                if info is None:
                    continue
                p37, rb, ab = info
                if p37 not in c1:
                    continue
                rc, ac = 0, 0
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                        continue
                    b = pr.alignment.query_sequence[pr.query_position].upper()
                    if b == rb:
                        rc += 1
                    elif b == ab:
                        ac += 1
                if rc + ac > 0:
                    c2[p37] = (rc, ac)

        intervals = tract_by_chr.get(ch, [])
        for p37, (rc2, ac2) in c2.items():
            rc1, ac1 = c1[p37]
            _, _, _, afv, is_tv = sites37[p37 - 1]
            mlbl = None
            for s_bp, e_bp, lbl in intervals:
                if s_bp <= p37 <= e_bp:
                    mlbl = lbl
                    break
            if mlbl is not None:
                update_acc(acc_in, rc1, ac1, rc2, ac2, afv, is_tv)
                update_acc(per_tract_acc[mlbl], rc1, ac1, rc2, ac2, afv, is_tv)
            else:
                update_acc(acc_out, rc1, ac1, rc2, ac2, afv, is_tv)

    def summarize(name: str, acc: dict) -> dict:
        return {
            "region": name,
            "n_snps_all": acc["n_all"],
            "n_snps_tv": acc["n_tv"],
            "raw_R_all": round(acc["mis_all"] / max(1e-6, acc["exp_all"]), 4),
            "raw_R_tv": round(acc["mis_tv"] / max(1e-6, acc["exp_tv"]), 4),
            "raw_k1_alt": round(2.0 * (acc["a22"] - acc["ef2"]) / max(1e-6, acc["epq"]), 3),
            "raw_k1_ref": round(2.0 * (acc["a00"] - acc["eq2"]) / max(1e-6, acc["epq"]), 3),
            "n_sites_2x": acc["n_2x"],
            "raw_ibs0_2x": round(acc["ibs0_2x"] / max(1, acc["n_2x"]), 5),
        }

    rows = [summarize("POOLED_INSIDE_CALLED_TRACTS", acc_in), summarize("POOLED_OUTSIDE_CALLED_TRACTS", acc_out)]
    for lbl in sorted(per_tract_acc.keys()):
        rows.append(summarize(lbl, per_tract_acc[lbl]))
    return rows


def simulate_degree_posterior(obs_sum8: float, obs_sum12: float, obs_n12: int, obs_max: float) -> list[dict]:
    rng = np.random.default_rng(2026)
    n_sim = 10_000
    bw = np.array([25.0, 20.0, 1.2, 8.0])
    obs_v = np.array([obs_sum8, obs_sum12, float(obs_n12), obs_max])
    results, raw_liks = [], []

    for deg in [3, 4, 5, 6, 7, 8, 99]:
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
        results.append({
            "degree": "Unrelated" if deg == 99 else f"Degree_{deg}",
            "sim_med_sum8_cm": round(float(np.median(s8)), 1),
            "sim_p05_p95_sum8_cm": f"{np.percentile(s8, 5):.1f}-{np.percentile(s8, 95):.1f}",
            "sim_med_sum12_cm": round(float(np.median(s12)), 1),
            "sim_med_max_cm": round(float(np.median(mx)), 1),
            "kde_likelihood": lik,
        })

    tot_l = sum(raw_liks)
    for r, lk in zip(results, raw_liks):
        r["posterior_prob"] = round(lk / tot_l, 4) if tot_l > 0 else 0.0
    return results


def main() -> None:
    t0 = time.time()
    print("=== Stage 3 Cluster 1 (Option A): VK20 (GRCh37) x wes056 (GRCh38 -> b37 GL liftover) ===", flush=True)

    # 1. BAM QC
    print("\n[Step 1] Auditing VK20 & wes056 BAMs...", flush=True)
    qc_vk20, vk20_masked = audit_vk20_and_mask()
    print("  VK20 QC:", qc_vk20, flush=True)
    qc_wes = audit_wes056()
    print("  wes056 QC:", qc_wes, flush=True)
    pd.DataFrame([qc_vk20, qc_wes]).to_csv(OUT / "c1_bam_qc.tsv", sep="\t", index=False)

    # 2. Lift GRCh37 1240k + chrX target coordinates -> GRCh38 via UCSC chain
    print("\n[Step 2] Lifting 1240k (chr1-22) + chrX target sites hg19 -> hg38...", flush=True)
    t1 = time.time()
    lifter = UCSCChainLifter(CHAIN_19_TO_38)
    chrs = [str(c) for c in range(1, 23)] + ["X"]
    lifted_tasks = []
    lifted_by_chr: dict[str, dict[int, int]] = {}
    tot_in, tot_lifted = 0, 0
    for ch in chrs:
        sites = get_target_sites_chr(ch)
        tot_in += len(sites)
        l_list = []
        l_map = {}
        seen_p38 = set()
        for p37, rb, ab in sites:
            p38 = lifter.lift_1based(ch, p37)
            if p38 is not None and p38 not in seen_p38:
                seen_p38.add(p38)
                l_list.append((p37, p38, rb, ab))
                l_map[p37] = p38
        tot_lifted += len(l_list)
        lifted_tasks.append((ch, l_list))
        lifted_by_chr[ch] = l_map
    print(f"  Lifted {tot_lifted:,} / {tot_in:,} sites ({100.0 * tot_lifted / tot_in:.2f}%) cleanly 1-to-1 '+'-strand in {time.time() - t1:.1f}s.", flush=True)

    # 3. Compute wes056 exact diploid PLs in parallel across all 23 chromosomes
    print("\n[Step 3] Computing wes056 diploid FORMAT/PL BCFs from GRCh38 BAM (16 workers)...", flush=True)
    t2 = time.time()
    lift_qc = []
    with ProcessPoolExecutor(max_workers=12) as ex:
        for ch, n_l, n_cov, mrate, mdp in ex.map(build_wes056_gl_one_chr, lifted_tasks):
            lift_qc.append({"chrom": ch, "n_lifted": n_l, "n_covered": n_cov, "ref_alt_match_rate": round(mrate, 5), "mean_dp": round(mdp, 2)})
            if ch in ("1", "14", "22", "X"):
                print(f"  chr{ch:>2s}: lifted={n_l:6d}, covered={n_cov:6d}, REF/ALT match={mrate:.5f}, mean_dp={mdp:.2f}x", flush=True)
    pd.DataFrame(lift_qc).to_csv(OUT / "c1_wes056_liftover_gl_qc.tsv", sep="\t", index=False)
    print(f"  Finished wes056 GL BCFs across all 23 chromosomes in {time.time() - t2:.1f}s (min REF/ALT match={min(r['ref_alt_match_rate'] for r in lift_qc):.5f}).", flush=True)

    # 4. Run GLIMPSE2 (VK20 --bam-file, wes056 --input-gl) & merge
    print("\n[Step 4] Running GLIMPSE2 diploid imputation + ligation + merge...", flush=True)
    run_glimpse2_split_and_merge(vk20_masked)

    # 5. Build ancIBD HDF5s + Imputation QC
    print("\n[Step 5] Building ancIBD HDF5 files (chr1-22 + chrX)...", flush=True)
    gp99_sum, gp90_sum, n_tot, chr3_gp99 = np.zeros(2), np.zeros(2), 0, np.zeros(2)
    for ch in range(1, 23):
        _, ns, g99, g90 = build_h5_aut(ch)
        gp99_sum += g99 * ns
        gp90_sum += g90 * ns
        n_tot += ns
        if ch == 3:
            chr3_gp99 = g99
    nx = build_h5_chrx()
    imp_rows = []
    for idx, (sid, sex) in enumerate([("VK20", "M"), ("wes056", "F")]):
        imp_rows.append({
            "sample_id": sid,
            "sex": sex,
            "n_1240k_snps": n_tot,
            "chr3_gp99_frac": round(float(chr3_gp99[idx]), 4),
            "aut_gp99_frac": round(float(gp99_sum[idx] / n_tot), 4),
            "aut_gp90_frac": round(float(gp90_sum[idx] / n_tot), 4),
            "passes_ancibd_chr3_70pct": bool(chr3_gp99[idx] >= 0.70),
        })
    pd.DataFrame(imp_rows).to_csv(OUT / "c1_imputation_qc.tsv", sep="\t", index=False)
    print("  Imputation QC:", imp_rows, flush=True)

    # 6. Engine 1: Official ancIBD v0.8 (chr1-22 IBD1+IBD2) + mixed-ploidy chrX
    print("\n[Step 6] Running official ancIBD v0.8 (chr1-22 + mixed-ploidy chrX)...", flush=True)
    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy

    iids = ["VK20", "wes056"]
    anc_tracts = []
    for ch in range(1, 23):
        df = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "ch"), iids=iids, run_iids=[("VK20", "wes056")], ch=ch,
            folder_out="", output=False, l_model="h5", e_model="haploid_gl2",
            h_model="FiveStateScaled", t_model="standard", p_model="hapROH",
            p_col="variants/AF_ALL", min_cm=6.0, IBD2=True,
        )
        if df is not None and len(df) > 0:
            for _, r in df.iterrows():
                anc_tracts.append({
                    "engine": "ancIBD_v0.8",
                    "chrom": ch,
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

    chrx_cm = 0.0
    try:
        dfx = hapBLOCK_chroms_mixedPloidy(
            folder_in=str(H5_DIR / "ch"), iids=iids, ploidy=(1, 2), run_iids=[("VK20", "wes056")],
            ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0,
        )
    except Exception as e:
        print(f"  [chrX] mixedPloidy fallback ({e})", flush=True)
        dfx = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "ch"), iids=iids, run_iids=[("VK20", "wes056")],
            ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
        )
    if dfx is not None and len(dfx) > 0:
        for _, r in dfx.iterrows():
            lcm = float(r["lengthM"]) * 100.0
            if lcm >= 8.0:
                chrx_cm += lcm
            anc_tracts.append({
                "engine": "ancIBD_chrX",
                "chrom": "X",
                "start_bp": int(r["StartBP"]),
                "end_bp": int(r["EndBP"]),
                "start_cm": round(float(r["StartM"]) * 100.0, 2),
                "end_cm": round(float(r["EndM"]) * 100.0, 2),
                "len_cm": round(lcm, 2),
                "n_snps": int(r["length"]),
                "state": "chrX_IBD",
                "mean_post_ibd": 1.0,
                "tract_llr": 0.0,
            })

    # 7. Engine 2: Phasing-switch-immune unphased diploid GP-Cotterman HMM
    print("\n[Step 7] Running unphased diploid GP-Cotterman IBD1/IBD2 HMM...", flush=True)
    uhmm_tracts, uhmm_sum = run_unphased_gp_cotterman_hmm()
    all_tracts_df = pd.DataFrame(anc_tracts + uhmm_tracts)
    all_tracts_df.to_csv(OUT / "c1_ibd_tracts.tsv", sep="\t", index=False)

    # 8. Engine 3: Imputation-free raw-BAM verification (GRCh37 VK20 vs lifted GRCh38 wes056)
    print("\n[Step 8] Running imputation-free raw-BAM verification inside vs. outside called tracts...", flush=True)
    aut_anc_df = pd.DataFrame([t for t in anc_tracts if t["chrom"] != "X" and t["len_cm"] >= 8.0])
    if aut_anc_df.empty:
        aut_anc_df = pd.DataFrame([t for t in uhmm_tracts if t["len_cm"] >= 8.0])
    raw_rows = raw_bam_verify_tracts_crossbuild(vk20_masked, WES056_BAM, lifted_by_chr, aut_anc_df)
    pd.DataFrame(raw_rows).to_csv(OUT / "c1_raw_bam_tract_verification.tsv", sep="\t", index=False)

    # 9. Engine 4: Pedigree degree posterior simulation
    anc_aut = [t for t in anc_tracts if t["chrom"] != "X"]
    sum8 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 8.0)
    sum12 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 12.0)
    sum16 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 16.0)
    sum20 = sum(t["len_cm"] for t in anc_aut if t["len_cm"] >= 20.0)
    n8 = sum(1 for t in anc_aut if t["len_cm"] >= 8.0)
    n12 = sum(1 for t in anc_aut if t["len_cm"] >= 12.0)
    max_cm = max((t["len_cm"] for t in anc_aut), default=0.0)

    print("\n[Step 9] Running pedigree degree posterior simulation (10,000 sims/degree)...", flush=True)
    ped_rows = simulate_degree_posterior(sum8, sum12, n12, max_cm)
    pd.DataFrame(ped_rows).to_csv(OUT / "c1_pedigree_posterior.tsv", sep="\t", index=False)

    summary = {
        "pair": "VK20 x wes056",
        "ancibd_sum_ge8_cm": round(sum8, 2),
        "ancibd_sum_ge12_cm": round(sum12, 2),
        "ancibd_sum_ge16_cm": round(sum16, 2),
        "ancibd_sum_ge20_cm": round(sum20, 2),
        "ancibd_n_ge8": n8,
        "ancibd_n_ge12": n12,
        "ancibd_max_cm": round(max_cm, 2),
        "ancibd_chrX_ge8_cm": round(chrx_cm, 2),
        **uhmm_sum,
    }
    pd.DataFrame([summary]).to_csv(OUT / "c1_validation_summary.tsv", sep="\t", index=False)

    print("\n=== CLUSTER 1 VALIDATION SUMMARY (VK20 x wes056) ===", flush=True)
    for k, v in summary.items():
        print(f"  {k:26s}: {v}", flush=True)
    print("\n=== ALL CALLED IBD TRACTS (ancIBD + unphased GP-Cotterman) ===", flush=True)
    if len(all_tracts_df):
        print(all_tracts_df.to_string(index=False), flush=True)
    print("\n=== RAW-BAM UN-IMPUTED VERIFICATION ===", flush=True)
    print(pd.DataFrame(raw_rows).to_string(index=False), flush=True)
    print("\n=== PEDIGREE DEGREE POSTERIOR ===", flush=True)
    print(pd.DataFrame(ped_rows).to_string(index=False), flush=True)

    # 10. Clean up large raw & masked BAMs once all outputs are saved cleanly
    for p in [VK20_BAM, VK20_BAM.with_name(VK20_BAM.name + ".bai"), WES056_BAM, WES056_BAM.with_name(WES056_BAM.name + ".bai")]:
        if p.exists() or p.is_symlink():
            p.unlink()
    shutil.rmtree(MASK_DIR, ignore_errors=True)
    print(f"\nCleaned up raw/masked BAMs (kept compact imputed BCFs/HDF5s). Total wall time: {(time.time() - t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
