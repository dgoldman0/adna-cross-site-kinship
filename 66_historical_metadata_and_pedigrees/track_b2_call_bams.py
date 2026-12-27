#!/usr/bin/env python3
"""Study 66 Track B2 — Pseudo-haploid 2M_compatibility caller, damage/sex QC,
full-tree YFull chrY audit, and HaploGrep 3 mtDNA caller for external ENA/SRA BAMs.

Produces:
  - <out_dir>/track_b2_bam_qc.tsv       (per-BAM read, damage, sex, SNP, polarity, Y, mt QC)
  - <out_dir>/yfull/<sample>_yfull_{path.tsv,derived_snps.tsv,summary.json}
  - <out_dir>/mt/<sample>.hg3.txt
  - <out_dir>/bundle_b2/{panel.npz,panel.tsv,markers.snp}  (for samples with >=min_snps aut SNPs)

All paths passed via CLI flags; zero hardcoded private paths.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic

import numpy as np
import pysam


TRANSITIONS = {("C", "T"), ("T", "C"), ("A", "G"), ("G", "A")}


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def load_snp_grid(snp_path: Path) -> tuple[int, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]]:
    """Return (n_snps, per_chrom_arrays: chrom -> (snp_idx, bp_0based, a1_byte, a2_byte))."""
    by_chr: dict[str, list[tuple[int, int, int, int]]] = defaultdict(list)
    n_snps = 0
    with snp_path.open("r", encoding="utf-8") as f:
        for idx, line in enumerate(f):
            parts = line.split()
            if len(parts) < 6:
                continue
            n_snps = idx + 1
            c_raw = parts[1]
            chrom = "X" if c_raw == "23" else ("Y" if c_raw == "24" else c_raw)
            bp0 = int(parts[3]) - 1
            a1 = ord(parts[4].upper())
            a2 = ord(parts[5].upper())
            by_chr[chrom].append((idx, bp0, a1, a2))
    out = {}
    for ch, lst in by_chr.items():
        lst.sort(key=lambda t: t[1])
        arr_i = np.array([t[0] for t in lst], dtype=np.int32)
        arr_p = np.array([t[1] for t in lst], dtype=np.int32)
        arr_1 = np.array([t[2] for t in lst], dtype=np.uint8)
        arr_2 = np.array([t[3] for t in lst], dtype=np.uint8)
        out[ch] = (arr_i, arr_p, arr_1, arr_2)
    return n_snps, out


def measure_damage_and_sex(bam_path: Path, ref_fa: Path, max_reads: int = 25_000) -> dict:
    """Measure 5'-C>T / 3'-G>A terminal deamination and Skoglund Ry sex from BAM."""
    c_tot = ct_5p = g_tot = ga_3p = 0
    aut_n = x_n = y_n = mt_n = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam, pysam.FastaFile(str(ref_fa)) as fa:
        ref_names = set(bam.references)
        for st in bam.get_index_statistics():
            c = st.contig.replace("chr", "")
            if c.isdigit() and 1 <= int(c) <= 22:
                aut_n += st.mapped
            elif c == "X":
                x_n += st.mapped
            elif c == "Y":
                y_n += st.mapped
            elif c in ("M", "MT"):
                mt_n += st.mapped
        # Sample reads from chr1 (or Y if chr1 empty) to estimate end damage
        probe_c = next((c for c in ("1", "chr1", "2", "chr2", "Y", "chrY") if c in ref_names), None)
        if probe_c is not None:
            fa_c = probe_c.replace("chr", "")
            if fa_c not in fa.references and f"chr{fa_c}" in fa.references:
                fa_c = f"chr{fa_c}"
            n_seen = 0
            for rec in bam.fetch(probe_c):
                if rec.flag & 0xF04 or rec.mapping_quality < 30 or rec.mapping_quality == 255:
                    continue
                seq = rec.query_sequence
                quals = rec.query_qualities
                if not seq or not quals or len(seq) < 25:
                    continue
                pairs = rec.get_aligned_pairs(matches_only=True)
                if not pairs:
                    continue
                # 5' end (read pos 0 on + strand; read pos len-1 on - strand)
                q0, r0 = pairs[0]
                q1, r1 = pairs[-1]
                if not rec.is_reverse:
                    if q0 == 0 and quals[q0] >= 30:
                        rb = fa.fetch(fa_c, r0, r0 + 1).upper()
                        qb = seq[q0].upper()
                        if rb == "C":
                            c_tot += 1
                            if qb == "T":
                                ct_5p += 1
                    if q1 == len(seq) - 1 and quals[q1] >= 30:
                        rb = fa.fetch(fa_c, r1, r1 + 1).upper()
                        qb = seq[q1].upper()
                        if rb == "G":
                            g_tot += 1
                            if qb == "A":
                                ga_3p += 1
                else:
                    # On reverse strand, biological 5' end is rightmost ref position (G->A in BAM)
                    if q1 == len(seq) - 1 and quals[q1] >= 30:
                        rb = fa.fetch(fa_c, r1, r1 + 1).upper()
                        qb = seq[q1].upper()
                        if rb == "G":
                            c_tot += 1
                            if qb == "A":
                                ct_5p += 1
                    if q0 == 0 and quals[q0] >= 30:
                        rb = fa.fetch(fa_c, r0, r0 + 1).upper()
                        qb = seq[q0].upper()
                        if rb == "C":
                            g_tot += 1
                            if qb == "T":
                                ga_3p += 1
                n_seen += 1
                if n_seen >= max_reads:
                    break

    rate_5p = (ct_5p / c_tot) if c_tot >= 20 else 0.0
    rate_3p = (ga_3p / g_tot) if g_tot >= 20 else 0.0
    xy = x_n + y_n
    ry = (y_n / xy) if xy >= 100 else float("nan")
    if xy < 100:
        sex = "U"
    elif ry >= 0.075:
        sex = "M"
    elif ry <= 0.016:
        sex = "F"
    else:
        sex = "U"
    return dict(
        aut_mapped=aut_n, x_mapped=x_n, y_mapped=y_n, mt_mapped=mt_n,
        ry=round(ry, 5) if np.isfinite(ry) else "",
        mol_sex=sex,
        ct_5p=round(rate_5p, 4), ga_3p=round(rate_3p, 4),
        c_5p_n=c_tot, g_3p_n=g_tot,
    )


def call_chrom_pseudohap(
    bam_path_str: str,
    chrom: str,
    snp_idx: np.ndarray,
    bp0: np.ndarray,
    a1: np.ndarray,
    a2: np.ndarray,
    trim_bp: int,
    seed: int,
) -> tuple[str, np.ndarray, np.ndarray, int]:
    """Single-pass read-centric reservoir sampling of 1 random MQ>=30, BQ>=30 base per SNP."""
    n = len(bp0)
    calls = np.full(n, 3, dtype=np.uint8)
    counts = np.zeros(n, dtype=np.uint32)
    rng = np.random.default_rng(seed)
    n_reads = 0

    with pysam.AlignmentFile(bam_path_str, "rb") as bam:
        ref_c = chrom if chrom in bam.references else (f"chr{chrom}" if f"chr{chrom}" in bam.references else None)
        if ref_c is None:
            return chrom, snp_idx, calls, 0
        pos_list = bp0.tolist()
        for rec in bam.fetch(ref_c):
            if rec.flag & 0xF04 or rec.mapping_quality < 30 or rec.mapping_quality == 255:
                continue
            rstart = rec.reference_start
            rend = rec.reference_end
            if rend is None or rend <= rstart:
                continue
            i0 = bisect_left(pos_list, rstart)
            if i0 >= n or pos_list[i0] >= rend:
                continue
            seq = rec.query_sequence
            quals = rec.query_qualities
            if not seq or not quals:
                continue
            qlen = len(seq)
            if qlen <= 2 * trim_bp:
                continue
            n_reads += 1
            # Walk cigar only when read overlaps >=1 target SNP
            pairs = rec.get_aligned_pairs(matches_only=True)
            p_i = 0
            plen = len(pairs)
            j = i0
            while j < n and pos_list[j] < rend:
                target = pos_list[j]
                while p_i < plen and pairs[p_i][1] < target:
                    p_i += 1
                if p_i < plen and pairs[p_i][1] == target:
                    qpos = pairs[p_i][0]
                    if trim_bp <= qpos < (qlen - trim_bp) and quals[qpos] >= 30:
                        b = ord(seq[qpos].upper())
                        if b == a1[j] or b == a2[j]:
                            c_new = int(counts[j]) + 1
                            counts[j] = c_new
                            if c_new == 1 or rng.integers(0, c_new) == 0:
                                calls[j] = 2 if b == a1[j] else 0
                j += 1

    return chrom, snp_idx, calls, n_reads


def call_mt_haplogrep3(
    sample_id: str,
    bam_path: Path,
    ref_fa: Path,
    bcftools: str,
    haplogrep3: str,
    out_dir: Path,
) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        mt_c = next((c for c in ("MT", "chrM", "chrMT", "M") if c in bam.references), None)
    if mt_c is None:
        return dict(mt_haplogroup="", mt_quality="", mt_mean_depth=0.0, mt_cov2_pct=0.0)

    # Check mean depth quickly
    dp_arr = np.zeros(16569, dtype=np.int32)
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for col in bam.pileup(mt_c, truncate=True, min_mapping_quality=30, min_base_quality=30, max_depth=5000, ignore_overlaps=True, ignore_orphans=False):
            if 0 <= col.reference_pos < 16569:
                dp_arr[col.reference_pos] = col.nsegments
    mean_dp = float(dp_arr.mean())
    cov2 = float((dp_arr >= 2).mean() * 100.0)
    if mean_dp < 1.0:
        return dict(mt_haplogroup="", mt_quality="", mt_mean_depth=round(mean_dp, 2), mt_cov2_pct=round(cov2, 2))

    vcf_gz = out_dir / f"{sample_id}.mt.vcf.gz"
    with pysam.FastaFile(str(ref_fa)) as fa:
        fa_mt_c = next((c for c in ("MT", "chrM", "chrMT", "M") if c in fa.references), "MT")
    use_bam = bam_path
    use_c = mt_c
    if mt_c != fa_mt_c:
        # Slice MT and rename contig to match ref_fa (e.g. chrM -> MT)
        mt_slice = out_dir / f"{sample_id}.mt_rehdr.bam"
        samtools_bin = str(Path(bcftools).with_name("samtools"))
        hdr = subprocess.check_output([samtools_bin, "view", "-H", str(bam_path)], text=True)
        hdr_new = hdr.replace(f"SN:{mt_c}\t", f"SN:{fa_mt_c}\t")
        hdr_f = out_dir / f"{sample_id}.mt_hdr.sam"
        hdr_f.write_text(hdr_new, encoding="utf-8")
        sub_cmd = f"{samtools_bin} view -b {bam_path} {mt_c} | {samtools_bin} reheader {hdr_f} - > {mt_slice} && {samtools_bin} index {mt_slice}"
        subprocess.run(["bash", "-o", "pipefail", "-c", sub_cmd], check=True)
        use_bam = mt_slice
        use_c = fa_mt_c
    cmd = (
        f"{bcftools} mpileup -Ou -f {ref_fa} -r {use_c} -q 30 -Q 30 -d 2000 --ff 3844 {use_bam} | "
        f"{bcftools} call -mv --ploidy 1 -Ou | "
        f"{bcftools} filter -i 'DP>=2 && QUAL>=20' -Oz -o {vcf_gz}"
    )
    res = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if res.returncode != 0:
        return dict(mt_haplogroup=f"ERR:{res.stderr[:60]}", mt_quality="", mt_mean_depth=round(mean_dp, 2), mt_cov2_pct=round(cov2, 2))
    subprocess.run([bcftools, "index", "-f", str(vcf_gz)], check=True)
    hg_out = out_dir / f"{sample_id}.hg3.txt"
    subprocess.run(
        [haplogrep3, "classify", "--in", str(vcf_gz), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg_out)],
        check=True, capture_output=True, text=True,
    )
    with hg_out.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    r0 = rows[0] if rows else {}
    return dict(
        mt_haplogroup=r0.get("Haplogroup", "").strip(),
        mt_quality=round(float(r0.get("Quality", "0") or 0.0), 4),
        mt_mean_depth=round(mean_dp, 2),
        mt_cov2_pct=round(cov2, 2),
    )


def polarity_check_against_bundle(packed_row: np.ndarray, ref_bundle_dir: Path, n_snps: int, aut_mask: np.ndarray) -> tuple[float, int]:
    """Compute median autosomal mismatch rate p0 against European reference bundle (expects ~0.24-0.28)."""
    npz = np.load(ref_bundle_dir / "panel.npz", allow_pickle=False)
    ref_mat = npz["packed_mat"]
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    lut = ((np.arange(256)[:, None] >> shifts) & 3).astype(np.uint8)
    q = lut[packed_row].ravel()[:n_snps]
    q_ok = aut_mask & (q != 3)
    rates = []
    step = max(1, len(ref_mat) // 25)
    for i in range(0, len(ref_mat), step):
        r = lut[ref_mat[i]].ravel()[:n_snps]
        ov = q_ok & (r != 3)
        n_ov = int(ov.sum())
        if n_ov >= 5000:
            rates.append(float(np.mean(q[ov] != r[ov])))
    return (round(float(np.median(rates)), 5) if rates else float("nan"), len(rates))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True, help="JSON list of Track B2 BAM specs")
    ap.add_argument("--markers-snp", type=Path, required=True, help="2M_compatibility .snp file")
    ap.add_argument("--ref-fa", type=Path, required=True, help="GRCh37/hs37d5 FASTA")
    ap.add_argument("--ref-bundle", type=Path, required=True, help="AADR European bundle for allele-polarity verification")
    ap.add_argument("--yfull-script", type=Path, required=True, help="call_sb676_yfull.py")
    ap.add_argument("--yfull-tree", type=Path, required=True)
    ap.add_argument("--yfull-pos", type=Path, required=True)
    ap.add_argument("--bcftools", type=str, required=True)
    ap.add_argument("--haplogrep3", type=str, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--min-snps", type=int, default=20_000)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()

    t0 = monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    specs = json.loads(args.manifest.read_text(encoding="utf-8"))
    print(f"[{monotonic()-t0:.1f}s] Loading 2M_compatibility SNP grid ({args.markers_snp.name})...", flush=True)
    n_snps, grid = load_snp_grid(args.markers_snp)
    snp_hash = file_sha256(args.markers_snp)
    aut_chroms = [str(i) for i in range(1, 23)]
    aut_mask = np.zeros(n_snps, dtype=bool)
    tv_mask = np.zeros(n_snps, dtype=bool)
    for ch in aut_chroms:
        idx, _, a1, a2 = grid[ch]
        aut_mask[idx] = True
        for k in range(len(idx)):
            if (chr(a1[k]), chr(a2[k])) not in TRANSITIONS:
                tv_mask[idx[k]] = True

    qc_rows = []
    passing_packed = []
    passing_meta = []
    pad = (-n_snps) % 4

    for s_idx, sp in enumerate(specs):
        gid = sp["genetic_id"]
        bam_path = Path(sp["bam_path"])
        t_s = monotonic()
        print(f"\n[{t_s-t0:.1f}s] Processing {gid} ({sp['run_acc']}, {bam_path.name})...", flush=True)
        dmg = measure_damage_and_sex(bam_path, args.ref_fa)
        is_udg_m = (dmg["ct_5p"] >= 0.03 or dmg["ga_3p"] >= 0.03)
        trim_bp = 3 if (is_udg_m or sp.get("force_trim_bp", 0) >= 3) else int(sp.get("trim_bp", 2))

        full_calls = np.full(n_snps, 3, dtype=np.uint8)
        chroms_to_call = aut_chroms + ["X", "Y"]
        tot_q30_reads = 0
        if dmg["aut_mapped"] > 0:
            with ProcessPoolExecutor(max_workers=min(args.workers, len(chroms_to_call))) as ex:
                futs = []
                for ci, ch in enumerate(chroms_to_call):
                    if ch not in grid:
                        continue
                    idx_a, bp_a, a1_a, a2_a = grid[ch]
                    futs.append(ex.submit(
                        call_chrom_pseudohap, str(bam_path), ch, idx_a, bp_a, a1_a, a2_a, trim_bp,
                        20266600 + s_idx * 100 + ci,
                    ))
                for fut in as_completed(futs):
                    ch, idx_a, c_a, nr = fut.result()
                    full_calls[idx_a] = c_a
                    tot_q30_reads += nr

        aut_called = int(np.count_nonzero(aut_mask & (full_calls != 3)))
        aut_tv_called = int(np.count_nonzero(aut_mask & tv_mask & (full_calls != 3)))
        all_called = int(np.count_nonzero(full_calls != 3))

        # Pack 2-bit EIGENSTRAT
        if pad:
            arr = np.concatenate([full_calls, np.full(pad, 3, dtype=np.uint8)])
        else:
            arr = full_calls
        a4 = arr.reshape(-1, 4)
        packed = ((a4[:, 0] << 6) | (a4[:, 1] << 4) | (a4[:, 2] << 2) | a4[:, 3]).astype(np.uint8)

        # Allele-polarity check against AADR European bundle
        med_p0, n_ref_chk = polarity_check_against_bundle(packed, args.ref_bundle, n_snps, aut_mask) if aut_called >= 5000 else (float("nan"), 0)

        # YFull full-tree chrY call for males or high-Y BAMs
        y_branch = ""
        y_der_snps = y_anc_snps = y_der_tv = y_der_reads = 0
        if dmg["y_mapped"] >= 500 and (dmg["mol_sex"] in ("M", "U") or sp.get("expected_sex") == "M"):
            y_out = args.out_dir / "yfull"
            y_out.mkdir(parents=True, exist_ok=True)
            subprocess.run([
                sys.executable, str(args.yfull_script),
                "--y-bam", str(bam_path),
                "--yfull-tree", str(args.yfull_tree),
                "--yfull-pos", str(args.yfull_pos),
                "--sample-id", gid,
                "--out", str(y_out),
            ], check=True)
            pfx = gid.split(".")[0].lower()
            ysum = json.loads((y_out / f"{pfx}_yfull_summary.json").read_text(encoding="utf-8"))
            y_branch = ysum.get("terminal_branch", "")
            y_der_snps = int(ysum.get("path_der_snps", 0))
            y_anc_snps = int(ysum.get("path_anc_snps", 0))
            y_der_tv = int(ysum.get("path_der_tv", 0))
            y_der_reads = int(ysum.get("path_der_reads", 0))

        # mtDNA HaploGrep 3 call
        mt_info = call_mt_haplogrep3(gid, bam_path, args.ref_fa, args.bcftools, args.haplogrep3, args.out_dir / "mt")

        # 2M_compatibility European-to-European empirical p0 is ~0.143-0.167 (inverted polarity ~0.84)
        polarity_ok = (not np.isfinite(med_p0)) or (0.11 <= med_p0 <= 0.25)
        admitted = (aut_called >= args.min_snps) and polarity_ok
        if admitted:
            status = "ADMITTED_AUTOSOMAL"
        elif dmg["aut_mapped"] == 0:
            status = "EXCLUDED_Y_MT_CAPTURE_0_AUT_SNPS"
        elif not polarity_ok:
            status = f"EXCLUDED_POLARITY_FAIL(p0={med_p0:.4f})"
        else:
            status = f"EXCLUDED_BELOW_{args.min_snps}_AUT_SNPS"
        row = dict(
            genetic_id=gid, master_id=sp["master_id"], project=sp["project_acc"], run_acc=sp["run_acc"],
            historical_label=sp["historical_label"], attribution_tier=sp["attribution_tier"],
            country=sp["country"], site=sp["site"], mean_ce=sp["mean_ce"],
            bam_sha256=file_sha256(bam_path),
            aut_mapped=dmg["aut_mapped"], x_mapped=dmg["x_mapped"], y_mapped=dmg["y_mapped"], mt_mapped=dmg["mt_mapped"],
            ry=dmg["ry"], mol_sex=dmg["mol_sex"],
            ct_5p=dmg["ct_5p"], ga_3p=dmg["ga_3p"], udg_inferred="minus" if is_udg_m else "treated_or_low_dmg",
            trim_bp=trim_bp, aut_snps_called=aut_called, aut_tv_called=aut_tv_called, all_2m_called=all_called,
            eur_ref_med_p0=med_p0 if np.isfinite(med_p0) else "",
            yfull_branch=y_branch, y_der_snps=y_der_snps, y_anc_snps=y_anc_snps, y_der_tv=y_der_tv, y_der_reads=y_der_reads,
            mt_haplogroup=mt_info["mt_haplogroup"], mt_quality=mt_info["mt_quality"],
            mt_mean_depth=mt_info["mt_mean_depth"], mt_cov2_pct=mt_info["mt_cov2_pct"],
            disposition=status,
        )
        qc_rows.append(row)
        print(
            f"  {gid:14s} | aut={aut_called:7d} (tv={aut_tv_called:6d}) | sex={dmg['mol_sex']} (Ry={dmg['ry']}) | "
            f"5'CT={dmg['ct_5p']:.3f} | p0_eur={row['eur_ref_med_p0']} | Y={y_branch} ({y_der_snps}/{y_anc_snps}) | "
            f"mt={mt_info['mt_haplogroup']} ({mt_info['mt_mean_depth']}x) | {status} [{monotonic()-t_s:.1f}s]",
            flush=True,
        )

        if admitted:
            passing_packed.append(packed)
            meta = dict(sp)
            meta["sex"] = dmg["mol_sex"] if dmg["mol_sex"] in ("M", "F") else sp.get("expected_sex", "U")
            meta["snps_1240k"] = str(aut_called)
            meta["udg"] = "minus" if is_udg_m else sp.get("udg", "half")
            meta["tv_only_guard"] = "1" if is_udg_m else sp.get("tv_only_guard", "1")
            meta["damage"] = str(dmg["ct_5p"])
            meta["y"] = y_branch if meta["sex"] == "M" else "n/a (female)"
            meta["mt"] = mt_info["mt_haplogroup"] or ".."
            meta["bam_sha256"] = row["bam_sha256"]
            passing_meta.append(meta)

    write_tsv(args.out_dir / "track_b2_bam_qc.tsv", qc_rows)

    if passing_packed:
        bdir = args.out_dir / "bundle_b2"
        bdir.mkdir(parents=True, exist_ok=True)
        out_snp = bdir / "markers.snp"
        if not out_snp.exists() or file_sha256(out_snp) != snp_hash:
            shutil.copyfile(args.markers_snp, out_snp)
        np.savez(
            bdir / "panel.npz",
            genetic_id=np.array([m["genetic_id"] for m in passing_meta], dtype=str),
            packed_mat=np.stack(passing_packed).astype(np.uint8),
            snp_sha256=np.array(snp_hash, dtype=str),
        )
        panel_fields = [
            "genetic_id", "master_id", "role", "owning_panel", "country", "site",
            "tv_only_guard", "source_bundle", "source_dataset", "poseidon_version",
            "package_version", "sex", "group", "alternative_ids", "skeletal_code",
            "location", "lat", "lon", "date_type", "early", "late", "mean_ce",
            "c14_uncal_bp", "c14_err", "c14_labnr", "date_note", "assay", "udg",
            "library_built", "library_type", "ploidy", "source_material",
            "snps_1240k", "y", "y_source_col", "mt", "contam_summary", "qc_flags",
            "accessions", "publication",
        ]
        with (bdir / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, panel_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for m in passing_meta:
                w.writerow(dict(
                    genetic_id=m["genetic_id"], master_id=m["master_id"], role="PRIMARY",
                    owning_panel="late_medieval_early_modern_europe",
                    country=m["country"], site=m["site"], tv_only_guard=m["tv_only_guard"],
                    source_bundle="s66_track_b2_bams", source_dataset=m["project_acc"],
                    poseidon_version="", package_version="",
                    sex=m["sex"], group=m["aadr_group"], alternative_ids=m["run_acc"],
                    skeletal_code=m["skeletal_code"], location=m["locality"],
                    lat=m["lat"], lon=m["lon"],
                    date_type="historical" if m.get("direct", "0") == "0" else "direct",
                    early=m["early"], late=m["late"], mean_ce=m["mean_ce"],
                    c14_uncal_bp="", c14_err="", c14_labnr="", date_note="",
                    assay=m["assay"], udg=m["udg"], library_built="", library_type="",
                    ploidy="pseudohaploid", source_material="",
                    snps_1240k=m["snps_1240k"], y=m["y"], y_source_col="bam_yfull",
                    mt=m["mt"], contam_summary="", qc_flags=f"track_b2_bam;{m['attribution_tier']}",
                    accessions=f"ena:{m['project_acc']}/{m['run_acc']}",
                    publication=m["publication"],
                ))
        print(f"\nPacked {len(passing_meta)} passing Track B2 BAMs into {bdir} (snp_sha256={snp_hash[:12]}...)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
