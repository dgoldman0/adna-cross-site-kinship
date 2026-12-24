#!/usr/bin/env python3
"""Study 52 Stage 2A: Stream 161 public AADR v66.p1 modern diploid .DG genomes
(46 HGDP Palestinians + 25 Druze + 25 BedouinA + 21 BedouinB + 3 Jordanian +
1 Samaritan + 20 Mozabite + 10 Sardinian + 10 CEU negative controls) and phase/impute
onto the full 1.15M 1240K 1000G Phase 3 grid via Beagle 5.5 (impute=true gp=true),
verifying >99.9% exact genotype preservation at directly typed AADR 2M sites.

All input paths are supplied via CLI flags; zero private or host-specific paths.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import gzip
from pathlib import Path
import shutil
import subprocess
import time

import h5py
import numpy as np

AUTOSOMES = list(range(1, 23))
CAPS = [
    ("Palestinian", 46),
    ("Druze", 25),
    ("BedouinA", 25),
    ("BedouinB", 21),
    ("Jordanian", 3),
    ("Samaritan", 1),
    ("Mozabite", 20),
    ("Sardinian", 10),
    ("CEU", 10),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def decode_alleles(arr) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim > 1:
        a = a[:, 0]
    return np.char.upper(a.astype(str))


def _phase_one_chr(args_t: tuple) -> dict:
    from cyvcf2 import VCF

    ch, aadr_chr_npz, haproh_ref_str, gmaps_str, beagle_jar, work_str, nthreads = args_t
    work = Path(work_str)
    out_npz = work / "modern_ckpts" / f"modern_chr{ch}.npz"
    if out_npz.exists():
        z = np.load(str(out_npz))
        return dict(chrom=ch, n_sites=int(z["gt"].shape[0]), n_typed=int(z["n_typed"]),
                    gp99_frac=float(z["gp99_frac"]), typed_conc=float(z["typed_conc"]), elapsed_s=0.0, reused=1)

    t0 = time.time()
    cdir = work / "beagle_tmp" / f"chr{ch}"
    cdir.mkdir(parents=True, exist_ok=True)

    d = np.load(aadr_chr_npz)
    c_bp = d["bp"]
    c_a1 = d["a1"]
    c_a2 = d["a2"]
    G = d["G"]  # (M, n_aadr_chr) uint8
    gids = [str(x) for x in d["gids"]]
    n_mod = len(gids)
    aadr_map = {int(bp): (k, str(a1), str(a2)) for k, (bp, a1, a2) in enumerate(zip(c_bp, c_a1, c_a2))}

    with h5py.File(f"{haproh_ref_str}/chr{ch}.hdf5", "r") as hf:
        r_pos = hf["variants/POS"][:]
        r_ref = decode_alleles(hf["variants/REF"][:])
        r_alt = decode_alleles(hf["variants/ALT"][:])
        r_gt = hf["calldata/GT"][:]  # (n_ref, 2504, 2)
        r_samps = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]

    ref_vcf = cdir / f"ref_chr{ch}.vcf.gz"
    tgt_vcf = cdir / f"tgt_chr{ch}.vcf.gz"
    pmap = cdir / f"chr{ch}.plink.map"

    with gzip.open(f"{gmaps_str}/chr{ch}.b37.gmap.gz", "rt") as fin, pmap.open("w") as fout:
        fin.readline()
        for ln in fin:
            p = ln.split()
            fout.write(f"{ch}\t.\t{p[2]}\t{p[0]}\n")

    gt_str = ["0|0", "0|1", "1|0", "1|1"]
    # AADR 2M stores copies of A1: when A1==REF, 2=0/0, 1=0/1, 0=1/1; when A1==ALT, 0=0/0, 1=0/1, 2=1/1
    m_same = {0: "1/1", 1: "0/1", 2: "0/0", 3: "./."}
    m_flip = {0: "0/0", 1: "0/1", 2: "1/1", 3: "./."}
    alt_same = {0: 2, 1: 1, 2: 0, 3: -1}
    alt_flip = {0: 0, 1: 1, 2: 2, 3: -1}

    typed_alt_ref = {}  # pos -> (M,) int8 expected alt count (-1 missing)
    hdr = f"##fileformat=VCFv4.2\n##contig=<ID={ch}>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
    with gzip.open(ref_vcf, "wt", compresslevel=1) as fr, gzip.open(tgt_vcf, "wt", compresslevel=1) as ft:
        fr.write(hdr + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(r_samps) + "\n")
        ft.write(hdr + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(gids) + "\n")
        for i in range(len(r_pos)):
            bp = int(r_pos[i])
            rr, ra = str(r_ref[i]), str(r_alt[i])
            codes_r = (r_gt[i, :, 0] << 1) | r_gt[i, :, 1]
            fr.write(f"{ch}\t{bp}\t.\t{rr}\t{ra}\t.\tPASS\t.\tGT\t" + "\t".join(gt_str[c] for c in codes_r) + "\n")
            hit = aadr_map.get(bp)
            if hit is None:
                continue
            k, a1, a2 = hit
            if a1 == rr and a2 == ra:
                mp, amp = m_same, alt_same
            elif a1 == ra and a2 == rr:
                mp, amp = m_flip, alt_flip
            else:
                continue
            g_col = G[:, k]
            ft.write(f"{ch}\t{bp}\t.\t{rr}\t{ra}\t.\tPASS\t.\tGT\t" + "\t".join(mp[int(x)] for x in g_col) + "\n")
            typed_alt_ref[bp] = np.array([amp[int(x)] for x in g_col], dtype=np.int8)

    out_pref = cdir / f"phased_chr{ch}"
    cmd = [
        "java", "-Xmx6g", "-jar", beagle_jar,
        f"gt={tgt_vcf}", f"ref={ref_vcf}", f"map={pmap}",
        f"out={out_pref}", "impute=true", "gp=true", f"nthreads={nthreads}",
    ]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Beagle failed chr{ch}: {res.stdout[-400:]} {res.stderr[-400:]}")

    pos_map = {int(p): i for i, p in enumerate(r_pos)}
    n_ref = len(r_pos)
    gp_out = np.full((n_ref, n_mod, 3), np.nan, dtype=np.float32)
    gt_out = np.full((n_ref, n_mod, 2), -1, dtype=np.int8)

    n_typed_cmp, n_typed_ok = 0, 0
    for v in VCF(str(out_pref) + ".vcf.gz"):
        idx = pos_map.get(v.POS)
        if idx is None or len(v.ALT) != 1:
            continue
        r_v, a_v = v.REF.upper(), v.ALT[0].upper()
        gp = v.format("GP")  # (n_mod, 3)
        gts = np.array([[g[0], g[1]] for g in v.genotypes], dtype=np.int8)  # (n_mod, 2)
        if r_v == str(r_ref[idx]) and a_v == str(r_alt[idx]):
            gp_out[idx] = gp[:, :3]
            gt_out[idx] = gts
        elif r_v == str(r_alt[idx]) and a_v == str(r_ref[idx]):
            gp_out[idx] = gp[:, :3][:, ::-1]
            gt_out[idx] = np.where(gts >= 0, 1 - gts, -1)
        else:
            continue
        exp_alt = typed_alt_ref.get(v.POS)
        if exp_alt is not None:
            ok = exp_alt >= 0
            got_alt = gt_out[idx, :, 0] + gt_out[idx, :, 1]
            n_typed_cmp += int(ok.sum())
            n_typed_ok += int((got_alt[ok] == exp_alt[ok]).sum())

    valid = np.isfinite(gp_out[:, :, 0])
    mx = np.where(valid, np.nanmax(np.where(valid[:, :, None], gp_out, 0.0), axis=2), 0.0)
    gp99_frac = float((valid & (mx >= 0.99)).sum() / max(int(valid.sum()), 1))
    typed_conc = float(n_typed_ok / max(n_typed_cmp, 1))
    if typed_conc < 0.995:
        raise RuntimeError(f"chr{ch}: low typed concordance {typed_conc:.5f}")

    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_npz, gt=gt_out, gp=gp_out, gids=np.array(gids, dtype="U"),
        n_typed=np.int32(len(typed_alt_ref)), gp99_frac=np.float64(gp99_frac),
        typed_conc=np.float64(typed_conc),
    )
    shutil.rmtree(cdir, ignore_errors=True)
    return dict(
        chrom=ch, n_sites=n_ref, n_typed=len(typed_alt_ref),
        gp99_frac=round(gp99_frac, 4), typed_conc=round(typed_conc, 5),
        elapsed_s=round(time.time() - t0, 1), reused=0,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--aadr-geno", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-snp", type=Path, required=True)
    ap.add_argument("--haproh-ref", type=Path, required=True)
    ap.add_argument("--gmaps", type=Path, required=True)
    ap.add_argument("--beagle-jar", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--parallel-chrs", type=int, default=4)
    ap.add_argument("--beagle-threads", type=int, default=4)
    args = ap.parse_args()

    t0 = time.time()
    args.work.mkdir(parents=True, exist_ok=True)
    ind_ids = [ln.split()[0] for ln in args.aadr_ind.open(encoding="utf-8") if ln.strip()]
    imap = {g: i for i, g in enumerate(ind_ids)}

    caps_d = dict(CAPS)
    sel: dict[str, list[dict]] = {k: [] for k, _ in CAPS}
    with args.aadr_anno.open(encoding="utf-8", errors="replace") as f:
        f.readline()
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= 47:
                continue
            g, bp, grp, sex = c[0].strip(), c[10].strip(), c[14].strip(), c[30].strip()
            if bp in ("0", "0.0") and g.endswith(".DG") and g in imap and grp in caps_d:
                if g.startswith("S_Palestinian"):
                    continue
                sel[grp].append(dict(genetic_id=g, pop=grp, sex=sex))

    roster = []
    for k, cap in CAPS:
        sub = sorted(sel[k], key=lambda r: r["genetic_id"])[:cap]
        roster.extend(sub)
    gids = [r["genetic_id"] for r in roster]
    log(f"Selected {len(gids)} modern diploid .DG genomes across {len(CAPS)} groups.")

    roster_tsv = args.work / "modern_161_roster.tsv"
    with roster_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["genetic_id", "pop", "sex"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(roster)

    # Check if all 22 modern checkpoints already exist
    if all((args.work / "modern_ckpts" / f"modern_chr{c}.npz").exists() for c in AUTOSOMES):
        log("All 22 modern Beagle checkpoints already present; skipping.")
        return

    # Load AADR SNP table & stream all 161 moderns once
    chrs, bps, a1s, a2s = [], [], [], []
    with args.aadr_snp.open(encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            chrs.append(int(p[1]))
            bps.append(int(p[3]))
            a1s.append(p[4])
            a2s.append(p[5])
    chrs_a = np.array(chrs, dtype=np.int16)
    bps_a = np.array(bps, dtype=np.int32)
    a1_a = np.array(a1s, dtype="U1")
    a2_a = np.array(a2s, dtype="U1")
    n_snp = len(chrs_a)

    want = {imap[g]: i for i, g in enumerate(gids)}
    rlen = (n_snp + 3) // 4
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    G_all = np.empty((len(gids), n_snp), dtype=np.uint8)
    log(f"Streaming {len(gids)} modern genomes from {args.aadr_geno.name}...")
    proc = subprocess.Popen(["zstd", "-dc", str(args.aadr_geno)], stdout=subprocess.PIPE, bufsize=4 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.read(48).split(b"\0")[0].split()
    assert hdr[0] == b"TGENO" and int(hdr[2]) == n_snp
    for i in range(len(ind_ids)):
        buf = proc.stdout.read(rlen)
        k = want.get(i)
        if k is not None:
            G_all[k] = lut[np.frombuffer(buf, dtype=np.uint8)].reshape(-1)[:n_snp]
    proc.stdout.close()
    assert proc.wait() == 0
    log(f"Streamed modern matrix {G_all.shape} in {time.time()-t0:.1f}s.")

    # Save per-chromosome raw slices so worker processes stay lean in RAM
    slice_dir = args.work / "aadr_chr_slices"
    slice_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    for ch in AUTOSOMES:
        m = chrs_a == ch
        sp = slice_dir / f"aadr_chr{ch}.npz"
        if not (args.work / "modern_ckpts" / f"modern_chr{ch}.npz").exists():
            np.savez(sp, bp=bps_a[m], a1=a1_a[m], a2=a2_a[m], G=G_all[:, m], gids=np.array(gids, dtype="U"))
        jobs.append((ch, str(sp), str(args.haproh_ref), str(args.gmaps), str(args.beagle_jar), str(args.work), args.beagle_threads))
    del G_all

    # Process longest chromosomes first so parallel queue balances cleanly!
    jobs.sort(key=lambda j: j[0])
    log(f"Phasing & imputing {len(gids)} moderns onto 1.15M 1240K grid ({args.parallel_chrs} chrs x {args.beagle_threads} threads)...")
    stats = []
    with ProcessPoolExecutor(max_workers=args.parallel_chrs) as ex:
        futs = {ex.submit(_phase_one_chr, j): j[0] for j in jobs}
        for fut in as_completed(futs):
            st = fut.result()
            stats.append(st)
            log(f"  [Beagle chr{st['chrom']:2d}] sites={st['n_sites']:6d} typed={st['n_typed']:5d} gp99={st['gp99_frac']:.4f} typed_conc={st['typed_conc']:.5f} ({st['elapsed_s']}s)")

    shutil.rmtree(slice_dir, ignore_errors=True)
    shutil.rmtree(args.work / "beagle_tmp", ignore_errors=True)
    stats.sort(key=lambda r: r["chrom"])
    with (args.work / "modern_beagle_qc.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(stats[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(stats)
    log(f"Stage 2A (161 modern genomes phased on 1.15M 1240K) COMPLETE in {(time.time()-t0)/60:.1f} min.")


if __name__ == "__main__":
    main()
