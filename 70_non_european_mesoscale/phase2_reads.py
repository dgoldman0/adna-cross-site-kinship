"""Audit sequenced samples, mask damage, count typed alleles and impute focal burials."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

import h5py
import numpy as np
import pysam

from phase2_common import AADR, HAP, PANEL, RUNS, TOOLS, WORK, sha, write
import stage2_ancient_bam_and_ibd as s52

BIO = TOOLS / "mamba_bio/bin"
SAM = str(BIO / "samtools")
FA = Path(os.environ["REF"]) / "refs/hs37d5/hs37d5.fa"
s52.pysam = pysam
s52.h5py = h5py


def prepare(rec, threads):
    sid = rec["sample"]
    src = WORK / "source"
    meta = json.loads((src / f"{sid}.json").read_text())
    raw = src / (rec["run"] + ".bam")
    assert all(meta[k] == v for k, v in rec.items()) and sha(raw) == meta["bam_sha256"]
    folder = WORK / "filtered"
    folder.mkdir(exist_ok=True)
    masked = folder / f"{sid}.masked.bam"
    report = folder / f"{sid}.json"
    if report.exists():
        qc = json.loads(report.read_text())
        assert qc["masked_sha256"] == sha(masked)
        return masked, qc
    clean = folder / f"{sid}.mq30.bam"
    with pysam.AlignmentFile(raw, "rb") as bam:
        assert bam.get_reference_length("chr1" if "chr1" in bam.references else "1") == 249250621
        order = bam.header.to_dict().get("HD", {}).get("SO", "unknown")
    print(sid, "original sort", order, flush=True)
    view = [SAM, "view", "-F", "0xF04", "-q", "30"]
    if order == "coordinate":
        subprocess.run(view + ["-@", str(min(3, threads-1)), "-b", "-o", clean, raw], check=True)
    else:
        with subprocess.Popen(view + ["-u", raw], stdout=subprocess.PIPE) as src_proc:
            subprocess.run([SAM, "sort", "-@", str(min(3, threads-1)), "-o", clean, "-"],
                           stdin=src_proc.stdout, check=True)
            if src_proc.wait():
                raise RuntimeError("Failed BAM filtering")
    # Seven bases on all nine, including EPS001 (unrecorded UDG, 29% terminal damage).
    args = dict(sample_id=sid, genetic_id=rec["genetic_id"], site=sid, era="historical", non_udg=True)
    info = s52.audit_and_mask_bam(args, clean, masked, FA, SAM, threads)
    info.update(original_sort=order, masked_sha256=sha(masked))
    report.write_text(json.dumps(info, indent=2))
    return masked, info


def pileup(job):
    bam, ch = job
    with np.load(WORK / f"slices/ancient{ch}.npz") as sl:
        pos, a1, a2 = sl["bp"], sl["a1"], sl["a2"]
    # Count only unambiguous genomic positions. Encode as [A2 reads, A1 reads].
    unique, idx, counts = np.unique(pos, return_index=True, return_counts=True)
    lut = {int(pos[i])-1: int(i) for i in idx[counts == 1]
           if a1[i] in "ACGT" and a2[i] in "ACGT" and a1[i] != a2[i]}
    calls = np.zeros((len(pos), 2), dtype=np.uint32)
    with pysam.AlignmentFile(bam, "rb") as reads:
        for col in reads.pileup(str(ch), stepper="all", min_base_quality=30, min_mapping_quality=30):
            i = lut.get(col.reference_pos)
            if i is None:
                continue
            bases = [b.upper() for b in col.get_query_sequences()]
            calls[i] = (bases.count(a2[i]), bases.count(a1[i]))
    return ch, calls


def majority(counts):
    return np.where(counts[:, 0] == counts[:, 1], -1, (counts[:, 1] > counts[:, 0]).astype(int))


def identity(rec, raw):
    same, total = np.zeros(len(RUNS), int), np.zeros(len(RUNS), int)
    n_sites = 0
    for c in range(1, 23):
        s = np.load(WORK / f"slices/ancient{c}.npz")
        assert list(s["gids"]) == [r["genetic_id"] for r in RUNS]
        counts = raw[str(c)]
        n_sites += int((counts.sum(axis=1) > 0).sum())
        g = majority(counts)
        ref = s["G"]
        valid = (g >= 0) & s["tv"] & ((ref == 0) | (ref == 2))
        same += (valid & (ref == 2*g)).sum(axis=1)
        total += valid.sum(axis=1)
    rates = same / np.maximum(total, 1)
    me = RUNS.index(rec)
    rows = [dict(sample=rec["sample"], compared=r["sample"], sites=n, agreements=a,
                 concordance=round(v, 6)) for r, n, a, v in zip(RUNS, total, same, rates)]
    write(WORK / f"identity/{rec['sample']}.tsv", rows)
    alt = np.max(np.delete(rates, me))
    print("Identity", rec["sample"], total[me], rates[me], "runner up", alt)
    if total[me] < 1000 or rates[me] <= alt:
        raise ValueError("Ambiguous sample assignment")
    return dict(covered=n_sites, tv_compared=total[me], tv_concordance=round(rates[me], 6),
                best_other=round(alt, 6))


def crosswalk(ch):
    """Map directly observed A1/A2 genotypes onto the Phase 3 hapROH grid."""
    with h5py.File(HAP / f"chr{ch}.hdf5") as hf:
        pos = hf["variants/POS"][:]
        ref = s52.decode_allele_arr(hf["variants/REF"][:])
        alt = s52.decode_allele_arr(hf["variants/ALT"][:])
    with np.load(WORK / f"slices/ancient{ch}.npz") as sl:
        bp, a1, a2 = sl["bp"], sl["a1"], sl["a2"]
    x, i, j = np.intersect1d(bp, pos, return_indices=True)
    unique = np.isin(x, np.unique(bp, return_counts=True)[0][np.unique(bp, return_counts=True)[1] == 1])
    same = (a1[i] == alt[j]) & (a2[i] == ref[j])
    reverse = (a1[i] == ref[j]) & (a2[i] == alt[j])
    ok = (same | reverse) & unique
    return i[ok], j[ok], reverse[ok]


def audit_gp(sid):
    own = [r["sample"] for r in RUNS].index(sid)
    total = high = n = same = grid = 0
    with np.load(WORK / f"checkpoints/{sid}.npz") as z:
        for ch in range(1, 23):
            i, j, flip = crosswalk(ch)
            gp = z[f"gp_{ch}"]
            grid += len(gp)
            total += int(np.isfinite(gp).all(axis=1).sum())
            high += int((gp.max(axis=1) >= .99).sum())
            with np.load(WORK / f"slices/ancient{ch}.npz") as sl:
                g = sl["G"][own, i].astype(int)
                valid = sl["tv"][i] & ((g == 0) | (g == 2))
            both = valid & ((gp[j, 0] >= .99) | (gp[j, 2] >= .99))
            n += int(both.sum())
            same += int((np.where(flip, 2-g, g)[both] == gp[j].argmax(axis=1)[both]).sum())
    return dict(grid_sites=grid, called=total, gp99=high, gp99_frac=round(high/total, 6),
                concordant_tv=same, compared_tv=n, tv_agreement=round(same/n, 6),
                eligible=int(high/total >= .65 and same/n >= .99))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples", nargs="+", choices=[r["sample"] for r in RUNS])
    ap.add_argument("--workers", required=True, type=int)
    args = ap.parse_args()
    assert 1 <= args.workers <= 16
    with (AADR / "v66.p1_1240K.aadr.PUB.anno").open(errors="replace") as f:
        anno = {a[0]: a for a in (line.rstrip("\n").split("\t") for line in f)
                if a[0] in {r["genetic_id"] for r in RUNS}}
    assert len({a[2] for a in anno.values()}) == len(RUNS)
    for rec in RUNS:
        sid = rec["sample"]
        if sid not in args.samples:
            continue
        tic = time.monotonic()
        a = anno[rec["genetic_id"]]
        assert rec["doi"] in a[7] and a[2] == sid
        bam, qc = prepare(rec, args.workers)
        dst = WORK / "counts" / f"{sid}.npz"
        dst.parent.mkdir(exist_ok=True)
        if not dst.exists():
            with ProcessPoolExecutor(args.workers) as pool:
                data = {str(ch): counts for ch, counts in pool.map(pileup, [(bam, c) for c in range(1, 23)])}
            tmp = dst.with_suffix(".new.npz")
            np.savez_compressed(tmp, **data)
            tmp.replace(dst)
        with np.load(dst) as raw:
            stats = identity(rec, raw)
        qc.update(master=a[2], sex=a[30], markers=a[26], library=a[44], counts_sha256=sha(dst), **stats)
        write(WORK / f"reports/{sid}.tsv", [qc])
        if rec not in RUNS[:2]:
            continue
        stats = s52.impute_one_genome(sid, a[30], bam, WORK, TOOLS / "glimpse2", PANEL,
                                      HAP, str(BIO / "bcftools"), args.workers)
        gp = audit_gp(sid)
        gp.update(sample=sid, elapsed_min=stats["glimpse2_min"],
                  sha256=sha(WORK / f"checkpoints/{sid}.npz"))
        print(gp, "total minutes", round((time.monotonic()-tic)/60, 2))
        write(WORK / f"reports/{sid}_gp.tsv", [gp])


if __name__ == "__main__":
    main()
