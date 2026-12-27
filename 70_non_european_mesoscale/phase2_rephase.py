"""Second estimate of phase from the 3,121 modern genomes alone, on observed markers."""
import gzip
import subprocess
import time

from cyvcf2 import VCF
import numpy as np

from phase2_common import JAR, OUT, PANEL, WORK, roster, write


def rephase(ch):
    start = time.monotonic()
    core, samples = roster()
    ids = [m["genetic_id"] for m in samples]
    data = np.load(WORK / f"slices/core{ch}.npz")
    all_ids = list(data["gids"])
    assert all_ids == [r["genetic_id"] for r in core]
    idx = [all_ids.index(g) for g in ids]
    bp, a1, a2, g = [data[k] for k in ("bp", "a1", "a2", "G")]
    folder = WORK / "typed"
    folder.mkdir(exist_ok=True)
    dest = folder / f"chr{ch}.npz"
    vcf = folder / f"chr{ch}.vcf"
    pmap = folder / f"chr{ch}.map"
    with gzip.open(PANEL / f"gmaps/chr{ch}.b37.gmap.gz", "rt") as src, pmap.open("w") as f:
        next(src)
        for line in src:
            p = line.split()
            f.write(f"{ch}\t.\t{p[2]}\t{p[0]}\n")
    positions, indexes, counts = np.unique(bp, return_index=True, return_counts=True)
    strings = np.array([b"\t0/0", b"\t0/1", b"\t1/1", b"\t./."], dtype="S4")
    # AADR counts A1. Write A2 as REF and preserve A1 counts in the result.
    lookup = {}
    with vcf.open("wb") as f:
        f.write(("##fileformat=VCFv4.2\n" + f"##contig=<ID={ch}>\n" +
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n' +
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                 "\t".join(all_ids) + "\n").encode())
        for j in indexes[counts == 1]:
            if not (a1[j] in "ACGT" and a2[j] in "ACGT" and a1[j] != a2[j]):
                continue
            lookup[bp[j]] = j
            f.write(f"{ch}\t{bp[j]}\t.\t{a2[j]}\t{a1[j]}\t.\tPASS\t.\tGT".encode())
            f.write(strings[g[:, j]].tobytes() + b"\n")
    prefix = folder / f"typed{ch}"
    with prefix.with_suffix(".out").open("w") as log:
        subprocess.run(["java", "-Xmx8g", "-XX:ActiveProcessorCount=3", "-XX:+UseSerialGC", "-jar",
                        JAR, f"gt={vcf}", f"map={pmap}", f"out={prefix}", "seed=71",
                        "nthreads=3"], stdout=log, stderr=subprocess.STDOUT, check=True)
    out = np.full((len(bp), len(ids), 2), -1, dtype=np.int8)
    handle = VCF(str(prefix) + ".vcf.gz", samples=ids)
    order = [handle.samples.index(m) for m in ids]
    for record in handle:
        j = lookup[record.POS]
        assert record.REF == a2[j] and record.ALT == [a1[j]]
        calls = np.asarray(record.genotypes)[order]
        assert calls[:, 2].all()
        out[j] = calls[:, :2]
    seen = (out >= 0).all(axis=2) & (g[idx].T < 3)
    n = int(seen.sum())
    concordance = float((out.sum(axis=2)[seen] == g[idx].T[seen]).mean())
    assert concordance >= .995 and n >= .90 * (g[idx] < 3).sum()
    np.savez_compressed(dest, gt=out, gids=ids, bp=bp)
    vcf.unlink()
    return dict(chrom=ch, panel=len(all_ids), markers=len(lookup), compared=n,
                concordance=concordance, elapsed_s=round(time.monotonic() - start, 2))


if __name__ == "__main__":
    rows = []
    for ch in (20, 8):
        rows.append(rephase(ch))
        print(rows[-1], flush=True)
        write(OUT / "p2_rephase_qc.tsv", rows)
