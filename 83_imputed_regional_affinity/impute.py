"""One GLIMPSE2 process per sample, identical inputs for each donor swap."""

import concurrent.futures
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pysam
from common import ARMS, BCF, CHROMS, GL, HAP, MAP, REGIONS, SIZE, W, donors, save


def bcf(path, header, rows):
    text = path.with_suffix(".vcf")
    with text.open("w") as f:
        f.write(header)
        f.writelines(rows)
    subprocess.run([BCF, "view", "--no-version", "-Ob", "-o", path, text], check=True)
    subprocess.run([BCF, "index", "-f", path], check=True)
    text.unlink()


def prepare(c, folder, pilot=False):
    folder.mkdir(parents=True, exist_ok=True)
    names, _, take, swap = donors()
    with h5py.File(HAP / f"chr{c}.hdf5") as h:
        ids = dict(zip(h["samples"][:].astype(str), range(len(h["samples"]))))
        p = h["variants/POS"][:]
        g = h["calldata/GT"][:][:, [ids[x] for x in names]]
        r = h["variants/REF"][:].astype(str).ravel()
        a = h["variants/ALT"][:, 0].astype(str)
        cm = h["variants/MAP"][:].astype(float) * 100
    m = (np.char.str_len(r) == 1) & (np.char.str_len(a) == 1) & (r != a)
    m &= (g.min((1, 2)) >= 0) & (g.max((1, 2)) <= 1)
    m &= g[:, take].min((1, 2)) < g[:, take].max((1, 2))
    m &= g[:, swap].min((1, 2)) < g[:, swap].max((1, 2))
    if pilot:
        m &= (p >= 25000000) & (p < 35000000)
    idx = np.flatnonzero(m)
    p, r, a, cm, g = p[m], r[m], a[m], cm[m], g[m]
    assert (np.diff(p) > 0).all() and len(p) > 500
    freq = g.mean((1, 2))
    head = f"##fileformat=VCFv4.2\n##contig=<ID={c}>\n"
    core = [f"{c}\t{x}\t.\t{y}\t{z}\t.\tPASS\t.\t" for x, y, z in zip(p, r, a)]
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
    for arm, ix in [("include", take), ("omit", swap)]:
        if pilot and arm == "omit":
            continue
        h = (
            head
            + '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="Chromosome count">\n'
        )
        h += '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n'
        h += cols + "\t".join(names[ix]) + "\n"
        enc = np.array([b"0|0\t", b"0|1\t", b"1|0\t", b"1|1\t"])
        strings = enc[2 * g[:, ix, 0] + g[:, ix, 1]]
        bcf(
            folder / f"{arm}.bcf",
            h,
            (
                s[:-2]
                + f"AC={count};AN={2 * len(ix)}\tGT\t"
                + v.tobytes().decode()[:-1]
                + "\n"
                for s, v, count in zip(core, strings, g[:, ix].sum((1, 2)))
            ),
        )
    h = (
        head
        + '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred genotype likelihoods">\n'
    )
    (folder / "head").write_text(h + cols + "ancient\n")
    (folder / "core").write_text("".join(s + "PL\t\n" for s in core))
    np.savez(
        folder / "grid.npz",
        p=p,
        r=r,
        a=a,
        cm=cm,
        idx=idx,
        freq=freq,
        inc=g[:, take].mean((1, 2)),
        om=g[:, swap].mean((1, 2)),
    )
    print("grid", c, len(p), flush=True)


def one(job):
    c, i, folder, arms, pilot = job
    start = time.monotonic()
    with np.load(folder / "grid.npz") as z:
        p = z["p"]
    head = (folder / "head").read_text()
    core = (folder / "core").read_text().splitlines()
    code = ["0,3,20\n", "20,3,0\n", "0,0,0\n"]
    region = f"{c}:{p[0]}-{p[-1]}"
    if pilot:
        x = np.random.default_rng(99).integers(-1, 2, len(p))
    for source in ("observed", "perm", "tv"):
        group = [
            a
            for a in arms
            if ("perm" if "shuffle" in a else "tv" if a == "tv" else "observed")
            == source
        ]
        if not group:
            continue
        if not pilot:
            x = np.load(folder / f"{source}.npy", mmap_mode="r")[i]
        src = folder / f"input_{i}.bcf"
        bcf(src, head, (line + code[j] for line, j in zip(core, x)))
        for arm in group:
            dest = folder / f"{arm}_{i}.bcf"
            ref = "omit" if "omit" in arm else "include"
            cmd = [
                GL,
                "--input-gl",
                src,
                "--reference",
                folder / f"{ref}.bcf",
                "--map",
                MAP / f"chr{c}.b37.gmap.gz",
                "--input-region",
                region,
                "--output-region",
                region,
                "--threads",
                "1",
                "--seed",
                str(830000 + 1000 * c + i),
                "--output",
                dest,
            ]
            with dest.with_suffix(".log").open("w") as log:
                subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
            pysam.set_verbosity(0)
            with pysam.VariantFile(str(dest)) as z:
                gt = np.empty((len(p), 2), dtype="i1")
                gp = np.empty((len(p), 3), dtype="f4")
                for j, v in enumerate(z):
                    assert v.pos == p[j]
                    gt[j] = v.samples[0]["GT"]
                    gp[j] = v.samples[0]["GP"]
                assert (
                    j + 1 == len(p)
                    and np.all((gt == 0) | (gt == 1))
                    and np.isfinite(gp).all()
                )
                assert np.allclose(gp.sum(1), 1, atol=0.003)
            np.savez(folder / f"{arm}_{i}.npz", gt=gt, gp=gp)
        src.unlink()
        Path(str(src) + ".csi").unlink()
    return time.monotonic() - start


if __name__ == "__main__":
    if sys.argv[1] == "pilot":
        for c in (20, 22):
            folder = W / f"pilot{c}"
            prepare(c, folder, True)
            print("seconds", c, one((c, 0, folder, ARMS[:1], True)), flush=True)
    else:
        n = int(sys.argv[1])
        assert 1 <= n <= 16
        jobs = [
            (c, i, W / str(c), ARMS, False)
            for c in CHROMS
            for i in range(2 * len(REGIONS) * SIZE)
        ]
        rows = []
        with concurrent.futures.ProcessPoolExecutor(n) as pool:
            for j, elapsed in enumerate(pool.map(one, jobs)):
                c, i, *_ = jobs[j]
                rows.append((c, i, round(elapsed, 4)))
                if j % 50 == 0:
                    print("completed", j + 1, len(jobs), flush=True)
        save("timing", "chrom index seconds", rows)
