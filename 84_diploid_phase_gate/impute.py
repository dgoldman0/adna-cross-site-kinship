"""Parallel single-sample GLIMPSE2 runner for Study 84 Modules 1 and 2."""

import argparse
import concurrent.futures
import subprocess
import time
from pathlib import Path

import numpy as np
import pysam
from common import (
    BCF,
    CHROMS,
    GL,
    M1_ARMS,
    M1_N,
    M2_ARMS,
    MAP,
    W,
    arm_tag,
    binomial_pl_arrays,
    save_tsv,
)


def write_input_bcf(path, head, core_lines, pl_strings):
    vcf = path.with_suffix(".vcf")
    with vcf.open("w") as f:
        f.write(head)
        for line, pl in zip(core_lines, pl_strings):
            f.write(f"{line}{pl}\n")
    subprocess.run([str(BCF), "view", "--no-version", "-Ob", "-o", str(path), str(vcf)], check=True)
    subprocess.run([str(BCF), "index", "-f", str(path)], check=True)
    vcf.unlink()


def pl_strings_from_reads(rc, ac):
    p0, p1, p2 = binomial_pl_arrays(rc, ac)
    return [f"{a},{b},{c}" for a, b, c in zip(p0.tolist(), p1.tolist(), p2.tolist())]


def pl_strings_from_1allele(x1):
    # Match Study 83 exact single-allele Phred likelihoods: 0,3,20 / 20,3,0 / 0,0,0
    code = ("0,3,20", "20,3,0", "0,0,0")
    return [code[j] for j in x1.tolist()]


def run_one_person(job):
    """Run all requested panels for one (module, chrom, depth, shuffled, person_idx)."""
    mod, c, depth, shuffled, idx, panels, out_root = job
    t0 = time.monotonic()
    folder = W / f"chr{c}"
    out_dir = Path(out_root) / f"chr{c}" / mod
    out_dir.mkdir(parents=True, exist_ok=True)

    with np.load(folder / "grid.npz") as g:
        p = g["p"]
    head = (folder / "head.txt").read_text()
    core = (folder / "core.txt").read_text().splitlines()
    region = f"{c}:{int(p[0])}-{int(p[-1])}"

    data_file = folder / (f"{mod}_data.npz")
    with np.load(data_file) as z:
        if depth == "1allele":
            key = "x1_shuf" if shuffled else "x1"
            pls = pl_strings_from_1allele(z[key][idx])
        else:
            suffix = "_shuf" if shuffled else ""
            dmap = {"0.5x": "05", "1.0x": "1", "2.0x": "2", "4.0x": "4", "full": "_full"}
            dk = dmap[depth]
            rc = z[f"r{dk}{suffix}"][idx]
            ac = z[f"a{dk}{suffix}"][idx]
            pls = pl_strings_from_reads(rc, ac)

    tag_in = f"{mod}_{depth}_{'shuf_' if shuffled else ''}{idx}"
    src = out_dir / f"in_{tag_in}.bcf"
    write_input_bcf(src, head, core, pls)

    n_runs = 0
    for panel in panels:
        atag = arm_tag(depth, panel, shuffled)
        npz_path = out_dir / f"{atag}_{idx}.npz"
        dest = out_dir / f"tmp_{atag}_{idx}.bcf"
        ref = folder / ("omit.bcf" if panel == "omit" else f"{mod}_include.bcf")
        seed = 8400000 + (0 if mod == "m1" else 500000) + 10000 * c + 1000 * (
            ["1allele", "0.5x", "1.0x", "2.0x", "4.0x", "full"].index(depth)
        ) + (500 if shuffled else 0) + idx
        cmd = [
            str(GL),
            "--input-gl",
            str(src),
            "--reference",
            str(ref),
            "--map",
            str(MAP / f"chr{c}.b37.gmap.gz"),
            "--input-region",
            region,
            "--output-region",
            region,
            "--threads",
            "1",
            "--seed",
            str(seed),
            "--output",
            str(dest),
        ]
        log_path = out_dir / f"tmp_{atag}_{idx}.log"
        with log_path.open("w") as lf:
            subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, check=True)
        pysam.set_verbosity(0)
        with pysam.VariantFile(str(dest)) as vf:
            gt = np.empty((len(p), 2), dtype=np.int8)
            gp = np.empty((len(p), 3), dtype=np.float32)
            j = -1
            for j, v in enumerate(vf):
                assert v.pos == p[j]
                gt[j] = v.samples[0]["GT"]
                gp[j] = v.samples[0]["GP"]
            assert j + 1 == len(p) and np.all((gt == 0) | (gt == 1)) and np.isfinite(gp).all()
            assert np.allclose(gp.sum(1), 1.0, atol=0.003)
        np.savez(npz_path, gt=gt, gp=gp)
        dest.unlink()
        csi = Path(str(dest) + ".csi")
        if csi.exists():
            csi.unlink()
        log_path.unlink()
        n_runs += 1

    src.unlink()
    src_csi = Path(str(src) + ".csi")
    if src_csi.exists():
        src_csi.unlink()
    return mod, c, depth, int(shuffled), idx, n_runs, round(time.monotonic() - t0, 4)


def build_jobs(chroms, modules, out_root, pilot=False):
    jobs = []
    if "m1" in modules:
        # Group panels sharing identical input BCF
        grouped = {}
        for d, p, sh in M1_ARMS:
            if pilot and (d not in ("1allele", "2.0x") or sh):
                continue
            grouped.setdefault((d, sh), []).append(p)
        n_people = 4 if pilot else M1_N
        for c in chroms:
            for (d, sh), panels in grouped.items():
                for idx in range(n_people):
                    jobs.append(("m1", c, d, sh, idx, tuple(panels), str(out_root)))
    if "m2" in modules:
        grouped = {}
        for d, p in M2_ARMS:
            if pilot and d not in ("1allele", "2.0x"):
                continue
            grouped.setdefault(d, []).append(p)
        n_people = 2 if pilot else 15
        for c in chroms:
            for d, panels in grouped.items():
                for idx in range(n_people):
                    jobs.append(("m2", c, d, False, idx, tuple(panels), str(out_root)))
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--chroms", type=int, nargs="+", default=list(CHROMS))
    ap.add_argument("--modules", nargs="+", default=["m1", "m2"])
    ap.add_argument("--out-root", default=str(W / "imp"))
    ap.add_argument("--timing-name", default="timing")
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args()
    assert 1 <= args.workers <= 16

    chroms = [22] if args.pilot else args.chroms
    jobs = build_jobs(chroms, args.modules, args.out_root, pilot=args.pilot)
    total_gl = sum(len(j[5]) for j in jobs)
    print(f"Launching {len(jobs)} input groups ({total_gl} GLIMPSE2 runs) on {args.workers} workers", flush=True)

    t0 = time.monotonic()
    rows = []
    done_gl = 0
    with concurrent.futures.ProcessPoolExecutor(args.workers) as pool:
        for rec in pool.map(run_one_person, jobs):
            rows.append(rec)
            done_gl += rec[5]
            if len(rows) % 100 == 0 or len(rows) == len(jobs):
                elapsed = time.monotonic() - t0
                rate = done_gl / max(elapsed, 1e-6)
                eta = (total_gl - done_gl) / max(rate, 1e-6)
                print(
                    f"progress {done_gl}/{total_gl} runs ({len(rows)}/{len(jobs)} groups) "
                    f"elapsed={elapsed:.1f}s rate={rate:.2f}/s eta={eta:.1f}s",
                    flush=True,
                )
    wall = time.monotonic() - t0
    print(f"DONE {total_gl} GLIMPSE2 runs in {wall:.2f}s ({wall / max(1, total_gl):.4f}s/run wall)", flush=True)
    if not args.pilot:
        save_tsv(args.timing_name, "module chr depth shuffled idx n_runs seconds", rows)


if __name__ == "__main__":
    main()
