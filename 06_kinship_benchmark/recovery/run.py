"""Run the three pinned engines on coded calls only, with separate completion records."""
import argparse
from contextlib import chdir
from datetime import datetime, timezone
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from calibrate import check, convert, digest, load_panel, MAP, read, roundtrip, write
from audit_calibration import direct_counts
from plink_screen import distances


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def capacity(work, gib, threads):
    while True:
        info = Path("/proc/meminfo").read_text().splitlines()
        available = int(next(r for r in info if r.startswith("MemAvailable:")).split()[1])/2**20
        if (available >= 30+gib and shutil.disk_usage(work).free >= 110*10**9 and
                os.getloadavg()[0]+threads <= 28):
            print(utc(), "available GiB", round(available, 1), "load", os.getloadavg()[0])
            return
        print(utc(), "waiting for capacity")
        time.sleep(60)


def prepare(base, snp, plink):
    p = load_panel(base/"panel.tsv", base/"panel.npz", snp)
    args = SimpleNamespace(size=len(p.rows), snp=snp, stage="roundtrip")
    with chdir(base):
        convert(args, p)
        roundtrip(args, p)
        with open("calls.bim") as f, snp.open() as marker:
            # Independently verify EIGENSTRAT orientation and the genetic map.
            for idx, row in enumerate(f):
                c, name, cm, bp, a2, a1 = row.split()
                check(name == f"M{idx}" and int(c) == p.chrom[idx] and int(bp) == p.bp[idx]
                      and np.isclose(float(cm), p.cm[idx]), "Map order")
                for x in marker:
                    _, chrom, _, pos, left, right = x.split()
                    if (int(chrom), int(float(pos))) == (int(c), int(bp)):
                        check((left, right) == (a1, a2), "Alleles")
                        break
                else:
                    raise ValueError("Marker missing")
        check(idx+1 == len(p.bp), "BIM count")
        subprocess.run([plink, "--bfile", "calls", "--distance", "square", "bin", "1-ibs",
                        "flat-missing", "--threads", "4", "--memory", "4096", "--out", "pairs"],
                       check=True, stdout=subprocess.DEVNULL)
        ov, diff = direct_counts(p)
        x = distances(base, ov)
        use = ov > 0
        check(np.array_equal(x[use], diff[use]/ov[use]), "PLINK differs from integer counts")
        np.savez("direct.npz", ov=ov.astype(np.int32), diff=diff.astype(np.int32))
        print(base.name, len(p.rows), len(p.bp), "verified BED and PLINK")


def sweep(base, snp, pilot):
    import scan
    # Keep the individual draw records that the standard sweep reduces to votes.
    execute = scan.execute

    def capture(*args, **kwargs):
        batch = execute(*args, **kwargs)
        draws = [r for _, selections, _, _ in batch for r in selections]
        if draws:
            write(base/"draws.tsv", draws)
        return batch

    scan.execute = capture
    try:
        scan.run("panel", snp, 4, pilot, work=base)
    finally:
        scan.execute = execute


def verify_lock(base):
    rec, = read(base/"prepared.tsv")
    for file, name in (("panel.npz", "packed"), ("panel.tsv", "roster")):
        check(digest(base/file) == rec[name+"_sha256"], "Coded roster or packed input changed")


def run(a):
    check(os.getpriority(os.PRIO_PROCESS, 0) == 15, "Require low priority")
    pins = {r["input_id"]: r["sha256"] for r in read(HERE/"outputs/inputs.tsv")}
    for tool in (a.pilot, a.plink, a.tools/"READ2.py", a.snp):
        check(digest(tool) == pins[tool.name], "Software or map differs from manifest")
    check(digest(a.snp) == MAP, "Marker version")
    for fit in read(a.coded/"fits.tsv"):
        name = fit["panel"]
        if name[0] != a.population or fit["status"] != "fit":
            continue
        base = a.coded/name
        verify_lock(base)
        record = base/(a.stage+".done.tsv")
        if record.exists():
            for r in read(record):
                check(digest(base/r["file"]) == r["sha256"], "Checkpoint changed")
            continue
        if a.stage != "prepare":
            for r in read(base/"prepare.done.tsv"):
                check(digest(base/r["file"]) == r["sha256"], "Conversion changed")
        need = 56 if a.stage == "read" and name == "V0" else 28 if a.stage == "read" and name == "V1" else 8
        capacity(base, need, 1 if a.stage == "read" else 4)
        start = utc()
        print(start, name, a.stage, "started")
        if a.stage == "prepare":
            prepare(base, a.snp, a.plink)
            files = ["calls.bed", "calls.bim", "calls.fam", "conversion.tsv",
                     "direct.npz", "pairs.mdist.bin", "pairs.mdist.id"]
        elif a.stage == "read":
            with (base/"read.log").open("a") as log:
                subprocess.run([a.tools/".venv/bin/python", "-Bu", a.tools/"READ2.py", "-i", "calls"],
                               check=True, cwd=base, stdout=log, stderr=subprocess.STDOUT)
            files = ["Read_Results.tsv"]
        else:
            sweep(base, a.snp, a.pilot)
            files = [str(p.relative_to(base)) for p in sorted((base/"panel").iterdir())
                     if p.is_file() and not p.name.endswith("moments.npz")]
            if (base/"draws.tsv").is_file():
                files.append("draws.tsv")
        end = utc()
        write(record, [dict(file=file, sha256=digest(base/file), started=start, finished=end)
                       for file in files])
        print(end, name, a.stage, "complete")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("population", choices=("S", "V"))
    cli.add_argument("stage", choices=("prepare", "read", "sweep"))
    for name in ("coded", "snp", "plink", "tools", "pilot"):
        cli.add_argument("--"+name, type=Path, required=True)
    run(cli.parse_args())
