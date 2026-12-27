"""Retrieve only the registered nuclear data and verify every transfer before use."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import time

from phase2_common import OUT, RUNS, TOOLS, WORK, sha, write
from stage2_ancient_bam_and_ibd import file_hashes

HERE = WORK / "source"
ARIA = TOOLS / "mamba_bio/bin/aria2c"
SAM = TOOLS / "mamba_bio/bin/samtools"
DUMP = TOOLS / "mamba_sra/bin/sam-dump"


def fetch(rec):
    run = rec["run"]
    if run.startswith("HRR"):
        filename = f"{run}.bam"
        url = f"https://download.cncb.ac.cn/gsa-human/{rec['study']}/{run}/{filename}"
    else:
        filename = f"{run}.sra"
        url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    target = HERE / filename
    partial = HERE / (filename + ".part")
    started = time.monotonic()
    if not target.exists():
        print("Retrieving", rec["sample"], url, flush=True)
        for attempt in range(150):
            rc = subprocess.run([ARIA, "-x", "4", "-s", "4", "-k", "2M",
                                 "--file-allocation=none", "--max-tries=2", "--retry-wait=3",
                                 "--timeout=20", "--connect-timeout=10", "--continue=true",
                                 "--auto-file-renaming=false", "--lowest-speed-limit=20K",
                                 "--summary-interval=30", "--console-log-level=warn",
                                 "--show-console-readout=false", "-d", HERE, "-o", partial.name, url]).returncode
            if rc == 0 and partial.exists() and not Path(str(partial) + ".aria2").exists():
                break
            print("Transfer retry", attempt + 1, "exit", rc, flush=True)
            time.sleep(min(4 + attempt // 20, 10))
        else:
            raise RuntimeError(f"Incomplete transfer of {run}")
    md5, digest, size = file_hashes(target if target.exists() else partial)
    if size != int(rec["size_bytes"]) or md5 != rec["md5"]:
        raise ValueError(f"Unverified archive file {run} {size} {md5}")
    if not target.exists():
        partial.replace(target)
    print("Verified", run, size, digest, flush=True)
    return dict(**rec, url=url, sha256=digest), target, time.monotonic() - started


def rebuild(sra, dest):
    """Keep the original SRA Normalized file. Require alignments and full headers."""
    probe = subprocess.run([DUMP, "--header", "--aligned-region", "MT:1-1", sra],
                           capture_output=True, text=True, check=True)
    contigs = []
    for line in probe.stdout.splitlines():
        if line.startswith("@SQ\t"):
            d = dict(p.split(":", 1) for p in line.split("\t")[1:] if ":" in p)
            if d["SN"].removeprefix("chr") in {str(i) for i in range(1, 23)} | {"X", "MT", "M"}:
                contigs.append((d["SN"], d["LN"]))
    assert len(contigs) >= 23
    def dump(item):
        name, n = item
        part = HERE / ("EPS001." + name + ".bam")
        with subprocess.Popen([DUMP, "--header", "--aligned-region", f"{name}:1-{n}", sra],
                              stdout=subprocess.PIPE) as proc:
            result = subprocess.run([SAM, "view", "-b", "-o", part, "-"], stdin=proc.stdout)
            proc.stdout.close()
            if proc.wait() or result.returncode:
                raise RuntimeError("Alignment reconstruction failed on " + name)
        return part
    with ThreadPoolExecutor(2) as pool:
        parts = list(pool.map(dump, contigs))
    temp = dest.with_suffix(".building.bam")
    subprocess.run([SAM, "cat", "-o", temp] + parts, check=True)
    subprocess.run([SAM, "quickcheck", temp], check=True)
    temp.replace(dest)
    for p in parts:
        p.unlink()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples", nargs="*")
    args = ap.parse_args()
    HERE.mkdir(parents=True, exist_ok=True)
    if set(args.samples) - {r["sample"] for r in RUNS}:
        ap.error("Unregistered sample")
    for rec in RUNS:
        sid = rec["sample"]
        if args.samples and sid not in args.samples:
            continue
        meta = HERE / f"{sid}.json"
        result, raw, dt = fetch(rec)
        bam = HERE / (rec["run"] + ".bam")
        if raw != bam and not bam.exists():
            rebuild(raw, bam)
        subprocess.run([SAM, "quickcheck", bam], check=True)
        result.update(bam_sha256=sha(bam), bam_bytes=bam.stat().st_size)
        if meta.exists() and json.loads(meta.read_text()) != result:
            raise ValueError("Changed source " + sid)
        meta.write_text(json.dumps(result, indent=2))
        print("Ready", sid, "transfer and verification seconds", round(dt, 1), flush=True)
    paths = [HERE / (r["sample"] + ".json") for r in RUNS]
    if all(p.is_file() for p in paths):
        write(OUT / "p2_sources.tsv", [json.loads(p.read_text()) for p in paths])


if __name__ == "__main__":
    main()
