"""Exercise the ordinary public-panel command with the pooled benchmark labels removed."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

import toolkit
from adaptive import PILOT_FILE
from benchmark import roster_path, key
from panels import ROOT, read, write
from study_paths import regional_dir
from stability import DEST


def check(path, benchmark=DEST):
    calls = {key(r): r for r in read(regional_dir("pooled")/"checks.tsv") if r["new_pass"] == "1"}
    pairs = read(path/"pairs.tsv")
    if len(pairs) != len(calls):
        raise ValueError("Wrong number of triggers")
    for r in pairs:
        ref = calls.pop(key(r))
        if (r["trigger"] != "1" or r["original"] != ref["plain_regional"] or any(
                r[field] != ref["new_"+field] for field in ("ratio", "z", "z_tv"))):
            raise ValueError("Trigger or baseline changed when labels were removed")
    keep = {key(r) for r in pairs if r["joint"] == "1"}
    for table in ("pairs", "draws", "tracks"):
        simulated = [dict(r, study="pooled") for r in read(path/(table+".tsv")) if key(r) in keep]
        expected = [r for r in read(benchmark/(table+".tsv")) if r["study"] == "pooled"
                    and (r["trigger"] == "1" if table == "pairs" else key(r) in keep)]
        if expected != simulated:
            raise ValueError("Public command disagrees with benchmark in "+table)
    summary, = read(path/"summary.tsv")
    all_pairs, = [r for r in read(benchmark/"summary.tsv") if r["study"] == "pooled" and r["group"] == "all"]
    if dict(summary, study="pooled") != all_pairs:
        raise ValueError("Public screen summary changed")
    print("Pooled fit reproduced without labels or caches.", len(pairs), "triggers,", len(keep),
          "joint positives,", summary["screen_priority_votes_11"], "stable.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    args = cli.parse_args()
    with tempfile.TemporaryDirectory(dir=ROOT/"work") as work:
        roster = Path(work)/"roster.tsv"
        folder = Path(work)/"out"
        fields = ("genetic_id", "master_id", "role", "damage")
        write(roster, [{k: r[k] for k in fields} for r in read(roster_path("pacific"))])
        subprocess.run([sys.executable, "-B", str(ROOT/"stability.py"), "--roster", str(roster),
                        "--archive", str(ROOT/"work/pacific.npz"), "--out", str(folder),
                        "--pilot", str(args.pilot), "--snp", str(args.snp),
                        "--workers", str(args.workers)], check=True)
        check(folder)
