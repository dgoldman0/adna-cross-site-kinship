"""Run a public panel with labels stripped and compare the automatic, inferred-only results."""
import argparse
from pathlib import Path
import subprocess
import sys

from adaptive import PILOT_FILE
from background import DEST, RANKS
from benchmark import key, roster_path
from panels import ROOT, read, write


def check(folder, results, name):
    expected = {key(r): r for r in read(results/"pairs.tsv")
                if r["study"] == name and r["route"] == "1"}
    automatic = read(folder/"pairs.tsv")
    if len(expected) != len(automatic):
        raise ValueError("The automatic search changed")
    # A public panel omits withheld edges and forced checks. Inferred-only peers
    # are still reproducible, including their ordering for every joint positive.
    for row in automatic:
        ref = expected[key(row)]
        for k in ("route", "trigger", "flag", "original", "mismatch", "mismatch_tv", "total_cm",
                  "longest_cm", "joint", "passes", "votes", "retained_cm"):
            if row[k] != ref[k]:
                raise ValueError(f"Changed observation {key(row)}, {k}")
        for k in RANKS:
            if row["matched_"+k] != ref["inferred_"+k]:
                raise ValueError(f"Changed inferred comparison {key(row)}, {k}")
        if row["automatic"] != ref["inferred_exceptional"] or row["read_sites"] != "NA":
            raise ValueError("Changed automatic result")
    audit = {key(r): r["indices"] for r in read(results/"audit.tsv") if r["study"] == name
             and key(r) in expected and r["arm"] == "inferred"}
    if audit != {key(r): r["indices"] for r in read(folder/"audit.tsv") if r["arm"] == "matched"}:
        raise ValueError("Reference identities changed")
    print(name, "reproduced without labels,", len(automatic), "tested,", len(audit), "joint,",
          sum(int(r["automatic"]) for r in automatic), "stable and exceptional.", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", choices=("pooled", "medieval"), default="pooled")
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--results", type=Path, default=DEST)
    cli.add_argument("--work", type=Path, required=True, help="new scratch directory")
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    args = cli.parse_args()
    source = "pacific" if args.study == "pooled" else args.study
    roster = args.work/"roster.tsv"
    if roster.exists():
        raise ValueError("Use a new work directory")
    folder = args.work/"out"
    rows = read(roster_path(source))
    fields = [k for k in ("genetic_id", "master_id", "role", "damage") if k in rows[0]]
    write(roster, [{k: row[k] for k in fields} for row in rows])
    subprocess.run([sys.executable, "-B", str(ROOT/"background.py"), "--roster", str(roster),
                    "--archive", str(ROOT/"work"/(source+".npz")), "--out", str(folder),
                    "--cache", str(args.work/"measurements"), "--pilot", str(args.pilot),
                    "--snp", str(args.snp), "--workers", str(args.workers)], check=True)
    check(folder, args.results, args.study)
