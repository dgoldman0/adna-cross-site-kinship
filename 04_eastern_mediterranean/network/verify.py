"""Audit the Mediterranean handoff and regenerate compact evidence in memory."""
import argparse
import json
import os
import subprocess
import sys

from build import build, FAMILY, OUT, PAIR, SEARCH
from snapshot import ROOT, STUDY, read, require


def check_panel():
    files = build()
    for name, data in files.items():
        require(data == (OUT / name).read_bytes(), name)
    panel = [json.loads(line) for line in files["panel.jsonl"].splitlines()]
    people = {r["id"]: r for r in panel if r["kind"] == "person"}
    links = [r for r in panel if r["kind"] == "link"]
    require(len(panel) == 30 and len(people) == 12 and len(links) == 17, "panel size")
    require({k for k, r in people.items() if r["root"]} ==
            {"I14820.AG", "I14844.AG", "VEN015.AG", "I26709.AG"}, "origins")
    require({k for k, r in people.items() if r["reserved"]} == set(), "reservations")
    require({(r["a"], r["b"]) for r in links} == {FAMILY}, "new or missing family")
    require(len({r["ref"] for r in links}) == 17, "segment references")
    require(len({r["span"][0] for r in links}) == 13, "chromosomes")
    for row in links:
        c, x, y, a, b = row["span"]
        require(c != 18 and 0 < x < y and float(b) - float(a) >= 12, row)
    windows = read(OUT / "pending.tsv")
    require({(r["recent"], r["earlier"]) for r in windows} == {PAIR}, "review pair")
    require([(r["window"], r["chrom"], r["start_cm"], r["end_cm"]) for r in windows] ==
            [("W0147", "3", "57", "69"), ("W0148", "3", "61", "73")], "pending windows")
    require(all(r["usable"] == "2" and r["regional_result"] == "asymmetric" and
                float(r["short_scan_cm"]) == 0 for r in windows), "earlier assessments")
    raw = read(ROOT / "eastern_mediterranean/04_erfurt_connections/outputs/direct/pairs.tsv")
    pairs = {(r["id1"], r["id2"]) for r in raw if r["id2"] in FAMILY}
    require(len(pairs) == 82 and not any(int(r["joint"]) for r in raw
                                       if r["id2"] in FAMILY), "prior comparison")
    require(all(r["id"] in people for r in read(SEARCH / "people.tsv") if r["origin"] == "1"),
            "missing origin")
    print("Verified the frozen inputs, 12 profiles, 17 intervals within one known family, "
          "82 earlier comparisons and two open windows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--studies", action="store_true", help="also run all seven compact audits")
    args = parser.parse_args()
    check_panel()
    if args.studies:
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
        for n in range(8, 15):
            [folder] = (ROOT / "eastern_mediterranean").glob(f"{n:02d}_*")
            subprocess.run([sys.executable, "-B", "verify.py"], cwd=folder, env=env, check=True)
        subprocess.run([sys.executable, "-B", "figure.py", "--check"],
                       cwd=ROOT / STUDY, env=env, check=True)
