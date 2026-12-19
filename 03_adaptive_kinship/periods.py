"""Fit both Pacific periods with independent markers and with pooled marker statistics."""
import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np

from adaptive import run, PILOT_FILE
from benchmark import OUT, roster_path
from panels import ROOT, load_panel, read, write, digest

WORK = ROOT / "work" / "periods"
REPORT = OUT / "periods"
PERIODS = ("early", "late")


def original(study, snp):
    roster, archive = roster_path(study), ROOT / "work" / f"{study}.npz"
    if [x["sha256"] for x in read(OUT / study / "sources.tsv")] != [
            digest(f) for f in (roster, archive, snp)]:
        raise ValueError(f"Rebuild the {study} reference before comparing fits")
    return load_panel(roster, archive, snp)


def split_inputs():
    rows = read(roster_path("pacific"))
    source = ROOT / "work/pacific.npz"
    with np.load(source, allow_pickle=False) as z:
        ids, packed, snp_hash = z["genetic_id"], z["packed_mat"], z["snp_sha256"]
        if list(ids) != [r["genetic_id"] for r in rows]:
            raise ValueError("Pooled rows are out of order")
    for period, n in zip(PERIODS, (79, 223)):
        use = [i for i, r in enumerate(rows) if r["period"] == period]
        if sum(rows[i]["role"] == "PRIMARY" for i in use) != n:
            raise ValueError("Unexpected period size")
        # No date, location or family information passes to either independent fit.
        write(WORK/f"{period}.tsv", [{c: rows[i][c] for c in
              ("genetic_id", "master_id", "role", "damage")} for i in use])
        np.savez(WORK/f"{period}.npz", genetic_id=ids[use], packed_mat=packed[use],
                 snp_sha256=snp_hash)


def separate(period, snp):
    return load_panel(WORK/f"{period}.tsv", WORK/f"{period}.npz", snp)


def fixed(panel, period):
    """Only the people contributing to background estimation change here."""
    use = [i for i, r in enumerate(panel.rows) if r["period"] == period]
    return replace(panel, rows=[panel.rows[i] for i in use], g=panel.g[use])


def cache(name):
    return WORK / f"{name}.moments.npz"


def main(snp, pilot):
    WORK.mkdir(parents=True, exist_ok=True)
    pooled = original("pacific", snp)
    split_inputs()
    for period in PERIODS:
        panel = separate(period, snp)
        restricted = fixed(pooled, period)
        if [r["genetic_id"] for r in panel.rows] != [r["genetic_id"] for r in restricted.rows]:
            raise ValueError("Independent and fixed panel rows differ")
        for name, p in ((period, panel), (period+"_fixed", restricted)):
            print(name, flush=True)
            # A restricted panel shares source hashes with the full panel. Never
            # reuse a pooled cache or record it as a separately extracted sample.
            run(p, REPORT / name, cache(name) if name == period else None, pilot,
                WORK / f"{name}.pairs.tsv")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    args = cli.parse_args()
    main(args.snp, args.pilot)
