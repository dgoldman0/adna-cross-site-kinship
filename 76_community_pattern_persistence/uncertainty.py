"""Descriptive intervals for carrier counts and site contributions in the frozen test bank.

Added after viewing the primary summaries. All contrasts and groups are retained at four selected times.
"""
import argparse
from pathlib import Path
import numpy as np

from communities import ARMS
from observe import MOMENTS
from prepare import CONTRASTS, check, table
from simulate import TEST, END, fingerprint
from summarize import interval


def comparisons(folder):
    checks = (folder / "stream_hashes.tsv").read_text().splitlines()
    for name in CONTRASTS:
        raw = dict(np.load(folder / (name+".npz"), allow_pickle=False))
        check(f"{name}\thistories\t{fingerprint(raw)}" in checks, "Different simulation results")
        data = raw["traces"][TEST:END]
        for i, arm in enumerate(ARMS):
            parent = ARMS.index(arm.split("_to_")[0]) if "_to_" in arm else 0
            for generation in (10, 11, 14, 20):
                for metric in ("complete", "two_plus", "within", "between", "excess"):
                    x = data[:, :, generation-1, :, MOMENTS.index(metric)]
                    for group in range(4):
                        y = x[:, :, group-1] if group else x.mean(axis=2)
                        yield (name, arm, generation, group or "all", metric, len(y), *interval(y[:, i]),
                               ARMS[parent], *interval(y[:, i]-y[:, parent]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    table(args.folder / "uncertainty.tsv",
          "contrast arm generation group metric n mean lo hi reference difference diff_lo diff_hi",
          comparisons(args.folder))
