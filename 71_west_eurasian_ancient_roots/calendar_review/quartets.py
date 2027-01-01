"""Compare unordered pairs of intact carrier-control units, retaining the time band."""
from collections import Counter
from pathlib import Path
import sys

import numpy as np


def observations(path):
    out = {}
    with np.load(path, allow_pickle=False) as arrays:
        for label in arrays.files:
            pattern, method, band = label.rsplit("_", 2)
            for row in arrays[label]:
                a, b, c, d = map(int, row[:4])
                key = (method, pattern, *sorted(((a, b), (c, d))))
                if key in out:
                    raise ValueError(key)
                out[key] = band, row[4:]
    return out


def compare(before, after):
    counts = Counter()
    for chrom in range(1, 23):
        filename = f"chr{chrom:02d}.npz"
        left, right = [observations(folder / filename) for folder in (before, after)]
        for key in left.keys() | right.keys():
            old, new = left.get(key), right.get(key)
            if old and new and not np.array_equal(old[1][:-1], new[1][:-1], equal_nan=True):
                raise ValueError(f"Changed agreement on identical people and markers: {key}")
            counts[key[0], old[0] if old else "-", new[0] if new else "-"] += 1
    print("method\told_band\tnew_band\tusable_quartets")
    for key, value in sorted(counts.items()):
        print(*key, value, sep="\t")


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
