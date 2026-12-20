"""Post-screen identity diagnostic for the six sampled people from the Chincha Valley."""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np

from assemble import OUT, prepare, read, write, digest


def check(folder):
    """Compare all representations on one fixed mask within each pair of master IDs."""
    if not __debug__:
        raise ValueError("Run without -O for source checks")
    pins = {r["input_id"]: r["sha256"] for r in read(OUT / "inputs.tsv")}
    for name in (prepare.ANNO, prepare.IND, prepare.SNP, prepare.GENO):
        if digest(folder / name) != pins[name]:
            raise ValueError(name)
    people = {p["master_id"]: p for p in read(OUT / "people.tsv")
              if p["doi"].endswith("/pnas.2005965117")}
    with (folder / prepare.IND).open() as f:
        index = {s.split()[0]: i for i, s in enumerate(f)}
    with (folder / prepare.ANNO).open() as f:
        metadata = {r[0]: r for r in csv.reader(f, delimiter="\t") if r[2] in people and r[0] in index}
    selected = [dict(genetic_id=g, source_row=index[g]) for g in metadata]
    with (folder / prepare.SNP).open() as f:
        autosomal = np.array([1 <= int(s.split()[1]) <= 22 for s in f])
    if len(people) != 6 or len(selected) != 11:
        raise ValueError("Unexpected number of people or assays")
    packed = prepare.stream_aadr(folder / prepare.GENO, len(index), len(autosomal), selected)
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    calls = {g: lut[raw].reshape(-1)[:len(autosomal)] for g, raw in packed.items()}
    result = []
    for a, b in combinations(sorted(calls), 2):
        x, y = metadata[a][2], metadata[b][2]
        keep = autosomal.copy()
        for g, v in calls.items():
            if metadata[g][2] in (x, y):
                keep &= (v == 0) | (v == 2)
        count = int(keep.sum())
        mismatches = int(np.count_nonzero(calls[a][keep] != calls[b][keep]))
        result.append(dict(id_a=a, id_b=b, master_a=x, master_b=y, status_a=metadata[a][47],
                           status_b=metadata[b][47], primary_a=int(a == people[x]["genetic_id"]),
                           primary_b=int(b == people[y]["genetic_id"]), markers=count,
                           mismatches=mismatches, fraction=round(mismatches/count, 7)))
    write(OUT / "chincha.tsv", result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, help="Public AADR cache directory")
    check(cli.parse_args().folder)
