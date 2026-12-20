"""Public-archive measurements only. Family rankings are evaluated separately."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np

from cohort import (ANNO, GENO, IND, SNP, MODES, PANELS, ROOT, choose, require, sha, sources, write)

sys.path[:0] = [str(ROOT / d) for d in ("02_pacific", "03_adaptive_kinship", "08_joint_pedigrees")]
from prepare import stream_aadr
from observations import Archive
from pedigree_model import engine, grid, infer, observation, probabilities


class ValidationArchive(Archive):
    def __init__(self, raw, path, rows, snp):
        # The Study 8 decoder accepts a packed matrix with its assay order.
        names = [r["assay"] for r in rows]
        ids = {r["assay"]: r["person"] for r in rows}
        people = {r["person"]: dict(family=r["person"], representative=str(int(r["role"] == "reference")))
                  for r in rows}
        np.savez(path, genetic_id=np.asarray(names), packed_mat=np.stack([raw[k] for k in names]))
        self.decode(path, snp, people, {"panel": list(people)}, ids,
                    sum(r["role"] == "reference" for r in rows))


def profile(a, b, chrom, index):
    c = chrom[index]
    n = np.bincount(c, minlength=23)[1:]
    d = np.bincount(c[a[index] != b[index]], minlength=23)[1:]
    return tuple(f"{x}/{y}" for x, y in zip(d, n, strict=True))


def measure(panel, rows, raw, temp, lib, pool, snp):
    p = ValidationArchive(raw, temp / (panel + ".npz"), rows, snp)
    g = grid(p)
    transitions = SimpleNamespace(tv=~p.tv, chrom=p.chrom, cm=p.cm)
    refs = p.ones, p.zeros
    tests = sorted(r["person"] for r in rows if r["role"] == "family")

    def run(q):
        x, y = q
        a, b = p.data[x], p.data[y]
        result = dict(panel=panel, a=x, b=y)
        both = np.flatnonzero((a < 2) & (b < 2))
        full = profile(a, b, p.chrom, both)
        thin = ("0/0",) * 22
        for mode in MODES:
            try:
                obs = observation(lib, transitions if mode == "ts" else p, g, refs, a, b, tv=mode != "all")
            except ValueError as error:
                if str(error) != "No markers":
                    raise
                result["n_" + mode], result[mode] = 0, "NA"
                continue
            if mode == "all":
                thin = profile(a, b, p.chrom, obs.idx)
            else:
                require(np.all(p.tv[obs.idx] == (mode == "tv")), "Marker partition")
            _, stats = infer(lib, g, obs.score)
            result["n_" + mode], result[mode] = len(obs.idx), stats["total8"]
        result["raw_by_chr"] = ",".join(full)
        result["thinned_by_chr"] = ",".join(thin)
        return result

    return list(pool.map(run, combinations(tests, 2)))


def run(archive, out):
    start = monotonic()

    def report(*items):
        print(round(monotonic() - start, 1), "s", *items, flush=True)

    provenance = list(sources(archive))
    n, people, labels, inventory = choose(archive / ANNO, archive / IND)
    report("Verified public source digests and", len(people), "identities")
    out.mkdir(parents=True, exist_ok=False)
    for name, rows in [("inputs", provenance), ("people", people), ("controls", labels),
                       ("inventory", inventory)]:
        write(out, name, rows)
    with (archive / SNP).open("rb") as f:
        markers = sum(1 for _ in f)
    selected = [dict(source_row=r["source_row"], genetic_id=r["assay"]) for r in people]
    raw = stream_aadr(archive / GENO, n, markers, selected)
    report("Read selected public samples", len(raw), "markers", markers)
    results = []
    with TemporaryDirectory(dir=out.parent) as work, ThreadPoolExecutor(4) as pool:
        lib = engine(work)
        probabilities(46)
        probabilities(121)
        for panel in PANELS:
            rows = [r for r in people if r["panel"] == panel]
            data = measure(panel, rows, raw, Path(work), lib, pool, archive / SNP)
            report(panel, len(data), "comparisons")
            results.extend(data)
    require(len(results) == 3636, "Missing comparisons")
    write(out, "measurements", results)
    report("Measurement SHA-256", sha(out / "measurements.tsv"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    run(args.archive, args.out)
