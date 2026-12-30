"""Follow-up selected after the original results. Independent pedigrees, fits and thresholds."""

import hashlib
import multiprocessing as mp
import sys
import time
from collections import defaultdict
from pathlib import Path

import estimate as est
import numpy as np
from evidence import layout, membership
from generate import array_digest
from panel import SEED
from simulate82 import FIRST, STOP, Panel
from sources import save, versions

START = 6000
VIEWS = ("phase8", "error10", "error25", "masked2", "single8", "sparse8")
SETTINGS = [(100, v) for v in VIEWS]
EXTRA = est.COMPARE + [("changing", "pairs"), ("pairs", "sites")]


def one(seed):
    dest, retries = panel.genomes(seed, 12, START+FIRST)
    nodes, truth, province, left, right = layout(82000+seed, 12)
    ids = membership(left, right, 8)
    sparse, _, x, single = panel.observe(dest[2], seed, 12, 100, left, right, add_single=True)
    rng = np.random.default_rng([SEED, 31, seed])
    # Reuse switches and errors in the corresponding substitute samples.
    slots = np.arange(28)
    slots[8:12] -= 4
    slots[16:20] -= 4
    slots[24+left] = 20 + right
    rows = (16*slots[:, None]+np.arange(16)).ravel()
    swaps = rng.random(sparse.shape, dtype="f")[rows]
    errors = (rng.random(x.shape, dtype="f") < .005)[rows]
    masked = np.where(sparse[:, None] >= 0, x ^ errors, -1).astype("i1")
    assert np.array_equal(masked[:, 0] < 0, single < 0)
    results = []
    for j, name in enumerate(VIEWS):
        if j <= 2:
            ix = (swaps < (0., .1, .25)[j])[:, None, :]
            data = np.where(ix, x[:, ::-1], x)
            assert np.array_equal(data[:, 0]+data[:, 1], x[:, 0]+x[:, 1])
        else:
            data = (masked, single, sparse)[j-3]
        pc = (panel.project(data)-panel.pc0)/panel.sd
        results.append(panel.features(data, pc, ids, nodes, SEED+211*seed))
    features, counts = [np.stack(t) for t in zip(*results)]
    assert np.array_equal(features[0, ..., :19], features[1, ..., :19])
    assert np.array_equal(features[0, ..., :19], features[2, ..., :19])
    assert np.array_equal(counts[4], counts[5])
    f = work / f"sample_{seed}.npz"
    np.savez(f, features=features, counts=counts, truth=truth, province=province)
    return [seed, 12, retries, hashlib.sha256(dest.tobytes()).hexdigest(), array_digest(f)]


def evaluate(i):
    return est.evaluate(i, SETTINGS, EXTRA)


def main(root, workers):
    global panel, work
    start = time.monotonic()
    versions()
    panel, work = Panel(root), root
    rows = []
    with mp.get_context("fork").Pool(workers) as pool:
        for row in pool.imap(one, range(START, START+STOP)):
            rows.append(row)
            if len(rows) % 384 == 0:
                print("phase networks", len(rows), round(time.monotonic()-start, 3), flush=True)
    out = root / "out"
    save(out / "phase_hashes.tsv", "seed drift redraws genomes_sha256 evidence_sha256", rows)
    tables = defaultdict(list)
    est.data = {"main": est.load(root, "phase", tables["positions"], (START, START+STOP, 12))}
    est.cal_draws, est.weights = est.prepare_boot()
    with mp.get_context("fork").Pool(min(workers, len(SETTINGS))) as pool:
        for parts in pool.imap(evaluate, range(len(SETTINGS))):
            for k, records in parts.items():
                tables[k].extend(records)
    for name, rows in tables.items():
        if name == "scores":
            assert len({r[-1] for r in rows if r[2] == "sites" and r[1] in VIEWS[:3]}) == 1
        if name not in ("positions", "scores"):
            for r in rows:
                r[2] = "phase"
        save(out / f"phase_{name}.tsv", est.HEAD[name], rows)
    print("phase seconds", round(time.monotonic()-start, 3), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))
