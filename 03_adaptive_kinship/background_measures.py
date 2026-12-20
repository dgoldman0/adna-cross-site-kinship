"""Compute ordinary and repeated segment lengths before consulting control labels."""
import argparse
from functools import partial
import hashlib
import os
from pathlib import Path
import tempfile
import time

import numpy as np

from adaptive import PILOT_FILE, PILOT_HASH
from panels import ROOT, digest, read, write
from regional import STUDIES
from study_paths import regional_dir
from regional_segments import frozen_context
from stability import inspect, worker_pool

CAP = 50000
SEED = 20261219
CACHE = ROOT/"work/background"
NUMERIC = ("index", "total", "longest", "joint", "passes", "votes", "retained")


def plan(p, data, fixed=()):
    """The reference sample is chosen before routing or adding diagnostic comparisons."""
    n = len(data["i"])
    sample = np.ones(n, bool)
    if n > CAP:
        sample[:] = False
        rng = np.random.Generator(np.random.PCG64(SEED))
        sample[rng.choice(n, CAP, replace=False)] = True
    route = (data["z"][0] >= 1.5) & (data["z"][1] >= .5)
    if np.any(data["trigger"] & ~route):
        raise ValueError("Wider search omitted an original trigger")
    manual = np.zeros(n, bool)
    ids = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
    for row in fixed:
        i, j = sorted((ids[row["id1"]], ids[row["id2"]]))
        a, b = np.searchsorted(data["i"], (i, i+1))
        k = a+np.searchsorted(data["j"][a:b], j)
        if k == b or data["j"][k] != j:
            raise ValueError("Missing frozen diagnostic comparison")
        manual[k] = True
    return sample, route, manual


def fingerprint(p, result, data, pilot):
    if digest(pilot) != PILOT_HASH:
        raise ValueError("Unknown segment engine")
    h = hashlib.sha256((p.fingerprint()+PILOT_HASH).encode())
    for fn in ("stability.py", "stability_rules.py", "regional_segments.py", "marker_priority.c",
               "location.py", "adaptive.py", "background_measures.py"):
        h.update((ROOT/fn).read_bytes())
    for arr in (result.overlap, result.adjustment, result.predictions, result.reason, data["i"],
                data["j"], data["index"], data["factor"], data["ratio"]):
        h.update(str((arr.shape, arr.dtype)).encode())
        h.update(np.ascontiguousarray(arr).view(np.uint8))
    return h.hexdigest()


def load_block(path, keys):
    if digest(path) != path.with_suffix(".sha256").read_text().strip():
        raise ValueError("Changed marker checkpoint")
    rows = read(path)
    for row in rows:
        for k in NUMERIC:
            row[k] = int(row[k])
    if [r["index"] for r in rows] != keys:
        raise ValueError("Unexpected checkpoint pair order")
    return rows


def measure(name, panel, result, data, masks, pilot, workers, cache):
    selected = np.flatnonzero(np.logical_or.reduce(masks))
    signature = fingerprint(panel, result, data, pilot)
    schedule = hashlib.sha256(selected.astype("<i8").tobytes()).hexdigest()
    folder = cache/name/signature/schedule
    folder.mkdir(parents=True, exist_ok=True)
    records = {}
    print(name, "scorable, reference sample, routed, diagnostic, total measurements",
          len(data["i"]), *(int(mask.sum()) for mask in masks), len(selected), flush=True)
    todo = []
    for start in range(0, len(selected), 1000):
        keys = selected[start:start+1000].tolist()
        path = folder/f"part-{start:06}.tsv"
        if path.exists() and path.with_suffix(".sha256").exists():
            records.update((r["index"], r) for r in load_block(path, keys))
        else:
            todo.append((keys, path))
    if todo:
        started = time.monotonic()
        with worker_pool(name, panel, result, data, pilot, workers) as pool:
            for order, (keys, path) in enumerate(todo):
                rows = pool.map(partial(inspect, background=True), keys, chunksize=4)
                tmp = path.with_suffix(f".{os.getpid()}.tmp")
                write(tmp, rows)
                tmp.replace(path)
                path.with_suffix(".sha256").write_text(digest(path)+"\n")
                records.update((r["index"], r) for r in load_block(path, keys))
                if order % 5 == 0 or order == len(todo)-1:
                    print(name, len(records), "completed after", round(time.monotonic()-started),
                          "seconds", flush=True)
    return dict(sorted(records.items()))


def benchmark_data(name, args):
    p, result, data = frozen_context(name, args.snp)
    checks = read(regional_dir(name)/"checks.tsv")
    masks = plan(p, data, checks)
    records = measure(name, p, result, data, masks, args.pilot, args.workers, args.cache)
    return p, result, data, masks, records, checks


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", required=True, type=Path)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--cache", type=Path, default=CACHE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=12)
    args = cli.parse_args()
    for study in STUDIES:
        benchmark_data(study, args)
