"""Exploratory check after the phase repeat. Add only fixed pairs at one distance."""

import multiprocessing as mp
import sys
import time
from pathlib import Path

import estimate as est
import numpy as np
from panel import BINS
from phase import SETTINGS as PHASE
from phase import START
from simulate82 import FIRST, SETTINGS, STOP, TEST, TRAIN
from sources import read, save, versions


def measure(task):
    name, k, gap, view = task
    x, _, edges, _ = bank[name]
    y = edges[:, :, 0, :, :, None] & edges[:, :, 1, :, None, :]
    rows = []
    for model in ("sites", *BINS):
        keys = est.M if model == "sites" else est.M + [model+"_pair"]
        s, _, columns = est.fit(x[:, k], edges, keys)
        score = np.minimum(s[:, :, 0, :, :, None], s[:, :, 1, :, None, :])
        maxima = np.where(y, -np.inf, score).max((1, 2, 3, 4))[TRAIN:FIRST]
        threshold = np.sort(maxima)[est.K-1]
        cut = np.partition(maxima[est.cal_draws], est.K-1, axis=1)[:, est.K-1]
        call, truth = score[FIRST:] > threshold, y[FIRST:]
        correct = (call[:, 0] & truth[:, 0]).sum((1, 2, 3))
        errors = (call & ~truth).reshape(TEST, 5, -1).sum(2)
        recall = correct/2
        estimates = est.uncertainty(score[FIRST:], truth, cut, recall, recall)[2]
        if model == "sites":
            reference, n0 = estimates, correct.sum()
            assert n0 == expected[name, str(gap), view]
            continue
        rows.append([name, gap, view, model, columns, n0, correct.sum(), errors[:, 0].sum(),
                     (errors > 0).any(1).sum(), est.rate(correct.sum()-n0, 2*TEST),
                     *est.intervals(estimates-reference), threshold, est.digest(s)])
    return rows


if __name__ == "__main__":
    versions()
    begin = time.monotonic()
    root, workers = Path(sys.argv[1]), int(sys.argv[2])
    out = root / "out"
    bank = {"main": est.load(root, "main", []), "phase": est.load(root, "phase", [], (START, START+STOP, 12))}
    expected = {(r["set"], r["gap"], r["view"]): int(r["hits"])
                for file in ("performance", "phase_performance") for r in read(out / (file+".tsv"))
                if r["method"] == "sites" and r["target"] == "corridor" and r["history"] == "turnover"}
    est.cal_draws, est.weights = est.prepare_boot()
    tasks = [(name, k, gap, view) for name, settings in [("main", SETTINGS), ("phase", PHASE)]
             for k, (gap, view) in enumerate(settings)]
    with mp.get_context("fork").Pool(workers) as pool:
        rows = [row for group in pool.map(measure, tasks) for row in group]
    save(out / "pairs_only.tsv",
         "set gap view distance columns baseline hits wrong any_error_seeds gain low high cutoff edge_sha256", rows)
    print("fixed pairs", round(time.monotonic()-begin, 3), flush=True)
