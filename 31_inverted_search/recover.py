"""One replay per distinct review item, shared by all rules choosing it."""
from argparse import ArgumentParser
import multiprocessing as mp
from time import monotonic
from pathlib import Path
import numpy as np
from common import people, OUT, read, write, require
from loci import ordered, edges_for, outside, state_table
from clock import AGES, REPS, test_integral, masks, trials, correct
from detection import check_core
from calibrate import calibrate, core_span


def simulate(item):
    key = item["key"]
    members = [ID[n] for n in item["people"].split(",")]
    tips = [TIPS[i] for i in members]
    t = int(item["tile"])
    refs = outside(DATA["peers"], DATA["groups"], BOUNDS[t, 0], members)
    sides, offset = masks(G, S, members, refs, EDGES[t], tips, item)
    trace = core_span(G, S, members, refs, BOUNDS[t]) if EXTRA else None
    stats, detected = check_core(G, S, DATA, COUNTS, TABLE, members, BOUNDS[t], item, trace)
    core = dict(key=key, trials=REPS, **stats)
    rows, validation = [], []
    for stress in (False, True):
        scores, endpoints = trials(key, tips, sides, offset, stress)
        if EXTRA:
            validation.extend(calibrate(key, tips, sides, offset, stress, scores))
        for j in (2, 1):
            young, old = correct(scores, j)
            a, b = correct(endpoints, j)
            rows.append(dict(key=key, stress=int(stress), older=int(AGES[j]), per_class=REPS,
                young=int(young.sum()), old=int(old.sum()), exact_young=int(a.sum()), exact_old=int(b.sum()),
                found_young=int((young & detected).sum()), found_old=int((old & detected).sum())))
    return core, rows, trace, validation


def run(work, out, workers, sample, extra):
    global G, S, ID, TIPS, BOUNDS, EDGES, TABLE, COUNTS, DATA, EXTRA
    EXTRA = extra
    start = monotonic()
    test_integral()
    out.mkdir(parents=True, exist_ok=False)
    G, S = ordered(work)
    TIPS = people()
    ID = {t["master_id"]:i for i,t in enumerate(TIPS)}
    BOUNDS = np.load(work/"bounds.npy")
    grid = {int(r["tile"]):(int(r["chrom"]),int(r["lo"])) for r in read(OUT/"grid.tsv")}
    EDGES = edges_for(grid, S)
    TABLE = state_table()
    with np.load(work/"sweep.npz") as f:
        COUNTS = f["count"]
    for policy, expected in (("regional", 107), ("pooled", 108)):
        with np.load(work/(policy+".npz")) as f:
            DATA = {k:f[k] for k in ("peers","groups")}
        rows = {r["key"]:r for r in read(OUT/(policy+"_shortlist.tsv"))}
        require(len(rows)==expected, "Changed review budget")
        keys = sorted(rows)
        if sample:
            keys = keys[::12]
        cores, scores, spans, tests = [], [], [], []
        with mp.get_context("fork").Pool(workers) as pool:
            for core, block, trace, validation in pool.imap(simulate, (rows[k] for k in keys)):
                cores.append(core)
                scores.extend(block)
                if extra:
                    spans.append(dict(key=core["key"],**trace))
                    tests.extend(validation)
                if len(cores)%25==0 or len(cores)==len(keys):
                    print(policy, len(cores), "of", len(keys), round(monotonic()-start, 2), "seconds", flush=True)
        write(out/(policy+"_recovery.tsv"),scores)
        write(out/(policy+"_detection.tsv"),cores)
        if extra:
            write(out/(policy+"_spans.tsv"), spans)
            write(out/(policy+"_validation.tsv"), tests)


if __name__=="__main__":
    ap=ArgumentParser()
    for k in ("work","out"):
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--workers",type=int,default=6,choices=range(1,9))
    ap.add_argument("--sample", action="store_true",help="Replay every twelfth item for verification")
    ap.add_argument("--extra", action="store_true",help="Add the secondary validation trials and screen audit")
    a=ap.parse_args()
    run(a.work,a.out,a.workers,a.sample,a.extra)
