"""Compare the Saipan pair against simulated pedigrees and observed local controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import tempfile
from time import monotonic

import numpy as np
from scipy.spatial import cKDTree

from toolkit import OUT
from panels import digest, write
from pedigree_model import (CONDITIONS, FIELDS, RUNS, SEED, SIZE, engine, models,
                            profiles, simulate, theoretical)
from pedigree_scan import collect
from pedigree_checks import matched_controls, overlap_check

DEST = OUT/"pedigree"
SCALE = np.array([200., 200., 6., 40.])
NTEST = 512


def vector(values):
    return np.sqrt(np.asarray(values)/SCALE)


def features(row):
    return [float(row[k]) for k in FIELDS]


def distances(tree, values):
    return tree.query(values, k=[64], workers=1)[0].ravel()


def tail(cal, distances):
    return (len(cal)+1-np.searchsorted(cal, distances, side="left"))/(len(cal)+1)


def check_transmission(model, truth, size):
    def pair(x):
        return [round(float(y), 8) for y in x]
    expected = np.array(theoretical(model))
    actual = truth/size
    mean = actual.mean(axis=0)
    se = actual.std(axis=0, ddof=1)/np.sqrt(len(actual))
    if np.any(np.abs(mean-expected) > 6*se+1e-8):
        raise ValueError(f"Transmission mismatch for {model[0]}")
    return dict(model=model[0], replicates=len(actual), expected_one=expected[0],
                observed_one=pair(mean)[0], se_one=pair(se)[0], expected_two=expected[1],
                observed_two=pair(mean)[1], se_two=pair(se)[1])


def experiments(pool, lib, g, observations, background, proxy, start):
    main, tv, single = observations
    arms = [(main, .01), (main, .003), (tv, .01), (single, 0.)]
    banks = np.empty((4, 3, SIZE, g.size), np.float32)

    def generate(k):
        index, state = divmod(k, 3)
        obs, error = arms[index]
        value = profiles(obs, state, error, SEED+k)
        banks[index, state] = value
        total = value[:, obs.counts > 0].astype(float).sum(axis=1)
        return dict(bank=("reads", "lower_error", "tv", "single")[index], copies=state,
                    replicates=SIZE, error=error, sites=len(obs.idx),
                    mean_log_ratio=round(float(total.mean()), 5),
                    sha256=sha256(value.tobytes()).hexdigest())

    bank_records = list(pool.map(generate, range(12)))
    print("Generated observation banks", round(monotonic()-start, 1), "seconds", flush=True)

    def evaluate(job):
        idx, model = job
        seed = SEED+100+idx
        result, truth = simulate(lib, g, banks, background, proxy, model, seed)
        checks = check_transmission(model, truth, g.size)
        checks.update(seed=seed, sha256=sha256(result.tobytes()+truth.tobytes()).hexdigest())
        return checks, result*[.5, .5, 1., .5]

    trials, checks = {}, []
    for k, (check, result) in enumerate(pool.map(evaluate, enumerate(models())), 1):
        trials[check["model"]] = result
        checks.append(check)
        if k in (1, 10, 20, 31):
            print(k, "models", round(monotonic()-start, 1), "seconds", flush=True)
    return trials, checks, bank_records

def summarize(pool, tables, trials):
    scans = {r["arm"]: features(r) for r in tables["scans"]}
    controls = [r for r in tables["local"] if r["group"] not in ("background", "linked")]
    n = RUNS//2
    # Use separate reference and calibration simulations. For cross-model
    # confusion the query simulations are held out from the reference bank.
    queries = vector([trials[m][n:n+NTEST, 0] for m in trials]).reshape(-1, 4)

    def check(job):
        h, arm, name = job
        values = trials[name][:, h]
        std = vector(values)
        tree = cKDTree(std[:n])
        cal = np.sort(distances(tree, std[n:]))
        selected = arm if arm in scans else "reads"
        target = scans[selected]
        delta = distances(tree, vector([target]))[0]
        count = int(n-np.searchsorted(cal, delta, side="left"))
        p = (1+count)/(1+n)
        result = dict(arm=arm, model=name, calibration=n, farther=count, tail=round(p, 7),
                      compatible=int(p >= .05), distance=round(float(delta), 7))
        for idx, label in enumerate(FIELDS):
            lo, mid, hi = np.percentile(values[:, idx], [5, 50, 95])
            result.update({label: target[idx], label+"_05": round(float(lo), 3),
                           label+"_50": round(float(mid), 3), label+"_95": round(float(hi), 3)})
        refs, overlap = [], []
        if arm == "single":
            fit = tail(cal, distances(tree, vector([features(r) for r in controls])))
            for row, rate in zip(controls, fit, strict=True):
                refs.append(dict(id1=row["id1"], id2=row["id2"], group=row["group"], model=name,
                                 tail=round(float(rate), 7), compatible=int(rate >= .05)))
        if arm == "reads":
            cross = tail(cal, distances(tree, queries)).reshape(len(trials), NTEST)
            for other, distances_ in zip(trials, cross, strict=True):
                overlap.append(dict(generated=other, tested=name, held_out=NTEST,
                                    compatible=int((distances_ >= .05).sum())))
        return result, refs, overlap

    tests = [(i, a, m) for i, a in enumerate(CONDITIONS) for m in trials]
    checks = list(pool.map(check, tests))
    tables.update(fits=[r[0] for r in checks], controls=[row for _, v, _ in checks for row in v],
                  confusion=[row for _, _, v in checks for row in v])


def run(args):
    if not args.replay and args.out.exists() and any(args.out.iterdir()):
        raise ValueError("Use fresh output or --replay")
    start = monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        lib = engine(tmp)
        tables, g, obs, background, proxy, controls, samples = collect(args.snp, lib, args.workers)
        with ThreadPoolExecutor(args.workers) as pool:
            trials, tables["transmission"], tables["banks"] = experiments(
                pool, lib, g, obs, background, proxy, start)
            summarize(pool, tables, trials)
            matched_controls(pool, lib, g, controls, background, proxy, tables,
                             (features, vector, distances, tail))
            print("Matched all control masks", round(monotonic()-start, 1), "seconds", flush=True)
            overlap_check(pool, lib, g, obs, samples, background, proxy, tables)
        for name, rows in tables.items():
            original = args.out/(name+".tsv")
            target = Path(tmp)/original.name if args.replay else original
            write(target, rows)
            if args.replay and digest(original) != digest(target):
                raise ValueError(f"Replay mismatch in {name}")
    if {f.stem for f in args.out.glob("*.tsv")} != set(tables):
        raise ValueError("Result inventory changed")
    print(len(tables), "tables", "reproduced" if args.replay else "written",
          round(monotonic()-start, 1), "seconds", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=DEST)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    cli.add_argument("--replay", action="store_true")
    run(cli.parse_args())
