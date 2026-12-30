"""Run paired bank(s) of complete 20-generation community histories."""
import argparse
import hashlib
from multiprocessing import get_context
from pathlib import Path
import sys
from time import monotonic

import numpy as np

from communities import ARMS, SWITCHES, histories, switch_rates
from observe import evaluate, template_draw
from prepare import VERSIONS, CONTRASTS, check, table

SCALE, TEST, END = 128, 384, 640


def replicate(seed):
    templates = template_draw(DATA, seed)
    traces, windows = [], []
    for arm, births in histories(DATA, seed):
        trace, scores = evaluate(births, DATA, seed, templates)
        traces.append(trace)
        windows.append(scores)
    for old, new in SWITCHES:
        a, b = ARMS.index(old), ARMS.index(f"{old}_to_{new}")
        check(np.array_equal(traces[a][:10], traces[b][:10]), "Change before the switch")
        check(np.array_equal(windows[a][..., :2], windows[b][..., :2]), "Observation scheme changed")
    return np.stack(traces), np.stack(windows)


def fingerprint(arrays):
    h = hashlib.sha256()
    for key, x in sorted(arrays.items()):
        h.update(f"{key}/{x.dtype}/{x.shape}".encode())
        h.update(x.tobytes())
    return h.hexdigest()


def main(args):
    global DATA
    from pattern_atlas.research.inputs import toolkit_versions
    versions = toolkit_versions()
    print(sys.version, np.__version__, versions, flush=True)
    check(versions == VERSIONS, "Check Discovery versions")
    seeds = range(10000, 10000+args.pilot) if args.pilot else range(END)
    args.out.mkdir(parents=True, exist_ok=False)
    start = monotonic()
    hashes = []
    for contrast in CONTRASTS:
        DATA = dict(np.load(args.prepared / (contrast+".npz"), allow_pickle=False))
        DATA["rates"] = switch_rates(DATA["chrom"], DATA["cm"])
        hashes.append((contrast, "prepared", fingerprint(DATA)))
        results = []
        with get_context("fork").Pool(args.workers) as pool:
            for n, item in enumerate(pool.imap(replicate, seeds), 1):
                results.append(item)
                if n % 64 == 0 or n == len(seeds):
                    print(contrast, n, "replicates at", round(monotonic()-start, 1), "seconds", flush=True)
        traces, windows = map(np.stack, zip(*results))
        raw = dict(traces=traces, windows=windows, seeds=np.array(seeds))
        hashes.append((contrast, "histories", fingerprint(raw)))
        np.savez(args.out / (contrast+".npz"), **raw)
    table(args.out / "stream_hashes.tsv", "contrast stage sha256", hashes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, choices=range(1, 17), required=True)
    parser.add_argument("--pilot", type=int, default=0)
    main(parser.parse_args())
