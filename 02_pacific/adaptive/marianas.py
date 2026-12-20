"""Run the registered Guam and Saipan follow-up, including all inter-island pairs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile
from time import monotonic

from toolkit import OUT
from adaptive import PILOT_FILE
from marianas_context import CACHE, measure
from marianas_scan import CONTROL_MODELS, scan
from panels import digest, write
from pedigree import distances, experiments, features, summarize, tail, vector
from pedigree_checks import matched_controls
from pedigree_model import engine

DEST = OUT/"marianas"


def run(args):
    if not args.replay and args.out.exists() and any(args.out.iterdir()):
        raise ValueError("Use fresh output or --replay")
    start = monotonic()
    with tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        lib = engine(tmp)
        tables, p, samples, inside, archive = measure(args.snp, args.workers, args.pilot)
        g, obs, background, proxy, controls = scan(tables, p, samples, inside, archive, lib, args.workers)
        with ThreadPoolExecutor(args.workers) as pool:
            trials, tables["transmission"], tables["banks"] = experiments(
                pool, lib, g, obs, background, proxy, start)
            summarize(pool, tables, trials)
            matched_controls(pool, lib, g, controls, background, proxy, tables,
                             (features, vector, distances, tail), CONTROL_MODELS)
        for name, rows in tables.items():
            original = args.out/(name+".tsv")
            target = Path(tmp)/original.name if args.replay else original
            fields = None
            if name == "segments" and not rows:
                fields = ["arm", "chrom", "start", "end", "cm", "first_bp", "last_bp", "markers",
                          "score", "original_cm", "called", "opposite", "high", "strict", "tv_opposite",
                          *("with_"+r["arm"] for r in tables["scans"])]
            write(target, rows, fields)
            if args.replay and digest(original) != digest(target):
                raise ValueError(f"Replay mismatch in {name}")
    if {f.stem for f in args.out.glob("*.tsv")} != set(tables):
        raise ValueError("Result inventory changed")
    print(len(tables), "tables", "reproduced" if args.replay else "written",
          round(monotonic()-start, 1), "seconds", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--out", type=Path, default=DEST)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    cli.add_argument("--replay", action="store_true")
    run(cli.parse_args())
