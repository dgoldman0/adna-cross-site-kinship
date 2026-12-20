"""Apply the registered adaptive fit and measure every scorable pair on the compute host."""
import argparse
import gc
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
TOOLKIT = HERE.parents[1] / "03_adaptive_kinship"
sys.path.insert(0, str(TOOLKIT))
from adaptive import REASONS, PILOT_FILE, PILOT_HASH, apply_quality, cross_fit, profile
from background_measures import measure, plan
from panels import digest, load_panel, moments, write
from regional import compiler, regional_fit
from stability import execute
from stability_rules import MAJORITY, WIDTH, encode, profile as coverage
from summaries import PANELS, ranges


def majority_starts(baseline, draws, arm, expected):
    """Keep all 0.01 cM start positions with majority support, including ties."""
    starts = []
    for r in draws:
        if r["arm"] == arm:
            for c, x, y in ranges(r["intervals"]):
                for d, a, b in ranges(baseline):
                    left, right = max(a, x), min(b, y) - WIDTH
                    if c == d and left <= right:
                        starts.append((c, left, right + 1))
    counts = list(coverage(starts))
    if max((n for _, _, _, n in counts), default=0) != expected:
        raise ValueError("Window maximum changed")
    return encode((c, x, y) for c, x, y, n in counts if n >= MAJORITY)


def run(name, snp, workers, pilot, *, work=WORK):
    start = time.monotonic()
    print("Preparing", name, flush=True)
    path = work / name
    path.mkdir(exist_ok=True)
    p = load_panel(work / (name + ".tsv"), work / (name + ".npz"), snp)
    sums = moments(p, path / (p.fingerprint() + ".moments.npz"))
    result = cross_fit(sums)
    apply_quality(result, p.rows)
    write(path / "members.tsv", result.members)
    write(path / "sources.tsv", p.sources)
    write(path / "quality.tsv", result.quality)
    write(path / "setup.tsv", [dict(panel=name, people=len(p.rows), floor=p.floor,
                                    markers=len(p.hs), tv=p.tv.sum())])
    n = int(np.triu(result.reason == 0, 1).sum())
    print(name, "eligible", n, "assembly and global fit seconds", round(time.monotonic()-start), flush=True)
    if n:
        with tempfile.TemporaryDirectory() as tmp:
            data, _ = regional_fit(p, sums, result, compiler(tmp))
        sample, route, _ = plan(p, data)
        # Keep the normal reference sample. Add every other pair to measurement only.
        records = measure(name, p, result, data, (sample, route, ~(sample | route)),
                          pilot, workers, work / "blocks")
        if list(records) != list(range(n)):
            raise ValueError("Missing or repeated direct comparison")
        write(path / "measures.tsv", list(records.values()))
        positives = [k for k, r in records.items() if r["joint"]]
        batch = execute(name, p, result, data, positives, pilot, workers, reverse=True)
        draws = []
        for k, (row, selections, _, _) in zip(positives, batch, strict=True):
            if (row["baseline"] != records[k]["intervals"] or
                    row["priority_votes"] != records[k]["votes"]):
                raise ValueError(f"Interval replay failed at {k}")
            draws.append(dict(index=k, priority_window=row["priority_window"],
                              density_votes=row["density_votes"], density_window=row["density_window"],
                              **{arm + "_starts": majority_starts(row["baseline"], selections, arm,
                                                                 row[arm + "_votes"])
                                 for arm in ("priority", "density")}))
        write(path / "density.tsv", draws, ["index", "priority_window", "density_votes",
                                            "density_window", "priority_starts", "density_starts"])
        chosen = [k for k, r in records.items() if r["joint"] or r["original"] == "check_identity"]
        profiles = [dict(index=k, ratios=",".join("NA" if x is None else f"{x:.6f}"
                    for x in profile(p, result, int(data["i"][k]), int(data["j"][k])))) for k in chosen]
        write(path / "profiles.tsv", profiles, ["index", "ratios"])
        arrays = {key: data[key] for key in ("i", "j", "z", "ratio", "trigger")}
        arrays.update(sample=sample, route=route)
    else:
        arrays = {}
    np.savez(path / "measurements.npz", reason=result.reason, overlap=result.overlap,
             names=np.array([r["master_id"] for r in p.rows]), reasons=np.array(REASONS), **arrays)
    print("Finished", name, "seconds", round(time.monotonic()-start), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", required=True, type=Path)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=14)
    cli.add_argument("--panels", nargs="+", choices=PANELS, default=PANELS)
    args = cli.parse_args()
    if digest(args.pilot) != PILOT_HASH:
        raise ValueError("Use the Stage 2 engine from b33aee7")
    for panel in args.panels:
        run(panel, args.snp, args.workers, args.pilot)
        gc.collect()
