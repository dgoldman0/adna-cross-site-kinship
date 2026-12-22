"""More independent test trials at every frozen threshold."""
import argparse
import multiprocessing as mp
from pathlib import Path
from time import monotonic
import run
from ledger import check, digest, plan, read, save

LOCK = "762c0a3fc049132e8c4ff8599a8e969ee2bd122a8ed91d7c1a26235b307180c9"


def blocks(key):
    counts = {}
    for j in range(10):
        stage = f"precision/{j}"
        for r in run.compute((stage, key))[stage]:
            group = r["key"], r["stress"], r["method"]
            if group not in counts:
                counts[group] = r
            else:
                for field in r:
                    if field not in ("method", "stress", "key", "threshold"):
                        counts[group][field] += r[field]
    return list(counts.values())


def main():
    t = monotonic()
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("work", "prep", "frozen", "out"):
        p.add_argument("--"+n, type=Path, required=True)
    p.add_argument("--reverse", action="store_true")
    a = p.parse_args()
    train = a.frozen/"train.tsv"
    check(digest(train) == LOCK, "Use frozen training thresholds")
    run.DATA = run.Data(a.work, a.prep)
    run.LIMITS = {(r["key"], int(r["stress"]), r["method"]):float(r["threshold"])
                  for r in read(train)}
    keys, _ = plan()
    if a.reverse:
        keys.reverse()
    a.out.mkdir(parents=True, exist_ok=False)
    rows = []
    with mp.get_context("fork").Pool(2 if a.reverse else 4) as pool:
        for i, items in enumerate(pool.imap(blocks, keys), 1):
            rows.extend(items)
            if i % 12 == 0:
                print("Precision check", i, "of", len(keys), round(monotonic()-t, 2), "s", flush=True)
    save(a.out, "precision", sorted(rows, key=lambda r: tuple(r.values())))


if __name__ == "__main__":
    main()
