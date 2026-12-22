"""Run one frozen stage. No database access or network writes."""
import argparse
from collections import defaultdict
import multiprocessing as mp
from pathlib import Path
from time import monotonic
from boundary import family_control, partner
from ledger import check, digest, plan, read, save
from markers33 import Data, largest, sites
from roles import audit, quartet


def compute(task):
    action, r = task
    if action == "parents":
        return {"windows": family_control(DATA, r)}
    people = r["people"].split(",")
    c, x = int(r["chrom"]), int(r["start"])
    w = DATA.window(people, c, x-24, x+32)
    key = r["key"]
    results = defaultdict(list)
    for stress in (0, 1):
        if action == "diagnose":
            b, p = partner(key, w, x+4, stress)
            results["partners"].extend(b)
            results["origin"].extend(p)
            if len(people) == 4:
                results["roles"].extend(quartet(key, w, x, stress))
            ix = sites(w, len(people), x-24, x+32, stress)
            pos = w.cm[ix]
            results["coverage"].append(dict(key=key, stress=stress, outside=w.bank,
                ts=int((~w.tv[ix]).sum()), tv=int(w.tv[ix].sum()),
                max_gap_cm=round(largest(pos, x-24, x+32), 5),
                left=int((pos < x).sum()), right=int((pos >= x+8).sum())))
        else:
            from carriers import recover
            tips = [DATA.people[n] for n in people]
            scores = recover(key, w, x, tips, stress, action, LIMITS)
            results[action].extend(scores)
    return dict(results)


def run(a):
    global DATA, LIMITS
    t0 = monotonic()
    DATA = Data(a.work, a.prep)
    LIMITS = {}
    keys, records = plan()
    tasks = [(a.stage, k) for k in keys]
    if a.stage == "evaluate":
        from ranking import lists
        check(a.frozen is not None, "Supply frozen rankings")
        trained = read(a.frozen / "train.tsv")
        frozen = read(a.frozen / "ranking.tsv")
        check(frozen == [{k: str(v) for k, v in r.items()} for r in lists(keys, trained)],
              "Ranking changed")
        LIMITS = {(r["key"], int(r["stress"]), r["method"]):float(r["threshold"])
                  for r in trained}
        print("Frozen ranking SHA-256", digest(a.frozen / "ranking.tsv"), flush=True)
    if a.stage == "diagnose":
        tasks.extend(("parents", r) for r in records if r["status"] == "eligible")
    if a.reverse:
        tasks.reverse()
    a.out.mkdir(parents=True, exist_ok=False)
    if a.stage == "diagnose":
        save(a.out, "audit", [audit()])
    data = defaultdict(list)
    with mp.get_context("fork").Pool(a.workers) as pool:
        for i, result in enumerate(pool.imap(compute, tasks), 1):
            for name, block in result.items():
                data[name].extend(block)
            if i == 1 or i % 12 == 0 or i == len(tasks):
                print(a.stage, i, "of", len(tasks), round(monotonic()-t0, 2), "seconds", flush=True)
    for name, rows in data.items():
        save(a.out, name, sorted(rows, key=lambda r: tuple(r.values())))
    if a.stage == "train":
        from ranking import lists
        save(a.out, "ranking", lists(keys, read(a.out/"train.tsv")))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["diagnose", "train", "evaluate"])
    for field in ("work", "prep", "out", "frozen"):
        p.add_argument("--"+field, type=Path, required=field != "frozen")
    p.add_argument("--workers", type=int, default=4, choices=range(1, 5))
    p.add_argument("--reverse", action="store_true")
    run(p.parse_args())
