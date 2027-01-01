"""Complete the same three comparisons for every change to either internal shortlist."""
import argparse
from pathlib import Path
from collect import RUNS, check, pair, read, write


def select(root):
    folder = root / "sensitivity"
    folder.mkdir()
    # Native results for all changes are covered by the ranked and additional batches.
    changed = {pair(r): r["pool"] for r in read(root / "additional/changes.tsv")}
    check(len(changed) == 46, "Unexpected candidate count")
    for screen in ("joint", "common"):
        run = RUNS[screen]
        done = {pair(r) for r in read(root / run / "outputs/targets.tsv")}
        write(folder / (run + ".tsv"), [dict(a=a, b=b, reason=reason)
              for (a, b), reason in sorted(changed.items()) if (a, b) not in done])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    select(ap.parse_args().root)
