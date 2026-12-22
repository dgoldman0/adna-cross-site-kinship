"""Rebuild the checked Study 31 arrays in an isolated directory."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
from time import monotonic
import numpy as np
from ledger import FAMILY, check, inputs, plan, population, save


def prepare(archive, work, out):
    from genetic_kinship import copies
    toolkit = Path(copies.__file__).resolve().parents[1]
    sys.path.insert(0, str(FAMILY.parent))
    from scan import get_data, mask, single_calls
    people, _, _ = population()
    keys, anchors = plan()
    sources = inputs(toolkit)
    work.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    rows = list(people.values())
    raw, original = get_data(archive, rows)
    calls = single_calls(rows, raw, original)
    check(calls.keys() == people.keys(), "Single-allele roster mismatch")
    keep = mask(original) & (original.cm >= 0)
    g = np.stack([calls[k][keep] for k in people])
    del raw, calls
    m = {k: getattr(original, k)[keep] for k in ("chrom", "bp", "cm", "tv")}
    for c in range(1, 23):
        j = m["chrom"] == c
        check(np.diff(m["bp"][j]).min() > 0 and np.diff(m["cm"][j]).min() >= 0,
              "Nonmonotonic chromosome map " + str(c))
    np.save(work / "calls.npy", g)
    np.savez(work / "map.npz", **m)
    save(out, "inputs", sources)
    save(out, "candidates", keys)
    save(out, "controls", anchors)
    save(out, "arrays", [dict(array=n, shape=",".join(map(str, a.shape)), dtype=a.dtype.str,
                              sha256=sha256(a.tobytes()).hexdigest())
                         for n, a in dict(calls=g, **m).items()])
    print(g.shape, len(keys), "review items,", sum(a["status"] == "eligible" for a in anchors),
          "parent–child pairs", flush=True)


if __name__ == "__main__":
    start = monotonic()
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("archive", "work", "out"):
        p.add_argument("--" + field, type=Path, required=True)
    a = p.parse_args()
    prepare(a.archive, a.work, a.out)
    print("Rebuilt and checked public data in", round(monotonic()-start, 2), "seconds")
