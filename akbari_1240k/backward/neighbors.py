"""Match smaller groups on the existing shared-map fit and replay the full historical test."""

import ctypes as C
import multiprocessing as mp
import os
import subprocess
from collections import defaultdict
from pathlib import Path
from time import monotonic

import numpy as np

from records_io import RESULT, W, digest, read, save, versions

PIN = "1c87102298b499f1b97238220df698c0756c460eb4ee5374761f0ad6037de8fa"


def cluster(rows):
    path = Path(
        os.environ.get("FIT", Path(os.environ["AKBARI"]) / "screen/work/common/embedding.npz")
    )
    assert digest(path) == PIN
    with np.load(path, allow_pickle=False) as z:
        lookup = {name.removeprefix("akbari4:"): i for i, name in enumerate(z["genetic_id"])}
        x = z["embedding"][[lookup[r["id"]] for r in rows]].astype(float)
    assert x.shape == (len(rows), 25) and np.isfinite(x).all()
    strata = defaultdict(list)
    for i, r in enumerate(rows):
        if r["unrelated"] == "1" and r["guard"] == r["review"] == "0":
            strata[tuple(r[k] for k in ("region", "band", "assay", "coverage"))].append(i)
    assignment = np.full(len(rows), -1, "i4")
    blocks = []

    def split(people):
        if len(people) < 5:
            return
        if len(people) < 10:
            assignment[people] = len(blocks)
            blocks.append(sorted(people))
            return
        axis = x[people].var(0).argmax()
        people = sorted(people, key=lambda i: (x[i, axis], i))
        k = len(people) // 2
        split(people[:k])
        split(people[k:])

    for k in sorted(strata):
        split(strata[k])
    rng = np.random.default_rng(1347)
    repl = np.full((len(rows), 40), -1, dtype="i4")
    for ids in blocks:
        repl[ids, 0] = ids
        for draw in range(1, 40):
            repl[ids, draw] = rng.permutation(ids)
    save(RESULT / "blocks.tsv", [dict(row=i, block=k) for i, k in enumerate(assignment)])
    save(
        RESULT / "fit.tsv",
        [
            dict(
                screen="common",
                name="embedding.npz",
                sha256=PIN,
                dimensions=x.shape[1],
                blocks=len(blocks),
                participants=int((assignment >= 0).sum()),
                eligible=sum(map(len, strata.values())),
            )
        ],
    )
    return assignment, repl


class Eligibility:
    def __init__(self, rows, assignment):
        self.block = np.asarray(assignment)
        self.eligible = np.array(
            [r["unrelated"] == "1" and r["guard"] == r["review"] == "0" for r in rows]
        )
        self.date = np.array([float(r["bp"]) for r in rows])
        self.region = np.unique([r["region"] for r in rows], return_inverse=True)[1]
        self.component = np.unique([r["component"] for r in rows], return_inverse=True)[1]
        self.oldest = np.full(self.block.max() + 2, -np.inf)
        np.maximum.at(self.oldest, self.block, self.date)
        self.families = np.zeros((len(self.oldest), len(rows)), bool)
        self.families[self.block, self.component] = True

    def include(self, a, b):
        pool = self.block[a]
        return (
            (pool >= 0)
            & self.eligible[b]
            & (self.date[b] - self.oldest[pool] >= 250)
            & ~self.families[pool, self.component[b]]
        )


def one(key):
    lo, mid, hi = bounds[key]
    with np.load(W / "direct" / (key + ".npz")) as z:
        targets = {
            int(s): np.flatnonzero(row[1] & ~row[2])
            for s, row in zip(
                z["indices"],
                np.unpackbits(z["masks"], axis=2, bitorder="little", count=len(el.date)).view(bool),
            )
        }
    grouped = defaultdict(list)
    for r in read(W / "direct" / (key + ".tsv")):
        seed = int(r["seed"])
        a = int(r["row"])
        b = targets[seed]
        ok = b[el.include(a, b)]
        if len(ok):
            grouped[grid[seed]].append(np.stack([np.full_like(ok, a), ok], axis=1))
    results = []
    n_checked = 0
    for gh in (False, True):
        pos = np.flatnonzero(outside[gh][lo:hi]) + lo
        x = np.ascontiguousarray(raw[pos].T)
        q, t, c = freq[pos], tv[pos].astype(float), cm[pos]
        k = int((pos < mid).sum())
        for tag, chunks in grouped.items():
            if ("G" in tag) != gh:
                continue
            pairs = np.concatenate(chunks).astype("i4")
            same = el.region[pairs[:, 0]] == el.region[pairs[:, 1]]
            for label, used in [("same", pairs[same]), ("different", pairs[~same])]:
                counts = np.zeros((40, 3), "i4")
                fn(len(used), len(pos), k, x, q, t, c, used, swaps, counts)
                n_checked += int(counts[0, 2])
                results.append((tag, label, len(used), counts))
    if not uniform:
        with np.load(W / "extension" / (key + ".npz")) as z:
            p = z["paths"]
        eligible = (p[:, 3] == 0) & el.include(p[:, 1].astype(int), p[:, 2].astype(int))
        assert n_checked == eligible.sum(), (key, n_checked, eligible.sum())
    return results


def main(exclude_all=False):
    global el, swaps, fn, raw, bounds, freq, tv, cm, grid, outside, uniform
    uniform = exclude_all
    versions()
    rows = read(RESULT / "roster.tsv")
    assignment, swaps = cluster(rows)
    el = Eligibility(rows, assignment)
    subprocess.run(
        [
            "g++",
            "-O3",
            "-fopenmp-simd",
            "-march=native",
            "-std=c++17",
            "-shared",
            "-fPIC",
            "neighbors.cpp",
            "-o",
            str(W / "neighbors.so"),
        ],
        check=True,
    )
    fn = C.CDLL(str(W / "neighbors.so")).strict
    u, i, d = [np.ctypeslib.ndpointer(dtype=k, flags="C_CONTIGUOUS") for k in ("u1", "i4", "f8")]
    fn.argtypes = [C.c_int] * 3 + [u, d, d, d, i, i, i]
    fn.restype = None
    grid = [r["grid"] for r in read(W / "starts.tsv")]
    bounds = {
        r["window"]: tuple(int(r[k]) for k in ("left", "mid", "right"))
        for r in read(RESULT / "windows.tsv")
    }
    raw = np.load(W / "raw.npy", mmap_mode="r")
    f = np.load(W / "freq.npz")
    outside = [f["valid"] & ~f[k] for k in ("union", "three")]
    if uniform:
        outside[0] = outside[1]
    freq = f["q"][0]
    a = np.load(W / "axis.npz")
    tv, cm = a["tv"], a["cm"]
    counts = defaultdict(lambda: np.zeros((40, 4), "i8"))
    start = monotonic()
    keys = sorted(p.stem for p in (W / "direct").glob("W*.npz"))
    with mp.get_context("fork").Pool(int(os.environ.get("WORKERS", "10"))) as pool:
        for j, results in enumerate(pool.imap_unordered(one, keys)):
            for tag, label, n, values in results:
                counts[tag, label][:, 0] += n
                counts[tag, label][:, 1:] += values
            if (j + 1) % 100 == 0:
                print(j + 1, round(monotonic() - start, 2), flush=True)
    save(
        RESULT / ("union_exchange.tsv" if uniform else "fine_exchange.tsv"),
        [
            dict(grid=tag, region_pair=region, draw=i, tested=n, enough=m, scores=s, passed=p)
            for (tag, region), v in sorted(counts.items())
            for i, (n, m, s, p) in enumerate(v)
        ],
    )
    print(
        "Complete",
        len(keys),
        "windows",
        int(sum(v[0, 0] for v in counts.values())),
        "tests",
        monotonic() - start,
    )


if __name__ == "__main__":
    main()
