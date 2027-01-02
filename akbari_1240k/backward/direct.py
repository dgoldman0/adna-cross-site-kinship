"""Run the original compiled half-window search and Discovery tract tests in window order."""

import ctypes as C
import multiprocessing as mp
import os
import subprocess
import sys
from collections import defaultdict
from time import monotonic

import numpy as np
from tools.profile_scores import detail, half_scores, shortlist

from records_io import MP, RESULT, W, read, save, versions

N = 9371
SIZES = {"A": 1449, "B": 467, "P": 325, "G": 272}
FIELDS = "seed row n tv left right left_tv right_tv gain tv_gain peak local".split()


def read_grids():
    return {
        r["grid"]: dict(np.load(W / ("grid_" + r["grid"] + ".npz")))
        for r in read(RESULT / "grids.tsv")
    }


def alleles(r, bounds, grids, valid):
    loc, p, g = (grids[r["grid"]][k] for k in ("loc", "p", "g"))
    lo, _, hi = np.searchsorted(loc, bounds)
    i, j = int(r["a"][1:]), int(r["b"][1:])
    if r["grid"][0] != r["grid"][1]:
        j += SIZES[r["a"][0]]
    a, b = g[i, lo:hi], g[j, lo:hi]
    pos = loc[lo:hi]
    mask = (a < 3) & (b < 3) & (a + b != 2) & valid[pos]
    return pos[mask], (a[mask] + b[mask] > 2).astype("u1"), p[lo:hi][mask]


def pack(x):
    x = np.pad(x.T, ((0, 0), (0, -len(x) % 4)), constant_values=3)
    return np.ascontiguousarray(
        (x[:, ::4] << 6) | (x[:, 1::4] << 4) | (x[:, 2::4] << 2) | x[:, 3::4]
    )


def run_window(key):
    lo, mid, hi = bounds[key]
    starts = queue[key]
    result = []
    entries = []
    packed = pack(raw[lo:hi])
    rng = np.random.default_rng(1271 + int(key[1:]))
    tests = np.zeros((len(grids), 3, 5), "i8")
    v = np.empty((N, 2, 7), "f8")
    seedcount = len(starts)
    masks = np.zeros((seedcount, 3, (N + 7) // 8), "u1")
    for slot, (num, r) in enumerate(starts):
        pos, a, p = alleles(r, (lo, mid, hi), grids, valid)
        loc = (pos - lo).astype("i4")
        k = int((pos < mid).sum())
        q, t, c = freq[0, pos], tv[pos], cm[pos]
        tag = r["grid"]
        base = dict(
            index=num,
            left_sites=k,
            right_sites=len(a) - k,
            eligible=0,
            weak=0,
            both=0,
            entries=0,
            local=0,
        )
        if min(k, len(pos) - k) < 25 or min(t[:k].sum(), t[k:].sum()) < 5:
            result.append(base)
            continue
        fn(N, packed.shape[1], len(a), k, packed, idx, loc, q, p, a, t.view("u1"), v)
        obs = ((v[:, :, 0] >= 25) & (v[:, :, 1] >= 5)).all(1)
        twotv = (v[:, :, 3] > 1e-12).all(1)
        z = np.minimum(v[:, 0, 2], v[:, 1, 2])
        weak = obs & twotv & (z >= 1.5)
        both = weak & (z >= 2.5)
        masks[slot] = np.packbits([obs, weak, both], axis=1, bitorder="little")
        cand = np.flatnonzero(both & (v[:, :, 5:].sum(axis=1) > 0).all(axis=1))
        if pilot and not result:
            target = {}
            compare = list(
                shortlist(
                    packed, loc, a, p, q, t, k, False, weak_z=1.5, save_target=target.__setitem__
                )
            )
            assert {int(i): int(both[i]) for i in np.flatnonzero(weak)} == target
            assert [j for j, call in compare if detail(call, a, p, q, t, c, k)] == [
                j for j in cand if detail(raw[pos, j], a, p, q, t, c, k)
            ]
        start = len(entries)
        repeat = 0
        for i in cand:
            x = raw[pos, i]
            test = detail(x, a, p, q, t, c, k)
            if test is None:
                continue
            again = detail(x, a, p, freq[regions[i], pos], t, c, k)
            repeat += int(again is not None)
            b = v[i]
            entries.append(
                dict(
                    seed=num,
                    row=i,
                    n=int(b[:, 0].sum()),
                    tv=int(b[:, 1].sum()),
                    left=round(float(b[0, 2]), 7),
                    right=round(float(b[1, 2]), 7),
                    left_tv=round(float(b[0, 3]), 7),
                    right_tv=round(float(b[1, 3]), 7),
                    gain=test["gain"],
                    tv_gain=test["tv_gain"],
                    peak=test["peak_min"],
                    local=int(again is not None),
                )
            )
        base.update(
            eligible=obs.sum(),
            weak=weak.sum(),
            both=both.sum(),
            entries=len(entries) - start,
            local=repeat,
        )
        result.append(base)
        # A fixed stratified sample of historical masks, held constant for the two trials.
        if slot % 5 == 0:
            sample = np.array([rng.choice(ix, 4, replace=False) for ix in groups]).ravel()
            x = raw[pos[:, None], sample].T
            y = np.where((x < 3) & (rng.random(x.shape) < 0.5), 2 * a, x)

            def screen(g):
                scores = [
                    half_scores(g[:, s], a[s], p[s], q[s], t[s])
                    for s in (slice(None, k), slice(k, None))
                ]
                return np.minimum(*scores) >= 2.5

            assert np.array_equal(screen(x), both[sample])
            hit = screen(y)
            full = [
                int(hit[j] and detail(row, a, p, q, t, c, k) is not None) for j, row in enumerate(y)
            ]
            values = np.stack((np.ones(len(x), "i8"), obs[sample], both[sample], hit, full), axis=1)
            tests[list(grids).index(tag)] += values.reshape(3, -1, 5).sum(1)
    save(folder / (key + ".tsv"), entries, FIELDS)
    np.savez_compressed(
        folder / (key + ".npz"), masks=masks, indices=np.array([n for n, _ in starts])
    )
    return result, tests


def run():
    global fn, idx, raw, tv, cm, freq, regions, grids, bounds, valid, groups, queue, folder, pilot
    versions()
    assert os.environ["OMP_THREAD_LIMIT"] == "1"
    pilot = sys.argv[1] == "pilot"
    folder = W / ("pilot" if pilot else "direct")
    folder.mkdir(exist_ok=True)
    subprocess.run(
        [
            "g++",
            "-shared",
            "-fPIC",
            "-O3",
            "-march=native",
            "-std=c++17",
            "-o",
            str(W / "direct.so"),
            str(MP / "04_backward/direct.cpp"),
        ],
        check=True,
    )
    fn = C.CDLL(str(W / "direct.so")).centers
    u, i, d = [np.ctypeslib.ndpointer(dtype=x, flags="C_CONTIGUOUS") for x in ("u1", "i4", "f8")]
    fn.argtypes = [C.c_int] * 4 + [u, i, i, d, d, u, u, d]
    fn.restype = None
    idx = np.arange(N, dtype="i4")
    raw = np.load(W / "raw.npy", mmap_mode="r")
    axis = np.load(W / "axis.npz")
    tv, cm = axis["tv"], axis["cm"]
    assert np.all(np.diff(cm[axis["chrom"] == 1]) >= 0)
    f = np.load(W / "freq.npz")
    freq, valid = f["q"], f["valid"]
    roster = read(RESULT / "roster.tsv")
    lookup = list(f["regions"])
    regions = [lookup.index(r["region"]) for r in roster]
    groups = [
        np.array([i for i, r in enumerate(roster) if int(r["coverage"]) == h]) for h in range(3)
    ]
    grids = read_grids()
    bounds = {
        r["window"]: tuple(int(r[k]) for k in ("left", "mid", "right"))
        for r in read(RESULT / "windows.tsv")
    }
    queue = defaultdict(list)
    for num, r in enumerate(read(W / "starts.tsv")):
        if not pilot or num % 97 == 0:
            queue[r["window"]].append((num, r))
    start = monotonic()
    result = []
    controls = np.zeros((len(grids), 3, 5), "i8")
    with mp.get_context("fork").Pool(int(os.environ.get("WORKERS", "10"))) as pool:
        for j, (rows, tests) in enumerate(pool.imap_unordered(run_window, sorted(queue))):
            result.extend(rows)
            controls += tests
            if (j + 1) % 100 == 0:
                print(j + 1, len(result), round(monotonic() - start, 1), flush=True)
    result.sort(key=lambda r: r["index"])
    save(folder / "counts.tsv", result)
    save(
        folder / "power.tsv",
        [
            dict(grid=tag, coverage=h, trials=a, eligible=b, unchanged=c, planted=d, passed=e)
            for k, tag in enumerate(grids)
            for h, (a, b, c, d, e) in enumerate(controls[k])
        ],
    )
    print(
        "Starts",
        len(result),
        "counts",
        {k: sum(r[k] for r in result) for k in list(result[0])[3:]},
        "seconds",
        monotonic() - start,
        flush=True,
    )


if __name__ == "__main__":
    run()
