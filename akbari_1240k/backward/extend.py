"""One historical step, the prespecified reassignment comparison and off-array controls."""

import ctypes as C
import multiprocessing as mp
import os
import subprocess
import sys
from collections import defaultdict
from time import monotonic

import numpy as np
from tools.experimental.snowball import read_protocol, scores
from tools.profile_scores import tract

from records_io import PROTOCOL, RESULT, W, read, save, versions


def load_lib():
    subprocess.run(
        [
            "g++",
            "-shared",
            "-fPIC",
            "-O3",
            "-fopenmp-simd",
            "-march=native",
            "-std=c++17",
            "extend.cpp",
            "-o",
            str(W / "extend.so"),
        ],
        check=True,
    )
    lib = C.CDLL(str(W / "extend.so"))
    u, i, d = [np.ctypeslib.ndpointer(dtype=k, flags="C_CONTIGUOUS") for k in ("u1", "i4", "f8")]
    lib.evaluate.argtypes = [C.c_int] * 3 + [u, d, d, d, i, d]
    lib.exchange.argtypes = [C.c_int] * 2 + [u, d, d, i, i, i]
    lib.evaluate.restype = lib.exchange.restype = None
    return lib


def evaluate(calls, pairs, q, t, c, k):
    out = np.zeros((len(pairs), 9))
    lib.evaluate(len(pairs), len(q), k, calls, q, t, c, pairs, out)
    return out


def reference(a, b, q, t, c, k):
    t = t.astype(bool)
    n, nt, z, zt, _ = scores(a, b, q, t)
    r = np.array([0, n, nt, z, zt, 0, 0, 0, 0], dtype=float)
    if n < 100 or nt < 20:
        return r
    r[0] = 1
    if z < 3 or zt < 2:
        return r
    r[0] = 2
    r[5:7] = [scores(a[s], b[s], q[s], t[s])[2] for s in [slice(None, k), slice(k, None)]]
    if min(r[5:7]) <= 0:
        return r
    ok = (a < 3) & (b < 3)
    x, y = a * 0.5, b * 0.5
    mismatch, base = x + y - 2 * x * y, x + q - 2 * x * q
    r[7:] = [tract(c[s], mismatch[s], base[s])[0] for s in [ok, ok & t]]
    r[0] = 3 + int(min(r[7:]) > 0)
    return r


def controls(calls, pairs, out, q, t, c, k, rng):
    if not len(pairs):
        return np.zeros(5, dtype=int)
    # Verify numerical agreement across available stages of the filter.
    used = 0
    for stage in np.unique(out[:, 0]):
        j = np.flatnonzero(out[:, 0] == stage)[0]
        a, b = pairs[j]
        ref = reference(calls[a], calls[b], q, t, c, k)
        assert np.allclose(out[j], ref, atol=1e-9, rtol=1e-9), (out[j], ref)
        used += 1
    chosen = rng.choice(len(pairs), min(12, len(pairs)), replace=False)
    x, y = calls[pairs[chosen].T]
    y = np.where((x < 3) & (y < 3) & (rng.random(x.shape) < 0.5), x, y)
    synthetic = np.ascontiguousarray(np.vstack((x, y)))
    pp = np.arange(len(x) * 2, dtype="i4").reshape(2, -1).T.copy()
    got = evaluate(synthetic, pp, q, t, c, k)
    assert np.allclose(got[0], reference(x[0], y[0], q, t, c, k), atol=1e-9, rtol=1e-9)
    return np.array(
        [
            len(chosen),
            (got[:, 0] > 0).sum(),
            (out[chosen, 0] == 4).sum(),
            (got[:, 0] == 4).sum(),
            used + 1,
        ]
    )


def sensitivity(calls, pairs, q, t, c, pos, mid):
    # Each comparison must survive using each region's frequencies separately.
    passed = np.ones(len(pairs), bool)
    for j in np.unique(regions[pairs]):
        choose = np.flatnonzero((regions[pairs] == j).any(1))
        f = freq[j, pos]
        use = (f >= 0.05) & (f <= 0.95)
        if len(choose):
            out = evaluate(
                np.ascontiguousarray(calls[:, use]),
                pairs[choose],
                f[use],
                t[use],
                c[use],
                int((pos[use] < mid).sum()),
            )
            passed[choose] &= out[:, 0] == 4
    return passed


def run(key):
    lo, mid, hi = bounds[key]
    with np.load(source / (key + ".npz")) as data:
        ids = data["indices"]
        masks = np.unpackbits(data["masks"], axis=2, bitorder="little", count=len(bp)).view(bool)
    entries = read(source / (key + ".tsv"))
    by = defaultdict(list)
    for j, d in enumerate(entries):
        by[int(d["seed"])].append(j)
    rows = []
    paths = []
    controls_by = []
    rng = np.random.default_rng(4512 + int(key[1:]))
    # Each window needs at most two off-array masks, irrespective of partner count.
    for with_gh in (False, True):
        pos = np.flatnonzero(outside[int(with_gh)][lo:hi]) + lo
        k = int((pos < mid).sum())
        calls = np.ascontiguousarray(raw[pos].T)
        q, t, c = freq[0, pos], tv[pos].astype("f8"), cm[pos]
        assert (np.diff(c) >= 0).all()
        bucket = defaultdict(list)
        for seed, mask in zip(ids, masks):
            grid = grids[seed]
            if ("G" in grid) != with_gh:
                continue
            if not by[seed]:
                continue
            target = np.flatnonzero(mask[1])
            for e in by[seed]:
                i = int(entries[e]["row"])
                assert mask[2, i]
                bucket[grid].append((int(seed), e, i, target, mask[2, target]))
        for tag, blocks in bucket.items():
            lens = np.array([len(b[3]) for b in blocks])
            sid, ent, orig = np.repeat(np.array([b[:3] for b in blocks], "i4"), lens, axis=0).T
            dest = np.concatenate([b[3] for b in blocks])
            already = np.concatenate([b[4] for b in blocks])
            delta = bp[dest] - bp[orig]
            use = delta > 0
            tied = ((delta == 0) & (dest != orig)).sum()
            later = (delta < 0).sum()
            assert len(blocks) == int((dest == orig).sum())
            sid, ent, orig, dest, already = [a[use] for a in (sid, ent, orig, dest, already)]
            pairs = np.stack([orig, dest], axis=1).astype("i4")
            out = evaluate(calls, pairs, q, t, c, k)
            counts = controls(calls, pairs, out, q, t, c, k, rng)
            new = ~already
            strong = out[:, 0] == 4
            winners = np.flatnonzero(strong)
            local = sensitivity(calls, pairs[winners], q, t, c, pos, mid)
            checked = np.zeros(len(out), bool)
            checked[winners] = local
            small = swaps[orig, 0] < 0
            ok = new & ~small & (bp[dest] > limit[orig])
            shuffled = np.zeros((40, 2), "i4")
            if ok.any():
                lib.exchange(int(ok.sum()), len(pos), calls, q, t, pairs[ok], swaps, shuffled)
            assert tuple(shuffled[0]) == ((out[ok, 0] > 0).sum(), (out[ok, 0] >= 2).sum())
            checks = shuffled.ravel().tolist()
            controls_by.append((tag, checks, counts.tolist()))
            base = dict(
                window=key,
                grid=tag,
                origins=len(blocks),
                same_date=tied,
                later=later,
                earlier=len(pairs),
                new_small=(new & small).sum(),
                new_order=(new & ~small & ~ok).sum(),
                new_control=ok.sum(),
            )
            for lab, sel in [("new", new), ("already", already)]:
                for j, measure in enumerate(["tested", "enough", "scores", "halves", "passed"]):
                    base[f"{lab}_{measure}"] = (sel & (out[:, 0] >= j)).sum()
                base[f"{lab}_regional"] = (sel & checked).sum()
            rows.append(base)
            for j in winners:
                paths.append(
                    [
                        sid[j],
                        orig[j],
                        dest[j],
                        int(already[j]),
                        int(checked[j]),
                        int(entries[ent[j]]["local"]),
                        int(ok[j]),
                        *out[j, 1:],
                    ]
                )
    np.savez_compressed(
        folder / (key + ".npz"), paths=np.asarray(paths, dtype="f8").reshape(-1, 15)
    )
    return rows, controls_by


def main():
    global raw, tv, cm, freq, outside, swaps, limit, bp, regions, source, folder, lib, bounds, grids
    versions()
    lib = load_lib()
    p = read_protocol(PROTOCOL)
    assert [
        p[f]
        for f in (
            "min_calls",
            "min_tv",
            "min_z",
            "min_tv_z",
            "weak_z",
            "min_half_z",
            "min_gain",
            "min_peers",
        )
    ] == [100, 20, 3, 2, 1.5, 0, 0, 5]
    pilot = sys.argv[1] == "pilot"
    source = W / ("pilot" if pilot else "direct")
    folder = W / ("test_extension" if pilot else "extension")
    folder.mkdir(exist_ok=True)
    raw = np.load(W / "raw.npy", mmap_mode="r")
    f = np.load(W / "freq.npz")
    freq = f["q"]
    outside = [f["valid"] & ~f[k] for k in ("union", "three")]
    axis = np.load(W / "axis.npz")
    tv, cm = axis["tv"], axis["cm"]
    roster = read(RESULT / "roster.tsv")
    bp = np.array([r["bp"] for r in roster], float)
    keys = list(f["regions"])
    regions = np.array([keys.index(r["region"]) for r in roster])
    s = np.load(W / "exchange.npz")
    swaps, limit = s["swaps"], s["limit"]
    bounds = {
        r["window"]: tuple(int(r[k]) for k in ("left", "mid", "right"))
        for r in read(RESULT / "windows.tsv")
    }
    grids = [r["grid"] for r in read(W / "starts.tsv")]
    start = monotonic()
    counts = defaultdict(lambda: np.zeros(80, "i8"))
    power = defaultdict(lambda: np.zeros(5, "i8"))
    result = []
    windows = sorted(p.stem for p in source.glob("W*.npz"))
    with mp.get_context("fork").Pool(int(os.environ.get("WORKERS", "10"))) as pool:
        for j, (rows, records) in enumerate(pool.imap_unordered(run, windows)):
            result.extend(rows)
            for grid, observed, tests in records:
                counts[grid] += observed
                power[grid] += tests
            if (j + 1) % 100 == 0:
                print(j + 1, len(result), round(monotonic() - start, 2), flush=True)
    result.sort(key=lambda r: (r["window"], r["grid"]))
    save(folder / "opportunities.tsv", result)
    save(
        folder / "exchange.tsv",
        [
            dict(grid=tag, draw=i, enough=n, passed=m)
            for tag in sorted(counts)
            for i, (n, m) in enumerate(counts[tag].reshape(40, 2))
        ],
    )
    save(
        folder / "power.tsv",
        [
            dict(grid=tag, trials=n, assessable=a, original=o, planted=b, verified=j)
            for tag, (n, a, o, b, j) in sorted(power.items())
        ],
    )
    print(
        len(windows),
        {
            k: int(sum(r[k] for r in result))
            for k in ["earlier", "new_tested", "new_passed", "new_regional"]
        },
        "seconds",
        monotonic() - start,
        flush=True,
    )


if __name__ == "__main__":
    main()
