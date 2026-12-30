"""Independent arithmetic, inheritance and changing-configuration controls."""
import ctypes as ct
import sys
import time
from pathlib import Path

import numpy as np
from evidence import layout
from panel import SEED, SITES
from simulate82 import FIRST, ORDER, STOP, Panel
from sources import save, versions


def crossovers(b, out):
    func = b.lib.sample_gametes
    func.argtypes = [ct.c_uint64, ct.c_int] + [ct.c_void_p]*3
    func.restype = None
    n = 32768
    x = np.empty((n, b.words*8), np.uint8)
    pos = b.p["pos"]
    func(SEED, n, b.p["ends"].ctypes.data, pos.ctypes.data, x.ctypes.data)
    h = np.unpackbits(x, axis=1, bitorder="little", count=b.size)
    assert np.abs(h.mean(0)-.5).max() < .015
    starts = np.diff(b.p["chrom"]) != 0
    observed = (h[:, 1:] != h[:, :-1]).mean(0)
    expected = np.where(starts, .5, -.5*np.expm1(-2*np.diff(pos)))
    strata = {"boundary": starts, "coincident": expected == 0,
              "under_1cm": ~starts & (np.diff(pos) > 0) & (np.diff(pos) < .01),
              "over_1cm": ~starts & (np.diff(pos) >= .01)}
    table = []
    for name, ix in strata.items():
        if ix.any():
            error = np.abs(observed[ix]-expected[ix]).max()
            assert error < .015
            table.append([name, n, ix.sum(), expected[ix].mean(), observed[ix].mean(), error])
    assert sum(v[2] for v in table) == b.size-1
    save(out / "crossovers.tsv", "group gametes intervals expected observed max_error", table)


def direct(b, out):
    rng = np.random.default_rng([SEED, 64])
    table = []
    for n, missing in ((8, .45), (16, .45), (16, 0.)):
        x = rng.integers(2, size=(28, len(b.keep), n), dtype="i1")
        x[rng.random(x.shape) < missing] = -1
        r = b.raw(x, 0, 42)
        raw = np.where(x < 0, np.nan, 2.*x-1)
        fs = raw[:, :SITES].reshape(28, 512, 3, n)
        f = np.concatenate([fs, fs[:, :, :1]*fs[:, :, 1:]], axis=2)
        valid = []
        for t in range(3):
            left = [j for j in range(512) if j < (j ^ (1 << t))]
            right = [j ^ (1 << t) for j in left]
            valid.extend((f[:, left, i], f[:, right, j]) for i in range(5) for j in range(5))
        terms = [(raw[:, :SITES].reshape(28, 512, 3, n)[:, :, [0, 0, 1]].reshape(28, -1, n),
                  raw[:, :SITES].reshape(28, 512, 3, n)[:, :, [1, 2, 2]].reshape(28, -1, n)),
                 *valid, (raw[:, b.pairs[:, 0]], raw[:, b.pairs[:, 1]])]
        error, k = 0, 0
        for a, c in terms:
            ok = np.isfinite(a+c)
            m = ok.sum(-1, keepdims=True)
            def center(v):
                v = np.where(ok, v, 0)
                return np.where(ok, v-v.sum(-1, keepdims=True)/np.maximum(1, m), 0)
            cov = (center(a)*center(c)).sum(-1)/np.maximum(1, m[..., 0]-1)
            good = m[..., 0] >= 3
            piece = r[:, :, k:k+good.shape[1]]
            assert np.array_equal(piece[:, 1], good)
            error = max(error, np.abs(piece[:, 0]-np.where(good, cov, 0)).max())
            k += good.shape[1]
        assert k == b.k and error < 2e-7
        nodes = layout(82923, 12)[0]
        values, counts = b.summarize(r, nodes, True)
        # Explicitly enumerate replacements for both intervals of one candidate.
        for t, label in enumerate(("short", "middle", "long")):
            offset = SITES + t*25*256
            part = r[:, :, offset:offset+25*256].reshape(28, 2, 5, 5, 256)
            for side in (0, 1):
                i, j = nodes[0, 4], nodes[0, 8*side]
                numerator, den = 0, 0
                for u in range(5):
                    for v in range(5):
                        a, z = (u, v) if side == 0 else (v, u)
                        if a == 0:
                            continue
                        repl = a+1 if a % 2 else a-1
                        u2, v2 = (repl, z) if side == 0 else (z, repl)
                        numerator += float(np.dot(part[i, 0, u, v], part[j, 0, u2, v2]))
                        den += int(np.dot(part[i, 1, u, v], part[j, 1, u2, v2]))
                found = values[2*ORDER.index(label+"_swap")][0, side, 0, 0]
                assert abs(numerator/max(1, den)-found) < 1e-6
        shuffled = b.raw(x, 1, 91)
        assert np.array_equal(shuffled[:, 1], r[:, 1])
        if not missing:
            b.raw(x, 2, 91)
        table.append((n, missing, 28*k, int(r[:, 1].sum()), error, 6))
    save(out / "arithmetic.tsv", "rows missing_fraction terms measurable max_error swap_checks", table)


def positive(b, out):
    # Four-way parity on 256 independent sets. Every choice of three bits
    # occurs twice among 16 copies, irrespective of a region's fourth bit.
    rng = np.random.default_rng([SEED, 509])
    ideal = np.arange(16)
    triples = ((ideal[None, :] >> np.arange(3)[:, None]) & 1).astype("i1")
    sites = b.p["mask"][:, b.keep]
    nodes = np.r_[0:4, 12:16, 4:8].reshape(1, 12)
    results = {}
    repeats = 128
    for _ in range(repeats):
        data = np.zeros((28, len(b.keep), 16), "i1")
        signs = rng.integers(2, size=(4, 256, 1), dtype="i1")
        for first, l, r in [(0, 1, 4), (12, 2, 4), (4, 2, 5)]:
            q = data[first:first+4, :SITES].reshape(4, 256, 6, 16)
            order = rng.random((4, 256, 16)).argsort(-1)
            x, y, z = [v[order] for v in triples]
            q[:, :, 0], q[:, :, l], q[:, :, 3], q[:, :, r] = x, y, z, x ^ y ^ z ^ signs
            for p in (3-l, 9-r):
                q[:, :, p] = rng.random((4, 256, 16)).argsort(-1) < 8
            assert (q.sum(-1) == 8).all()
        mask = sites[rng.integers(len(sites), size=(28, 8))].transpose(0, 2, 1)
        choice = rng.integers(2, size=mask.shape, dtype="i1") + np.arange(0, 16, 2)
        single = rng.integers(2, size=(28, 1, 8), dtype="i1") + np.arange(0, 16, 2)
        errors = rng.random(mask.shape) < .005
        for name, ix in [("ideal16", None), ("single8", single), ("sparse8", choice)]:
            obs = data if ix is None else np.where(mask, np.take_along_axis(data, ix, 2) ^ errors, -1)
            raw = b.raw(np.ascontiguousarray(obs, dtype="i1"), 0, 1)
            vals, _ = b.summarize(raw, nodes, False)
            for term in ("short_pair", "short_higher", "short_swap"):
                score = vals[2*ORDER.index(term)][0]
                best = score == score.max(-1, keepdims=True)
                credit = best.diagonal(axis1=1, axis2=2)/best.sum(-1)
                results.setdefault((name, term), []).extend(credit.ravel())
    assert np.mean(results["ideal16", "short_swap"]) > .90
    save(out / "positive.tsv", "view measurement replicates comparisons credit win",
         [[*keys, repeats, len(v), sum(v), np.mean(v)] for keys, v in results.items()])


if __name__ == "__main__":
    start = time.monotonic()
    versions()
    root = Path(sys.argv[1])
    p = Panel(root)
    for test in (crossovers, direct, positive):
        test(p, root / "out")
        print(test.__name__, time.monotonic()-start, flush=True)
