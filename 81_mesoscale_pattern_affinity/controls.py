"""Independent checks on transmission, region labels and artificial complete turnover."""

import ctypes as ct
import sys
import time
from pathlib import Path

import numpy as np
from evidence import covariances, fingerprints, layout, matrices, permute, similarity
from generate import SEED, STOP, TEST, setup
from scipy.linalg import hadamard
from score import win
from simulate import split
from sources import save


def transmission(out, b):
    lib = ct.CDLL(str(Path(__file__).with_name("regions.so")))
    func = lib.sample_gametes
    func.argtypes = [ct.c_uint64, ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_void_p]
    n = 32768
    x = np.empty((n, 352), np.uint8)
    func(SEED, n, b.ends.ctypes.data, b.positions.ctypes.data, x.ctypes.data)
    alleles = np.unpackbits(x, axis=1, bitorder="little", count=b.length)
    assert np.abs(alleles.mean(0) - 0.5).max() < 0.015
    empirical = np.not_equal(alleles[:, 1:], alleles[:, :-1]).mean(0)
    starts = np.diff(b.d["chrom"]) != 0
    expected = np.where(starts, 0.5, -0.5 * np.expm1(-2 * np.diff(b.positions)))
    groups = {
        "boundary": starts,
        "same": ~starts & (expected == 0),
        "short": ~starts & (expected > 0) & (expected < 0.01),
        "long": ~starts & (expected >= 0.01),
    }
    rows = []
    for name, ix in groups.items():
        if ix.any():
            error = np.abs(empirical[ix] - expected[ix])
            assert error.max() < 0.015
            rows.append([name, n, int(ix.sum()), expected[ix].mean(), empirical[ix].mean(), error.max()])
    assert starts.sum() == 21
    save(out / "crossovers.tsv", "group gametes intervals expected observed max_error", rows)


def labels(out):
    first = np.zeros((2, 4, 4), int)
    single = np.zeros((2, 4, 4), int)
    for seed in range(TEST, STOP):
        _, truth, _, _, _ = layout(seed, 12)
        first += truth[0]
        single += truth[2]
        assert not (truth[2].any(2).all(0)).any()
        assert not truth[3:].any()
    assert (first.sum((1, 2)) == (STOP - TEST) * 3).all()
    assert (single.sum((1, 2)) == (STOP - TEST) * 2).all()
    assert first.min() > 90
    save(
        out / "positions.tsv",
        "side middle endpoint turnover_true split_true",
        [[*idx, first[idx], single[idx]] for idx in np.ndindex(first.shape)],
    )


def artificial(out, b):
    # Fixed eight-member middle. Assign independent balanced columns even at
    # inactive loci. Every person is resampled in every community and epoch.
    masks = matrices(split(b)[:1])
    pattern = masks[0][0].astype(bool)
    assert (pattern.sum(1) == 4).all() and (pattern.sum(0) <= 1).all()
    chrom = np.array([b.info["terms"][k]["chrom"] for k in b.route])
    ids = np.stack([np.flatnonzero(t) for t in pattern])
    rows = []
    total = 512
    for n in [8, 64]:
        for strength in (1.0, 0.5):
            rng = np.random.default_rng([SEED, 42, n, int(strength * 10)])
            rowsigns = hadamard(4)
            # Randomize regional identities within each period.
            slots = rng.random((total, 3, 4)).argsort(2)
            true = slots[:, 1, :, None, None] == slots[:, 0, None, :, None]
            true = true & (slots[:, 1, :, None, None] == slots[:, 2, None, None, :])
            shape = (total, 3, 4, n, len(chrom))
            z = np.where(rng.random(shape).argsort(axis=3) < n // 2, 1.0, -1.0)
            for t in range(3):
                a, d = ids[t : t + 2]
                active = z[:, t]
                sync = rng.random((total, 4, 1, 4)) < strength
                paired = active[..., a] * rowsigns[slots[:, t]][:, :, None, :]
                active[..., d] = np.where(sync, paired, active[..., d])
            assert (z.sum(3) == 0).all()
            for view in ("exact", "masked"):
                obs = z if view == "exact" else np.where(rng.random(shape) < 0.5, z, np.nan)
                x = obs.reshape(-1, n, len(chrom))
                shuffled = permute(x, chrom, rng)
                assert np.array_equal(np.sort(x, axis=1), np.sort(shuffled, axis=1), equal_nan=True)
                for method in ("moving", "fixed", "marginal", "shuffled"):
                    before, after = fingerprints(
                        covariances(shuffled if method == "shuffled" else x), masks
                    )

                    def shaped(s):
                        return s.reshape(total, 3, 4, 2, 4)

                    before, after = shaped(before), shaped(after)

                    def matches(u, v, t):
                        early, later = u[:, t, :, t], v[:, t + 1, :, t]
                        a, c = (early, later) if t == 0 else (later, early)
                        return similarity(a[:, None], c[:, :, None])[..., 1]

                    edges = []
                    for t in range(2):
                        if method == "fixed":
                            f = (matches(before, before, t) + matches(after, after, t)) / 2
                        elif method == "marginal":
                            v = obs[..., ids[t + 1]]
                            mu = np.nansum(v, 3) / np.maximum(1, np.isfinite(v).sum(3))
                            v = np.repeat(mu[:, :, :, None, :], 2, axis=3)
                            f = matches(v, v, t)
                        else:
                            f = matches(before, after, t)
                        edges.append(f)
                    # Sum distances, with no reward for an unavailable side.
                    score = edges[0][:, :, :, None] + edges[1][:, :, None, :]
                    eligible = np.isfinite(score)
                    chosen = win(np.where(eligible, score, -np.inf), true, (-2, -1))
                    if view == "exact" and method == "marginal":
                        assert np.all(chosen == 0.0625)
                    rows.append(
                        [
                            n,
                            strength,
                            view,
                            method,
                            total,
                            4 * total,
                            (eligible & true).sum(),
                            eligible.all((-2, -1)).sum(),
                            round(chosen.mean(), 8),
                        ]
                    )
    save(
        out / "positive.tsv",
        "people coupling view score networks corridors eligible all_candidates forced",
        rows,
    )


if __name__ == "__main__":
    start = time.monotonic()
    b = setup(Path(sys.argv[1]))
    out = Path(sys.argv[2]) / "out"
    labels(out)
    transmission(out, b)
    artificial(out, b)
    print("controls", time.monotonic() - start, flush=True)
