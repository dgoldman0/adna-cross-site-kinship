"""Array checks and adapters for the pinned single-allele copy model."""
from hashlib import sha256
from itertools import combinations
from types import SimpleNamespace
import numpy as np

from genetic_kinship.copies import coefficients
from ledger import check, population, read, reference


def stream(*parts):
    key = "/".join(map(str, ("study33", *parts)))
    return np.random.default_rng(int.from_bytes(sha256(key.encode()).digest()[:16], "big"))


class Data:
    def __init__(self, work, prep):
        self.people, self.blocks, self.held = population()
        self.idx = {n: i for i, n in enumerate(self.people)}
        self.g = np.load(work / "calls.npy", mmap_mode="r")
        with np.load(work / "map.npz") as m:
            self.m = SimpleNamespace(**m)
        for r in read(prep / "arrays.tsv"):
            a = self.g if r["array"] == "calls" else getattr(self.m, r["array"])
            check(sha256(memoryview(a)).hexdigest() == r["sha256"], "Array digest")
        self.starts = np.searchsorted(self.m.chrom, np.arange(24))

    def window(self, names, c, low, high, bank=None):
        left, right = self.starts[c:c+2]
        i, j = left + np.searchsorted(self.m.cm[left:right], [low, high])
        if bank is None:
            bank = reference(names, self.people, self.blocks, self.held)
        ref = self.g[[self.idx[n] for n in bank], i:j]
        z, o = (ref == 0).sum(axis=0), (ref == 1).sum(axis=0)
        x = self.g[[self.idx[n] for n in names], i:j]
        valid = (o >= 2) & (z >= 2) & (o + z >= 14)
        return SimpleNamespace(z=z, o=o, valid=valid, calls=x, bank=len(bank),
                               cm=self.m.cm[i:j], bp=self.m.bp[i:j], tv=self.m.tv[i:j],
                               f=(o+.5)/(o+z+1))


def sites(w, n, lo, hi, stress, hole=False):
    ok = w.valid & (w.calls[:n] < 2).all(axis=0) & (w.cm >= lo) & (w.cm < hi)
    keep = np.flatnonzero(ok)[::2 if stress else 1]
    if hole:
        keep = keep[np.abs(w.cm[keep] - (lo+hi)/2) >= 4]
    return keep


def largest(cm, lo, hi):
    return float(np.diff(np.r_[lo, cm, hi]).max())


def table(states, f, chosen=None):
    """Log ratios for every pattern, using the first assignment as reference."""
    n = len(states[0])
    weights = coefficients(states)
    if chosen is not None:
        weights = weights[:, chosen]
    powers = np.stack([f**i * (1-f)**j for i in range(n+1) for j in range(n+1)])
    p = weights @ powers
    check((p > 0).all(), "Invalid probabilities")
    return np.log(p / p[:, :1])


def pattern(calls):
    return sum(calls[:, i].astype("u1") << i for i in range(calls.shape[1]))


def sampled(rng, first, second, stress):
    y = np.where(rng.integers(2, size=first.shape, dtype=np.uint8), first, second)
    if stress:
        y ^= rng.random(y.shape) < .01
    return y


def by_bin(scores, codes, bins, n, sel=None):
    """Sum positions within bins, including leading, trailing and internal empty bins."""
    if sel is None:
        sel = np.arange(len(bins))
    x = bins[sel]
    check(np.all((0 <= x) & (x < n)) and np.all(np.diff(x) >= 0), "Grid order")
    out = np.zeros((len(codes), scores.shape[1], n))
    if not len(x):
        return out
    first = np.r_[0, np.flatnonzero(x[1:] != x[:-1])+1]
    ix = codes[:, sel]
    for j in range(1, scores.shape[1]):
        out[:, j, x[first]] = np.add.reduceat(scores[ix, j, sel], first, axis=1)
    return out


def reorder(states, order):
    return tuple(tuple(row[i] for i in order) for row in states)


def subset_states(k):
    """One ancestral copy for a subset, with distinct outside homologues."""
    members = [()] + [s for n in range(2, k+1) for s in combinations(range(k), n)]
    states = tuple(tuple(("A" if i in s else "BCDE"[i])+"FGHI"[i]
                         for i in range(k)) for s in members)
    return members, states
