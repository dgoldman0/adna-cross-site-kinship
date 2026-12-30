"""Study 82. Draw pedigrees, form the five networks and compare joint marker use."""

import ctypes as ct
import hashlib
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import PCAModel, project_pca_ridge
from evidence import basic, layout, membership
from generate import array_digest
from observations import standard
from panel import BINS, SEED, SITES
from sources import community, save, versions

TRAIN, CAL, TEST = 384, 768, 768
FIRST = TRAIN + CAL
STOP = FIRST + TEST
SPAN = (20, 50, 100)
VIEWS = ("sparse8", "sparse16", "phase8", "single8")
SETTINGS = [(g, v) for g in SPAN for v in VIEWS if g == 50 or v != "single8"]
SETS = {"main": (0, STOP, 12), "repeat": (STOP, STOP+TEST, 12),
        "weak": (STOP+TEST, STOP+2*TEST, 2), "pilot": (5000, 5016, 12)}
ORDER = ["within"] + [f"{name}_{kind}" for name in BINS for kind in ("pair", "higher", "swap")] + ["atlas"]
SUPPORT = ["within"] + [f"{name}_{kind}" for name in BINS for kind in ("two", "three", "four", "swap")] + ["atlas"]
BASE = ["mask", "background", "focal", "atlas_mask", "regional"]
WIDTHS = [3, 5, 4, 3, 4]
COLS = list(zip(BASE, WIDTHS)) + [(p+k, 2) for p in ("", "random_", "flip_") for k in ORDER]


class Panel:
    def __init__(self, root):
        self.p = p = dict(np.load(root / "panel.npz"))
        self.size = len(p["chrom"])
        self.words = (self.size + 63) // 64
        self.part = [np.flatnonzero(p["chrom"] == i) for i in range(1, 23)]
        self.focus = p["tri"].ravel()
        self.atlas, pairs = np.unique(p["pairs"].ravel(), return_inverse=True)
        self.keep = np.r_[self.focus, self.atlas]
        self.panel = np.r_[p["bg"], self.focus]
        self.reg = np.union1d(p["bg"], self.atlas)
        self.pairs = np.ascontiguousarray(pairs.reshape(-1, 2)+SITES, dtype="i")
        self.k = SITES + 3*25*256 + len(self.pairs)
        self.center = p["freq"]
        self.scale = np.sqrt(np.maximum(self.center*(1-self.center), .01))
        self.pc = PCAModel(np.arange(len(p["bg"])), p["mu"], p["sd"], p["v"], None, None, ())
        self.pc0, self.sd = standard(self.project(p["gt"][p["ref"]]))
        self.lib = ct.CDLL(str(root / "linked.so"))
        self.lib.regions.argtypes = [ct.c_uint64, ct.c_int] + [ct.c_void_p]*4
        self.lib.regions.restype = ct.c_int
        self.lib.joint.argtypes = [ct.c_int]*4 + [ct.c_uint32] + [ct.c_void_p]*3
        self.lib.joint.restype = None
        self.sites = [np.flatnonzero(p["site"] == i) for i in range(4)]
        self.swap = np.array([0, 2, 1, 4, 3])
        self.orders = 2 + (np.arange(5)[:, None] >= 3) + (np.arange(5)[None, :] >= 3)

    def project(self, observations):
        x = observations[..., self.p["bg"]]
        dosage = np.where(x < 0, 3, 2*x) if x.ndim == 2 else np.where(x[:, 0] < 0, 3, x.sum(1))
        return project_pca_ridge(community.pack(dosage.astype("u1")), np.arange(len(x)), self.pc)[0]

    def genomes(self, seed, drift, evaluation_start=FIRST):
        rng = np.random.default_rng([SEED, seed, drift, 1])
        role = int(seed >= evaluation_start)
        p = self.p
        init = np.zeros((4, 80, 2, self.words*64), np.uint8)
        for part in self.part:
            pool = []
            for src, n in [("south", 30), ("north", 50)]:
                g = p[src][role]
                pool.append(g[rng.random((4, len(g))).argsort(1)[:, :n]])
            ix = rng.permuted(np.hstack(pool), axis=1)
            assert (np.diff(np.sort(ix, axis=1), axis=1) > 0).all()
            s = slice(part[0], part[-1]+1)
            init[:, :, :, s] = p["gt"][ix, :, s]
        founders = np.packbits(init, axis=-1, bitorder="little")
        dest = np.empty((3, 28, 16, 2, self.words*8), np.uint8)
        assert founders.flags.c_contiguous
        count = self.lib.regions(int(rng.bit_generator.random_raw()), drift, p["ends"].ctypes.data,
                                 p["pos"].ctypes.data, founders.ctypes.data, dest.ctypes.data)
        assert np.array_equal(dest[1, 24:], dest[2, 4:8])
        assert np.array_equal(dest[0, :4], dest[2, :4])
        assert np.array_equal(dest[0, 12:20], dest[1, 12:20])
        for group in [founders, *dest]:
            a, b = group.reshape(-1, 2, self.words*8).transpose(1, 0, 2)
            keys = np.hstack([a & b, a ^ b])
            assert len(set(map(bytes, keys))) == len(keys)
        return dest, count

    def observe(self, packed, seed, drift, gap, left, right, add_single=False):
        rng = np.random.default_rng([SEED, seed, drift, gap, 2])
        slots = np.arange(28)
        slots[8:12] -= 4
        slots[16:20] -= 4
        slots[24+left] = 20 + right
        template = np.array([rng.choice(self.sites[j], 16) for j in rng.integers(4, size=28)])
        valid = self.p["mask"][template[slots]].reshape(-1, self.size)
        order = (16*slots[:, None] + np.arange(16)).ravel()
        x = np.unpackbits(packed, axis=-1, count=self.size, bitorder="little")
        x = x.reshape(-1, 2, self.size).view("i1")
        error = (rng.random(valid.shape, dtype="f") < .005)[order]

        def masked(choice):
            y = np.where(choice, x[:, 0], x[:, 1]) ^ error
            y[~valid] = -1
            return y

        single = None
        sparse = masked(rng.integers(2, size=valid.shape, dtype="i1")[order])
        if gap == 50 or add_single:
            single = masked(rng.integers(2, size=(len(x), 22), dtype="i1")[order][:, self.p["chrom"]-1])
            assert np.array_equal(single < 0, sparse < 0)
        return (sparse, sparse, x, single)

    def raw(self, data, mode, seed):
        assert data.shape[:2] == (28, len(self.keep)) and data.flags.c_contiguous and data.dtype == np.int8
        out = np.empty((28, 2, self.k), dtype="f")
        self.lib.joint(data.shape[-1], data.shape[1], len(self.pairs), mode, seed, data.ctypes.data,
                       self.pairs.ctypes.data, out.ctypes.data)
        return out

    def summarize(self, raw, nodes, record):
        # All outer samples in membership() occupy rows 0:12. The other rows
        # specify the middle samples under each possible settlement substitution.
        middle = nodes[:, 4:8][:, None, :, None] - 12
        outer = nodes[:, [range(4), range(8, 12)]][:, :, None, :]
        scores, counts = [], []
        def support(n, maximum):
            if record:
                counts.append([n.min(), (n == 0).sum(), n.sum(), maximum * n.size])

        def add(product, den, maximum=None):
            n = den[middle, outer]
            if maximum is not None:
                support(n, maximum)
            z = product[middle, outer]/np.maximum(n, 1)
            rel = z-z.mean(-1, keepdims=True)-z.mean(-2, keepdims=True)+z.mean((-2, -1), keepdims=True)
            scores.extend([z, np.where(n > 0, rel, 0)])

        def dot(vals):
            return vals[12:] @ vals[:12].T

        def simple(a):
            add(dot(a[:, 0]), dot(a[:, 1]), a.shape[-1])

        simple(raw[:, :, :SITES])
        groups = raw[:, :, SITES:-len(self.pairs)].reshape(28, 2, 3, 5, 5, 256)
        for t in range(3):
            r = groups[:, :, t]
            simple(r[:, :, :3, :3].reshape(28, 2, -1))
            triple = r[:, :, self.orders == 3].reshape(28, 2, -1)
            quad = r[:, :, 3:, 3:].reshape(28, 2, -1)
            n3, n4 = dot(triple[:, 1]), dot(quad[:, 1])
            if record:
                support(n3[middle, outer], 12*256)
                support(n4[middle, outer], 4*256)
            add(dot(triple[:, 0])+dot(quad[:, 0]), n3+n4)
            # At each step only the 20 terms involving a substituted marker enter.
            new = []
            for step in (0, 1):
                a = r if step == 0 else r.swapaxes(2, 3)
                u = a[12:, :, 1:].reshape(16, 2, -1)
                v = a[:12, :, self.swap[1:]].reshape(12, 2, -1)
                p = u[:, 0] @ v[:, 0].T
                denom = u[:, 1] @ v[:, 1].T
                new.append((p, denom))
            prod, num = [np.where(np.arange(12) < 4, a, b) for a, b in zip(*new)]
            add(prod, num, 20*256)
        simple(raw[:, :, -len(self.pairs):])
        assert len(scores) == len(ORDER)*2
        return scores, counts

    def features(self, x, pc, ids, nodes, seed):
        a = x if x.ndim == 2 else x.mean(1)
        values = a[ids]
        valid = values >= 0
        num = valid.sum(1)
        means = (np.where(valid, values, 0).sum(1) / np.maximum(1, num) - self.center) / self.scale
        means[num == 0] = np.nan
        def mask(ix):
            avail = num[:, ix] / ids.shape[1]
            d = basic(avail, nodes)
            return [d[1], d[2], basic(avail.mean(1, keepdims=True), nodes)[0]]

        base = mask(self.panel) + basic(means[:, self.p["bg"]], nodes)[:3]
        base += basic(pc[ids].mean(1), nodes)[:2]
        for ix, total in [(self.focus, self.panel), (self.atlas, self.reg)]:
            if ix is self.atlas:
                base.extend(mask(total))
            base += basic(means[:, ix], nodes)[:3] + basic(means[:, total], nodes)[2:3]
        data = x[ids].reshape(28, -1, self.size)[:, :, self.keep]
        data = np.ascontiguousarray(data.transpose(0, 2, 1))
        flip = np.flatnonzero(self.p["flip"]) * 3 + 2
        q = data[:, flip]
        data[:, flip] = np.where(q < 0, -1, 1-q)
        for mode in (0, 1, 2):
            if mode == 2 and x.ndim == 2:
                base.extend([np.zeros_like(base[0])]*(len(ORDER)*2))
                continue
            raw = self.raw(data, mode, seed + mode)
            products, support = self.summarize(raw, nodes, mode == 0)
            base.extend(products)
            if mode == 0:
                counts = support
        features = np.stack(base, -1).astype("f")
        assert features.shape == (5, 2, 4, 4, sum(k for _, k in COLS)) and np.isfinite(features).all()
        return features, np.array(counts, dtype="i8")


def simulate(job):
    seed, drift, full, root = job
    nodes, truth, province, l, r = layout(seed + 82000, drift)
    dest, retries = panel.genomes(seed, drift)
    observations = []
    for gap, packed in zip(SPAN, dest):
        if not full and gap != 50:
            continue
        streams = panel.observe(packed, seed, drift, gap, l, r)
        for j, x in enumerate(streams):
            if x is None:
                continue
            if j != 1:
                pc = (panel.project(x) - panel.pc0) / panel.sd
            ids = membership(l, r, 16 if j == 1 else 8)
            observations.append(panel.features(x, pc, ids, nodes, SEED + seed*211 + gap + j*1000000))
    e, support = [np.stack(t) for t in zip(*observations)]
    data = dict(features=e, counts=support, truth=truth, province=province)
    name = root / f"sample_{seed}.npz"
    np.savez(name, **data)
    return [seed, drift, retries, hashlib.sha256(dest.tobytes()).hexdigest(), array_digest(name)]


def main(root, workers, plan):
    global panel
    versions()
    panel = Panel(root)
    start = time.monotonic()
    i, j, drift = SETS[plan]
    args = [(seed, drift, plan in ("main", "pilot"), root) for seed in range(i, j)]
    rows = []
    with mp.get_context("fork").Pool(workers) as pool:
        for row in pool.imap(simulate, args):
            rows.append(row)
            if len(rows) % 128 == 0 or len(rows) == len(args):
                print(plan, "networks", len(rows), "seconds", round(time.monotonic()-start, 3), flush=True)
    save(root / "out" / (plan + "_hashes.tsv"), "seed drift redraws genomes_sha256 evidence_sha256", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
