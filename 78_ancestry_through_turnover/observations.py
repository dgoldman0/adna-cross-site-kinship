"""Readouts for the projected Atlas states on the two public founder pools."""

import ctypes as ct
import json
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import PCAModel, project_pca_ridge
from pattern_atlas.models.recognition import (
    chain_target_posterior,
    fit_chain_model,
    fit_short_ld_two_copy,
    two_copy_carrier_posterior,
)
from sources import community, four


def standard(x):
    return np.nanmean(x, 0), np.maximum(np.nanstd(x, 0), 1e-5)


def time_noise(rng, dates):
    lo, hi = dates.transpose(2, 0, 1)
    u = rng.random(len(lo)) * (hi - lo).sum(1)
    i = np.arange(len(lo))
    j = ((hi - lo).cumsum(1) < u[:, None]).sum(1)
    return lo[i, j] + rng.random(len(lo)) * (hi[i, j] - lo[i, j])


def sample(rng, f, n):
    priority = rng.permutation(len(f))
    return rng.permutation(priority[np.unique(f[priority], return_index=True)[1]])[:n]


class Model:
    """One or two linked windows. The same weights apply at all simulation times."""

    def __init__(self, term, inv, train):
        self.ix = []
        self.ids = []
        self.mods = []
        blocks = term["blocks"]
        for b in blocks:
            use = [i for i, x in enumerate(b["cols"]) if x in inv]
            ix = np.array([inv[b["cols"][i]] for i in use])
            assert len(ix) >= 2
            self.ix.append(ix)
            self.ids.append(b["target"])
            self.mods.append(
                fit_short_ld_two_copy(train[:, ix], np.array(b["theta"])[:, use], np.array(b["p"])[use])
            )
        self.cols = np.concatenate(self.ix)
        if len(blocks) == 2:
            self.chain = fit_chain_model(
                [train[:, i] for i in self.ix], self.mods, [max(0.05, blocks[1]["start"] - blocks[0]["end"])]
            )
        else:
            assert len(blocks) == 1

    def masked(self, x):
        obs = [x[:, i] for i in self.ix]
        if len(obs) == 1:
            y = two_copy_carrier_posterior(obs[0], self.mods[0])[:, self.ids[0] - 1]
            valid = (obs[0] >= 0).sum(1) >= 2
        else:
            y = chain_target_posterior(obs, self.chain, self.ids)
            valid = (obs[0] >= 0).any(1) & (obs[1] >= 0).any(1)
        y[~valid] = np.nan
        return y

    def phased(self, x):
        # Full copies observed. Sum over the latent state of one copy at a time.
        like = []
        for i, m in zip(self.ix, self.mods):
            z = x[:, i]
            mu = m.mu()
            ll = z @ np.log(mu / (1 - mu)).T + np.log(1 - mu).sum(1)
            like.append(np.exp(ll - ll.max(1, keepdims=True)))
        a = like[0] * self.mods[0].pi
        p = a[:, self.ids[0]]
        if len(like) == 2:
            tr = self.chain.transitions[0]
            p = p * tr[tuple(self.ids)] * like[1][:, self.ids[1]]
            a = (a @ tr) * like[1]
        return 1 - (1 - p / a.sum(1)).reshape(-1, 2).prod(1)


class Bank:
    def __init__(self, path, name):
        self.name = name
        self.d = d = dict(np.load(path / (name + ".npz")))
        self.info = info = json.loads((path / "terms.json").read_text())
        pat = info["patterns"]
        self.triples = info["triples"]
        self.route = sorted({k for t in self.triples for p in t for k in pat[p]})
        self.parent = sorted(pat[four.PARENT])
        self.keys = self.route + sorted(set(self.parent) - set(self.route))
        inv = {v: i for i, v in enumerate(d["cols"])}
        self.bg = d["bg"]
        self.focal = np.setdiff1d(np.arange(len(inv)), self.bg)
        self.pc = PCAModel(self.bg, d["mu"], d["sd"], d["v"], None, None, ())
        training = d["gt"][d["training"]]
        r = np.random.default_rng([78001, 201])
        draw = np.where(r.integers(2, size=training[:, 0].shape), training[:, 1], training[:, 0])
        self.models = [Model(info["terms"][k], inv, draw) for k in self.keys]
        self.pc0, self.pcscale = standard(self.project(training))
        self.center = training.mean((0, 1))
        self.scale = np.sqrt(np.maximum(self.center * (1 - self.center), 0.01))
        self.length = len(inv)
        self.ends = np.zeros(22)
        self.positions = np.zeros(self.length)
        left = 0.0
        for c in range(1, 23):
            cm = d["cm"][d["chrom"] == c]
            assert np.diff(cm).min() >= 0
            end = left + (cm[-1] - cm[0]) / 100
            self.positions[d["chrom"] == c] = np.minimum(np.nextafter(end, 0), left + (cm - cm[0]) / 100)
            self.ends[c - 1] = left = end
        assert np.all(np.diff(self.positions) >= 0)
        self.lib = ct.CDLL(str(Path(__file__).with_name("transmit.so")))
        self.lib.generate.argtypes = [
            ct.c_uint64,
            ct.c_int,
            ct.c_void_p,
            ct.c_void_p,
            ct.c_int,
            ct.c_void_p,
            ct.c_void_p,
            ct.c_void_p,
            ct.c_int,
        ]
        self.lib.generate.restype = None
        self.norm = {}
        # Separate donor frequency, ancestry and coverage regressions for each observation type.
        for masked in [False, True]:
            x = training if not masked else np.tile(draw, (3, 1))
            if masked:
                valid = d["mask"][r.integers(len(d["mask"]), size=len(x))]
                x = np.where(valid, x, -1)
            y = self.states(x, masked, len(self.keys))
            pc = self.covariates(x, masked)
            mu, sd = standard(y)
            reg = []
            for v in ((y - mu) / sd).T:
                good = np.isfinite(v)
                reg.append(np.linalg.lstsq(pc[good], v[good], rcond=1e-8)[0])
            self.norm[masked] = mu, sd, np.array(reg).T

    def project(self, x):
        dosage = np.where(x >= 0, x * 2, 3) if x.ndim == 2 else x.sum(1)
        return project_pca_ridge(community.pack(dosage.astype("uint8")), np.arange(len(x)), self.pc)[0]

    def covariates(self, x, masked):
        return np.column_stack(
            [
                (self.project(x) - self.pc0) / self.pcscale,
                (x >= 0).mean(1) if masked else np.ones(len(x)),
                np.ones(len(x)),
            ]
        )

    def states(self, x, masked, n=None):
        n = n or len(self.route)
        if masked:
            return np.column_stack([m.masked(x) for m in self.models[:n]])
        gt = x.reshape(-1, self.length)
        return np.column_stack([m.phased(gt) for m in self.models[:n]])

    def founders(self, rng):
        v = np.zeros(160, int)
        a = rng.choice(self.d["pool0"], 60, replace=False)
        b = rng.choice(self.d["pool1"], 90, replace=False)
        v[:40], v[40:120] = a[:40], b[:80]
        v[120:125], v[130:135], v[125:130], v[135:140] = a[40:45], a[45:50], b[80:85], b[85:]
        v[140:145], v[150:155] = a[50:55], a[55:]
        assert len(np.unique(v[np.r_[0:145, 150:155]])) == 150
        return v

    def simulate(self, index, gap, depth=0):
        rng = np.random.default_rng([77001 if depth else 78001, int(self.name == "wide"), gap, index])
        donor = self.founders(rng)
        n = 2 if depth else 15
        copies = np.empty((n, 20, 2, self.length), np.int16)
        families = np.empty((n, 20), np.int16)
        truth = np.zeros((n, 4))
        self.lib.generate(
            int(rng.bit_generator.random_raw()),
            gap,
            self.ends.ctypes.data,
            self.positions.ctypes.data,
            self.length,
            copies.ctypes.data,
            families.ctypes.data,
            truth.ctypes.data,
            depth,
        )
        assert np.min(copies) >= 0 and np.max(copies) < 310
        assert not np.isin(copies // 2, np.arange(145, 150)).any()
        assert (truth[:, 0] <= truth[:, 1] + 1e-9).all()
        if not depth:
            assert truth[6, 0] == 0 and truth[6, 2] == 0 and np.all(families[5] == families[6])
        return self.d["gt"][donor[copies // 2], copies % 2, np.arange(self.length)], families, truth, rng
