"""Definitions fixed for Study 89. No panel or registry access here."""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SCALES = ("region_time", "country_time", "region", "country")
EPOCHS = ("before_-3000", "-3000_-1001", "-1000_-1", "0_999", "1000_onwards")
DESIGN = "e69448d863449a6ca171cef3fedf5427d56af61578b5609867c16e0ab9accafb"
CENSUS = "34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with open(path, "rb") as f:
        h = sha256()
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def fmt(value):
    if isinstance(value, (float, np.floating)):
        return f"{value:.10g}" if np.isfinite(value) else "NA"
    return value


def save(path, rows):
    it = iter(rows)
    first = next(it)
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(first)
        writer.writerow(map(fmt, first.values()))
        for row in it:
            require(tuple(row) == tuple(first), path.name)
            writer.writerow(map(fmt, row.values()))


def assign_roles(sites, discovery):
    withheld = set(sites[~discovery])
    def role(site, train):
        if not train:
            return "evaluation"
        if site in withheld or not site:
            return "excluded"
        key = sha256(("89|" + site).encode()).hexdigest()
        return "calibration" if int(key, 16) % 3 == 0 else "history"
    return np.array([role(s, t) for s, t in zip(sites, discovery, strict=True)])


def groups(data, scale):
    history = data["role"] == "history"
    place = data[scale.split("_")[0]]
    labels = [(x, EPOCHS[int(t)] if scale.endswith("_time") else "all")
              for x, t in zip(place, data["period"], strict=True)]
    cells = {}
    for i in np.flatnonzero(history):
        if place[i].lower() not in ("", "unknown", "..", "na", "other"):
            cells.setdefault(labels[i], []).append(i)
    return {k: np.array(v) for k, v in sorted(cells.items()) if len(v) >= 10}


def normalize(x):
    total = x.sum(axis=1, keepdims=True)
    return np.divide(x, total, out=np.zeros_like(x, dtype=float), where=total > 0)


def regularize(freq, observed, pooled, sizes):
    """Column per cell. Empty measurements carry the pooled prior only."""
    rate = (observed * freq + 20 * pooled[:, None]) / (observed + 20)
    return normalize(rate * np.sqrt(sizes[None, :]))


def weights(hits, chrom):
    """A chromosome has one vote even when it contributes several calls."""
    w = np.zeros(hits.shape, dtype=float)
    for c in np.unique(chrom):
        j = chrom == c
        w[:, j] = normalize(hits[:, j])
    return normalize(w)


def affinity(x, y):
    return np.sqrt(x*y).sum(axis=1)


def period_gap(first, last, site, i, j):
    return ((first[i] - last[j] >= 500) & (site[i] != site[j])
            & (site[i] != "") & (site[j] != ""))


def pairs(data, role, minimum):
    """Complete funnel. Orient each comparison toward the earlier person."""
    rows = np.flatnonzero(data["role"] == role)
    n = len(rows)
    flow = dict(role=role, chromosomes=minimum, people=n, possible=n*(n-1)//2)
    rows = rows[data["breadth"][rows] >= minimum]
    flow.update(carriers=len(rows), carrier_pairs=len(rows)*(len(rows)-1)//2)
    first, last, site = (data[k] for k in ("first", "last", "site"))
    rows = rows[np.isfinite(first[rows]) & np.isfinite(last[rows]) & (site[rows] != "")]
    x, y = np.triu_indices(len(rows), 1)
    a, b = rows[x], rows[y]
    flow["dated_sites"] = len(a)
    flow["cross_site"] = int((site[a] != site[b]).sum())
    i, j = np.where(first[a] > first[b], (a, b), (b, a))
    k = period_gap(first, last, site, i, j)
    i, j = i[k], j[k]
    flow["separated"] = len(i)
    hit = data["hit"]
    k = ~(hit[i] & hit[j]).any(axis=1)
    i, j = i[k], j[k]
    flow["disjoint"] = len(i)
    idx = data["local"]
    k = (data["overlap"][:, idx[i], idx[j]] >= 2000).all(axis=0)
    flow["assessable"] = int(k.sum())
    return i[k], j[k], flow


def comparisons(i, j, sites, outcome):
    """Query-specific pairs of earlier people from different sites."""
    left, right, owners = [], [], []
    for q in np.unique(i):
        edges = np.flatnonzero(i == q)
        s = sites[j[edges]]
        if len(edges) < 5 or len(set(s)) < 3:
            continue
        a, b = np.triu_indices(len(edges), 1)
        keep = (s[a] != s[b]) & (outcome[edges[a]] != outcome[edges[b]])
        if keep.any():
            left.extend(edges[a[keep]])
            right.extend(edges[b[keep]])
            owners.extend([q]*int(keep.sum()))
    return tuple(np.array(v, dtype=int) for v in (left, right, owners))


def rank_weights(owners, sites):
    """Equal mass per later site, person within site, comparison within person."""
    ids, inv, nt = np.unique(owners, return_inverse=True, return_counts=True)
    labels, gi, nq = np.unique(sites[ids], return_inverse=True, return_counts=True)
    return 1.0 / (len(labels) * nq[gi][inv] * nt[inv])


def concordance(prediction, truth, left, right):
    direction = np.sign(truth[left]-truth[right])
    return (1 + direction*np.sign(prediction[left]-prediction[right])) * .5


def fit_ridge(x, y, z):
    scale = x.std(axis=0)
    use = scale > 1e-12
    x0 = x[:, use].mean(axis=0)
    X = (x[:, use]-x0) / scale[use]
    Z = (z[:, use]-x0) / scale[use]
    penalty = .001 * len(y) * np.eye(X.shape[1])
    coeff = np.linalg.solve(X.T @ X + penalty, X.T @ (y - y.mean()))
    return y.mean() + Z @ coeff


class AppendRidge:
    """Cache the fixed predictors when permuting the two profile columns."""
    def __init__(self, x, y, z):
        self.center = y.mean()
        self.y = y - self.center
        self.penalty = .001 * len(y)
        sd = x.std(axis=0)
        use = sd > 1e-12
        base = x[:, use].mean(axis=0)
        self.x = (x[:, use] - base) / sd[use]
        self.z = (z[:, use] - base) / sd[use]
        gram = self.x.T @ self.x + self.penalty * np.eye(self.x.shape[1])
        self.inverse = np.linalg.inv(gram)
        self.coef = self.inverse @ (self.x.T @ self.y)
        self.original = self.center + self.z @ self.coef

    def predict(self, u, v):
        sd, mu = u.std(axis=0), u.mean(axis=0)
        keep = sd > 1e-12
        if not keep.any():
            return self.original
        a, b = [(m[:, keep] - mu[keep]) / sd[keep] for m in (u, v)]
        h = self.x.T @ a
        correction = self.inverse @ h
        schur = a.T @ a + self.penalty*np.eye(a.shape[1]) - h.T @ correction
        extra = np.linalg.solve(schur, a.T @ self.y - h.T @ self.coef)
        return self.original + (b-self.z @ correction) @ extra
