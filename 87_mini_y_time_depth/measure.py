"""Measurements for Study 87. All genomic distances are in centimorgans."""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256

import numpy as np
from scipy.spatial.distance import cdist

BANDS = ("0-499", "500-1999", "2000-4999", "5000+")
METHODS = ("pattern", "constituent", "separate")
LIMITS = np.array([500, 2000, 5000])
REPS = 131071


def seed(key):
    return int.from_bytes(sha256(key.encode()).digest()[:8], "big")


def strict(draws, posterior):
    """Call a fitted state, keeping ambiguous and inadequately observed people apart."""
    enough = 2 * (draws >= 0).sum(axis=1) >= draws.shape[1]
    minor = (draws == 1).sum(axis=1)
    return np.select([enough & (minor >= 2) & (posterior >= .8),
                      enough & (minor == 0) & (posterior <= .05)],
                     [1, 0], default=-1).astype(np.int8)


def costs(pc, coverage, assay, dates, blocked):
    """Prepare distances without viewing any tested chromosome or geographic label."""
    dis = cdist(pc, pc, "sqeuclidean")
    dis /= dis.mean()
    dc = np.abs(coverage[:, None] - coverage)
    dt = np.abs(dates[:, None] - dates)
    dis += (dc / .1) ** 2 + (dt / 1000) ** 2 + (assay[:, None] != assay)
    allowed = (dc <= .25) & (dt <= np.maximum(1000, np.abs(dates) / 5)[:, None])
    dis[~allowed | blocked] = np.inf
    return dis


def units(states, costs):
    cases = np.flatnonzero(states == 1)
    controls = np.flatnonzero(states == 0)
    sub = costs[np.ix_(cases, controls)]
    matches = []
    for row in np.argsort(np.isfinite(sub).sum(axis=1), kind="stable"):
        if len(controls):
            col = np.argmin(sub[row])
            if np.isfinite(sub[row, col]):
                matches.append((cases[row], controls[col]))
                sub[:, col] = np.inf
    return np.asarray(matches, dtype=int).reshape(-1, 2)


def bands(early, late, i, j):
    lo = np.maximum(0, np.maximum(early[i] - late[j], early[j] - late[i]))
    hi = np.maximum(late[j] - early[i], late[i] - early[j])
    group = np.searchsorted(LIMITS, lo, side="right")
    return group, group == np.searchsorted(LIMITS, hi, side="right")


def ring(cm, lo, hi, lower, upper):
    dist = np.maximum(lo - cm, cm - hi)
    return np.flatnonzero((dist >= lower) & (dist < upper))


def windows(cm, lo, hi):
    def shifted(offset):
        return ring(cm, lo + offset, hi + offset, .05, .5)
    return (shifted(0), np.r_[shifted(-30), shifted(-20)], np.r_[shifted(20), shifted(30)],
            ring(cm, lo, hi, .5, 1.5), ring(cm, lo, hi, 1.5, 4))


def products(draws, matched, left, right, cols):
    # Difference-product totals and joint denominators use exactly the same sites.
    a, b = (draws[np.ix_(ix, cols)] for ix in matched.T)
    valid = (a >= 0) & (b >= 0)
    delta = np.where(valid, a - b, 0)
    total = np.empty(len(left), dtype=np.int32)
    count = np.empty_like(total)
    for off in range(0, len(left), 1024):
        sl = slice(off, off + 1024)
        u, v = left[sl], right[sl]
        total[sl] = (delta[u] * delta[v]).sum(axis=1)
        count[sl] = (valid[u] & valid[v]).sum(axis=1)
    return total, count


def ratio(total, count, floor):
    return np.divide(total, count, where=count >= floor, out=np.full(len(total), np.nan))


def swap_test(key, i, j, diff, reps=REPS):
    """Conditional Monte Carlo. One sign per matched unit, including every recurrence."""
    idx, rev = np.unique(np.r_[i, j], return_inverse=True)
    a, b = np.split(rev, 2)
    w = np.zeros((len(idx), len(idx)))
    np.add.at(w, (a, b), diff)
    rng = np.random.default_rng(seed(key))
    exceed = 0
    for off in range(0, reps, 2048):
        signs = (2 * rng.integers(2, size=(min(2048, reps-off), len(idx))) - 1).astype(float)
        vals = ((signs @ w) * signs).sum(axis=1)
        exceed += int((vals >= diff.sum() - 1e-11).sum())
    return (1 + exceed) / (1 + reps)


def holm(rows):
    tests = sorted((r for r in rows if np.isfinite(r["p"])), key=lambda r: r["p"])
    prior = 0.
    for i, row in enumerate(tests):
        prior = max(prior, min(1., row["p"] * (len(tests) - i)))
        row["adjusted"] = prior


def mean(vector):
    return np.nanmean(vector) if np.isfinite(vector).any() else np.nan


@dataclass
class Observation:
    # persons has columns carrier, control, carrier, control.
    persons: np.ndarray
    near: np.ndarray
    distant: np.ndarray
    placebo: np.ndarray
    mid: np.ndarray
    far: np.ndarray
    stable: np.ndarray

    @property
    def effect(self):
        return self.near - self.distant


def score(draws, matched, indices, early, late, blocked):
    """Each quartet is visited once, with loss counts even in empty time bands."""
    x, y = np.triu_indices(len(matched), 1)
    group, stable = bands(early, late, matched[x, 0], matched[y, 0])
    nominated = np.bincount(group, minlength=4)
    allowed = np.ones(len(x), dtype=bool)
    for a in matched.T:
        for b in matched.T:
            allowed &= ~blocked[a[x], b[y]]
    x, y, group, stable = x[allowed], y[allowed], group[allowed], stable[allowed]
    near, neg, pos, mid, far = [products(draws, matched, x, y, idx) for idx in indices]
    n = ratio(*near, 5)
    d = ratio(neg[0]+pos[0], neg[1]+pos[1], 10)
    place = ratio(*neg, 5) - ratio(*pos, 5)
    m, f = ratio(*mid, 5), ratio(*far, 5)
    people = np.column_stack([matched[x], matched[y]])
    for k, band in enumerate(BANDS):
        mask = group == k
        near_ok = mask & np.isfinite(n)
        ok = near_ok & np.isfinite(d)
        counts = dict(nominated=nominated[k], unblocked=int(mask.sum()), near_ok=int(near_ok.sum()),
                      usable=int(ok.sum()), near_calls=near[1][ok].sum(),
                      distant_calls=(neg[1][ok] + pos[1][ok]).sum())
        yield band, counts, Observation(people[ok], n[ok], d[ok], place[ok], m[ok], f[ok], stable[ok])


def deletions(people, effects):
    """Recalculate a marker mean after each person is removed from all their quartets."""
    valid = np.isfinite(effects)
    effects, people = effects[valid], people[valid]
    ids, index, counts = np.unique(people.ravel(), return_inverse=True, return_counts=True)
    sums = np.bincount(index, np.repeat(effects, people.shape[1]))
    return ids, ratio(effects.sum() - sums, len(effects) - counts, 1)


def individual(key, band, obs):
    n = len(obs.near)
    units = np.unique(obs.persons[:, ::2]).size
    p, min_omit = np.nan, np.nan
    if band != BANDS[0] and units >= 18 and n >= 20:
        p = swap_test(key + "|" + band, *obs.persons[:, ::2].T, obs.effect)
        min_omit = np.min(deletions(obs.persons[:, ::2], obs.effect)[1])
    return dict(units=units, p=p, min_omit=min_omit, adjusted=np.nan)


def jackknife(ests):
    return np.std(ests) * np.sqrt(len(ests) - 1) if len(ests) >= 2 else np.nan


def jack_stats(records):
    """Equal-weight markers. Paired contrasts re-intersect markers on every deletion."""
    # Each record contains chromosome and one or two (people, measurements) tuples.
    n = len(records)
    if not n:
        return dict(estimate=np.nan, chromosomes=0, people=0, se_chr=np.nan, se_person=np.nan,
                    min_chr=np.nan)
    chrom, means, changes = [], [], {}
    for c, vectors in records:
        original = [mean(vals) for people, vals in vectors]
        effect = original[0] - (original[1] if len(original) > 1 else 0)
        means.append(effect)
        chrom.append(c)
        omit = []
        for people, vals in vectors:
            ids, deleted = deletions(people, vals)
            omit.append(dict(zip(ids, deleted)))
        for who in set().union(*omit):
            after = [d.get(who, m) for d, m in zip(omit, original)]
            value = after[0] - (after[1] if len(after) > 1 else 0)
            delta = changes.setdefault(who, [0., 0])
            if np.isfinite(value):
                delta[0] += value - effect
            else:
                delta[0] -= effect
                delta[1] += 1
    total = sum(means)
    people_omit = [(total+d)/(n-lost) if n > lost else np.nan for d, lost in changes.values()]
    chrom, means = np.asarray(chrom), np.asarray(means)
    chr_omit = [mean(means[chrom != c]) for c in np.unique(chrom)]
    return dict(estimate=total/n, chromosomes=len(chr_omit), people=len(people_omit),
                se_chr=jackknife(chr_omit), se_person=jackknife(people_omit), min_chr=min(chr_omit))
