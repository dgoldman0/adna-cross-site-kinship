"""Insertion and matched disruption checks at frozen windows."""
from itertools import combinations
import numpy as np
from clock import REPS, stream
from common import row, require
from support import outside


def bank(calls):
    z, o = (calls == 0).sum(axis=0), (calls == 1).sum(axis=0)
    return z, o, (o + .5)/(z + o + 1), (z >= 2) & (o >= 2) & (z+o >= 14)


def screen(x, marker, mid, pairs, triples, table, gates=None):
    # x is person by replicate by marker, with any value >=2 missing.
    n = x.shape[1]
    measurable = np.ones(n, bool)
    direct = np.ones(n, bool)
    support = np.ones(n, bool)
    strict = np.ones(n, bool)
    weakest = np.full(n, np.inf)
    for (a, b), (freq, valid, background) in pairs.items():
        both = (x[a] < 2) & (x[b] < 2)
        same = x[a] == x[b]
        count = (both & ~marker).sum(axis=1)
        differences = (both & ~same & ~marker).sum(axis=1)
        flag = ((count >= 120) & (background > 0) & (background < 1)
                & (count*background - differences >= 3.75*np.sqrt(count*background*(1-background))))
        direct &= flag
        if gates is not None:
            gates[a,b] = flag
        live = both & valid
        measurable &= ((live & marker).sum(axis=1) >= 35) & ((live & ~marker).sum(axis=1) >= 120)
        p = np.where(x[a] == 1, freq, 1-freq)
        lr = np.log(.75 + .25 * same / p) * live
        ts, tv = lr[:, ~marker].sum(axis=1), lr[:, marker].sum(axis=1)
        weakest = np.minimum(weakest, ts + tv)
        support &= ((ts >= 4) & (tv > 0) & (lr[:, :mid].sum(axis=1) > 0)
                    & (lr[:, mid:].sum(axis=1) > 0))
    for (a, b, c), (z, o, valid) in triples.items():
        live = valid & (x[a] < 2) & (x[b] < 2) & (x[c] < 2)
        measurable &= ((live & marker).sum(axis=1) >= 15) & ((live & ~marker).sum(axis=1) >= 60)
        # The likelihood table is shared, but variable call masks require row-specific sums.
        keep = np.flatnonzero(measurable & support)
        js = np.flatnonzero(valid & live.any(axis=0))
        tv = marker[js]
        for first in range(0, len(keep), 48):
            r = keep[first:first+48]
            where = np.ix_(r, js)
            code = (x[a][where] + 2*x[b][where] + 4*x[c][where]) & 7
            scores = table[z[js], o[js], code] * live[where][:, :, None]
            tr, vr = scores[:, ~tv].sum(axis=1), scores[:, tv].sum(axis=1)
            support[r] &= (tr[:, 0] > tr[:, 1:].max(axis=1)) & (vr[:, 0] > 0)
            strict[r] &= vr[:, 0] > vr[:, 1:].max(axis=1)
    return measurable, support & measurable, direct, strict, weakest


def check_core(g, s, data, counts, table, members, bounds, item, trace=None):
    chrom, lo, mid, hi = bounds
    tv = s.tv[lo:hi]
    people = range(len(members))
    observed = g[list(members), lo:hi]
    def refs(which):
        return outside(data["peers"], data["groups"], chrom, [members[i] for i in which])
    def frequencies(which):
        idx = refs(which)
        require(len(idx) >= 20, "Reference union")
        return bank(g[idx, lo:hi])

    pairs, triples = {}, {}
    for a, b in combinations(people, 2):
        _, _, freq, live = frequencies((a, b))
        v = counts[row(members[a], members[b], len(g))]
        n, d = (v.sum(axis=0) - v[chrom])[:2]
        pairs[a, b] = (freq, live, d/n if n >= 10_000 else 0.)
    for three in combinations(people, 3):
        z, o, _, valid = frequencies(three)
        triples[three] = z, o, valid
    def assess(x, gates=None):
        return screen(x, tv, mid-lo, pairs, triples, table, gates)

    ok, passed, blind, strict, value = assess(observed[:, None, :])
    require(ok[0] and passed[0] and int(blind[0]) == int(item["direct"]), "Original core")
    require(abs(value[0] - float(item["strength"])) < .000006, "Original score")
    if triples:
        require(int(strict[0]) == int(item["triple_tv"]), "Original triple")

    # One historic carrier at a time. Use real transversions of the replacement
    # with the original missingness superimposed. Hold the reference bank fixed.
    swaps = usable = retained = 0
    for i in people:
        donors = np.array(sorted(set(refs([i])) & set(refs(people))), dtype=int)
        v = np.repeat(observed[:, None, :], len(donors), axis=1)
        change = tv & (observed[i] < 2)
        v[i][:, change] = g[donors, lo:hi][:, change]
        good, pass_swap, *_ = assess(v)
        swaps += len(donors)
        usable += int(good.sum())
        retained += int(pass_swap.sum())

    info = dict(swaps=swaps, usable=usable, retained=retained)
    _, _, freq, _ = frequencies(people)
    for shared in (True, False):
        rng = stream(item["key"], "insert" if shared else "background")
        size = (REPS, len(tv))
        founder = rng.random(size, dtype=np.float32) < freq
        x = np.full((len(people), *size), 2, np.uint8)
        for i in people:
            inherit = (rng.random(size, dtype=np.float32) < .5) & shared
            calls = np.where(inherit, founder, rng.random(size, dtype=np.float32) < freq)
            x[i] = np.where(observed[i] < 2, calls, 2)
        gates = {}
        good, match, hit, *_ = assess(x, gates)
        require(good.all(), "Changed masks")
        name = "insert" if shared else "background"
        info[name + "_checked"] = int(match.sum())
        info[name + "_direct"] = int((match & hit).sum())
        if trace is not None:
            connected = np.zeros((len(people), REPS), bool)
            connected[0] = True
            for _ in range(len(people)-1):
                for (a, b), flag in gates.items():
                    connected[b] |= flag & connected[a]
                    connected[a] |= flag & connected[b]
            trace[name+"_any"] = int((match & np.logical_or.reduce(list(gates.values()))).sum())
            trace[name+"_connected"] = int((match & connected.all(axis=0)).sum())
        if shared:
            detected = match & hit
    return info, detected
