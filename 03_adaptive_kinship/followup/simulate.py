"""Known relationships by gene dropping. No founder is reused across trios."""
from types import SimpleNamespace

import numpy as np

from adaptive_kinship.panels import Panel

SEEDS = (2801, 2802, 2803)
HISTORIES = ("line3", "line4", "cousins4", "line5", "coparents")


def generate(seed):
    rng = np.random.default_rng(seed)
    size = 7600
    n = 22*size
    freq = rng.uniform(.15, .85, n)
    chrom = np.repeat(np.arange(1, 23), size)
    bp = np.tile(40000000 + np.arange(size)*10000, 22)
    cm = np.tile(np.linspace(0., 150., size), 22)
    sub = rng.choice(6, n, p=[.375, .375, .0625, .0625, .0625, .0625])
    smap = SimpleNamespace(chrom=chrom, bp=bp, cm=cm, tv=sub >= 2, sub=sub)
    rows, calls, truth = [], {}, {}

    def founder():
        return rng.random((2, n)) < freq

    def gamete(parent):
        # Independent chromosome starts and Poisson increments in Morgans.
        flips = rng.poisson(1.5/(size-1), (22, size))
        flips[:, 0] = rng.integers(2, size=22)
        pick = flips.cumsum(axis=1).ravel() % 2
        return np.where(pick, parent[1], parent[0])

    def child(x, y=None):
        return np.stack([gamete(x), gamete(y) if y is not None else rng.random(n) < freq])

    def observe(name, person):
        values = np.where(rng.integers(2, size=n), person[1], person[0])
        g = (values ^ (rng.random(n) < .005)).astype(np.uint8)
        g[rng.random(n) < .10] = 2
        calls[name] = g
        rows.append(dict(master_id=name, genetic_id=name, site="simulation", lat=0., lon=0.,
                         early=0, late=0, damage="0"))

    for history in HISTORIES:
        for trial in range(6):
            a, b, c = [f"{history}_{trial}_{role}" for role in "ABC"]
            if history == "coparents":
                x, z = founder(), founder()
                y = child(x, z)
                arms = (1, 1)
            elif history == "cousins4":
                y, partner = founder(), founder()
                x = child(child(y, partner))
                z = child(child(child(y, partner)))
                arms = (2, 3)
            else:
                x = founder()
                y = child(child(x))
                arms = (2, int(history[-1])-2)
                z = y
                for _ in range(arms[1]):
                    z = child(z)
            for person, genome in zip((a, b, c), (x, y, z)):
                observe(person, genome)
            truth[a, b] = "arm"+str(arms[0])
            truth[b, c] = "arm"+str(arms[1])
            truth[a, c] = history
    for i in range(50):
        observe(f"outside_{i}", founder())
    g = np.stack([np.where(x == 2, 3, 2*x) for x in calls.values()]).astype(np.uint8)
    count = (g != 3).sum(axis=0)
    freq = np.where(g == 3, 0, g).sum(axis=0)/(2*np.maximum(count, 1))
    hs = 2*freq*(1-freq)
    floor = 35
    ok = (hs >= .02) & (count >= floor)
    panel = Panel(rows, np.ascontiguousarray(g[:, ok]), chrom[ok], cm[ok], smap.tv[ok],
                  freq[ok], hs[ok], floor, [], bp[ok])
    return panel, smap, calls, truth
