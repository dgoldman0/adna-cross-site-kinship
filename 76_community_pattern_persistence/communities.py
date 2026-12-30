"""Forward transmissions for the four-site, twenty-generation experiment."""
from dataclasses import dataclass

import numpy as np

SEED = 760030
STABLE = ("open", "isolated", "assortative", "neighbours", "exogamy", "immigration")
SWITCHES = (("isolated", "open"), ("open", "isolated"), ("assortative", "open"),
            ("open", "assortative"), ("open", "immigration"))
ARMS = STABLE + tuple(f"{a}_to_{b}" for a, b in SWITCHES)
SITES = np.tile(np.arange(40)//10, 2)
PA, PB = np.triu_indices(4, 1)


def stream(seed, purpose, generation=0):
    return np.random.default_rng(np.random.SeedSequence([SEED, seed, purpose, generation]))


def switch_rates(chrom, cm):
    """Odd crossover probability. A fair parity draw restarts each chromosome."""
    gap = np.diff(cm)
    starts = np.diff(chrom) != 0
    if np.any(gap[~starts] < 0):
        raise ValueError("Unordered map")
    return np.r_[.5, np.where(starts, .5, -.5*np.expm1(-gap / 50))].astype(np.float32)


def gametes(genomes, adults, rates, rng):
    # Bit 0 is an allele and bit 1 the source of its founder haplotype.
    swaps = rng.random((len(adults), len(rates)), dtype=np.float32) < rates
    copy = np.cumsum(swaps, axis=1, dtype=np.uint8) & 1
    return np.where(copy, genomes[adults, 1], genomes[adults, 0])


def founders(d, seed):
    rng = stream(seed, 1)
    source = np.tile(np.r_[np.arange(10) >= 8, np.arange(10) >= 8,
                           np.arange(10) >= 2, np.arange(10) >= 2], 2)
    for block in source.reshape(8, 10):
        rng.shuffle(block)
    idx = np.empty(80, int)
    arrivals = np.empty((20, 2), int)
    for i in (0, 1):
        idx[source == i] = rng.choice(d[f"founders{i}"], 40, replace=False)
        arrivals[:, i] = rng.choice(d[f"migrants{i}"], 20, replace=False)
    if len(np.unique(np.r_[idx, arrivals.ravel()])) != 120:
        raise ValueError("Reused founder or immigrant")
    return d["gt"][idx] | (source.astype(np.int8)[:, None, None] << 1), arrivals


def pair(rule, families, ancestry, rng):
    """Return mother index by father. Keep both assignments eligible on a repair."""
    males = np.arange(40)
    females = np.arange(40, 80)
    if rule == "assortative":
        ranks = ancestry + rng.normal(0, .05, 80)
        males = np.argsort(ranks[:40])
        females = np.argsort(ranks[40:]) + 40
        blocks = [(males, females)]
    elif rule in ("open", "immigration"):
        blocks = [(males, rng.permutation(females))]
    else:
        pool = np.stack([rng.permutation(row) for row in females.reshape(4, 10)])
        if rule == "neighbours":
            pool[:, 0] = np.roll(pool[:, 0], 1)
            pool[:, 1] = np.roll(pool[:, 1], -1)
        elif rule == "exogamy":
            pool = pool[[1, 0, 3, 2]]
        elif rule != "isolated":
            raise ValueError(rule)
        blocks = [(m, rng.permutation(f)) for m, f in zip(males.reshape(4, 10), pool)]
    mates = np.empty(40, int)
    for men, women in blocks:
        for i in np.flatnonzero(families[men] == families[women]):
            if families[men[i]] != families[women[i]]:
                continue
            eligible = np.flatnonzero((families[men] != families[women[i]]) &
                                      (families[women] != families[men[i]]))
            j = eligible[np.argmin(abs(eligible-i))] if rule == "assortative" else rng.choice(eligible)
            women[i], women[j] = women[j], women[i]
        mates[men] = women
    if np.any(families[:40] == families[mates]) or not np.array_equal(np.sort(mates), np.arange(40, 80)):
        raise ValueError("Invalid marriage")
    return mates


def families_of_children(rng):
    # One couple has no offspring, another has four, and the other eight have two.
    idx = np.arange(40).reshape(4, 10)
    for row in idx:
        a, b = rng.choice(10, 2, replace=False)
        row[a] = row[b]
        rng.shuffle(row)
    return np.tile(idx.ravel(), 2)


def flags(g, d):
    """At least one physical copy matches the eight-marker target."""
    return ((g[:, :, d["focal"]] & 1) == d["target"]).all(axis=-1).any(axis=1).reshape(-1, 3, 4)


def transmission(children, father, mother):
    """Counts for each group pooled across its six distinct pairs of loci."""
    def pairs(x):
        return x[:, :, PA] & x[:, :, PB]
    born = pairs(children)
    prior = pairs(father) | pairs(mother)
    counts = children.sum(axis=-1)
    total = lambda x: x.sum(axis=(0, 2))
    return np.stack([(counts >= 2).sum(axis=0), (counts == 4).sum(axis=0),
                     total(born), total(prior), total(born & ~prior), total(prior & ~born)], axis=-1)


@dataclass
class Births:
    genotypes: np.ndarray
    families: np.ndarray
    carriage: np.ndarray
    ancestry: np.ndarray
    counts: np.ndarray


def breed(prev, rule, seed, t, d, arrivals):
    g, fam = prev.genotypes, prev.families
    a, before = prev.ancestry, prev.carriage
    if rule == "immigration":
        g, fam, a, before = g.copy(), fam.copy(), a.copy(), before.copy()
        women = stream(seed, 2, t).choice(np.arange(40, 80), 2, replace=False)
        g[women] = d["gt"][arrivals[t-1]] | np.array([0, 2], np.int8)[:, None, None]
        fam[women] = [-1, -2]
        a[women] = [0, 1]
        before[women] = flags(g[women], d)
    wives = pair(rule, fam, a, stream(seed, 3, t))
    fathers = families_of_children(stream(seed, 4, t))
    mothers = wives[fathers]
    babies = gametes(g, np.column_stack((fathers, mothers)).ravel(), d["rates"],
                      stream(seed, 5, t)).reshape(80, 2, -1)
    child = flags(babies, d)
    return Births(babies, fathers, child, (babies[:, :, d["bg"]] >> 1).mean(axis=(1, 2)),
                  transmission(child, before[fathers], before[mothers]))


def histories(d, seed):
    """Share birth records through generation ten. Never copy final outcomes across branches."""
    g, arrivals = founders(d, seed)
    start = Births(g, np.arange(80), flags(g, d), (g[:, 0, 0] >> 1).astype(float), None)
    halves = {}
    for arm in ARMS:
        if arm in STABLE:
            births, rule = [], arm
        else:
            old, rule = arm.split("_to_")
            births = halves[old].copy()
        for t in range(len(births)+1, 21):
            births.append(breed(births[-1] if births else start, rule, seed, t, d, arrivals))
        if arm in STABLE:
            halves[arm] = births[:10]
        yield arm, births
