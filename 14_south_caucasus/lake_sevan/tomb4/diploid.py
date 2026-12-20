"""Three-person read likelihoods for the registered Lake Sevan pedigrees.

The original forward function takes up to five emission columns per model.
Here each column is the conditional likelihood of the six observed chromosome
copies under a particular pattern of shared founders. Each transmission state
selects one column. Neither genotypes nor inherited copies are called first.
"""
from functools import lru_cache
from itertools import permutations, product

import numpy as np


def canonical(copies):
    """Within-person copy order has no effect on the unphased likelihood."""
    variants = []
    for pairs in product(*(permutations(pair) for pair in copies)):
        seen = {}
        variants.append(tuple(seen.setdefault(v,len(seen)) for pair in pairs for v in pair))
    return min(variants)


FREE = canonical(((0,1),(2,3),(4,5)))


@lru_cache(None)
def states(family):
    parents = family.parents()
    # An unphased founder transmitting to a single child can use a fixed homolog.
    active = [(p,k) for k,pp in parents.items() for p in pp
              if parents[p] or sum(p in q for q in parents.values()) > 1]
    if len(active) > 12:
        raise ValueError("Unexpected number of transmissions")
    patterns, index = [], []
    for mask in range(1 << len(active)):
        copies = {}
        for j,(k,pp) in enumerate(parents.items()):
            inherited = [2*j,2*j+1]
            for i,parent in enumerate(pp):
                edge = (parent,k)
                bit = (mask >> active.index(edge)) & 1 if edge in active else 0
                inherited[i] = copies[parent][bit]
            copies[k] = inherited
        pattern = canonical([copies[k] for k in "ABC"])
        if pattern not in patterns:
            patterns.append(pattern)
        index.append(patterns.index(pattern))
    if len(patterns) > 5:
        raise ValueError("Too many classes for the original forward recursion")
    return tuple(patterns), np.array(index,np.int32)


@lru_cache(None)
def configurations(pattern):
    """Counts by three diploid dosages and the number of first alleles among founders."""
    n = len(set(pattern))
    counts = np.zeros((27,n+1))
    for x in product((0,1), repeat=n):
        a,b,c,d,e,f = (x[i] for i in pattern)
        counts[9*(a+b)+3*(c+d)+e+f,sum(x)] += 1
    return counts


def genotype(x,y,error):
    """Relative likelihood for zero, one and two copies of the first allele."""
    logp = np.column_stack((x*np.log(error)+y*np.log1p(-error), (x+y)*np.log(.5),
                            y*np.log(error)+x*np.log1p(-error)))
    return np.exp(logp-logp.max(axis=1,keepdims=True))


def likelihoods(ones, zeros, counts, patterns, error):
    """Integrate each distinct founder copy once, including alleles absent from the reads."""
    n = len(ones)
    if (counts.shape != (n,3,2) or np.any(counts < 0) or not 0 < error < .5
            or np.any(np.sum(counts.sum(axis=2)>0, axis=1) < 2)
            or np.any(ones < 2) or np.any(zeros < 2) or np.any(ones+zeros < 14)):
        raise ValueError("Invalid counts or reference")
    a,b,c = (genotype(x,y,error) for x,y in counts.transpose(1,2,0))
    data = (a[:,:,None,None]*b[:,None,:,None]*c[:,None,None,:]).reshape(n,27)
    u,v = ones.astype(float)+.5, zeros.astype(float)+.5

    @lru_cache(None)
    def moments(m):
        # E[p^k (1-p)^(m-k)] for an ordered founder configuration, k=0,...,m.
        w = np.ones((n,m+1))
        for k in range(m+1):
            for i in range(m):
                w[:,k] *= (u+i if i < k else v+i-k)/(u+v+i)
        return w

    raw = {}
    for key in set(patterns) | {FREE}:
        m = len(set(key))
        raw[key] = ((data @ configurations(key))*moments(m)).sum(axis=1)
        if not np.all(np.isfinite(raw[key]) & (raw[key] > 0)):
            raise ArithmeticError("Invalid emission")
    return {key:x/raw[FREE] for key,x in raw.items()}


def score(fn, transitions, ratios, model):
    keys,index = states(model)
    # Use the same chromosome resets and binary transitions as in the single-call fits.
    data = np.ones((len(transitions),5))
    for j,k in enumerate(keys):
        data[:,j] = ratios[k]
    result = fn(len(data),len(index),len(keys),index,np.eye(len(keys),5),data,
                np.ascontiguousarray(transitions,dtype=np.float64))
    if not np.isfinite(result):
        raise ArithmeticError("Invalid forward score")
    return round(result,7)
