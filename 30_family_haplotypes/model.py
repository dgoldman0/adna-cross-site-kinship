"""Conditional predictions for three single-allele observations at one marker."""
import numpy as np

GENETIC = ("transmitted", "parent_other", "child_other", "two_paths")
SCORES = GENETIC + ("pair_parent", "pair_child")
METHODS = ("family", "stronger", "weaker", "sum")


def prediction(p, a, b):
    """Return P(target observes 1) under each model given parent a and child b.

    Of four possible choices of which copies were sampled, just one
    reads the shared transmission twice. If the parent's untransmitted
    copy was read, the two observations were independent. Likewise
    for the child's other copy.
    """
    qa, qb = np.where(a==1, p, 1-p), np.where(b==1, p, 1-p)
    joint = .75*qa*qb + .25*qa*(a==b)
    t = .25*p*((a==1)+qa)*((b==1)+qb)/joint
    other = .5*qa*qb/joint
    u = p + other*(a-p)
    m = p + other*(b-p)
    return np.stack(((t+p)/2, (u+p)/2, (m+p)/2, (u+m)/2,
                     .75*p+.25*a, .75*p+.25*b), axis=-1)


def ratios(p, a, b, x):
    q = prediction(p,a,b)
    if np.isscalar(x):
        return np.log((q if x else 1-q) / (p if x else 1-p)[...,None])
    return np.log(np.where(x[...,None],q,1-q)/np.where(x,p,1-p)[...,None])


def scores(values):
    t, _, _, _, left, right = values.T
    return np.stack((t, np.maximum(left,right), np.minimum(left,right), left+right), axis=1)


def passes(values, both=False):
    """Wins are strict, including against background, whose log ratio is zero."""
    return (values[...,0]>0) & (values[...,0] > values[...,1:(4 if both else 3)].max(axis=-1))


def simulate(rng, p, a, b, reps=1000):
    """Fix the observations and vary only the third person's sampled allele."""
    q = prediction(p,a,b)
    zero = np.log((1-q)/(1-p[:,None]))
    diff = np.log(q/p[:,None]) - zero
    for k, prob in zip(GENETIC+("background",), [*q[:,:4].T,p], strict=True):
        v = (rng.random((reps,len(p))) < prob) @ diff + zero.sum(axis=0)
        yield dict(truth=k, replicates=reps, simple=int(passes(v).sum()),
                   stringent=int(passes(v,True).sum()))
