"""Predict B from three exact synthetic dates under a conditional lag model."""
from functools import lru_cache
import numpy as np

from model import MODELS, ROUTES, winners


@lru_cache(None)
def volume(h,lo,hi):
    """Count permitted lag triples given the possible fourth observed parent edge."""
    w = hi-lo+1
    if len(h.edges)==3:
        return w**3
    lag = np.arange(lo,hi+1)
    a,b,c = np.ix_(lag,-lag,lag)
    # Both closed orientations alternate signs. The extra lag is a - b + c
    # for three positive lag magnitudes.
    d = a+b+c
    return int(((lo<=d)&(d<=hi)).sum())


def allowed(h,b,c,d,lo,hi):
    years = dict(A=0,B=b,C=c,D=d)
    ok = True
    for p,x in h.edges:
        lag = years[x]-years[p]
        ok = ok & (lo<=lag) & (lag<=hi)
    if "U" in h.parents():
        first,second = [years[x] for x,pp in h.pedigree if "U" in pp]
        ok = ok & (np.abs(first-second)<=hi-lo)
    return ok


def generate(h,rng,lo,hi):
    signs = np.array([1 if s=="R" else -1 for s in h.name[:3]])
    while True:
        b,c,d = np.cumsum(signs*rng.integers(lo,hi+1,size=3))
        if allowed(h,b,c,d,lo,hi):
            return int(b),int(c),int(d)


def weights(c,d,lo=12,hi=60):
    years = np.arange(-hi,hi+1)
    mass = np.array([allowed(h,years,c,d,lo,hi)/volume(h,lo,hi) for h in MODELS])
    if not mass.sum()>0:
        raise ValueError("No calendar fit")
    return years,mass


def predict(c,d,scores):
    years,mass = weights(c,d)
    supported = mass.sum(axis=1)>0
    weighted = mass * np.exp(np.where(supported,scores-np.max(scores[supported]),-np.inf))[:,None]
    cdf = weighted.sum(axis=0).cumsum()
    lo,mid,hi = years[np.searchsorted(cdf,cdf[-1]*np.array([.05,.5,.95]))]
    routes = {k:sum(float(w.sum()) for h,w in zip(MODELS,weighted,strict=True)
                    if h.route==k) for k in ROUTES}
    norm = sum(routes.values())
    return dict(early=int(lo),estimate=int(mid),late=int(hi),
                preferred=",".join(winners({k:v/norm for k,v in routes.items()})))
