"""Autosomal single-allele likelihoods for the twelve directed path histories."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from pathlib import Path
import ctypes as ct
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE/"03_adaptive_kinship"))
from joint.model import ERROR, transitions

ROUTES = ("parents", "full", "grand", "half")
DEGREES = ("parents", "full", "second")
VIEWS = {"pair": (0,2), "trio": (0,1,2), "four": (0,1,2,3)}
TOL = 1.e-5
MARGIN = 2.


def unique_paths(paths):
    """A nomination selects observations. Repeated mentions add no evidence."""
    return list(dict.fromkeys(paths))


@dataclass(frozen=True)
class History:
    name: str
    route: str
    # Parents precede children. U denotes the other parent of full siblings.
    pedigree: tuple

    def parents(self):
        return dict(self.pedigree)

    @property
    def edges(self):
        return [(p,x) for x,pp in self.pedigree for p in pp if p != "U"]


def histories():
    # R means the left person is the parent. L means the right person is.
    for arrows in map("".join, product("RL", repeat=3)):
        fork = arrows.find("LR")
        for shared in ([False,True] if fork>=0 else [False]):
            parents = {x:[] for x in "ABCD"}
            for a,b,d in zip("ABC","BCD",arrows,strict=True):
                p,c = (a,b) if d=="R" else (b,a)
                parents[c].append(p)
            if shared:
                x,y = "ABCD"[fork], "ABCD"[fork+2]
                other = (set(parents[x]) ^ set(parents[y]))
                if not other:
                    parents["U"] = []
                    other = {"U"}
                for child in (x,y):
                    parents[child] = sorted(set(parents[child]) | other)
            order = {}
            while len(order)<len(parents):
                x = next(x for x,pp in parents.items() if x not in order and set(pp)<=order.keys())
                order[x] = tuple(parents[x])
            route = {"RL":"parents","LR":"full" if shared else "half"}.get(arrows[:2],"grand")
            suffix = ("_full" if shared else "_half") if fork>=0 else ""
            yield History(arrows+suffix, route, tuple(order.items()))


MODELS = tuple(histories())


def partition(values):
    # Four sampled copies are exchangeable except for common founder identity.
    labels = {}
    return tuple(labels.setdefault(x,len(labels)) for x in values)


PARTS = sorted({partition(v) for v in product(range(4),repeat=4)})
FREE = PARTS.index((0,1,2,3))
CHOICES = tuple(product(range(2),repeat=4))
POWERS = np.array([27,9,3,1],np.int32)


def inheritance(h):
    """A single transmission from a founder has exchangeable starting copies."""
    pp = h.parents()
    bits = [(p,x) for x,parents in h.pedigree for p in parents
            if pp[p] or sum(p in q for q in pp.values())>1]
    weights = np.zeros((1 << len(bits),len(PARTS)))
    for mask in range(len(weights)):
        copies = {}
        for x,parents in h.pedigree:
            copies[x] = [(x,0),(x,1)]
            for i,p in enumerate(parents):
                k = (mask >> bits.index((p,x))) & 1 if (p,x) in bits else 0
                copies[x][i] = copies[p][k]
        for pick in CHOICES:
            group = partition(copies[x][k] for x,k in zip("ABCD",pick,strict=True))
            weights[mask,PARTS.index(group)] += 1/16
    return weights


STATES = tuple(map(inheritance,MODELS))
START = np.array([0]+list(np.cumsum(list(map(len,STATES)))),np.int32)
WEIGHT, INDEX = np.unique(np.vstack(STATES),axis=0,return_inverse=True)
INDEX = INDEX.ravel().astype(np.int32)


def engine(tmp):
    library = Path(tmp)/"families.so"
    subprocess.run(["g++","-std=c++17","-O3","-fPIC","-shared",str(HERE/"forward.cpp"),
                    "-o",str(library)],check=True)
    f = ct.CDLL(str(library)).forward
    ints = np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")
    nums = np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
    f.argtypes = [ct.c_int]*3 + [ints,ints,nums,nums,ints,nums]
    f.restype = None
    return f


def lookup(ones,zeros):
    """Tabulate likelihood ratios for 81 observation patterns at each frequency.

    Each distinct founder allele is drawn once per marker. Each missing call
    contributes a factor of one. No pairwise or segment score enters here.
    """
    u,v = ones.astype(float)+.5, zeros.astype(float)+.5
    truth = np.zeros((len(u),16,len(PARTS)))
    for j,part in enumerate(PARTS):
        for alleles in product((0,1), repeat=max(part)+1):
            code = sum(alleles[g] << (3-i) for i,g in enumerate(part))
            prob = np.ones(len(u))
            for i in range(len(alleles)):
                prob *= (u+i if i<sum(alleles) else v+i-sum(alleles))/(u+v+i)
            truth[:,code,j] = prob
    calls = np.array(list(product(range(3),repeat=4)))
    bits = np.array(CHOICES)
    errors = np.where(calls[:,None,:]==2,1.,
                      np.where(calls[:,None,:]==bits,1.-ERROR,ERROR)).prod(axis=2)
    raw = errors @ truth
    odds = raw / raw[:,:,FREE,None]
    odds[:,(calls<2).sum(axis=1)<2,:] = 1.
    result = odds @ WEIGHT.T
    if not np.isfinite(result).all() or result.min()<=0:
        raise ArithmeticError("Invalid likelihood ratio")
    return result


@lru_cache(None)
def table(maxref):
    u,v = np.indices((maxref+1,maxref+1))
    valid = (u>=2)&(v>=2)&(u+v>=14)&(u+v<=maxref)
    ix = np.full(u.shape,-1,np.int32)
    ix[valid] = np.arange(valid.sum())
    return ix,lookup(u[valid],v[valid])


def fit(fn,data,calls,keep,view):
    """Return log likelihood ratios per model and chromosome for one view."""
    index,values = table(56)
    obs = calls[keep].astype(np.int32)
    for i in range(4):
        if i not in VIEWS[view]:
            obs[:,i] = 2
    chrom = np.ascontiguousarray(data["chrom"][keep],np.int32)
    ref = index[data["ones"][keep],data["zeros"][keep]]
    if (not len(obs) or obs.shape!=(len(chrom),4) or (ref<0).any() or
            not np.isin(obs,(0,1,2)).all() or min(chrom)<1 or max(chrom)>22):
        raise ValueError("Invalid observations")
    emit = np.ascontiguousarray(values[ref,obs @ POWERS])
    q = transitions(chrom,data["cm"][keep])
    out = np.zeros((len(MODELS),22))
    fn(len(chrom),len(MODELS),len(WEIGHT),START,INDEX,emit,q,chrom,out)
    if not np.isfinite(out).all():
        raise ArithmeticError("Nonfinite score")
    return out


def classes(scores,degree):
    groups = {key:max(v for h,v in zip(MODELS,scores,strict=True) if h.route==key)
              for key in ROUTES}
    if degree:
        groups["second"] = max(groups.pop("grand"),groups.pop("half"))
    return groups


def winners(scores,margin=TOL):
    return sorted(k for k,v in scores.items() if max(scores.values())-v<=margin)


def review(scores,truth,degree):
    groups = classes(scores,degree)
    top, kept = winners(groups),winners(groups,MARGIN)
    return dict(winner=",".join(top),correct=int(top==[truth]),wrong=int(truth not in top and len(top)==1),
                tied=int(len(top)>1),compatible=",".join(kept),size=len(kept),excluded=int(truth not in kept))


def shortlist(trio,four):
    groups = classes(trio,False)
    limit = sorted(groups.values(),reverse=True)[1]
    retained = sorted(g for g,v in groups.items() if v>=limit-TOL)
    top = winners(classes(four,False))
    return dict(retained=",".join(retained),models=sum(h.route in retained for h in MODELS),
                lost=int(not set(top).intersection(retained)),partial=int(not set(top)<=set(retained)))


def draw(h,data,rng):
    """Independent gene drop using physical crossover positions."""
    n = len(data["chrom"])
    p = rng.beta(data["ones"]+.5,data["zeros"]+.5)
    def founder():
        return rng.random(n)<p
    begin = np.r_[0,np.flatnonzero(np.diff(data["chrom"]))+1]
    def inherit(copies):
        out = np.empty(n,bool)
        for a,b in zip(begin,np.r_[begin[1:],n],strict=True):
            loc = (data["cm"][a:b]-data["cm"][a])*.01
            events = np.sort(rng.uniform(0,loc[-1],rng.poisson(loc[-1])))
            copy = (rng.integers(2)+np.searchsorted(events,loc))%2
            out[a:b] = copies[np.arange(a,b),copy]
        return out
    genomes = {}
    for x,pp in h.pedigree:
        two = [inherit(genomes[y]) for y in pp]
        two.extend(founder() for _ in range(2-len(pp)))
        genomes[x] = np.column_stack(two)
    calls = np.column_stack([genomes[x][np.arange(n),rng.integers(2,size=n)] for x in "ABCD"])
    calls ^= rng.random(calls.shape)<ERROR
    replacement = founder() ^ (rng.random(n)<ERROR)
    return np.where(data["calls"]==2,2,calls).astype(np.uint8),replacement
