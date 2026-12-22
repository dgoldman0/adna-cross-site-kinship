"""Shared paths, family blocking, and harmonized archive input."""
from pathlib import Path
from collections import defaultdict
import sys
from types import SimpleNamespace
import numpy as np
from index import HERE, ROOT, OLD, OUT, read, write, require
from scan import mask, get_data, single_calls

def people():
    return [r for r in read(OUT/"people.tsv") if r["hold"]==r["damage"]=="0"]


def load(work):
    g=np.load(work/"calls.npy",mmap_mode="r")
    with np.load(work/"map.npz") as f:
        smap=SimpleNamespace(**{k:f[k] for k in f})
    return g,smap


def pairs(n):
    return np.triu_indices(n,1)


def row(a,b,n):
    lo,hi=min(a,b),max(a,b)
    return lo*(2*n-lo-1)//2+hi-lo-1


def components(names, close):
    links={k:k for k in names}
    def root(k):
        while links[k]!=k:
            links[k]=links[links[k]]
            k=links[k]
        return k
    for a,b in close:
        if a in links and b in links:
            x,y=sorted((root(a),root(b)))
            links[y]=x
    return np.array([root(n) for n in names])


def sample(ids):
    return ",".join(ids)
