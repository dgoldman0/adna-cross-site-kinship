"""Small reference calculations. No archive or network checkout required."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import math

import numpy as np

import births
import model as m
from joint import model as old
from sources import validate,load,save,require


def brute(h,calls,delta):
    # Keep every transmission, including the exchangeable founder bits that
    # the production recursion drops. Enumerate all founder allele assignments.
    edges = [(x,p) for x,pp in h.pedigree for p in pp]
    roots = [(x,k) for x,pp in h.pedigree for k in range(len(pp),2)]
    bits = np.array(list(product((0,1),repeat=len(roots))))
    counts = bits.sum(axis=1)
    def moment(n,k):
        return math.prod(20.5+i for i in range(k))*math.prod(20.5+i for i in range(n-k))/math.prod(41+i for i in range(n))
    prior = np.array([moment(len(roots),k) for k in counts])
    # Unrelated reference for the four observed calls with the same error law.
    base = np.array(list(product((0,1),repeat=4)))
    ref = np.array([moment(4,k) for k in base.sum(axis=1)])
    states = list(product((0,1),repeat=len(edges)))
    raw = []
    for state in states:
        copies = {}
        for x,pp in h.pedigree:
            v = [copies[p][state[edges.index((x,p))]] for p in pp]
            v.extend(roots.index((x,k)) for k in range(len(pp),2))
            copies[x] = v
        freq = bits[:,[copies[x] for x in "ABCD"]].mean(axis=2)
        def likelihood(t,data,weights):
            q = data*(1-2*m.ERROR)+m.ERROR
            return np.where(t==2,1.,np.where(t==1,q,1-q)).prod(axis=1) @ weights
        raw.append([likelihood(t,freq,prior)/likelihood(t,base,ref) for t in calls])
    # Two linked observations followed by a fresh chromosome.
    q = (1-math.exp(-.02*delta))/2
    pair = 0.
    for i,j in product(range(len(states)),repeat=2):
        diff = (i^j).bit_count()
        pair += raw[i][0]*raw[j][1]*q**diff*(1.-q)**(len(edges)-diff)/len(states)
    return np.array([math.log(pair),math.log(np.mean([r[2] for r in raw]))])


def dataset(calls,chrom,cm):
    n = len(calls)
    return dict(chrom=np.asarray(chrom),cm=np.asarray(cm),bp=np.arange(n)+10,
                ones=np.full(n,20),zeros=np.full(n,20),tv=np.arange(n)%2==0,
                calls=np.array(calls,dtype=np.uint8))


def tests(fn,tmp):
    results = []
    def check(test,value=0.):
        require(abs(value)<1e-6,test+" "+str(value))
        results.append(dict(test=test,max_error=float(value),status="pass"))
    def reject(test,operation):
        try:
            operation()
        except ValueError:
            check(test)
            return
        raise AssertionError(test)

    require(len(m.MODELS)==len(set(h.name for h in m.MODELS))==12 and len(m.PARTS)==15,"Model count")
    calls = np.array([[0,1,0,1],[1,1,0,2],[0,1,1,1]])
    data = dataset(calls,[1,1,2],[0.,7.,0.])
    whole = m.fit(fn,data,calls,slice(None),"four")
    expected = np.array([brute(h,calls,7.) for h in m.MODELS])
    check("full_enumeration_and_reset",np.max(abs(expected-whole[:,:2])))
    plain = m.fit(fn,data,calls,slice(None),"trio")
    masked = calls.copy()
    masked[:,3] = 2
    check("missing_fourth",np.max(abs(plain-m.fit(fn,data,masked,slice(None),"four"))))
    # Repeating the same history under an additional path label changes
    # neither the canonical parent graph nor its likelihood.
    paths = m.unique_paths(["A-B-C-D","A-B-C-D"])
    require(paths==["A-B-C-D"],"Repeated path")
    check("duplicate_path",np.max(abs(sum(m.fit(fn,data,calls,slice(None),"four") for _ in paths)-whole)))
    with TemporaryDirectory(dir=tmp) as d:
        trio = old.engine(Path(d))
        def legacy(obs,view):
            raw = obs["calls"][:,:3].copy()
            if view=="pair":
                raw[:,1] = 2
            odds = old.emissions(old.probabilities(obs["ones"],obs["zeros"]),raw)
            return old.fit(trio,odds,old.transitions(obs["chrom"],obs["cm"]),m.MODELS)
        for view in ("pair","trio"):
            prior = legacy(data,view)
            now = m.fit(fn,data,calls,slice(None),view).sum(axis=1)
            check("study8_"+view,np.max(abs(now-[prior[h.name] for h in m.MODELS])))
        x,y = (0,1,0,2),(0,0,1,2)
        one,two = [x]*20+[y]*40,[x,y,y]*20
        require(Counter(one)==Counter(two),"Grouped data")
        for series,reference in ((one,1.4629515),(two,-.6727898)):
            example = dataset(series,np.ones(60),np.arange(60)*.05)
            vals = legacy(example,"trio")
            score = vals["RRR"]-vals["RLL"]
            check("ordered_"+("grouped" if series==one else "interleaved"),abs(score-reference))
    a,b = [[p for p in m.CHOICES if sum(p)%2==s] for s in (0,1)]
    require(not set(a)&set(b),"Parity examples must differ")
    for n in (2,3):
        for ix in combinations(range(4),n):
            def counts(seq):
                return Counter(tuple(p[i] for i in ix) for p in seq)
            require(counts(a)==counts(b),"Parity mismatch")
    check("equal_pair_trio_totals_disjoint_quartets")
    file = tmp/"check.npz"
    sig = save(file,data,"ordered")
    restored = load(file,"ordered",sig)
    check("cache",np.max(abs(m.fit(fn,restored,restored["calls"],slice(None),"four")-whole)))
    reject("stale_key",lambda:load(file,"old",sig))
    changed = dict(data,calls=masked)
    np.savez(tmp/"bad.npz",key="ordered",sha256=sig,**changed)
    reject("altered_payload",lambda:load(tmp/"bad.npz","ordered",sig))
    reject("duplicate_marker",lambda:validate(dict(data,bp=np.array([10,10,12]))))
    maximum = 0.
    for h in m.MODELS:
        yes = Counter()
        for lags in product(range(2,6),repeat=3):
            z = dict(A=0)
            for x,y,s,k in zip("ABC","BCD",h.name[:3],lags,strict=True):
                z[y] = z[x]+(k if s=="R" else -k)
            if any(not 2<=z[c]-z[p]<=5 for p,c in h.edges):
                continue
            if "U" in h.parents() and not any(all(2<=z[x]-u<=5 for x,pp in h.pedigree if "U" in pp)
                                              for u in range(-25,26)):
                continue
            yes[z["B"],z["C"],z["D"]]+=1
        volume = sum(yes.values())
        require(volume==births.volume(h,2,5),"Calendar volume")
        for c,d in {(c,d) for _,c,d in yes}:
            yrs,mass = births.weights(c,d,2,5)
            expected = np.array([yes[b,c,d]/volume for b in yrs])
            maximum = max(maximum,abs(expected-mass[m.MODELS.index(h)]).max())
    check("calendar_enumeration",maximum)
    return results


if __name__=="__main__":
    with TemporaryDirectory() as d:
        root = Path(d)
        for result in tests(m.engine(root),root):
            print(result)
