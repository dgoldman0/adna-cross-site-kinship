"""Check state summation, reversal, omitted calls and the pilot likelihoods."""
from itertools import product
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pathmodel import kernel,paths,pilot,require,ERROR,routes
from checks import dataset


def brute(h,obs):
    """Integrate all founder allele assignments, including single transmissions."""
    n = obs.shape[1]
    edges = [(p,x) for x,pp in h.pedigree for p in pp]
    roots = [(x,k) for x,pp in h.pedigree for k in range(len(pp),2)]
    def draws(length):
        bits = np.array(list(product((0,1),repeat=length)))
        numerators = [math.prod(20.5+i for i in range(k)) for k in range(length+1)]
        den = math.prod(41+i for i in range(length))
        return bits,np.array([numerators[k]*numerators[length-k]/den for k in bits.sum(axis=1)])
    def prob(data,prior):
        q = ERROR+(1-2*ERROR)*data
        return np.array([prior@np.where(t==2,1.,np.where(t==1,q,1.-q)).prod(axis=1) for t in obs])
    bits,prior = draws(len(roots))
    base = prob(*draws(n))
    scores = []
    for gametes in product((0,1),repeat=len(edges)):
        copies = {}
        for x,pp in h.pedigree:
            ids = [copies[p][gametes[edges.index((p,x))]] for p in pp]
            ids.extend(roots.index((x,k)) for k in range(len(pp),2))
            copies[x] = ids
        dosages = bits[:,[copies[x] for x in range(n)]].mean(axis=2)
        scores.append(prob(dosages,prior)/base)
    a,b,c = np.array(scores).T
    delta = (1.-math.exp(-.14))/2
    # Sum the two-marker transition matrix directly, followed by a reset.
    size = len(scores)
    distance = np.array([v.bit_count() for v in range(size)])
    changes = distance[np.arange(size)[:,None]^np.arange(size)]
    transitions = delta**changes*(1.-delta)**(len(edges)-changes)
    return np.log([a@transitions@b/size,c.mean()])


def control(fn,data):
    out = []
    for mode,keep in (("all",slice(None)),("tv",data["tv"])):
        for view,n in (("trio",3),("four",4)):
            values = kernel(n).fit(fn,data,data["calls"][:,:n],keep)
            previous = pilot.fit(fn,data,data["calls"],keep,view)
            old = {}
            for row,h in zip(previous,pilot.MODELS,strict=True):
                key = h.name if n==4 else h.name[:2]+(h.name[3:] if h.name.startswith("LR") else "")
                old[key] = row
            maximum = 0.
            for row,h in zip(values,paths(n),strict=True):
                key = h.arrows+(("_full" if h.full else "_half") if "LR" in h.arrows else "")
                maximum = max(maximum,abs(row-old[key]).max())
            require(maximum<1e-6,"Pilot disagreement")
            out.append(dict(test="pilot_"+view+"_"+mode,max_error=float(maximum)))
    return out


def tests(fn):
    results = []
    def check(name,error):
        require(error<1e-6,name)
        results.append(dict(test=name,max_error=float(error)))
    calls = np.array([[1,0,1,0,1,2],[1,2,0,0,1,1],[0,1,0,1,0,1]])
    obs = dataset(calls,[1,1,2],[0.,7.,0.])
    for n,count in enumerate((5,12,28,64),3):
        k = kernel(n)
        require(len(k.paths)==count,"Enumeration")
        sample = calls[:,:n]
        score = k.fit(fn,obs,sample,slice(None))
        reverse = k.fit(fn,obs,sample[:,::-1],slice(None))
        by_id = {h.name:row for h,row in zip(k.paths,reverse,strict=True)}
        differences = []
        for h,row in zip(k.paths,score,strict=True):
            opposite = h.arrows[::-1].translate(str.maketrans("LR","RL"))
            label = opposite+"_"+"".join(str(n-3-j) for j in h.full[::-1])
            differences.append(abs(row-by_id[label]).max())
        check("reversal_"+str(n),max(differences))
        if n>=5:
            indices = [0,int(np.argmax(np.diff(k.start)))]
            check("direct_states_"+str(n),max(abs(brute(k.paths[i],sample)-score[i,:2]).max()
                                              for i in indices))
        if n>=4:
            missing = sample.copy()
            missing[:,-1] = 2
            masked = k.fit(fn,obs,missing,slice(None))
            smaller = kernel(n-1).fit(fn,obs,missing[:,:-1],slice(None))
            reduced = {h.name:r for h,r in zip(paths(n-1),smaller,strict=True)}
            errors = []
            for h,row in zip(k.paths,masked,strict=True):
                key = h.arrows[:-1]+"_"+"".join(str(j) for j in h.full if j<n-3)
                errors.append(abs(row-reduced[key]).max())
            check("missing_endpoint_"+str(n),max(errors))
    example = dataset(calls[:,:4],[1,1,2],[0.,7.,0.])
    example["tv"] = np.array([True,False,True])
    return results+control(fn,example)


if __name__=="__main__":
    with TemporaryDirectory() as d:
        for row in tests(pilot.engine(Path(d))):
            print(row)
