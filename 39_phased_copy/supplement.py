"""Secondary-copy dependence and conditioning on an unobserved heterozygote."""
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
import argparse
import numpy as np

import empirical
from panel import Panel,TEST,LENGTHS,LAYOUTS,save
from model import model
from likelihood import channels,posterior,signature
from trials import POS,replicate


def masses(y,types,f):
    prior=np.column_stack((1-f,f))
    allele=np.array([[0,1],[1,2]])
    def mean(a):
        return (a*prior[:,None,:]).sum(axis=2)
    factors=[channels(k=="D",.01)[allele].transpose(2,0,1)[g] for k,g in zip(types,y.T)]
    base=prior.copy()
    for m in factors[:-2]:
        base*=mean(m)
    a,b=factors[-2:]
    return base*mean(a)*mean(b),base*mean(a*b)


def combined(y,types,f,weight):
    a,b=masses(y,types,f)
    v=(1-weight)*a+weight*b
    return v[:,1]/v.sum(axis=1)


def weight(layout,y,f,tv,x):
    m=model(layout)
    _,_,scores=m.evidence(y,f,tv,x)
    sums=scores.sum(axis=(0,1))
    a=["AB","AC","AD","AE"][:len(layout)]
    b=a.copy()
    b[-1]=b[-2]
    def index(pattern):
        return next(j for j,state in enumerate(m.states) if signature(state)==signature(pattern))
    return float(np.exp(-np.logaddexp(0.,sums[index(a)]-sums[index(b)])))


class Checks:
    def __init__(self):
        self.data=defaultdict(Counter)

    def compare(self,key,types,y,f,tv,t,het,w=None):
        ok=(t>=0)&(y>=0).all(axis=1)
        obs,ref,valid,truth,hetero=y[ok],f[ok],tv[ok],t[ok],het[ok]
        estimates=dict(joint=posterior(obs,types.count("D"),ref),
                       first=posterior(obs[:,:1],int(types[0]=="D"),ref),
                       last=posterior(obs[:,-1:],int(types[-1]=="D"),ref),frequency=ref)
        if w is not None:
            estimates["mixture"]=combined(obs,types,ref,w)
        for target,select in (("all",np.ones(len(truth),bool)),("het",hetero)):
            for view,keep in (("all",select),("tv",select&valid)):
                for method,p in estimates.items():
                    high=keep&(np.maximum(p,1-p)>=.90)
                    self.data[(*key,target,view,method)].update(
                        windows=1,sites=int(keep.sum()),high=int(high.sum()),
                        right=int(((p[high]>=.5)==truth[high]).sum()),
                        loss=float(np.sum((p[keep]-truth[keep])**2)))

    def simulate(self,r,y,f,tv,x,n,copies):
        layout=r["layout"]
        w=weight(layout,y[:n],f[:n],tv[:n],x[:n])
        key=("simulation",r["pop"],r["length"],layout,r["case"])
        t=copies[n:,0]
        self.compare(key,layout[1:],y[n:,1:],f[n:],tv[n:],t,t!=copies[n:,1],w)

    def family(self,r,y,f,tv,t,het):
        key=("family",r["family"],r["length"],r["layout"],"same")
        self.compare(key,r["layout"][1],y[:,1:2],f,tv,t,het)

    def save(self,out):
        rows=[]
        for key,v in sorted(self.data.items()):
            v["loss"]=round(v["loss"],9)
            rows.append(dict(zip(("source","group","length","layout","case","mask","view","method"),key),**v))
        save(out/"masked.tsv",rows)


def run(a):
    obj=Checks()
    panel=Panel(a.inputs,a.panel)
    for spec in product(TEST,LENGTHS,LAYOUTS,POS,range(60)):
        list(replicate(panel,*spec,supplement=obj.simulate))
    del panel
    empirical.run(a,supplement=obj.family)
    obj.save(a.out)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    for name in ("inputs","panel","out"):
        ap.add_argument(name,type=Path)
    run(ap.parse_args())
