"""Conditional prediction under two alternative histories of the other copy."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np

import simulate as sim
from likelihood import channels, ERROR
from prepare import save
from simple import family_data

GROUP = ("source","group","length","condition","case","mask","view","model")


def masses(y,f):
    """Joint mass of the observations and each A allele, for AB/AC/AD and AB/AC/AC."""
    prior = np.column_stack((1-f,f))
    # Last two axes index A and the other allele respectively.
    dosage = np.array([[0,1],[1,2]])
    def evidence(c,diploid):
        values = channels(diploid,ERROR)[dosage].transpose(2,0,1)
        return np.where(c[:,None,None]<0,1.,values[c])
    def average(x):
        return (x*prior[:,None,:]).sum(axis=2)
    first = prior*average(evidence(y[:,0],True))
    left,right = (evidence(c,False) for c in y[:,1:].T)
    return first*average(left)*average(right),first*average(left*right)


def log_ratio(y,f,tv,q):
    complete = (y>=0).all(axis=1)
    bins = np.bincount(q[complete]+4*tv[complete],minlength=8).reshape(2,4)
    if bins.sum(axis=1).min()<20 or bins.min()<2:
        return 0.
    p0,p1 = masses(y[complete],f[complete])
    return np.log(p1.sum(axis=1)/p0.sum(axis=1)).sum()


def estimates(y,f,ratio,known):
    a,b = masses(y,f)
    for model,w in (("independent",0.),("full",np.exp(-np.logaddexp(0.,-ratio))),
                    ("quarter",np.exp(-np.logaddexp(0.,-.25*ratio))),("imposed",known)):
        if w is None:
            continue
        h = (1-w)*a+w*b
        yield model,h[:,1]/h.sum(axis=1),w


def add(records,key,y,f,truth,tv,homo,ratio):
    simulated = key[0]=="simulation"
    known = float(key[-1]=="extra") if simulated else None
    hidden = y.copy()
    hidden[:,0] = -1
    tasks = [(hidden,[("homo",homo)])]
    if simulated:
        tasks[0][1].append(("any",np.ones_like(homo)))
        tasks.append((y,[("het",(y[:,0]==1)&(y>=0).all(axis=1))]))
    for obs,masks in tasks:
        for model,p,w in estimates(obs,f,ratio,known):
            confident = np.maximum(p,1-p)>=.9
            correct = (p>=.5)==truth
            for mask,ok in masks:
                for view,keep in (("all",ok),("tv",ok&tv)):
                    records[(*key,mask,view,model)].update(
                        windows=1,extra_weight=float(w),sites=int(keep.sum()),
                        confident=int((keep&confident).sum()),correct=int((keep&confident&correct).sum()),
                        brier=float(((p[keep]-truth[keep])**2).sum()))


def run(inputs,panel,out):
    sim.setup(inputs,panel)
    records = defaultdict(Counter)
    for pop,length,case,rep in product(sim.TEST,sim.LENGTHS,sim.POS,range(100)):
        for r,_,sites,q,held,obs,f,h in sim.observations(3,case,rep,length,pop,sim.win[length]):
            key = ("simulation",pop,length,r["condition"],case)
            k = len(sites)
            ratio = log_ratio(obs[:k],f[:k],sim.modern["tv"][sites],q)
            add(records,key,obs[k:],f[k:],h[k:,0],sim.modern["tv"][held],h[k:,0]==h[k:,1],ratio)
    for r,g,children,arm,f,tv,y,df,dtv,q in family_data(inputs,panel,out,with_detection=True):
        if r["truth"]=="same":
            key = (r["source"],r["family"],int(r["length"]),"observed","same")
            obs = np.column_stack((g[:,arm],children))
            add(records,key,obs,f,g[:,arm]//2,tv,np.isin(g[:,arm],[0,2]),log_ratio(y,df,dtv,q))
    data = []
    for key,values in sorted(records.items()):
        for m in ("extra_weight","brier"):
            values[m] = round(values[m],9)
        data.append(dict(zip(GROUP,key),**values))
    save(out/"histories.tsv",data)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    for name in ("inputs","panel","out"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    run(a.inputs,a.panel,a.out)
