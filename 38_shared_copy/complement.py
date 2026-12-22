"""Post hoc check of complementary coverage when the diploid contributor is hidden."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np

import simulate as sim
from likelihood import posterior
from prepare import read, save, require
from simple import family_data

GROUP = ("source","group","length","condition","case","mask","view","subset")
LOSSES = ("joint","first","second","frequency")


def probabilities(y,f):
    a,b = (y>=0).T
    first,second = f.copy(),f.copy()
    first[a] = posterior(y[a,:1],0,f[a])
    second[b] = posterior(y[b,1:],0,f[b])
    joint = np.where(a,first,second)
    joint[a&b] = posterior(y[a&b],0,f[a&b])
    return joint,first,second,f


def add(records,key,passed,y,f,truth,tv,homo):
    predictions = probabilities(y,f)
    a,b = (y>=0).T
    confident = np.maximum(predictions[0],1-predictions[0])>=.9
    correct = (predictions[0]>=.5)==truth
    masks = [("homo",homo)]
    if key[0]=="simulation":
        masks.append(("any",np.ones_like(homo)))
    for mask,ok in masks:
        for view,keep in (("all",ok),("tv",ok&tv)):
            stats = dict(windows=1,sites=int(keep.sum()),seen_first=int((keep&a).sum()),
                         seen_second=int((keep&b).sum()),seen_both=int((keep&a&b).sum()),
                         seen_either=int((keep&(a|b)).sum()),confident=int((keep&confident).sum()),
                         correct=int((keep&confident&correct).sum()))
            for name,p in zip(LOSSES,predictions):
                stats[name] = float(((p[keep]-truth[keep])**2).sum())
            for subset in ("label","passing"):
                row = records[(*key,mask,view,subset)]
                row.update(stats if passed or subset=="label" else dict.fromkeys(stats,0))


def run(inputs,panel,out):
    scores = {(r["pop"],int(r["length"]),r["case"],int(r["rep"]),r["condition"]):r
              for r in read(out/"simulation.tsv") if r["n"]=="3" and r["case"] in sim.POS}
    cutoff = {int(r["length"]):float(r["threshold"]) for r in read(out/"thresholds.tsv")
              if r["n"]=="3" and r["method"]=="mixed"}

    def passing(r):
        return r["mixed"]!="NA" and float(r["mixed"])>cutoff[int(r["length"])]

    sim.setup(inputs,panel)
    records = defaultdict(Counter)
    for pop,length,case,rep in product(sim.TEST,sim.LENGTHS,sim.POS,range(100)):
        for r,_,sites,_,held,obs,f,h in sim.observations(3,case,rep,length,pop,sim.win[length]):
            old = scores.pop((pop,length,case,rep,r["condition"]))
            require(int(old["start"])==r["start"],"simulation window mismatch")
            key = ("simulation",pop,length,r["condition"],case)
            k = len(sites)
            add(records,key,passing(old),obs[k:,1:],f[k:],h[k:,0],sim.modern["tv"][held],
                h[k:,0]==h[k:,1])
    require(not scores,"missing simulated comparisons")
    for r,g,children,arm,f,tv in family_data(inputs,panel,out):
        if r["truth"]=="same":
            key = (r["source"],r["family"],int(r["length"]),"observed","same")
            add(records,key,passing(r),children,f,g[:,arm]//2,tv,np.isin(g[:,arm],[0,2]))
    data = []
    for key,values in sorted(records.items()):
        for m in LOSSES:
            values[m] = round(values[m],9)
        data.append(dict(zip(GROUP,key),**values))
    save(out/"coverage.tsv",data)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    for name in ("inputs","panel","out"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    run(a.inputs,a.panel,a.out)
