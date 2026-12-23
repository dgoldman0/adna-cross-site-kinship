"""Linked whole-copy simulation and calibration with fixed held-out perturbations."""
import argparse
from itertools import product
from multiprocessing import get_context
from pathlib import Path
import numpy as np

from panel import LENGTHS, LAYOUTS, TRAIN, TEST, SEED, Panel, require, save
from model import model, allele_loss, METHODS

POS=("common","extra")
CONDITIONS=("ordinary","exchange","reference","combined")


def patterns(n):
    common=["AB","AC","AD","AE"][:n]
    extra=common.copy()
    extra[-1]=extra[-2]
    bg=["AB","CD","EF","GH"][:n]
    first=["AB","AC","DE","DF"][:n]
    second=["AB","DE","AC","DF"][:n]
    options=dict(common=[common],extra=[extra],background=[bg],partner=[first,second],
                 cycle=[["AB","AC","BC","AD"][:n]])
    for i in range(n):
        subset=common.copy()
        subset[i]=bg[-1]
        options[f"drop{i}"]=[subset]
        bridge=["AC","BD","BE"][:n-1]
        bridge.insert(i,"AB")
        options[f"bridge{i}"]=[bridge]
    options["partial"]=[common,options[f"drop{n-1}"][0]]
    return options


def observe(h,layout,rand,missing,errors,flip,bad=False):
    a=h^(errors<(.02 if bad else .01)).astype(np.int8)
    y=a.sum(axis=2,dtype=np.int8)
    y[:,0]=np.where(flip,2*a[:,0,1]+a[:,0,0],2*a[:,0,0]+a[:,0,1])
    for j,k in enumerate(layout):
        if k=="S":
            y[:,j]=np.where(missing[:,j]>(.55 if bad else .8),-1,
                            np.where(rand[:,j]<.5,a[:,j,0],a[:,j,1]))
    return y


def replicate(panel,pop,length,layout,case,rep,supplement=None):
    n=len(layout)
    cases=patterns(n)
    rng=np.random.default_rng([SEED,(TRAIN+TEST).index(pop),length,
                               LAYOUTS.index(layout),list(cases).index(case),rep])
    window=panel.win[length]
    start,sites,_,_,held=window[rng.integers(len(window))]
    idx=np.r_[sites,held] if case in POS else sites
    count=len(sites)
    x=(panel.meta["cm"][idx]-start)/length
    tv=panel.meta["tv"][idx]
    people=rng.choice(panel.donors[pop],2*n,replace=False)
    copies=panel.h[idx[:,None],people,rng.integers(0,2,size=2*n)]
    labels=np.array([[[ord(v)-65 for v in pair] for pair in row] for row in cases[case]])
    h=copies[:,labels[0]]
    boundary=rng.uniform(.30,.70)
    side="none"
    if len(labels)>1:
        side="left" if rep%2==0 else "right"
        swap=x>=boundary if side=="left" else x<boundary
        h[swap]=copies[swap][:,labels[1]]
    direction=int(rng.integers(2))
    switch=rng.uniform(.30,.70)
    rand,missing=rng.random((2,len(idx),n))
    errors=rng.random(h.shape)
    freq=panel.refs[pop][idx]
    badref=(freq+panel.pooled[idx])*.5
    for cond in CONDITIONS[:1] if pop in TRAIN else CONDITIONS:
        exchange=cond in ("exchange","combined")
        y=observe(h,layout,rand,missing,errors,direction^(exchange&(x>=switch)),cond=="combined")
        f=badref if cond in ("reference","combined") else freq
        key=dict(pop=pop,length=length,layout=layout,case=case,rep=rep,condition=cond)
        if supplement is not None:
            supplement(key,y,f,tv,x,count,copies)
            return
        record,_=model(layout).compare(y[:count],f[:count],tv[:count],x[:count])
        row=dict(**key,start=start,direction=direction,truth_side=side,
                 endpoint=round(boundary,8) if side!="none" else "NA",
                 switch=round(switch,8) if exchange else "NA",**record)
        losses=[]
        if case in POS and pop in TEST:
            t=copies[count:,0]
            for r in allele_loss(y[count:],layout,f[count:],tv[count:],x[count:],
                                 t,t!=copies[count:,1],record):
                losses.append(dict(**key,**r))
        yield row,losses


def task(args):
    rows,losses=[],[]
    for rep in range(60):
        for r,loss in replicate(panel,*args,rep):
            rows.append(r)
            losses.extend(loss)
    return rows,losses


def calibrate(trials):
    results=[]
    for length,layout,m in product(LENGTHS,LAYOUTS,METHODS):
        group=[r for r in trials if r["length"]==length and r["layout"]==layout]
        valid=[r for r in group if r["eligible"]]
        scores=np.array([r[m] for r in valid])
        truth=np.array([r["case"] in POS for r in valid])
        for step in range(61):
            hit=scores>step/2
            calls=int(hit.sum())
            wrong=int((hit&~truth).sum())
            if calls>=20 and 20*(wrong+1)<=calls+1:
                cutoff=step/2
                break
        else:
            cutoff,calls,wrong="abstain",0,0
        results.append(dict(length=length,layout=layout,method=m,cutoff=cutoff,
                            trials=len(group),eligible=len(valid),calls=calls,wrong=wrong))
    return results


def main(a):
    global panel
    panel=Panel(a.inputs,a.panel)
    train=a.mode=="train"
    if not train:
        require((a.out/"cutoffs.tsv").is_file(),"calibration first")
    for layout in LAYOUTS:
        model(layout)
    jobs=[(p,w,l,c) for p,w,l in product(TRAIN if train else TEST,LENGTHS,LAYOUTS)
          for c in patterns(len(l))]
    trials,losses=[],[]
    with get_context("fork").Pool(a.workers) as pool:
        for i,(rows,loss) in enumerate(pool.imap(task,jobs),1):
            trials.extend(rows)
            losses.extend(loss)
            if i%50==0:
                print(a.mode,i,len(jobs),flush=True)
    if train:
        save(a.out/"calibration.tsv",trials)
        save(a.out/"cutoffs.tsv",calibrate(trials))
    else:
        save(a.out/"trials.tsv",trials)
        save(a.out/"alleles.tsv",losses)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("mode",choices=["train","test"])
    for name in ("inputs","panel","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--workers",type=int,default=6,choices=range(1,17))
    main(ap.parse_args())
