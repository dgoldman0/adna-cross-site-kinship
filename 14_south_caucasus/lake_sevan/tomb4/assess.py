"""Check the two men first and then compare transmission through both parents."""
import argparse
from pathlib import Path
import sys
from time import monotonic

import numpy as np

import diploid
from preprocess import BASE, TRIO, prepared, read, require, write
from pair_check import pm, scans, calibrate
from dates import calendar
from hypotheses import histories, designs
from joint.model import engine, transitions


def set_up(p, builder):
    sys.path.insert(0,str(builder.resolve()))
    from genetic_network.pedigrees import families
    require(Path(families.__file__).resolve().is_relative_to(builder.resolve()), "Family definitions")
    require([{k:str(v) for k,v in r.items()} for r in designs(p.people)] == read(BASE/"models.tsv"),
            "Family definitions differ")
    models = [m for _,m in histories()]
    patterns = {k for m in models for k in diploid.states(m)[0]}
    return models,patterns


def reductions(fn, p, models, patterns):
    # One allele per person must give the original scores exactly to the saved precision.
    old = {(r["markers"],r["model"]):r for r in read(BASE/"scores.tsv") if r["view"] == "joint"}
    full = p.observe(TRIO)
    for arm,obs in (("all",full),("tv",full.subset(full.tv))):
        counts = np.stack([obs.calls==1,obs.calls==0],axis=2).astype(int)
        q = transitions(obs.chrom,obs.cm)
        ratios = diploid.likelihoods(obs.ones,obs.zeros,counts,patterns,.005)
        for m in models:
            fit = diploid.score(fn,q,ratios,m)
            row = old[arm,m.name]
            require(len(q)==int(row["sites"]) and abs(fit-float(row["log_ratio"])) <= 1e-6,
                    "Single-call reduction "+m.name)
            yield dict(markers=arm,model=m.name,sites=len(q),reference=row["log_ratio"],reconstructed=fit)


def pair_reduction(focal, data, models):
    # Hide the mother. A father and son share exactly one copy at every autosomal site.
    father, = [m for m in models if m.name == "father"]
    (key,),_ = diploid.states(father)
    for mode,obs in zip(("all","tv"),focal[:2],strict=True):
        pair = data[obs.idx].copy()
        pair[:,0,:] = 0
        ratio = diploid.likelihoods(obs.a,obs.b,pair,[key],.01)[key]
        delta = np.max(np.abs(np.log(ratio).clip(-3,3)-obs.loglr))
        require(delta < 1e-9, "Pair likelihood mismatch")
        yield dict(markers=mode,sites=len(ratio),max_absolute_error=f"{delta:.4g}")


def thin(p,refs,data,gap):
    u,v = refs
    ok = (u>=2) & (v>=2) & (u+v>=14) & ((data.sum(axis=2)>0).sum(axis=1)>=2)
    keep = []
    for i in np.flatnonzero(ok):
        if not keep or p.chrom[i] != p.chrom[keep[-1]] or p.cm[i]-p.cm[keep[-1]] >= gap:
            keep.append(i)
    return np.asarray(keep)


def joint(fn,p,refs,data,models,patterns,out):
    whole,terms = [],[]
    for setting,gap,error in (("primary",.05,.01), ("lower_error",.05,.003), ("wider",.10,.01)):
        idx = thin(p,refs,data,gap)
        for mode,j in (("all",idx),("tv",idx[p.tv[idx]])):
            obs = data[j]
            covered = obs.sum(axis=2)>0
            n = dict(sites=len(j),ab=(covered[:,0]&covered[:,1]).sum(),bc=(covered[:,1]&covered[:,2]).sum(),
                     ac=(covered[:,0]&covered[:,2]).sum(),triple=covered.all(axis=1).sum())
            require(len(np.unique(p.chrom[j]))==22,"All autosomes required")
            q = transitions(p.chrom[j],p.cm[j])
            odds = diploid.likelihoods(refs[0][j],refs[1][j],obs,patterns,error)
            full = {m.name:diploid.score(fn,q,odds,m) for m in models}
            for name,v in full.items():
                whole.append(dict(setting=setting,markers=mode,gap_cm=gap,error=error,**n,
                                  model=name,log_ratio=v,loss=round(max(full.values())-v,7)))
            if setting != "primary":
                continue
            total = dict.fromkeys(full,0.)
            for c in range(1,23):
                use = p.chrom[j]==c
                sub = {k:x[use] for k,x in odds.items()}
                require(q[use][0] == .5, "Missing reset")
                for m in models:
                    v = diploid.score(fn,q[use],sub,m)
                    total[m.name] += v
                    terms.append(dict(markers=mode,chrom=c,sites=use.sum(),model=m.name,log_ratio=v))
            require(all(abs(v-total[k])<2e-6 for k,v in full.items()),"Chromosome contributions differ")
    write(out,"joint",whole)
    write(out,"chromosomes",terms)


def run(archive,builder,out,workers):
    start = monotonic()
    p,samples,refs = prepared(archive,out)
    models,patterns = set_up(p,builder)
    lib = pm.engine(out/"work")
    grid = pm.grid(p)
    focal,rows = scans(lib,p,samples,refs,grid,out)
    print("Pair scans and mother–son control passed",round(monotonic()-start,1),"seconds",flush=True)
    fn = engine(out/"work")
    data = np.stack([np.column_stack((samples[k].a,samples[k].b)) for k in TRIO],axis=1)
    write(out,"reductions",reductions(fn,p,models,patterns))
    write(out,"pair_reductions",pair_reduction(focal,data,models))
    print("Single-allele and paired reductions passed",round(monotonic()-start,1),"seconds",flush=True)
    joint(fn,p,refs,data,models,patterns,out)
    write(out,"calendar",calendar())
    print("Joint likelihood and calendar checks complete",round(monotonic()-start,1),"seconds",flush=True)
    calibrate(lib,p,refs,grid,focal,rows,out,workers,start)
    print("Pedigree simulations and control checks complete",round(monotonic()-start,1),"seconds",flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","builder","out"):
        cli.add_argument("--"+arg,type=Path,required=True)
    cli.add_argument("--workers",type=int,choices=range(1,16),default=6)
    run(**vars(cli.parse_args()))
