"""Post hoc transmission benchmark. Regenerate the observation mask, never the ranking."""
import argparse
from pathlib import Path

import numpy as np

from prepare import require, read, save
from families import one, transmitted
from likelihood import posterior
from simulate import SEED, windows, frequency
from prepare import pedigree


def compare(y, f, t):
    p = posterior(y,1,f)
    simple = np.where(y[:,0]==1,.25+.5*y[:,1],y[:,0]/2)
    def hits(q):
        return float((((q>.5)==t)*(q!=.5)+.5*(q==.5)).sum())
    return dict(sites=len(t),joint=round(float(((p-t)**2).sum()),9),
                simple=round(float(((simple-t)**2).sum()),9),
                diploid=round(float(((posterior(y[:,:1],1,f)-t)**2).sum()),9),
                joint_hits=hits(p),simple_hits=hits(simple))


def family_data(inputs,panel,out,with_detection=False):
    _,pool,pop,_ = pedigree(inputs)
    with np.load(panel/"modern.npz") as z:
        names = z["names"].tolist()
        h = z["hap"]
        mod = {k:z[k] for k in ("cm","pos","tv")}
    old = read(out/"siblings.tsv")
    reference = {}
    for who in read(out/"families.tsv"):
        unit,chrom = int(who["unit"]),int(who["chrom"])
        if who["source"]=="IGSR":
            data = mod
            group = who["reference"]
            if group not in reference:
                reference[group] = frequency(h,[names.index(x) for x in pool if pop[x][1]==group])
            freq = reference[group]
            ids = [names.index(who[k]) for k in ("father","mother","first","second")]
            g = h[:,ids,:].sum(axis=2,dtype=np.int8)
            children = one(g[:,2:],np.random.default_rng([SEED,2,unit-1]),.8)
        else:
            with np.load(panel/f"ancient{chrom}.npz") as z:
                data = dict(z)
            g, first, freq = (data[k] for k in ("g","observed","freq"))
            children = np.column_stack((first,one(g[:,3],np.random.default_rng([SEED,4,chrom]),1.)))
        win = windows(data)
        for r in old:
            if int(r["unit"])!=unit or int(r["chrom"])!=chrom:
                continue
            arm = int(r["parent"]=="mother")
            match, = [w for w in win[int(r["length"])] if w[0]==int(r["start"])]
            _,sites,q,_,ix = match
            result = r,g[ix],children[ix],arm,freq[ix],data["tv"][ix]
            if with_detection:
                y = np.column_stack((g[sites,arm],children[sites]))
                result += (y,freq[sites],data["tv"][sites],q)
            yield result


def run(inputs,panel,out):
    rows = []
    for r,g,children,arm,freq,tv in family_data(inputs,panel,out):
        t,_ = transmitted(g[:,3],g[:,1-arm])
        y = np.column_stack((g[:,arm],children[:,0]))
        mask = (y>=0).all(axis=1)&(t>=0)
        for view in ("all","tv","het","het_tv"):
            keep = mask.copy()
            if view.startswith("het"):
                keep &= y[:,0]==1
            if view.endswith("tv"):
                keep &= tv
            key = {k:r[k] for k in ("source","family","chrom","reference","unit","length","start","parent")}
            rows.append(dict(**key,view=view,**compare(y[keep],freq[keep],t[keep])))
    require(len(rows)==len(read(out/"siblings.tsv"))*4,"all family windows")
    save(out/"simple.tsv",rows)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    for name in ("inputs","panel","out"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    run(a.inputs,a.panel,a.out)
