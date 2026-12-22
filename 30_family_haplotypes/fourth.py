"""Exploratory four-person sharing at preselected and background positions."""
from argparse import ArgumentParser
from collections import defaultdict
import multiprocessing as mp
from pathlib import Path
from time import monotonic

import numpy as np

from freeze import OLD, OUT, read, write, require
from model import passes, ratios
from scan import ARM, FOCUS, NAMES, columns, get_data, mask, reference, single_calls

TRIO = (*ARM[1:],FOCUS)
LOCI = {"core":(18,45.23,57.23),"span":(18,40.94,89.75),"peak":(11,60.,72.)}


def quarters(g,smap,armenian):
    rows = []
    for region,(chrom,start,end) in LOCI.items():
        ix = np.flatnonzero((smap.chrom==chrom)&(smap.cm>=start)&(smap.cm<end if region=="peak"
                            else smap.cm<=end))
        a,b,x = (g[t][ix] for t in TRIO)
        others = [g[t][ix] for t in armenian if t not in TRIO]
        zero,one = (sum((v==i).astype("i2") for v in others) for i in (0,1))
        use = (a<2)&(b<2)&(x<2)&(zero>=2)&(one>=2)&(zero+one>=14)
        fraction = np.minimum(3,((smap.cm[ix]-start)*4/(end-start)).astype(int))
        for tag,tv in enumerate(NAMES):
            for part in range(5):
                ok = use & (smap.tv[ix]==tag)
                if part:
                    ok &= fraction==part-1
                p = (one[ok]+.5)/(one[ok]+zero[ok]+1)
                v = ratios(p,a[ok],b[ok],x[ok]).sum(axis=0)
                rows.append(dict(region=region,markers=tv,quarter=part,n=ok.sum(),
                                 checked=int(passes(v)),stringent=int(passes(v,True)),**columns(v)))
    return rows


def setup(g,smap,armenian,center):
    a,b,x = (g[t] for t in TRIO)
    idx = np.flatnonzero(mask(smap)&(smap.cm>=0)&(a<2)&(b<2)&(x<2))
    refs = sorted(set(armenian)-set(TRIO))
    zero,one = reference(g,refs)
    zero,one = zero[idx],one[idx]
    # Index by whether the fourth person contributed to the Armenian frequencies,
    # then by their allele. Always subtract the candidate when present.
    table = np.zeros((2,len(idx),2,5))
    valid = np.zeros((2,len(idx),2),dtype=bool)
    for subtract in range(2):
        for y in range(2):
            z = zero - int(subtract and not y)
            o = one - int(subtract and y)
            good = (z>=2)&(o>=2)&(z+o>=14)
            valid[subtract,good,y]=True
            j = idx[good]
            f = (o[good]+.5)/(z[good]+o[good]+1)
            table[subtract,good,y,:4]=ratios(f,a[j],b[j],y)[:,:4]
            pred = .75*f+.25*x[j]
            table[subtract,good,y,4] = np.log(pred/f if y else (1-pred)/(1-f))
    cells = []
    chrom,cm = smap.chrom[idx],smap.cm[idx]
    for width in (12,48.81):
        for c in range(1,23):
            if c in (11,18):
                continue
            grid = smap.cm[smap.chrom==c]
            for k in range(int(grid.max()/width)):
                start,end = k*width,(k+1)*width
                if start>=grid.min():
                    cells.append(("background",c,start,end))
    cells.extend((key,*v) for key,v in LOCI.items())
    # A position can appear once per width, including the two nested tests.
    maps = []
    for large in (False,True):
        codes = np.full(len(idx),-1,dtype=int)
        for i,(key,c,lo,hi) in enumerate(cells):
            if (hi-lo>20)!=large:
                continue
            take = (chrom==c)&(cm>=lo)&((cm<=hi) if key in ("span","core") else (cm<hi))
            require((codes[take]<0).all(),"Overlapping grid cells")
            codes[take] = 2*i+smap.tv[idx[take]]
        maps.append(codes)
    cut = np.searchsorted(smap.chrom,np.arange(1,23))
    return (g,set(refs),center,cut,idx,table,valid,cells,maps)


def init(state):
    global shared
    shared = state


def match(target):
    g,refs,center,cut,idx,table,valid,cells,maps = shared
    y = g[target]
    audit = dict(target=target)
    held = False
    for who,q in zip(TRIO,("parent","child","focus"),strict=True):
        use = (y<2)&(g[who]<2)
        n = np.add.reduceat(use,cut)
        dif = np.add.reduceat(use&(y!=g[who]),cut)
        r = dif[n>0]/n[n>0]/center[n>0]
        audit[q+"_observed"]=len(r)
        audit[q+"_max"]=round(float(r.max()),6) if len(r) else "NA"
        held |= len(r)<22 or r.max()<=.65
    audit["hold"]=int(held)
    if held:
        return audit, []
    in_refs = int(target in refs)
    call = y[idx]
    seen = np.flatnonzero(call<2)
    seen = seen[valid[in_refs,seen,call[seen]]]
    evidence = table[in_refs,seen,call[seen]]
    n = np.zeros((len(cells),2), dtype=int)
    sums = np.zeros((len(cells),2,5))
    for codes in maps:
        active = codes[seen]>=0
        loc = codes[seen[active]]
        n += np.bincount(loc,minlength=n.size).reshape(n.shape)
        for j,v in enumerate(evidence[active].T):
            sums[:,:,j] += np.bincount(loc,weights=v,minlength=n.size).reshape(n.shape)
    scale = np.array([4 if end-start>20 else 1 for key,c,start,end in cells])
    tested = np.all(n>=scale[:,None]*[120,35],axis=1)
    den = np.sqrt(np.maximum(n,1))
    value = np.minimum(sums[:,:,0],sums[:,:,4])/den
    margin = np.min(value,axis=1)
    family = np.all(passes(sums,True),axis=1)
    direct = np.all(sums[:,:,4]>0,axis=1)
    output = []
    for j in np.flatnonzero(tested):
        output.append((int(j),int(family[j]),int(direct[j]),float(margin[j]),
                       (n[j].tolist(),sums[j].tolist()) if cells[j][0]!="background" else None))
    return audit,output


def review(cells,raw):
    context,regions = [],[]
    for j,(key,chrom,lo,hi) in enumerate(cells):
        batch = sorted(raw[j],key=lambda x:(-x[3],x[0]))
        win = [r for r in batch if r[1] and r[2]]
        context.append(dict(region=key,chrom=chrom,start_cm=round(lo,2),end_cm=round(hi,2),
                            tested=len(batch),family=sum(v[1] for v in batch),direct=sum(v[2] for v in batch),
                            both=len(win),top=win[0][0] if win else "-",
                            margin=round(win[0][3],8) if win else "NA"))
        if key=="background":
            continue
        for rank,(target,f,d,score,(n,sums)) in enumerate(batch,1):
            row = dict(region=key,target=target,rank=rank,margin=round(score,8),family=f,direct=d,both=f*d)
            for number,tag in enumerate(NAMES):
                row[tag+"_n"]=n[number]
                row.update({tag+"_"+k:round(v,8) for k,v in zip(
                    ("transmitted","parent_other","child_other","two_paths","focus"),sums[number],strict=True)})
            regions.append(row)
    return context,regions


def main(archive,out,jobs):
    t = monotonic()
    out.mkdir(parents=True,exist_ok=False)
    members = read(OUT/"members.tsv")
    available = [r for r in members if r["damage"]=="0"]
    raw,smap = get_data(archive,available)
    g = single_calls(available,raw,smap)
    armenian = {r["master_id"] for r in members if "lake_sevan" in r["panels"].split(",")} & g.keys()
    write(out/"quarters.tsv",quarters(g,smap,armenian))
    prior = {r["master_id"] for r in members if r["hold"]=="1"}
    ids = sorted(g.keys()-prior-set(TRIO))
    require(len(g)==len(available) and set(TRIO)<=armenian,"New non-single calls or missing query")
    centers = [r for r in read(OLD/"old/centers.tsv") if r["panel"]=="lake_sevan"]
    require([int(r["chrom"]) for r in centers]==list(range(1,23)),"Centers")
    state = setup(g,smap,armenian-prior,np.array([float(r["median"]) for r in centers]))
    cells = state[-2]
    print(len(ids),"candidates before identity audit",len(cells),"regions",round(monotonic()-t,1),flush=True)
    checks, raw = [],defaultdict(list)
    with mp.get_context("fork").Pool(jobs,init,(state,)) as pool:
        for audit,found in pool.imap(match,ids,chunksize=8):
            checks.append(audit)
            for i,*r in found:
                raw[i].append((audit["target"],*r))
    context, regions = review(cells,raw)
    for name,rows in (("identities",checks),("locations",context),("fourth",regions)):
        write(out/(name+".tsv"),rows)
    print("Elapsed seconds",round(monotonic()-t,1))


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--archive",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--workers",type=int,choices=range(1,5),default=3)
    args=ap.parse_args()
    main(args.archive,args.out,args.workers)
