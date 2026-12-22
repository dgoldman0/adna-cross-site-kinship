"""Preserve linkage on empirical chromosome copies while imposing local inheritance."""
import argparse
import itertools
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from likelihood import METHODS, loss, score, Scores
from prepare import pedigree, require, save

SEED = 38038
CAL = ("JPT","TSI")
TEST = ("CHB","FIN","GIH","LWK")
LENGTHS = (5,10)
POS = ("common","extra")
CASES = {
    3: POS+("background","pair","bridge0","bridge1","bridge2","triangle","switch","partial"),
    4: POS+("background","pair","bridge0","subset","two_pairs","five","switch","partial"),
}
PATTERNS = {
    3: dict(common="AB AC AD",extra="AB AC AC",background="AB CD EF",pair="AB AC DE",
            bridge0="AB AC BD",bridge1="AC AB BD",bridge2="AC BD AB",triangle="AB AC BC",
            switch="AB AC DE|AB DE AC",partial="AB AC AD|AB AC DE"),
    4: dict(common="AB AC AD AE",extra="AB AC AD AD",background="AB CD EF GH",pair="AB AC DE FG",
            bridge0="AB AC BD BE",subset="AB AC AD EF",two_pairs="AB AC DE DF",five="AB AC BC AD",
            switch="AB AC DE DF|AB DE AC DF",partial="AB AC AD AE|AB AC AD EF"),
}


def hashed(pos):
    x = np.asarray(pos,dtype=np.uint64)
    x = ((x ^ (x>>16))*0x7feb352d)&0xffffffff
    x = ((x ^ (x>>15))*0x846ca68b)&0xffffffff
    return x ^ (x>>16)


def windows(panel):
    pos,cm,tv = (panel[k] for k in ("pos","cm","tv"))
    key = hashed(pos)
    bucket = key%5
    q = np.floor(cm*100).astype(int)*2 + tv
    pool = np.flatnonzero(bucket>=3)
    pool = pool[np.argsort(key[pool],kind="stable")]
    idx = np.sort(pool[np.unique(q[pool],return_index=True)[1]])
    # Anchor and validation sites are independent of score eligibility.
    result = {}
    for width in LENGTHS:
        result[width] = []
        for start in range(int(np.ceil(cm.min()/width))*width,int(cm.max())-width+1,width):
            mask = (cm>=start)&(cm<start+width)
            ix = idx[mask[idx]]
            quarter = np.floor((cm[ix]-start)*4/width).astype(int)
            result[width].append((start,ix,quarter,np.flatnonzero(mask&(bucket<2)),
                                  np.flatnonzero(mask&(bucket==2))))
    return result


def dosage(haps,d,coins,missing,flips):
    mutated = haps ^ flips.astype(np.int8)
    out = mutated[:,:,0].copy()
    out[:,:d] += mutated[:,:d,1]
    out[:,d:] = np.where(missing,-1,np.where(coins,mutated[:,d:,0],mutated[:,d:,1]))
    return out


def observations(n,case,rep,width,group,wi):
    popnum = (CAL+TEST).index(group)
    ix = CASES[n].index(case)
    seed = [SEED,popnum,width,n,ix,rep]
    rng = np.random.default_rng(seed)
    start,sites,quarter,_,held = wi[rng.integers(len(wi))]
    pick = np.r_[sites,held]
    donors = rng.choice(pools[group],2*n,replace=False)
    h = hap[pick[:,None],donors,rng.integers(0,2,size=2*n)].astype(np.int8)
    # Label A is the common copy in both positive scenarios.
    a = np.array([[[ord(x)-65 for x in person] for person in part.split()]
                  for part in PATTERNS[n][case].split("|")])
    side = "none"
    core = h[:,a[0]]
    if len(a)==2:
        cut = np.r_[quarter,np.zeros(len(held),int)]>=2
        if rep%2:
            cut = ~cut
        core[cut] = h[cut][:,a[1]]
        side = "right2" if rep%2 else "left2"
    coins = rng.random((len(pick),2))<.5
    cover = rng.random((len(pick),2))
    errors = rng.random(core.shape)
    base = dict(pop=group,length=width,n=n,case=case,rep=rep,start=start,side=side)
    for stress in ([False] if group in CAL else [False,True]):
        key = dict(**base,condition="stress" if stress else "ordinary")
        freq = frequencies[group][pick]
        if stress:
            freq = .5*(freq+pooled[pick])
            # A short added background match on secondary labels.
            core = core.copy()
            block = (modern["cm"][pick]>=start+.4*width)&(modern["cm"][pick]<start+.6*width)
            core[block,-1,1] = core[block,0,1]
        obs = dosage(core,n-2,coins,cover>(.55 if stress else .80),errors<(.02 if stress else .01))
        yield key,seed,sites,quarter,held,obs,freq,h


def draw_case(n,case,rep,width,group,wi):
    for key,seed,sites,quarter,held,obs,freq,h in observations(n,case,rep,width,group,wi):
        k = len(sites)
        result = score(obs[:k],n-2,freq[:k],modern["tv"][sites],quarter,
                       np.random.default_rng(seed+[99]))
        predictions = []
        if case in POS:
            predictions = loss(obs[k:],n-2,freq[k:],modern["tv"][held],h[k:,0])
        yield dict(**key,**result),[dict(**key,**s) for s in predictions]


def task(spec):
    pop,n,length,case,count = spec
    rows, errors = [],[]
    for rep in range(count):
        for row,losses in draw_case(n,case,rep,length,pop,win[length]):
            rows.append(row)
            errors.extend(losses)
    return rows,errors


def frequency(hap,idx):
    return (hap[:,idx].sum(axis=(1,2))+.5)/(2*len(idx)+1)


def calibration(rows):
    result = []
    for n,width in itertools.product((3,4),LENGTHS):
        subset = [r for r in rows if r["length"]==width and r["n"]==n]
        for method in METHODS:
            passing = [r for r in subset if r[method]!="NA"]
            truth = np.array([r["case"] in POS for r in passing],dtype=bool)
            scores = np.array([float(r[method]) for r in passing])
            for x in range(61):
                calls = scores>x/2
                fp, count = int(sum(calls & ~truth)), int(calls.sum())
                if count>=20 and (fp+1)/(count+1)<=.05:
                    cutoff = x/2
                    break
            else:
                cutoff,fp,count = "abstain",0,0
            result.append(dict(n=n,length=width,method=method,threshold=cutoff,
                               trials=len(subset),eligible=len(passing),calls=count,wrong=fp))
    return result


def setup(inputs,panel):
    global modern, hap, pools, frequencies, pooled, win
    _,independent,pop,_ = pedigree(inputs)
    with np.load(panel/"modern.npz") as z:
        modern = {k:z[k] for k in ("cm","pos","tv")}
        names = z["names"].tolist()
        hap = z["hap"]
    win = windows(modern)
    pooled = frequency(hap,[names.index(a) for a in independent if pop[a][0] in CAL])
    pools, frequencies = {},{}
    counts = []
    for group in CAL+TEST:
        ind = [names.index(a) for a in independent if pop[a][0]==group]
        require(len(ind)>=48,group)
        pools[group] = np.array(ind[40:])
        frequencies[group] = frequency(hap,ind[:40])
        counts.append(dict(pop=group,part="calibration" if group in CAL else "test",
                           frequency_people=40,donors=len(ind)-40))
    return counts


def run(args):
    counts = setup(args.inputs,args.panel)
    print(counts,flush=True)
    for n in (3,4):
        for d in (0,n-2):
            Scores(n,d)
    args.out.mkdir(exist_ok=True,parents=True)
    if args.mode=="test":
        require((args.out/"thresholds.tsv").is_file(),"calibration required first")
    groups = CAL if args.mode=="calibrate" else TEST
    jobs = [(g,n,l,c,args.reps) for g in groups for n in (3,4) for l in LENGTHS for c in CASES[n]]
    records, losses = [],[]
    with get_context("fork").Pool(args.workers) as workers:
        for i,(rows,err) in enumerate(workers.imap(task,jobs)):
            records.extend(rows)
            losses.extend(err)
            if (i+1)%20==0:
                print(args.mode,i+1,len(jobs),flush=True)
    if args.mode=="calibrate":
        save(args.out/"pools.tsv",counts)
        save(args.out/"calibration.tsv",records)
        save(args.out/"thresholds.tsv",calibration(records))
    else:
        save(args.out/"simulation.tsv",records)
        save(args.out/"prediction.tsv",losses)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode",choices=("calibrate","test"))
    for p in ("inputs","panel","out"):
        parser.add_argument(p,type=Path)
    parser.add_argument("--workers",type=int,choices=range(1,17),default=4)
    parser.add_argument("--reps",type=int,default=100)
    run(parser.parse_args())
