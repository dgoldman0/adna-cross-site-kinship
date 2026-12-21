"""Compare marker selections within family and resample intact families."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path
import numpy as np

from paired import model,previous,require,REPEATS
from sources import read,write

MODES = ("all","current","matched","first")
CONTRASTS = (("matched","all"),("current","matched"),("first","current"),("first","all"))
FIELDS = ("correct","resolved","false_single","excluded","unresolved","tied","degree","informative")
N = 1024


def rounded(x):
    return round(float(x),6)


def load(directory):
    # One array row per family. The extra axis holds the matched controls.
    cube = {(m,n):np.full((N,REPEATS if m=="matched" else 1,len(FIELDS)),np.nan)
            for m,n in product(MODES,range(3,7))}
    truth = np.array([model.paths(6)[i//16].route(1) for i in range(N)])
    confusion = Counter()
    for r in read(directory/"trials.tsv"):
        i,n,mode,rep = int(r["draw"]),int(r["n"]),r["mode"],int(r["rep"])
        require(r["truth"]==truth[i] and int(r["template"])==i%4 and
                r["history"]==model.paths(6)[i//16].name,"Family identity")
        j = rep-1 if mode=="matched" else rep
        v = cube[mode,n]
        require(0<=j<v.shape[1] and np.isnan(v[i,j,0]),"Repeated fit")
        scores = {k:float(r[k]) for k in model.ROUTES}
        result = previous.grade(scores,truth[i],False)
        result["degree"] = previous.grade(scores,"second" if truth[i] in ("grand","half") else truth[i],True)["correct"]
        result["unresolved"] = int(result["size"]>1)
        result["informative"] = int(r["informative"])
        v[i,j] = [result[k] for k in FIELDS]
        confusion[mode,n,truth[i],result["top"],result["retained"]] += 1
    require(all(np.isfinite(v).all() for v in cube.values()),"Missing measurement")
    return cube,truth,confusion


def balanced_weights(truth):
    totals = Counter(truth)
    require(len(totals)==4,"Missing relationship")
    return np.array([1./totals[k] for k in truth])


def summarize(cube,truth):
    groups = dict(overall=np.ones(N,bool),ambiguous=cube["current",3][:,0,FIELDS.index("unresolved")]==1)
    require(groups["ambiguous"].sum()==631,"Changed transversion trios")
    groups.update({k:truth==k for k in model.ROUTES})
    groups.update({f"map_{i}":np.arange(N)%4==i for i in range(4)})
    for name,included in groups.items():
        for (mode,n),v in cube.items():
            scores = v[included].mean(axis=1)
            sums = scores.sum(axis=0)
            counts = {key:float(val) for key,val in zip(FIELDS,sums,strict=True) if key!="informative"}
            balanced = "NA"
            if len(set(truth[included]))==4:
                weights = balanced_weights(truth[included])
                balanced = rounded(100*np.average(scores[:,0],weights=weights))
            yield dict(group=name,mode=mode,n=n,families=len(scores),**counts,
                       accuracy_pct=rounded(100*scores[:,0].mean()),balanced_pct=balanced,
                       mean_informative=rounded(scores[:,-1].mean()))


def resample(series):
    # The four replicates in each map/history cell have draw indices four apart.
    rng = np.random.default_rng(18032027)
    cells = np.arange(N).reshape(64,4,4).transpose(0,2,1).reshape(256,4)
    require(np.all(np.ptp(cells//16,axis=1)==0) and np.all(np.ptp(cells%4,axis=1)==0),"Bootstrap pairing")
    matrix = np.column_stack(series)
    estimates = []
    for _ in range(40):
        selected = cells[np.arange(256)[None,:,None],rng.integers(4,size=(250,256,4))]
        freq = np.bincount((selected+np.arange(250)[:,None,None]*N).ravel(),minlength=250*N).reshape(250,N)
        values = freq@matrix
        require((values[:,::2]>0).all(),"Empty denominator")
        estimates.append(100*values[:,1::2]/values[:,::2])
    return np.quantile(np.vstack(estimates),[.025,.975],axis=0).T


def compare(cube,truth):
    table,series = [],[]
    unit = np.ones(N)
    weights = balanced_weights(truth)
    subset = cube["current",3][:,0,FIELDS.index("unresolved")]
    metrics = [(k,k,unit) for k in FIELDS if k!="informative"]
    metrics += [("balanced","correct",weights),("ambiguous_resolved","resolved",subset)]
    for route in ("half","grand"):
        metrics += [(route+"_"+k,k,(truth==route).astype(float))
                    for k in ("correct","resolved","false_single","excluded")]
    for n in range(3,7):
        for test,base in CONTRASTS:
            delta = cube[test,n]-cube[base,n]
            for name,key,w in metrics:
                changes = delta[:,:,FIELDS.index(key)]
                up = (changes>0).mean(axis=1)
                down = (changes<0).mean(axis=1)
                num = w*(up-down)
                table.append(dict(n=n,test=test,base=base,metric=name,
                                  families=int(np.count_nonzero(w)),
                                  increased=float((up*(w>0)).sum()),decreased=float((down*(w>0)).sum()),
                                  change_pp=rounded(100*num.sum()/w.sum())))
                series.extend((w,num))
    for row,(lo,hi) in zip(table,resample(series),strict=True):
        yield dict(**row,low_pp=rounded(lo),high_pp=rounded(hi))


def decisions(changes):
    lookup = {(r["test"],r["base"],r["metric"]):r for r in changes if r["n"]==6}
    equal = lookup["current","matched","balanced"]
    gain = lookup["first","current","balanced"]
    loss = lookup["first","current","excluded"]
    for test,rule,r,passed in (
            ("similarity","interval_within_two_points",equal,equal["low_pp"]>=-2 and equal["high_pp"]<=2),
            ("filter_order","gain_at_least_two_and_lower_positive",gain,gain["change_pp"]>=2 and gain["low_pp"]>0),
            ("filter_order","exclusion_rise_at_most_two",loss,loss["change_pp"]<=2)):
        yield dict(question=test,criterion=rule,passed=int(passed),**r)


def derive(directory,out):
    out.mkdir(parents=True,exist_ok=True)
    cube,truth,confusion = load(directory)
    write(out/"outcomes.tsv",summarize(cube,truth))
    write(out/"confusion.tsv",(dict(mode=m,n=n,truth=t,top=b,retained=k,
          families=count/(REPEATS if m=="matched" else 1))
          for (m,n,t,b,k),count in sorted(confusion.items())))
    changes = list(compare(cube,truth))
    write(out/"contrasts.tsv",changes)
    write(out/"decisions.tsv",decisions(changes))


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    args = p.parse_args()
    derive(args.directory,args.directory)
