"""Replay choices from their five screening chromosomes and assess held-out scores."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from pathlib import Path
from statistics import mean
import numpy as np

from pathmodel import ROUTES,SCREEN,SEED,paths,require,pilot
from sources import read,write


def groups(rows,*keys):
    answer = defaultdict(list)
    for r in rows:
        answer[tuple(r[k] for k in keys)].append(r)
    return answer


def order(evidence,start,rule):
    screen = {int(r["person"]):r for r in evidence}
    def priority(x):
        row = screen[x]
        margin = float(row["margin"])
        high = rule=="targeted" and margin>pilot.MARGIN
        return (high,margin if high else 0.,int(row["overlap"]),-x)
    left = start
    result = {3:left}
    for n in range(3,6):
        ends = [x for x in (left-1,left+n) if 0<=x<6]
        x = max(ends,key=priority)
        left = min(left,x)
        result[n+1] = left
    require(result[6]==0,"Complete path")
    return result


def grade(values,truth,observed):
    within = pilot.winners(values,pilot.MARGIN)
    degree = values.copy()
    if observed:
        degree["second"] = max(degree.pop("grand"),degree.pop("half"))
    best = pilot.winners(degree)
    kept = pilot.winners(degree,pilot.MARGIN)
    return dict(top=",".join(best),correct=int(best==[truth]),tied=int(len(best)>1),
                retained=",".join(kept),size=len(kept),routes=",".join(within),
                resolved=int(kept==[truth]),false_single=int(len(kept)==1 and truth not in kept),
                excluded=int(truth not in kept))


def assess(directory,observed):
    field = "trio" if observed else "draw"
    candidates = groups(read(directory/("screen.tsv" if observed else "nominations.tsv")),field)
    scores = read(directory/("scores.tsv" if observed else "trials.tsv"))
    roster = {r["trio"]:r for r in read(directory/"roster.tsv")}
    if observed:
        chromosomes = groups(read(directory/"chromosomes.tsv"),field,"n","left","mode")
    results,alternatives = [],[]
    for (key,),rows in groups(scores,field).items():
        first = rows[0]
        meta = roster[key] if observed else dict(target=first["truth"],start=1,
                                                 component=first["template"],path=first["history"])
        start,truth = int(meta["start"]),meta["target"]
        base = dict(case=key,group=meta["component"],family=meta["path"],sides=1+start,truth=truth)
        choose = {rule:order(candidates[key,],start,rule) for rule in ("targeted","coverage")}
        graded = {}
        for row in rows:
            n,left,mode = int(row["n"]),int(row["left"]),row["mode"]
            values = {g:float(row[g]) for g in ROUTES}
            comparison = grade(values,truth,observed)
            if observed:
                raw = chromosomes[key,str(n),str(left),mode]
                vectors = {r["model"]:np.array([float(r["chr"+str(i)]) for i in range(1,23)
                           if i not in SCREEN]) for r in raw}
                names = {h.name:h.route(start-left) for h in paths(n)}
                require(names.keys()==vectors.keys(),"Missing chromosome row")
                def project(omit):
                    projected = {k:v.sum()-(v[omit] if omit is not None else 0.) for k,v in vectors.items()}
                    return {g:max(projected[h] for h in names if names[h]==g) for g in ROUTES}
                require(max(abs(x-values[g]) for g,x in project(None).items())<1e-6,"Chromosome sum")
                drops = [grade(project(j),truth,True) for j in range(17)]
                comparison.update(top_stable=sum(v["top"]==comparison["top"] for v in drops),
                                  resolved_omissions=sum(v["resolved"] for v in drops))
            graded[n,left,mode] = comparison
        for mode in ("all","tv"):
            initial = int("," in graded[3,start,mode]["routes"])
            for n in range(3,7):
                choices = [r for (i,j,k),r in graded.items() if (i,k)==(n,mode)]
                different = int(choose["targeted"][n]!=choose["coverage"][n])
                label = dict(**base,mode=mode,ambiguous=initial,n=n)
                if len(choices)>1:
                    alternatives.append(dict(**label,different=different,
                          changed_top=int(len({v["top"] for v in choices})>1),
                          changed_set=int(len({v["retained"] for v in choices})>1),
                          any_exclusion=max(v["excluded"] for v in choices)))
                for rule,windows in choose.items():
                    left = windows[n]
                    current = graded[n,left,mode]
                    before = graded[n-1,windows[n-1],mode] if n>3 else current
                    other = graded[n,left,"tv" if mode=="all" else "all"]
                    results.append(dict(**label,rule=rule,left=left,different=different,**current,
                                   gained=int(current["correct"]>before["correct"]),
                                   lost=int(current["correct"]<before["correct"]),
                                   new_resolution=int(current["resolved"]>before["resolved"]),
                                   lost_resolution=int(current["resolved"]<before["resolved"]),
                                   marker_agree=int(current["top"]==other["top"])))
    return results,alternatives


def aggregate(rows,keys):
    for factors,group in sorted(groups(rows,*keys).items()):
        yield dict(zip(keys,factors,strict=True),families=len(group),
                   **{k:sum(r[k] for r in group) for k in
                      ("correct","tied","resolved","false_single","excluded","gained","lost",
                       "new_resolution","lost_resolution","different","marker_agree")},
                   mean_size=round(mean(r["size"] for r in group),5))


def summarize(rows,real):
    splits = [("overall",rows)]
    if real:
        splits.extend([("positive",[r for r in rows if r["truth"]!="parents"]),
                       ("background",[r for r in rows if r["truth"]=="parents"]),
                       ("choice",[r for r in rows if r["sides"]==2]),
                       ("one_end",[r for r in rows if r["sides"]==1])])
    for col in ("truth","group"):
        for (name,),sub in sorted(groups(rows,col).items()):
            splits.append((col+"_"+name,sub))
    for subset,group in splits:
        for subset2,section in (("all",group),("ambiguous",[r for r in group if r["ambiguous"]])):
            for a in aggregate(section,["mode","rule","n"]):
                yield dict(subset=subset,initial=subset2,**a)


def uncertainty(rows):
    # Keep a family's entire trajectory together in all 10,000 resamples.
    # Every block has four independent replicates with the same map and history.
    data = {(int(r["case"]),r["mode"],r["rule"],r["n"]):r for r in rows}
    comparisons = []
    series = []
    for mode in ("all","tv"):
        for test,n,ref,base in [("size",4,"targeted",3),("size",5,"targeted",3),
                                ("size",6,"targeted",3),("order",4,"coverage",4),("order",5,"coverage",5)]:
            target = [data[i,mode,"targeted",n] for i in range(1024)]
            prior = [data[i,mode,ref,base] for i in range(1024)]
            include = np.array([r["ambiguous"] for r in target])
            for field in ("resolved","excluded","correct"):
                delta = np.array([x[field]-y[field] for x,y in zip(target,prior)])
                comparisons.append(dict(test=test,mode=mode,n=n,reference=base,metric=field,
                                   cases=int(include.sum()),gain=int(sum(include*(delta>0))),
                                   loss=int(sum(include*(delta<0))),
                                   change_pp=round(100*float(include@delta)/include.sum(),6)))
                series.extend([include,delta*include])
    for r,(a,b) in zip(comparisons,intervals(series),strict=True):
        yield dict(**r,low_pp=round(float(a),6),high_pp=round(float(b),6))


def intervals(series):
    """Each pair of columns gives a denominator and a paired change in its numerator."""
    matrix = np.array(series,dtype=float).T
    rng = np.random.default_rng(SEED+1)
    indices = np.arange(1024).reshape(64,4,4).transpose(0,2,1).reshape(-1,4)
    draws = []
    for _ in range(40):
        ix = indices[np.arange(256)[None,:,None],rng.integers(4,size=(250,256,4))]
        weights = np.bincount((ix+np.arange(250)[:,None,None]*1024).ravel(),
                              minlength=250*1024).reshape(250,1024)
        sums = weights@matrix
        require((sums[:,0::2]>0).all(),"Empty resampled subset")
        draws.append(100*sums[:,1::2]/sums[:,0::2])
    low,high = np.quantile(np.vstack(draws),[.025,.975],axis=0)
    return zip(low,high,strict=True)


def balanced(rows):
    """Post hoc context only. Give each of the four routes the pilot's equal weight."""
    data = {(int(r["case"]),r["mode"],r["rule"],r["n"]):r for r in rows}
    truth = [data[i,"all","targeted",3]["truth"] for i in range(1024)]
    counts = Counter(truth)
    require(set(counts)==set(ROUTES),"Missing route")
    weights = np.array([1./counts[t] for t in truth])
    series,comparisons = [],[]
    for mode in ("all","tv"):
        for rule in ("targeted","coverage"):
            def correct(n):
                return np.array([data[i,mode,rule,n]["correct"] for i in range(1024)])
            base = correct(3)
            for n in range(3,7):
                current = correct(n)
                comparisons.append(dict(mode=mode,rule=rule,n=n,
                    accuracy_pct=round(float(100*np.average(current,weights=weights)),6),
                    change_pp=round(float(100*np.average(current-base,weights=weights)),6)))
                series.extend([weights,weights*(current-base)])
    for r,(a,b) in zip(comparisons,intervals(series),strict=True):
        yield dict(**r,low_pp=round(float(a),6),high_pp=round(float(b),6))


def decisions(comparisons):
    lookup = {(r["test"],r["mode"],r["n"],r["metric"]):r["change_pp"] for r in comparisons}
    for test,n in (("size",6),("order",4),("order",5)):
        for mode in ("all","tv"):
            gain,excl = [lookup[test,mode,n,metric] for metric in ("resolved","excluded")]
            enough = gain>=2 if test=="order" else (gain>=5 if mode=="all" else gain>0)
            yield dict(test=test,n=n,mode=mode,resolution_change_pp=gain,exclusion_change_pp=excl,
                       sufficient=int(enough),safe=int(excl<=2),passed=int(enough and excl<=2))


def derive(directory,out):
    out.mkdir(exist_ok=True,parents=True)
    real,options = assess(directory,True)
    sims,cases = assess(directory,False)
    write(out/"assessment.tsv",real)
    write(out/"choice.tsv",options)
    write(out/"observed.tsv",summarize(real,True))
    write(out/"simulation.tsv",summarize(sims,False))
    write(out/"sensitivity.tsv",aggregate_choices(cases))
    comparisons = list(uncertainty(sims))
    write(out/"comparisons.tsv",comparisons)
    write(out/"decisions.tsv",decisions(comparisons))
    write(out/"balanced.tsv",balanced(sims))


def aggregate_choices(options):
    for (mode,n),section in sorted(groups(options,"mode","n").items()):
        for key,sub in (("all",section),("ambiguous",[r for r in section if r["ambiguous"]])):
            yield dict(mode=mode,n=n,initial=key,families=len(sub),
                       **{k:sum(r[k] for r in sub) for k in ("different","changed_top","changed_set","any_exclusion")})


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    args = parser.parse_args()
    derive(args.directory,args.directory)
