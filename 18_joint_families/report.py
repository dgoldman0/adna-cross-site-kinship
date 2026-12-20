"""Derive the registered comparisons from the archived scores without genotype data."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from statistics import mean,median

import numpy as np

import model as m
from sources import read,write,require


def groups(rows,keys):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[k] for k in keys.split())].append(row)
    return sorted(result.items())


def summary(rows,keys):
    for labels,data in groups(rows,keys):
        yield dict(zip(keys.split(),labels,strict=True),n=len(data),
                   **{k:sum(r[k] for r in data) for k in ("correct","wrong","tied","excluded")},
                   mean_size=round(mean(r["size"] for r in data),5))


def observed(directory):
    paths = {r["path"]:r for r in read(directory/"paths.tsv")}
    results,shortcuts = [],[]
    for (path,mode),rows in groups(read(directory/"scores.tsv"),"path mode"):
        meta = paths[path]
        scores = {}
        for view in m.VIEWS:
            chosen = {r["history"]:r for r in rows if r["view"]==view}
            require(len(chosen)==len(m.MODELS),"Missing history")
            values = np.array([[float(chosen[h.name]["chr"+str(i)]) for i in range(1,23)] for h in m.MODELS])
            total = values.sum(axis=1)
            scores[view] = total
            target = meta["target"]
            result = m.review(total,target,True)
            drops = [m.review(total-v,target,True) for v in values.T]
            best = m.winners(m.classes(total,False))
            kept = m.winners(m.classes(total,False),m.MARGIN)
            loss = max(total)-m.classes(total,True)[target]
            models = {h.name:v for h,v in zip(m.MODELS,total,strict=True)}
            results.append(dict(path=path,component=meta["component"],primary=int(meta["primary"]),
                                first=int(meta["first"]),control=int(meta["control"]),mode=mode,view=view,
                                target=target,**result,loss=round(loss,6),best_route=",".join(best),
                                kept_routes=",".join(kept),best_model=",".join(m.winners(models)),
                                stable=sum(r["winner"]==result["winner"] for r in drops),
                                correct_omissions=sum(r["correct"] for r in drops)))
        shortcuts.append(dict(path=path,mode=mode,**m.shortlist(scores["trio"],scores["four"])))
    primary = [r for r in results if r["primary"]]
    for (path,view),rows in groups(results,"path view"):
        require(len(rows)==2,"Incomplete marker comparison")
        for row in rows:
            row["agreement"] = int(rows[0]["winner"]==rows[1]["winner"])
    strata = []
    for stratum,chosen in [("primary",primary),("positive",[r for r in primary if r["target"]!="parents"]),
                            ("component",[r for r in primary if r["first"]])]:
        for r in summary(chosen,"mode view"):
            strata.append(dict(subset=stratum,**r))
    for r in summary(primary,"target mode view"):
        strata.append(dict(subset=r.pop("target"),**r))
    return results,strata,shortcuts


def simulated(directory):
    results,pruning = [],[]
    for (draw,mode),rows in groups(read(directory/"trials.tsv"),"draw mode"):
        scores = {}
        for r in rows:
            view = r["view"]
            values = np.array([float(r[h.name]) for h in m.MODELS])
            scores[view] = values
            results.append(dict(mode=mode,view=view,truth=r["truth"],**m.review(values,r["truth"],False)))
        if mode!="substitute":
            pruning.append(dict(mode=mode,**m.shortlist(scores["trio"],scores["four"])))
    rates = list(summary(results,"mode view truth"))
    balances = []
    for (mode,view),rows in groups(rates,"mode view"):
        require(len(rows)==4,"Missing route")
        def balanced(field):
            return round(mean(r[field]/r["n"] for r in rows),8)
        balances.append(dict(mode=mode,view=view,n=sum(r["n"] for r in rows),
                             balanced=balanced("correct"),balanced_exclusion=balanced("excluded"),
                             excluded=sum(r["excluded"] for r in rows),
                             mean_size=round(mean(r["mean_size"] for r in rows),5)))
    return rates,balances,pruning


def dating(directory):
    for (lags,view),rows in groups(read(directory/"calendar.tsv"),"lags view"):
        errors = [abs(int(r["estimate"])-int(r["b"])) for r in rows]
        widths = [int(r["late"])-int(r["early"]) for r in rows]
        covered = sum(int(r["early"])<=int(r["b"])<=int(r["late"]) for r in rows)
        yield dict(lags=lags,view=view,n=len(rows),median_error_years=median(errors),
                   mean_error_years=round(mean(errors),4),median_width_years=median(widths),
                   covered=covered,coverage=round(covered/len(rows),6),
                   route_correct=sum(r["preferred"]==r["truth"] for r in rows))


def decisions(samples,balances,dates):
    observed = {(r["mode"],r["view"]):r for r in samples if r["subset"]=="positive"}
    simulated = {(r["mode"],r["view"]):r for r in balances}
    def difference(data,k,field):
        return data[k,"four"][field]-data[k,"trio"][field]
    for k in ("all","tv"):
        gain = difference(simulated,k,"balanced")
        exclusion = difference(simulated,k,"balanced_exclusion")
        threshold = .05 if k=="all" else 0.
        yield dict(test="route_accuracy",condition=k,change=round(gain,7),criterion=f">={threshold}",passed=int(gain>=threshold))
        yield dict(test="route_exclusion",condition=k,change=round(exclusion,7),criterion="<=0.02",passed=int(exclusion<=.02))
        for col in ("correct","wrong"):
            diff = difference(observed,k,col)
            yield dict(test="documented_"+col,condition=k,change=diff,
                       criterion=">0" if col=="correct" else "<=0",passed=int(diff>0 if col=="correct" else diff<=0))
    calendar = {(r["lags"],r["view"]):r for r in dates}
    for lags in ("12-60","18-40"):
        full = calendar[lags,"four"]
        for col in ("median_error_years","median_width_years"):
            diff = full[col]-calendar[lags,"calendar"][col]
            yield dict(test=col,condition=lags,change=diff,criterion="<0",passed=int(diff<0))
        yield dict(test="coverage_minus_floor",condition=lags,change=round(full["coverage"]-.85,6),
                   criterion=">=0",passed=int(full["coverage"]>=.85))


def alternatives(directory,out):
    paths = {r["path"]:r for r in read(directory/"paths.tsv")}
    scores = read(directory.parent/"alternatives/outputs/scores.tsv")
    tests = []
    for r in scores:
        path = r["path"]
        truth = paths[path]["target"]
        values = [float(r[h.name]) for h in m.MODELS]
        tests.append(dict(path=path,original=r["original"],mode=r["mode"],view=r["view"],
                          target=truth,**m.review(values,truth,True)))
    sensitivity = []
    for (original,mode),rows in groups(tests,"original mode"):
        trio = {r["winner"] for r in rows if r["view"]=="trio"}
        four = [r for r in rows if r["view"]=="four"]
        require(len(trio)==1,"Trio result changed with D")
        sensitivity.append(dict(original=original,mode=mode,target=paths[original]["target"],
                                trio=next(iter(trio)),n=len(four),
                                choices=" ".join(r["path"].split("-")[-1]+"="+r["winner"] for r in four),
                                different=int(len({r["winner"] for r in four})>1),
                                any_exclusion=max(r["excluded"] for r in four)))
    out.mkdir(exist_ok=True,parents=True)
    write(out/"assessment.tsv",tests)
    write(out/"sensitivity.tsv",sensitivity)


def derive(directory,out):
    out.mkdir(exist_ok=True,parents=True)
    real,samples,probe = observed(directory)
    rates,balances,pruning = simulated(directory)
    dates = list(dating(directory))
    shortcuts = []
    for source,records in (("observed",probe),("simulated",pruning)):
        for (mode,),rows in groups(records,"mode"):
            shortcuts.append(dict(source=source,mode=mode,n=len(rows),
                                  **{k:sum(r[k] for r in rows) for k in ("models","lost","partial")}))
    for name,values in (("assessment",real),("agreement",samples),("pruning",probe),
                        ("shortcuts",shortcuts),("recovery",rates),("balanced",balances),
                        ("dating",dates),("decisions",decisions(samples,balances,dates))):
        write(out/(name+".tsv"),values)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--alternatives",action="store_true")
    args = parser.parse_args()
    if args.alternatives:
        alternatives(args.directory,args.directory.parent/"alternatives/outputs")
    else:
        derive(args.directory,args.directory)
