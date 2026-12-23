"""Compute all summaries from the compact, prespecified comparisons."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent
METHODS=("phase","fixed","unordered")
POS=("common","extra")
DIMS=("condition","layout","length")
TRIAL=(*DIMS,"pop","case","rep")
FAMILY=(*DIMS,"unit","start","parent")


def read(folder,name):
    with (folder/(name+".tsv")).open(newline="",encoding="utf8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def write(folder,name,rows):
    with (folder/(name+".tsv")).open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(r,keys):
    return tuple(r[k] for k in keys)


def group(rows,*keys):
    data=defaultdict(list)
    for r in rows:
        data[key(r,keys)].append(r)
    for k,v in sorted(data.items()):
        yield dict(zip(keys,k)),v


def ratio(a,b):
    return round(a/b,7) if b else "NA"


def ci(k,n):
    if n==0:
        return "NA","NA"
    z=1.95996398454
    mid=(k+z*z/2)/(n+z*z)
    span=z*math.sqrt(k*(n-k)/n+z*z/4)/(n+z*z)
    return round(max(0.,mid-span),7),round(min(1.,mid+span),7)


def mark(records,cuts):
    for r in records:
        for m in METHODS:
            c=cuts[r["length"],r["layout"],m]
            r[m+"_hit"]=r[m]!="NA" and c!="abstain" and float(r[m])>float(c)


def rates(rows,method):
    pos=sum(r["case"] in POS for r in rows)
    tp=sum(r[method+"_hit"] and r["case"] in POS for r in rows)
    calls=sum(r[method+"_hit"] for r in rows)
    a,b=ci(tp,pos)
    c,d=ci(calls-tp,calls)
    return dict(method=method,trials=len(rows),eligible=sum(int(r["eligible"]) for r in rows),
                positives=pos,recovered=tp,calls=calls,wrong=calls-tp,recall=ratio(tp,pos),
                recall_lo=a,recall_hi=b,fdf=ratio(calls-tp,calls),fdf_lo=c,fdf_hi=d)


def counts(rows):
    return dict(windows=len(rows),eligible=sum(int(r["eligible"]) for r in rows),
                **{m:sum(r[m+"_hit"] for r in rows) for m in METHODS})


def switch_ok(r):
    return (r["switch"]!="NA" and int(r["cut"])>0 and float(r["pooled"])>0
            and abs(float(r["switch"])-int(r["cut"])/8)*int(r["length"])<=.5)


def partial_ok(r):
    return (r["alt"]==r["truth_side"] and float(r["pooled"])<0 and
            abs(float(r["endpoint"])-int(r["altcut"])/8)*int(r["length"])<=.5)


def readout(rows):
    sums={k:sum(int(r[k]) for r in rows)
          for k in ("sites","oriented","correct","fixed_n","fixed_ok","confident","blind_ok")}
    n=sums["sites"]
    return dict(windows=len(rows),**sums,
                read_accuracy=ratio(sums["correct"],sums["oriented"]),
                fixed_accuracy=ratio(sums["fixed_ok"],sums["fixed_n"]),
                yield90=ratio(sums["confident"],n),accuracy90=ratio(sums["blind_ok"],sums["confident"]),
                **{k:ratio(math.fsum(float(r[k]) for r in rows),n) for k in ("joint","first","last","freq")})


def build(folder):
    tables=defaultdict(list)
    cuts={(r["length"],r["layout"],r["method"]):r["cutoff"] for r in read(folder,"cutoffs")}
    trials=read(folder,"trials")
    sib=read(folder,"siblings")
    ctrl=read(folder,"controls")
    for records in (trials,sib,ctrl):
        mark(records,cuts)
    for k,g in group(trials,*DIMS):
        results=[rates(g,m) for m in METHODS]
        tables["performance"].extend(dict(**k,**r) for r in results)
        main,_,baseline=results
        positives=[r for r in g if r["case"] in POS]
        gained=sum(r["phase_hit"] and not r["unordered_hit"] for r in positives)
        lost=sum(not r["phase_hit"] and r["unordered_hit"] for r in positives)
        n=len(positives)
        gain=(gained-lost)/n
        err=main["calls"]>0 and main["wrong"]*20<=main["calls"]
        recall=main["recovered"]*2>=n
        diff=(cuts[k["length"],k["layout"],"unordered"]!="abstain" and 10*(gained-lost)>=n)
        se=math.sqrt(max(0,(gained+lost)/n-gain*gain)/(n-1))
        tables["decision"].append(dict(**k,positive=n,gained=gained,lost=lost,gain=round(gain,7),
            gain_lo=round(gain-1.96*se,7),gain_hi=round(gain+1.96*se,7),
            error_ok=int(err),recovery_ok=int(recall),gain_ok=int(diff),pass_all=int(err and recall and diff)))
    for k,g in group(trials,*DIMS,"pop"):
        tables["populations"].extend(dict(**k,**rates(g,m)) for m in METHODS)
    for k,g in group(trials,*DIMS,"case"):
        partial=k["case"]=="partial"
        swapped=k["condition"] in ("exchange","combined") and k["case"] in POS
        tables["scenarios"].append(dict(**k,**counts(g),
                phase_change=sum(float(r["pooled"])>0 and int(r["cut"])>0 for r in g),
                switch_ok=sum(map(switch_ok,g)) if swapped else "NA",
                endpoint_ok=sum(map(partial_ok,g)) if partial else "NA"))
    for k,g in group(sib,*DIMS,"truth"):
        tables["family_detection"].append(dict(**k,**counts(g),
                phase_change=sum(float(r["pooled"])>0 and int(r["cut"])>0 for r in g),
                switch_ok=sum(map(switch_ok,g)) if k["truth"]=="same" and k["condition"]=="exchange" else "NA"))
    for k,g in group(sib,*DIMS,"family","truth"):
        tables["family_detail"].append(dict(**k,**counts(g)))
    for k,g in group(ctrl,"length","diploid"):
        tables["parent_controls"].append(dict(**k,**counts(g)))
    for records,cols,source,dims,detail,name in (
        (trials,TRIAL,"alleles",(*DIMS,"case","view"),"pop","recovery"),
        (sib,FAMILY,"transmissions",(*DIMS,"view"),"family","transmission")):
        passing={key(r,cols) for r in records if r["phase_hit"]}
        rows=read(folder,source)
        for keys in (dims,(*dims,detail)):
            for k,g in group(rows,*keys):
                for mode,subset in (("label",g),("called",[r for r in g if key(r,cols) in passing])):
                    tables[name+("_detail" if detail in k else "")].append(
                        dict(**k,subset=mode,**readout(subset)))
    for k,g in group(read(folder,"challenges"),"case","span","layout","library","reference"):
        pooled,ts,tv=({r["view"]:r for r in g}[v] for v in ("pooled","ts","tv"))
        weakest=min(float(ts["phase"]),float(tv["phase"]))
        last="exclude"+str(len(k["layout"])-1)
        tables["sensitivity"].append(dict(**k,eligible=pooled["eligible"],ts=pooled["ts"],tv=pooled["tv"],
            ts_margin=ts["phase"],tv_margin=tv["phase"],weaker=weakest,pooled=pooled["phase"],
            pooled_alt=pooled["alt"],cut=pooled["altcut"],tv_alt=tv["alt"],tv_cut=tv["altcut"],
            exclude_last=pooled[last],exclude_last_tv=tv[last]))
    for k,g in group(trials,*DIMS):
        if k["condition"]!="ordinary":
            continue
        for m in METHODS:
            calls=[r for r in g if r["eligible"]=="1" and float(r[m])>0]
            tp=sum(r["case"] in POS for r in calls)
            pos=sum(r["case"] in POS for r in g)
            tables["zero"].append(dict(**k,method=m,positives=pos,calls=len(calls),recovered=tp,
                                      recall=ratio(tp,pos),fdf=ratio(len(calls)-tp,len(calls))))
    for k,g in group(sib,*DIMS,"truth"):
        tables["paired_family"].append(dict(**k,windows=len(g),
                    both=sum(r["phase_hit"] and r["unordered_hit"] for r in g),
                    phase_only=sum(r["phase_hit"] and not r["unordered_hit"] for r in g),
                    unordered_only=sum(not r["phase_hit"] and r["unordered_hit"] for r in g),
                    neither=sum(not r["phase_hit"] and not r["unordered_hit"] for r in g)))
    for k,g in group(read(folder,"masked"),"source","length","layout","case","mask","view","method"):
        n,h,y=(sum(int(r[t]) for r in g) for t in ("sites","high","right"))
        tables["hidden"].append(dict(**k,windows=sum(int(r["windows"]) for r in g),
                sites=n,high=h,right=y,brier=ratio(math.fsum(float(r["loss"]) for r in g),n),
                yield90=ratio(h,n),accuracy90=ratio(y,h)))
    return tables


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("out",type=Path,nargs="?",default=ROOT/"outputs")
    path=ap.parse_args().out
    for name,data in build(path).items():
        write(path,name,data)
