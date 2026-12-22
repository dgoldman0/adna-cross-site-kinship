"""Build all public comparison tables using only the saved per-window records."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
METHODS = ("mixed","single","pairwise","limited")
POS = ("common","extra")


def read(path):
    with path.open(newline="",encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path,rows):
    with path.open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def group(rows,*keys):
    groups=defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in keys)].append(r)
    for values,records in sorted(groups.items()):
        yield dict(zip(keys,values)),records


def div(a,b):
    return round(a/b,7) if b else "NA"


def wilson(k,n):
    if not n:
        return ("NA","NA")
    z=1.959963984540054
    center = (k+z*z/2)/(n+z*z)
    delta = z*math.sqrt(k*(n-k)/n+z*z/4)/(n+z*z)
    return round(max(0,center-delta),7),round(min(1,center+delta),7)


def performance(g,method):
    tp = sum(r["case"] in POS and r[method+"_hit"] for r in g)
    fp = sum(r["case"] not in POS and r[method+"_hit"] for r in g)
    positives = sum(r["case"] in POS for r in g)
    lo,hi = wilson(tp,positives)
    a,b = wilson(fp,tp+fp)
    return dict(method=method,trials=len(g),eligible=sum(r["mixed"]!="NA" for r in g),
                positive=positives,recovered=tp,false_calls=fp,
                recall=div(tp,positives),recall_lo=lo,recall_hi=hi,
                fdf=div(fp,tp+fp),fdf_lo=a,fdf_hi=b)


def totals(g):
    return dict(windows=len(g),eligible=sum(r["mixed"]!="NA" for r in g),
                **{k:sum(r[k+"_hit"] for r in g) for k in METHODS},
                stable=sum(r["mixed_hit"] and float(r["omit"])>0 for r in g),
                positive_mixed=sum(r["mixed"]!="NA" and float(r["mixed"])>0 for r in g),
                positive_limited=sum(r["limited"]!="NA" and float(r["limited"])>0 for r in g))


def loss(g,keys,confidence=True):
    count = sum(int(x["sites"]) for x in g)
    o = dict(windows=len(g),sites=count)
    o.update({k:div(math.fsum(float(r[k]) for r in g),count) for k in keys})
    if confidence:
        high = sum(int(r["confident"]) for r in g)
        correct = sum(int(r["correct"]) for r in g)
        o.update(confident=high,correct=correct,yield90=div(high,count),accuracy90=div(correct,high))
    return o


def indexed(data,fields):
    result={tuple(r[k] for k in fields):r for r in data}
    if len(data)!=len(result):
        raise ValueError("duplicate group key")
    return result


def key(r,fields):
    return tuple(r[k] for k in fields)


def build(folder):
    load=lambda name:read(folder/(name+".tsv"))
    thresholds = {(r["n"],r["length"],r["method"]):r["threshold"] for r in load("thresholds")}
    sim, fam, controls = [load(name) for name in ("simulation","siblings","controls")]
    for r in sim+fam+controls:
        for method in METHODS:
            t=thresholds[r.get("n","3"),r["length"],method]
            r[method+"_hit"] = r[method]!="NA" and t!="abstain" and float(r[method])>float(t)
    tables=defaultdict(list)
    dims=("condition","n","length")
    for cols in (dims, (*dims,"pop")):
        for k,g in group(sim,*cols):
            rows = [performance(g,m) for m in METHODS]
            tables["populations" if "pop" in k else "performance"].extend(dict(**k,**r) for r in rows)
            if "pop" in k:
                continue
            main=rows[0]
            err = main["false_calls"]*20 <= main["recovered"]+main["false_calls"] and main["recovered"]>0
            recall = main["recovered"]*2 >= main["positive"]
            gain1,gain2 = [main["recovered"]-r["recovered"] for r in rows[1:3]]
            gain = min(gain1,gain2)*10 >= main["positive"]
            tables["decision"].append(dict(**k,precision_ok=int(err),sensitivity_ok=int(recall),
                         gain_single=div(gain1,main["positive"]),gain_pairs=div(gain2,main["positive"]),
                         gain_ok=int(gain),all_ok=int(err and recall and gain)))
    for k,g in group(sim,*dims,"case"):
        r = dict(**k,**totals(g))
        r["boundary_correct"] = (sum(x["side"]==x["ts_fit"]==x["tv_fit"] for x in g)
                                 if k["case"]=="partial" else "NA")
        tables["scenarios"].append(r)
    for name,data,variable in (("family_detection",fam,"truth"),("parent_controls",controls,"diploid")):
        for k,g in group(data,"source","length",variable):
            tables[name].append(dict(**k,**totals(g)))
        if name=="family_detection":
            for k,g in group(data,"source","length","family","truth"):
                tables["family_detail"].append(dict(**k,**totals(g)))
    family_key=("unit","chrom","length","parent","start")
    for source,rows,fields,summary,sets in (
            ("simulation",sim,("pop","n","length","condition","case","rep"),"prediction",
             [(*dims,"case","view"),(*dims,"pop","case","view")]),
            ("families",fam,family_key,"family_loss",
             [("source","length","view"),("source","family","length","view")])):
        index=indexed(rows,fields)
        predictions=load(summary)
        for r in predictions:
            r["hit"]=index[key(r,fields)]["mixed_hit"]
        for cols in sets:
            for k,g in group(predictions,*cols):
                for mode,data in (("label",g),("passing",[r for r in g if r["hit"]])):
                    name = "sim_loss" if source=="simulation" else "transmission"
                    if "pop" in k or "family" in k:
                        name += "_detail"
                    tables[name].append(dict(**k,subset=mode,**loss(data,("joint","diploid","frequency"))))
    families=indexed(fam,family_key)
    simple=load("simple")
    for r in simple:
        result=families[key(r,family_key)]
        r["same"] = result["truth"]=="same"
        r["hit"] = result["mixed_hit"]
    for k,g in group(simple,"source","length","view"):
        for mode in ("same","hit"):
            s=[r for r in g if r[mode]]
            tables["simple_comparison"].append(dict(**k,subset=mode,**loss(s,(
                "joint","simple","diploid","joint_hits","simple_hits"),False)))
    for k,g in group(load("coverage"),"source","length","condition","case","mask","view","subset"):
        stats=loss(g,("joint","first","second","frequency"))
        stats["windows"]=sum(int(r["windows"]) for r in g)
        for field in ("seen_first","seen_second","seen_both","seen_either"):
            stats[field]=sum(int(r[field]) for r in g)
        stats["first_rate"]=div(stats["seen_first"],stats["sites"])
        stats["second_rate"]=div(stats["seen_second"],stats["sites"])
        stats["union_rate"]=div(stats["seen_either"],stats["sites"])
        tables["complement"].append(dict(**k,**stats))
    for k,g in group(load("histories"),"source","length","condition","case","mask","view","model"):
        stats=loss(g,("brier",))
        stats["windows"]=sum(int(r["windows"]) for r in g)
        stats["mean_extra_weight"]=div(math.fsum(float(r["extra_weight"]) for r in g),stats["windows"])
        tables["mixture"].append(dict(**k,**stats))
    return tables


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path,nargs="?",default=ROOT/"outputs")
    folder=parser.parse_args().folder
    for name,rows in build(folder).items():
        write(folder/(name+".tsv"),rows)
