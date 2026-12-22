"""Rebuild the review lists and decision from the compact tables. No archive required."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import isclose, isfinite
from pathlib import Path

from freeze import ROOT, OUT, OLD, RELEASE, read, require, write
from check_extension import check_joint, check_search

ARM = ("lake_sevan","I14619","I14617")
METHODS = ("family","stronger","weaker","sum")
COLUMNS = ("panel","parent","child")
STATUS = ("parent_child","recorded")
MODELS = ("transmitted","parent_other","child_other","two_paths")
FILES = ("coverage","inventory","peaks","region","simulation","quarters","identities","locations","fourth")


def key(row, fields=COLUMNS):
    return tuple(row[f] for f in fields)


def pair(group,x,y):
    return (group,*sorted((x,y)))


def ident(row):
    return (row["panel"],*sorted(key(row,("parent","child","target"))))


def unique(rows,fields):
    index = {key(r,fields):r for r in rows}
    require(len(index)==len(rows),"Duplicate record "+str(fields))
    return index


def check_model(r,tag=""):
    values = [float(r[tag+k]) for k in MODELS]
    require(all(map(isfinite,values)), "Nonfinite prediction")
    require(int(r["checked"])==(values[0]>max(0,*values[1:3])) and
            int(r["stringent"])==(values[0]>max(0,*values[1:])), "Wrong model comparison")


def bind():
    rows = read(OUT/"inputs.tsv")
    require(rows[:4]==read(OLD/"inputs.tsv")[:4] and rows[6]["sha256"]==RELEASE,"Input identity")
    for r in rows+read(OUT/"extension_inputs.tsv"):
        if r["public_source_accession"] in ("Study 29","adna-cross-site-kinship"):
            require(sha256((ROOT/r["input_id"]).read_bytes()).hexdigest()==r["sha256"],r["input_id"])
    anchors = read(OUT/"anchors.tsv")
    use = [key(a) for a in anchors if a["included"]=="1"]
    require(len(anchors)==21 and len(set(use))==len(use)==20 and ARM in use,"Anchor coverage")
    require(all((a["included"]=="0")== (a["parent"]=="unknown") for a in anchors),"Direction")
    return use


def score_rank(directory, anchors):
    labels = {key(r,("panel","a","b")):r["evidence"] for r in read(OUT/"labels.tsv")}
    previous = unique(read(OLD/"old/pairs.tsv"),("panel","a","b"))
    stable = {key(r,("panel","a","b")) for r in read(OLD/"old/stability.tsv")
              if r["common_window"]!="-"}
    inventory = unique(read(directory/"inventory.tsv"),("panel","person"))
    expected = {(r["panel"],r["master_id"]) for r in read(OLD/"people.tsv")
                if r["panel"] in {p for p,_,_ in anchors}}
    require(len(expected)==751 and expected==inventory.keys(),"Wrong study roster")
    coverage = unique(read(directory/"coverage.tsv"),COLUMNS)
    require(coverage.keys()==set(anchors),"Incomplete anchor results")
    scored = {k for k,v in inventory.items() if v["reason"]=="eligible"}
    groups = defaultdict(list)
    for r in read(directory/"peaks.tsv"):
        name,p,c = key(r)
        m,x = r["method"],r["target"]
        require(m in METHODS and (name,p,c) in coverage and len({p,c,x})==3,"Invalid target")
        require((name,x) in scored and all(labels.get(pair(name,a,x))!="hold" for a in (p,c)),
                "Ineligible target")
        require(1<=int(r["chrom"])<=22 and int(r["start_cm"])%12==0 and
                int(r["n_ts"])>=120 and int(r["n_tv"])>=35 and int(r["eligible"])>0,"Window inputs")
        v,w = float(r["ts_pair_parent"]),float(r["ts_pair_child"])
        s = dict(family=float(r["ts_transmitted"]),stronger=max(v,w),weaker=min(v,w),sum=v+w)
        require(isclose(float(r["score"]),s[m],abs_tol=2e-8),"Wrong ranking score")
        check_model(r,"tv_")
        groups[name,p,c,m].append(r)
    results, controls = [],[]
    for group,p,c in anchors:
        require(labels[pair(group,p,c)]=="parent_child","Nonparent query")
        count = coverage[group,p,c]
        require(int(count["eligible"])==sum(int(count[k]) for k in ("held","low","scorable")),
                "Candidate counts")
        if (group,p) in scored and (group,c) in scored:
            require(int(count["eligible"])==sum(k[0]==group for k in scored)-2,"Pool")
        benchmarks = [x for g,x in expected if g==group and x not in (p,c) and
                      all(labels.get(pair(g,a,x)) in STATUS for a in (p,c))]
        seen = None
        for method in METHODS:
            choices = groups[group,p,c,method]
            targets = {r["target"] for r in choices}
            require(len(choices)==len(targets)==int(count["scorable"]) and (seen is None or seen==targets),
                    "Different candidate budgets")
            seen = targets
            for rank,r in enumerate(sorted(choices,key=lambda z:(-float(z["score"]),int(z["chrom"]),
                    int(z["start_cm"]),z["target"])),1):
                x=r["target"]
                sides=[pair(group,a,x) for a in (p,c)]
                record = {f:r[f] for f in COLUMNS+("target","method")}
                n_recorded = sum(labels.get(k) in STATUS for k in sides)
                record.update(rank=rank,pool=len(choices),recorded_arms=n_recorded,
                              prior_flags=sum(previous.get(k,{}).get("trigger")=="1" for k in sides),
                              prior_stable=sum(k in stable for k in sides))
                for f in ("chrom","start_cm","score","checked","stringent"):
                    record[f]=r[f]
                if rank<=5:
                    results.append(record)
                if x in benchmarks or (key(r)==ARM and x=="I14601"):
                    controls.append(record)
            for x in sorted(set(benchmarks)-targets):
                controls.append(dict(panel=group,parent=p,child=c,target=x,method=method,
                    rank="NA",pool=len(choices),recorded_arms=2,prior_flags="NA",prior_stable="NA",
                    chrom="NA",start_cm="NA",score="NA",checked="NA",stringent="NA"))
    return results,controls


def assess(choices,controls):
    summary = []
    for method in METHODS:
        for panel in sorted({c["panel"] for c in controls}|{r["panel"] for r in choices})+["all"]:
            def subset(rows):
                return [r for r in rows if r["method"]==method and panel in ("all",r["panel"])]
            recorded = [r for r in subset(controls) if r["recorded_arms"]==2]
            rows = subset(choices)
            queries = [r for r in rows if r["recorded_arms"]==2]
            checked = [r for r in queries if r["checked"]=="1"]
            other = [r for r in rows if r["checked"]=="1" and r["recorded_arms"]<2]
            summary.append(dict(method=method,panel=panel,available=len(recorded),
                scorable=sum(r["rank"]!="NA" for r in recorded),reviews=len(rows),
                controls=len(queries),checked=len(checked),distinct=len(set(map(ident,checked))),
                stringent=len({ident(r) for r in checked if r["stringent"]=="1"}),
                other=len(other),unlisted=sum(r["recorded_arms"]==0 for r in other)))
    total = {r["method"]:r for r in summary if r["panel"]=="all"}
    family = total["family"]
    rules = []
    for m in METHODS[1:]:
        d = family["distinct"]-total[m]["distinct"]
        gains = sum(r["distinct"]>b["distinct"] for r in summary if r["method"]=="family"
                    and r["panel"]!="all" for b in summary if b["method"]==m and b["panel"]==r["panel"])
        extra = family["unlisted"]-total[m]["unlisted"]
        rules.append(dict(comparator=m,delta_distinct=d,panels_gained=gains,delta_unlisted=extra,
                          strongest=int(total[m]["distinct"]==max(total[k]["distinct"] for k in METHODS[1:])),
                          meets=int(d>=2 and gains>=2 and extra<=0)))
    return summary,rules


def inspect(directory):
    region = read(directory/"region.tsv")
    groups=defaultdict(list)
    for r in region:
        check_model(r)
        if r["omit"]=="0":
            groups[key(r,("reference","region","markers"))].append(r)
    require(len(groups)==8,"Missing reference check")
    reported=[]
    for k, group in sorted(groups.items()):
        floor = 120 if k[-1]=="ts" else 35
        rows = [r for r in group if int(r["n"])>=floor]
        for i,r in enumerate(sorted(rows,key=lambda r:(-float(r["transmitted"]),r["target"])),1):
            if i<=3 or r["target"] in ("I14601","I14065"):
                reported.append(dict(**r,rank=i,eligible=len(rows)))
    tests = read(directory/"simulation.tsv")
    require(set(unique(tests,("region","markers","truth")))==set(product(
        ("core","span"),("ts","tv"),MODELS+("background",))),"Simulation inventory")
    for t in tests:
        require(0<=int(t["stringent"])<=int(t["simple"])<=int(t["replicates"])==1000,"Trial counts")
        require(any(r["target"]=="I14601" and r["n"]==t["n"]
                    for r in groups["panel",t["region"],t["markers"]]),"Simulation mask")
    return reported


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summarize",action="store_true")
    p.add_argument("--repeat",type=Path)
    args=p.parse_args()
    anchors=bind()
    if args.repeat:
        for f in FILES:
            require((args.repeat/(f+".tsv")).read_bytes()==(OUT/(f+".tsv")).read_bytes(),f)
    results,controls=score_rank(OUT,anchors)
    summary,rules=assess(results,controls)
    check_search()
    write(OUT/"joint_summary.tsv",check_joint(),check=not args.summarize)
    for name,rows in (("review",results),("controls",controls),("performance",summary),
                      ("decisions",rules),("regional_ranks",inspect(OUT))):
        write(OUT/(name+".tsv"),rows,check=not args.summarize)
    print("Verified",len(anchors),"oriented parent-child records and",len(results),"review slots.")
    print("Verified the four-person search, 45 local assignments and gap comparisons.")
    for r in summary:
        if r["panel"]=="all":
            print(r)
    print("Ranking criterion met:",all(r["meets"] for r in rules if r["strongest"]))


if __name__=="__main__":
    main()
