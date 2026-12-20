"""Offline checks of every nominated row, hidden-arm mask, model fit and paired trial."""
import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

from study import (BASE, CONTROLS, HERE, NET, cohort, digest, inputs, layer, read,
                   require, rosters, search, setup)
from run import assessments, summary


def check(saved, expected, label):
    require(saved==[{k:str(v) for k,v in r.items()} for r in expected],label)


def verify(path, builder=None):
    sys.path.insert(0,str(BASE/"03_adaptive_kinship"))
    from calibrate import CUTS, DRAWS, summarize
    def get(name):
        return read(path/(name+".tsv"))
    evidence = [json.loads(line) for line in (path/"evidence.jsonl").read_text().splitlines()]
    src = get("inputs")
    for r in src:
        if r["input_id"].startswith("02_pacific/"):
            target = BASE / r["input_id"]
            require(digest(target)==r["sha256"] and target.stat().st_size==int(r["size_bytes"]),target)
    original = {r["input_id"]:r for r in read(NET/"inputs.tsv")}
    for row in src[:2]:
        require(row["sha256"]==original[row["input_id"]]["sha256"],"Archive provenance")
    records = {r["person"]:r for r in read(NET/"people.tsv")}
    trios = rosters(records)
    check(get("trios"), (dict(control=k,a=a,b=b,c=c,groups=len({records[x]["family"] for x in (a,b,c)}))
                         for k,(a,b,c) in trios.items()), "Controls")
    require(len(set(trios.values()))==18,"Repeated controls")
    if builder is not None:
        check(src,inputs(builder),"Check the pinned builder or panel")
        panel = setup(builder)
        require(cohort(panel)==records and layer(panel,records)==evidence,"Evidence changed")
        for k,rows in search(panel,evidence).items():
            check(get(k),rows,k)
    require(len(evidence)==235 and len({r["release"] for r in evidence})==1,"Layer")
    for r in get("ranks"):
        require(int(r["rank"])==int(r["ties"])==1 and r["measured"]=="2","Search")
    require(len(get("ranks"))==4 and len(get("reverse"))==236,"Search size")
    for key,(a,b,c) in CONTROLS.items():
        rows = [r for r in get("reverse") if r["control"]==key]
        require({r["b"] for r in rows}==set(records)-{a,c} and rows[0]["b"]==b,"Endpoints")
        require(all(r["a"]==a and r["c"]==c for r in rows),"Endpoint order")
    groups = defaultdict(dict)
    fits = get("scores")
    for row in fits:
        key = row["control"],row["markers"],row["view"]
        require(row["model"] not in groups[key],key)
        groups[key][row["model"]] = row
    require(set(groups)==set(product(trios,("all","tv"),("direct","arms","joint"))),"Score grid")
    for key, block in groups.items():
        require(len(block)==70 and float(block["unrelated"]["log_ratio"])==0,key)
        top = max(float(r["log_ratio"]) for r in block.values())
        for r in block.values():
            delta = top-float(r["log_ratio"])
            require(abs(delta-float(r["loss"]))<1e-6 and int(r["best"])==int(delta<=1e-5),key)
            if key[-1]=="arms":
                require(r["ac"]=="0" and int(r["ab"])+int(r["bc"])==int(r["sites"]),key)
            if key[-1]=="direct":
                require(r["ab"]==r["bc"]=="0" and r["ac"]==r["sites"],key)
        if key[-1]=="arms":
            for d in range(1,5):
                x,y = (float(block[f"{m}_{d}_{d}"]["log_ratio"]) for m in ("descent","separate"))
                require(abs(x-y)<1e-5,"Masked ancestry tie")
    check(get("fits"),summary(fits),"Best models")
    check(get("assessment"),assessments(fits,get("feasibility")),"Marker disagreements")
    trials = get("trials")
    keys = set()
    for r in trials:
        key = tuple(r[k] for k in ("steps","truth","draw","pct","view"))
        require(key not in keys,key)
        keys.add(key)
        values = {m:float(r[m]) for m in ("descent","separate","unrelated","parent_siblings")
                  if r[m]!="NA"}
        best = ",".join(sorted(m for m,v in values.items() if max(values.values())-v<=.00001))
        require(best==r["best"] and values["unrelated"]==0,key)
        if r["view"]=="arms":
            require(r["ac"]=="0" and abs(values["descent"]-values["separate"])<=.00001,key)
    expected = {(str(d),t,str(i),str(c),v)
                for d in range(1,5) for t in ("descent","separate","unrelated","parent_siblings")
                if d==1 or t!="parent_siblings"
                for i,c,v in product(range(1,DRAWS+1),CUTS,("direct","arms","joint"))}
    require(keys==expected,"Simulation grid")
    check(get("recovery"),summarize(trials),"Recovery")
    tests = get("diagnostic")
    for mode in ("all","tv"):
        block = groups["Guam",mode,"joint"]
        delta = float(block["descent_1_1"]["log_ratio"])-float(block["parent_siblings"]["log_ratio"])
        chroms = [r for r in tests if r["mode"]==mode]
        require(len(chroms)==22 and abs(sum(float(r["delta"]) for r in chroms)-delta)<.0001,"Map")
        require(all(abs(float(r["delta"])+float(r["without"])-delta)<.00001 for r in chroms),
                "Omitted chromosome")
    matched = [r for r in tests if r["mode"]=="matched"]
    require(len(matched)==64 and sum(float(r["delta"])>0 for r in matched)==25 and
            all(r["sites"]==groups["Guam","tv","joint"]["unrelated"]["sites"] for r in matched),
            "Count-matched subsets")
    print("Verified 2 family controls, 16 distinct background trios, 70 pedigrees, 832 gene drops, "
          "7,488 paired fits and 64 marker subsets.")
    if builder:
        print("Recreated both network searches, release evidence and role constraints.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--builder",type=Path)
    parser.add_argument("--outputs",type=Path,default=HERE/"outputs")
    args = parser.parse_args()
    verify(args.outputs,args.builder)
