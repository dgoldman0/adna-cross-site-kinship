"""Offline study checks from the tracked files, using only the standard library."""
from collections import Counter
import hashlib
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from report import ROOT, TRIAL, FAMILY, METHODS, POS, read, write, build, key, group

OUT=ROOT/"outputs"
TYPES=("PDS","PSS","PDDS")
LENGTHS=("5","10")
TEST=("KHV","GBR","ITU","MSL")
TRAIN=("JPT","TSI")
CONDITIONS=("ordinary","exchange","reference","combined")


def check(ok,name):
    if not ok:
        raise ValueError(name)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(name):
    return read(OUT,name)


def identity():
    hashes={name:sha for sha,name in (s.split() for s in (ROOT/"checksums.sha256").read_text().splitlines())}
    check(set(p.name for p in OUT.glob("*.tsv"))==
          {Path(n).name for n in hashes if n.startswith("outputs/")},"inventory")
    for name,sha in hashes.items():
        check(digest(ROOT/name)==sha,name)
    inputs=table("inputs")
    check(len(inputs)==len({r["file"] for r in inputs})==24,"sources")
    check(inputs[:7]==table("sources"),"public modern files")
    for r in inputs:
        p=r["file"]
        check(len(r["sha256"])==64 and int(r["bytes"])>0,p)
        if p.endswith(".py"):
            check(digest(ROOT.parent/"38_shared_copy"/p)==r["sha256"],p)
        if p in ("targets.tsv","runs.tsv"):
            check(digest(ROOT/p)==r["sha256"],p)
    check(inputs[2]["sha256"]=="a925c112a1085faf01332bef0707b7f0304079fbd974a82de402d248037ea48b",
          "chromosome 21")
    check(hashes["outputs/cutoffs.tsv"]=="63a57b4f43368c5a6a16c428d34d14deb82ff0fcac04ba3123b429b07d0d1193",
          "calibration")
    inv=table("inventory")
    for r in inv:
        if r["pop"] in TRAIN+TEST:
            check(int(r["donors"])>=8 and int(r["eligible"])==40+int(r["donors"]),r)
        else:
            check(int(r["eligible"])<48 and r["split"]=="too_few",r)


def manifest(records,pops,conditions):
    by_cell=Counter()
    for r in records:
        by_cell[key(r,TRIAL[:-2])]+=1
    for pop,layout,length,condition in product(pops,TYPES,LENGTHS,conditions):
        check(by_cell[condition,layout,length,pop]==(14 if layout=="PDDS" else 12)*60,
              (pop,layout,length,condition))
    check(len(by_cell)==len(pops)*6*len(conditions),"design cells")
    for k,g in group(records,*TRIAL[:-1]):
        check(len(g)==60 and {int(x["rep"]) for x in g}==set(range(60)),k)
    for r in records:
        check((r["eligible"]=="1")==all(r[m]!="NA" for m in METHODS),"eligibility")
        if r["eligible"]=="1":
            check(min(int(r["ts"]),int(r["tv"]))>=16 and
                  float(r["phase"])==min(float(r["ts_margin"]),float(r["tv_margin"])) and
                  float(r["phase"])>=float(r["fixed"]),r)


def simulations():
    train=table("calibration")
    manifest(train,TRAIN,("ordinary",))
    check(len(train)==9120,"calibration size")
    thresholds=table("cutoffs")
    check(len(thresholds)==18,"calibration groups")
    for r in thresholds:
        m=r["method"]
        scores=[(float(t[m]),t["case"] not in POS) for t in train if t[m]!="NA"
                and t["layout"]==r["layout"] and t["length"]==r["length"]]
        target=("abstain",0,0)
        for x in range(61):
            calls=[bad for value,bad in scores if value*2>x]
            if len(calls)>=20 and (sum(calls)+1)*20<=len(calls)+1:
                target=(str(x/2),len(calls),sum(calls))
                break
        check(target==(r["cutoff"],int(r["calls"]),int(r["wrong"])),r)
    del train
    rows=table("trials")
    check(len(rows)==72960,"test size")
    manifest(rows,TEST,CONDITIONS)
    for k,g in group(rows,"pop","layout","length","case","rep"):
        a,b,c,d=g
        check(tuple(r["condition"] for r in g)==CONDITIONS and
              len({key(r,("start","direction","endpoint","truth_side")) for r in g})==1,k)
        check(a["unordered"]==b["unordered"] and b["switch"]==d["switch"] and
              int(d["ts"])<=int(a["ts"]) and int(d["tv"])<=int(a["tv"]),k)
    predictions=table("alleles")
    check(len(predictions)==23040 and {key(r,TRIAL)+ (v,) for r in rows if r["case"] in POS
          for v in ("all","tv")}=={key(r,(*TRIAL,"view")) for r in predictions},"simulated prediction set")


def families():
    people=table("families")
    check(len(people)==len({r["family"] for r in people})==5,"sibling families")
    for r in people:
        check(len(set(key(r,("father","mother","first","second"))))==4,"reuse")
    ctrl=table("controls")
    check(len(ctrl)==1194 and len({r["family"] for r in ctrl})==594 and
          len({key(r,("unit","length")) for r in ctrl})==1194,"parental controls")
    sib=table("siblings")
    check(len(sib)==len({key(r,FAMILY) for r in sib})==760,"sibling windows")
    for r in sib:
        a,b,c=map(int,key(r,("left","right","agree")))
        check(0<=c<=a+b,"informative sites")
        state="ambiguous"
        if a+b>=12 and min(a,b)>=2:
            if 20*c>=19*(a+b):
                state="same"
            if 20*c<=a+b:
                state="opposite"
        check(r["truth"]==state,"inheritance labels")
    for k,g in group(sib,"unit","length","parent","start","layout"):
        check(len(g)==2 and g[0]["unordered"]==g[1]["unordered"] and g[0]["truth"]==g[1]["truth"],k)
    tx=table("transmissions")
    check(len(tx)==376 and {key(r,FAMILY)+(v,) for r in sib if r["truth"]=="same" for v in ("all","tv")}
          =={key(r,(*FAMILY,"view")) for r in tx},"family prediction set")
    for r in tx:
        check(r["joint"]==r["first"]==r["last"],"held-out sibling leakage check")


def challenge():
    targets={(r["case"],r["span"]):r for r in read(ROOT,"targets")}
    runs=read(ROOT,"runs")
    check(len({r[k] for r in runs for k in ("shotgun","capture")})==8 and len(targets)==11,"public cases")
    scores=table("challenges")
    direct=table("direct")
    libs=table("libraries")
    check((len(scores),len(direct),len(libs))==(270,39,33),"historical tables")
    for k,r in targets.items():
        group_rows=[t for t in scores if key(t,("case","span"))==k]
        people=r["people"].split(",")
        check(len(set(people))==len(r["layout"]),"distinct participants")
        check(len(group_rows)==(0 if r["layout"]=="PS" else 27),"pair stays descriptive")
        for t in group_rows:
            for i in range(len(people)):
                check(float(t["static_margin"])<=float(t["exclude"+str(i)]),"noncommon competitors")
        for lib in ("merged","shotgun","capture"):
            pair,=[t for t in libs if key(t,("case","span","library"))==k+(lib,)]
            d,=[t for t in direct if key(t,("case","span","library","burial"))==k+(lib,people[-1])]
            check(float(pair["polarity"])>.97 and key(pair,("pair_n","pair_h0","pair_h1"))==
                  key(d,("n","h0","h1")),"mismatch counts")


def summaries():
    data=build(OUT)
    with TemporaryDirectory() as folder:
        for name,rows in data.items():
            write(Path(folder),name,rows)
            check((Path(folder)/(name+".tsv")).read_bytes()==(OUT/(name+".tsv")).read_bytes(),name)
    selected=[r for r in data["decision"] if r["condition"] in ("ordinary","exchange")]
    check(len(selected)==12 and sum(r["pass_all"] for r in selected)==2 and
          all(r["layout"]=="PDDS" and r["condition"]=="exchange" for r in selected if r["pass_all"]),
          "study decision")
    errors=Counter()
    for r in data["scenarios"]:
        if r["condition"]=="ordinary" and r["case"] not in POS:
            errors[r["case"]]+=r["phase"]
    check(sum(errors.values())==52 and errors["partial"]==49,"false calls")
    for label,source in (("recovery","simulation"),("transmission","family")):
        for r in data[label]:
            if r["subset"]!="label" or r["condition"]!="ordinary":
                continue
            h,=[t for t in data["hidden"] if t["mask"]=="het" and t["method"]=="joint" and
                t["source"]==source and t["case"]==r.get("case","same") and
                key(t,("length","layout","view"))==key(r,("length","layout","view"))]
            check(h["sites"]==r["sites"] and h["brier"]==r["joint"] and
                  h["right"]==r["blind_ok"] and h["high"]==r["confident"],"common denominators")
    c=[r for r in data["sensitivity"] if r["case"]=="L1" and r["span"]=="primary"]
    check(len(c)==9 and all(float(r["tv_margin"])<0 and r["tv_alt"]=="right" and
          r["tv_cut"]=="1" for r in c),"chromosome 2 sensitivity")
    print(f"Verified inputs, thresholds, simulations, transmissions and challenges. Rebuilt {len(data)} summaries.")


if __name__=="__main__":
    identity()
    simulations()
    families()
    challenge()
    summaries()
