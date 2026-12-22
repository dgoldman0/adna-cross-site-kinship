"""Check the public study without genotype matrices, network access or third-party packages."""
from collections import Counter
from hashlib import sha256
from itertools import product
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from summarize import read, write, group, indexed, key, build, METHODS, POS

ROOT = Path(__file__).resolve().parent
OUT = ROOT/"outputs"
TRIAL = ("pop","n","length","condition","case","rep")
FAMILY = ("unit","chrom","length","parent","start")
VIEWS = {"all","tv","het","het_tv"}


def check(test,why):
    if not test:
        raise ValueError(why)


def table(name):
    return read(OUT/(name+".tsv"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def integrity():
    hashes = {name:sha for sha,name in (s.split() for s in (ROOT/"checksums.sha256").read_text().splitlines())}
    check({p.relative_to(ROOT).as_posix() for p in OUT.glob("*.tsv")} ==
          {p for p in hashes if p.startswith("outputs/")},"table inventory")
    for name,sha in hashes.items():
        check(digest(ROOT/name)==sha,name)
    manifest = {r["file"]:r for r in table("inputs")}
    check(len(manifest)==14 and all(len(r["sha256"])==64 and int(r["bytes"])>0
          for r in manifest.values()),"source inventory")
    previous = ROOT.parent/"13_parental_transmission/outputs"
    for file in ("identity.tsv","inputs.tsv"):
        check(digest(previous/file)==manifest["study13_"+file]["sha256"],file)
    check(digest(ROOT.parent/"01_viking_age_pilot/outputs/viking_roster.tsv")==
          manifest["viking_roster.tsv"]["sha256"],"public roster")
    upstream = {r["file"]:r["sha256"] for r in read(previous/"inputs.tsv")}
    reused = [k for k in manifest if k in upstream]
    check(len(reused)==9 and all(upstream[k]==manifest[k]["sha256"] for k in reused),"upstream inputs")
    check(hashes["outputs/thresholds.tsv"]==
          "5e3b6b6226b0e0341c246042498fda509e3e71ea99eb8ab1facc39b94327c674","frozen thresholds")


def simulations():
    training,test = table("calibration"),table("simulation")
    for rows,pops,conditions in ((training,("JPT","TSI"),("ordinary",)),
                                 (test,("CHB","FIN","GIH","LWK"),("ordinary","stress"))):
        trials = indexed(rows,TRIAL)
        cells = Counter(k[:4] for k in trials)
        check(set(cells)==set(product(pops,("3","4"),("5","10"),conditions))
              and set(cells.values())=={1000},"balanced design")
        for k,g in group(rows,*TRIAL[:5]):
            check(len(g)==100 and {int(r["rep"]) for r in g}==set(range(100)),k)
        for k,r in trials.items():
            check(all((r[m]=="NA")==(r["mixed"]=="NA") for m in METHODS),"matched eligibility")
            if r["mixed"]!="NA":
                check(min(int(r["ts"]),int(r["tv"]))>=20,"class coverage")
            if k[3]=="stress":
                original=trials[k[:3]+("ordinary",)+k[4:]]
                check(key(original,("start","side"))==key(r,("start","side")) and
                      all(int(r[t])<=int(original[t]) for t in ("ts","tv")),"paired stress cases")
    # Refit independently with integer arithmetic and strict exceedance.
    cuts=indexed(table("thresholds"),("n","length","method"))
    for (n,length,method),r in cuts.items():
        data=[(float(s[method]),s["case"] not in POS) for s in training
              if s["n"]==n and s["length"]==length and s[method]!="NA"]
        expected=("abstain",0,0)
        for half in range(61):
            calls=[wrong for score,wrong in data if score*2>half]
            if len(calls)>=20 and 20*(sum(calls)+1)<=len(calls)+1:
                expected=(str(half/2),len(calls),sum(calls))
                break
        check(int(r["eligible"])==len(data) and
              (r["threshold"],int(r["calls"]),int(r["wrong"]))==expected,r)
    check(len(cuts)==16,"threshold count")
    loss=indexed(table("prediction"),(*TRIAL,"view"))
    check(set(loss)=={key(r,TRIAL)+(v,) for r in test if r["case"] in POS for v in VIEWS},
          "prediction coverage")
    check(len(test)==32000 and len(training)==8000 and len(loss)==25600,"trial counts")
    for k,row in loss.items():
        check(0<=int(row["correct"])<=int(row["confident"])<=int(row["sites"]),k)


def families():
    people=table("families")
    check(len(people)==7 and len({r["family"] for r in people})==6,"family count")
    for r in people:
        check(len(set(key(r,("father","mother","first","second"))))==4,"distinct family members")
    controls=table("controls")
    modern=[r for r in controls if r["source"]=="IGSR"]
    check(len(controls)==1300 and len(modern)==1194 and len({r["family"] for r in modern})==594
          and len({r["unit"] for r in modern})==597,"pedigree controls")
    check(len(indexed(modern,("unit","length")))==1194,"one modern control per parental pair and length")
    check(Counter(r["diploid"] for r in modern)==dict.fromkeys(("father","mother","child"),398),
          "role rotation")
    for r in table("orientation"):
        check(int(r["checked"])>=100 and int(r["agree"])>=.98*int(r["checked"]),"allele alignment")
    siblings=indexed(table("siblings"),FAMILY)
    check(len(siblings)==326,"all sibling windows")
    for k,r in siblings.items():
        a,b,j=map(int,key(r,("left","right","agree")))
        check(0<=j<=a+b,"transmission agreement")
        truth="ambiguous"
        if min(a,b)>=2 and a+b>=12:
            if 20*j>=19*(a+b):
                truth="same"
            if 20*j<=a+b:
                truth="opposite"
        check(r["truth"]==truth,k)
    prim=indexed(table("family_loss"),(*FAMILY,"view"))
    simple=indexed(table("simple"),(*FAMILY,"view"))
    check(set(prim)=={k+(v,) for k,r in siblings.items() if r["truth"]=="same" for v in VIEWS},
          "same-copy labels")
    check(len(prim)==652 and len(simple)==4*len(siblings),"transmission coverage")
    for k,r in prim.items():
        for field in ("sites","joint","diploid"):
            check(r[field]==simple[k][field],(k,field))


def supplements():
    fields=("source","group","length","condition","case","mask","view")
    masked=indexed(table("coverage"),(*fields,"subset"))
    for k,r in masked.items():
        a,b,both,union,n=map(int,key(r,("seen_first","seen_second","seen_both","seen_either","sites")))
        check(0<=both<=min(a,b)<=max(a,b)<=union==a+b-both<=n,k)
        check(n<=int(masked[k[:-1]+("label",)]["sites"]),k)
    recovered=set()
    for k,g in group(table("histories"),*fields):
        check({r["model"] for r in g}==({"independent","full","quarter","imposed"}
              if k["source"]=="simulation" else {"independent","full","quarter"}),k)
        check(len({r["sites"] for r in g})==1,k)
        for r in g:
            check(0<=float(r["extra_weight"])<=int(r["windows"]),r)
            if r["model"]!="independent" or r["mask"]=="het":
                continue
            ident=key(r,fields)+("label",)
            other=masked[ident]
            recovered.add(ident)
            check(all(r[c]==other[c] for c in ("sites","confident","correct","windows"))
                  and math.isclose(float(r["brier"]),float(other["joint"]),abs_tol=1e-7),r)
    check(recovered=={k for k in masked if k[-1]=="label"},"all hidden-parent comparisons")
    original=indexed(table("sim_loss"),("condition","n","length","case","view","subset"))
    for r in table("mixture"):
        if r["mask"]=="het" and r["model"]=="independent":
            t=original[r["condition"],"3",r["length"],r["case"],
                       "het_tv" if r["view"]=="tv" else "het","label"]
            check(r["brier"]==t["joint"] and all(r[f]==t[f] for f in ("correct","sites","confident")),r)


def report():
    derived=build(OUT)
    with TemporaryDirectory() as temp:
        for name,rows in derived.items():
            p=Path(temp)/(name+".tsv")
            write(p,rows)
            check(p.read_bytes()==(OUT/p.name).read_bytes(),name)
    decisions=derived["decision"]
    check({(r["condition"],r["n"],r["length"]) for r in decisions if r["all_ok"]}==
          {("ordinary","3","10"),("ordinary","4","5")},"decision")
    check(all(not r["precision_ok"] for r in decisions if r["condition"]=="stress"),"stress")
    fail=[r for r in derived["scenarios"] if r["condition"]=="ordinary" and r["case"] not in POS]
    check(sum(r["mixed"] for r in fail)==60 and sum(
          r["mixed"] for r in fail if r["case"]=="partial")==58,"overextended intervals")
    for name in ("sim_loss_detail","transmission_detail"):
        for r in derived[name]:
            check(r["joint"]<min(r["diploid"],r["frequency"]),r)
    print(f"Rebuilt {len(derived)} summaries. All study checks passed.")


if __name__=="__main__":
    integrity()
    simulations()
    families()
    supplements()
    report()
