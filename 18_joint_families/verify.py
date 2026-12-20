"""Read-only audit of the public four-person study. Optional numerical replay."""
import argparse
from collections import Counter,defaultdict
import csv
from hashlib import sha256
from itertools import combinations,product
import math
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
ALT = HERE/"alternatives/outputs"
WORKER = "cache calendar checks code coverage histories identity inputs paths scores source template trials".split()


def check(condition,message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows(table,out=OUT):
    with (out/(table+".tsv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def manifest():
    expected = {path:sha for sha,path in (line.split("  ",1) for line in
                (HERE/"checksums.sha256").read_text().splitlines())}
    files = {str(p.relative_to(HERE)) for folder in (OUT,ALT) for p in folder.glob("*.tsv")}
    check(set(expected)==files,"Unexpected study table inventory")
    for name,sha in expected.items():
        check(digest(HERE/name)==sha,"Changed "+name)
    for r in rows("code"):
        check(digest(HERE/r["file"])==r["sha256"],"Worker inputs changed")
    archive = {r["input_id"]:r["sha256"] for r in
               rows("inputs",HERE.parent/"08_joint_pedigrees/moedling/outputs")}
    for folder in (OUT,ALT):
        for r in rows("inputs",folder):
            key = r["input_id"]
            if key in archive:
                check(archive[key]==r["sha256"],"Previous source "+key)
            if key not in archive or key.startswith(("03_","06_","08_")):
                check(digest(HERE.parent/key)==r["sha256"],"Dependency "+key)
    release = sha256((digest(OUT/"inputs.tsv")+digest(OUT/"code.tsv")).encode()).hexdigest()
    check(rows("template")[0]["release"]==release,"Input release")
    check(len(rows("checks"))==13 and all(float(t["max_error"])<1e-6 and t["status"]=="pass"
          for t in rows("checks")),"Worker controls")


def source_check():
    source = {(r["a"],r["b"]):r for r in rows("source")}
    edges = defaultdict(set)
    for (a,b),r in source.items():
        if r["classification"]=="pc":
            check(r["kin"]=="pc" and r["breadr"]=="First_Degree" and float(r["margin"])>3
                  and any(t in r["aadr"] for t in ("father","mother")),"Arm evidence")
            edges[a].add(b)
            edges[b].add(a)
    all_paths = {"-".join((a,b,c,d)) for b in edges for a in edges[b] for c in edges[b]
                 for d in edges[c] if len({a,b,c,d})==4}
    inventory = rows("paths")
    check(len(inventory)==228 and {r["path"] for r in inventory}==all_paths,"Path enumeration")
    people = {r["person"]:r for r in rows("people",HERE.parent/"08_joint_pedigrees/moedling/outputs")}
    taken,groups,chosen = set(),set(),{}
    for r in sorted(inventory,key=lambda t:(-int(t["fewest"]),t["path"])):
        ids = r["path"].split("-")
        check(min(int(people[x]["markers"]) for x in ids)==int(r["fewest"])>=50000,"Eligibility")
        check(len({people[x]["assay"] for x in ids})==len({people[x]["specimen"] for x in ids})==4,
              "Aliased specimens")
        ac = tuple(sorted((ids[0],ids[2])))
        src = source[ac]
        label = src["classification"]
        check(r["target"]==label,"Assessment crosswalk")
        if label in ("parents","second","full"):
            kin,breadr = {"parents":("un","Unrelated"),"second":("sec","Second_Degree"),
                          "full":("sib","First_Degree")}[label]
            check((src["kin"],src["breadr"])==(kin,breadr),"Source classifications")
            if label=="parents":
                check(src["aadr"]=="none","Recorded contact among controls")
            else:
                check(float(src["margin"])>3 and src["aadr"].startswith("1.0d" if label=="full" else "2.0d"),
                      "Positive target")
            pick = ac not in taken
            check((r["primary"]=="1")==pick and (r["first"]=="1")==
                  (pick and r["component"] not in groups),"Predeclared ordering")
            if pick:
                chosen[r["path"]]=label
                taken.add(ac)
                groups.add(r["component"])
        else:
            check(r["primary"]=="0","Unverified comparison")
    check(Counter(chosen.values())=={"full":18,"second":23,"parents":12} and len(groups)==8,"Primary groups")
    template, = rows("template")
    check(template["path"]==next(iter(chosen)) and template["per_history"]=="64","Simulation selection")
    return chosen


def evidence(folder,eligible):
    seen,held = defaultdict(set),set()
    for r in rows("identity",folder):
        path = r["path"]
        seen[path].add((r["a"],r["b"]))
        usable = int(r["minimum"])>0 and max(float(r[f"chr{i}"]) for i in range(1,23))>.65
        check(usable==(r["status"]=="usable") and int(r["min_reference_pairs"])>0,"Identity policy")
        if not usable:
            held.add(path)
    check(set(seen)==eligible and all(pairs==set(combinations(path.split("-"),2))
          for path,pairs in seen.items()),"Six-pair checks")
    check({r["path"] for r in rows("cache",folder)}==eligible-held,"Cache identities")
    return held


def real(chosen):
    check(not evidence(OUT,set(chosen)),"Primary hold")
    histories = [r["history"] for r in rows("histories")]
    check(len(set(histories))==12,"Pedigree count")
    keys = set(product(chosen,("all","tv"),("pair","trio","four")))
    scores = rows("scores")
    check({(r["path"],r["mode"],r["view"],r["history"]) for r in scores}==
          {k+(h,) for k in keys for h in histories} and len(scores)==12*len(keys),"Fit coverage")
    coverage = rows("coverage")
    check({(r["path"],r["mode"],r["view"]) for r in coverage}==keys and
          all(r["exact"]=="1" and 0<int(r["informative"])<=int(r["sites"]) for r in coverage),
          "Ordered replay and observation counts")
    check(all(math.isfinite(float(r[f"chr{i}"])) for r in scores for i in range(1,23)),"Score finiteness")
    checks = rows("assessment")
    for mode,expected in [("all",(41,41,40)),("tv",(36,36,41))]:
        for view,want in zip(("pair","trio","four"),expected,strict=True):
            data = [r for r in checks if r["mode"]==mode and r["view"]==view]
            check(len(data)==53 and sum(r["winner"]==chosen[r["path"]] for r in data)==want+12,
                  "Agreement count")
            check(all(r["winner"]=="parents" for r in data if r["target"]=="parents"),"Background")
            check(all(r["correct"]=="1" for r in data if r["first"]=="1"),"Component diagnostic")
    control = [r for r in checks if r["control"]=="1" and r["view"]=="four"]
    check(len(control)==2 and all(r["best_model"]=="LLR_full" for r in control),"Grandmother control")
    problems = [r for r in checks if r["view"]=="four" and r["wrong"]=="1"]
    check(len(problems)==1 and problems[0]["stable"]=="22" and problems[0]["excluded"]=="1",
          "Conflicting marker sets")
    return histories


def sensitivity(chosen,histories):
    index = {p.rsplit("-",1)[0]:p for p in chosen}
    cases = {r["path"] for r in rows("paths") if r["path"].rsplit("-",1)[0] in index}
    held = evidence(ALT,cases)
    check(len(cases)==91 and held=={"MGS471-MGS037-MGS036-MGS141"},"Alternative coverage")
    fingerprints,triples = defaultdict(set),defaultdict(set)
    for r in rows("cache",ALT):
        check(index[r["path"].rsplit("-",1)[0]]==r["original"],"Trio ID")
        fingerprints[r["original"]].add(r["trio"])
    for r in rows("scores",ALT):
        check(r["exact"]=="1","Alternative replay")
        if r["view"]=="trio":
            triples[r["original"],r["mode"]].add(tuple(r[k] for k in histories))
    check(len(fingerprints)==53 and len(triples)==106 and
          all(len(v)==1 for v in [*fingerprints.values(),*triples.values()]),"Varying trio input")
    for mode,expected in [("all",2),("tv",3)]:
        s = [r for r in rows("sensitivity",ALT) if r["mode"]==mode and int(r["n"])>1]
        check(len(s)==25 and sum(int(r["different"]) for r in s)==expected,"Alternate D result")


def simulated(histories):
    data = rows("trials")
    check(len(data)==7680 and len({(r["draw"],r["mode"],r["view"]) for r in data})==7680,"Trial inventory")
    for r in data:
        i = int(r["draw"])
        check(0<=i<768 and histories[i//64]==r["history"] and int(r["seed"])==18052026+i,
              "Simulation labels")
    results = defaultdict(list)
    for r in rows("calendar"):
        results[r["lags"],r["view"]].append(r)
    check(len(results)==6,"Calendar experiments")
    for k,values in results.items():
        check(len(values)==768 and len({r["draw"] for r in values})==768,"Birth-year trials")
        check(all(int(r["early"])<=int(r["estimate"])<=int(r["late"]) for r in values),"Interval order")
    check({(r["test"],r["condition"]) for r in rows("decisions") if r["passed"]=="0"}==
          {("route_accuracy","all"),("documented_correct","all"),("documented_wrong","all")},"Decision gates")


def numerical():
    import numpy as np
    import births,checks,model,report
    with TemporaryDirectory() as name:
        temp = Path(name)
        checks.tests(model.engine(temp),temp)
        report.derive(OUT,temp/"primary")
        report.alternatives(OUT,temp/"alternative")
        for src,target in ((temp/"primary",OUT),(temp/"alternative",ALT)):
            for path in src.glob("*.tsv"):
                check(path.read_bytes()==(target/path.name).read_bytes(),"Changed report "+path.name)
        scores = {(r["draw"],r["view"]):np.array([float(r[h.name]) for h in model.MODELS])
                  for r in rows("trials") if r["mode"]=="all"}
        for r in rows("calendar"):
            seed = int(r["seed"])
            lo,hi = map(int,r["lags"].split("-"))
            h = model.MODELS[int(r["draw"])//64]
            b,c,d = births.generate(h,np.random.default_rng([seed,lo,hi]),lo,hi)
            check((b,c,d)==tuple(int(r[k]) for k in "bcd"),"Simulated family dates")
            result = births.predict(c,d,scores.get((r["draw"],r["view"]),np.zeros(12)))
            check(all(str(v)==r[k] for k,v in result.items()),"Calendar replay")
    print("Verified the reference calculations, estimates for 4,608 calendar fits and all summary tables.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numerical",action="store_true")
    parser.add_argument("--replay",type=Path,help="fresh primary worker output")
    args = parser.parse_args()
    manifest()
    primary = source_check()
    names = real(primary)
    sensitivity(primary,names)
    simulated(names)
    print("Verified source locks, 53 targets, 768 simulated families, 91 alternatives and decision checks.")
    if args.numerical:
        numerical()
    if args.replay:
        for table in WORKER:
            check(digest(args.replay/(table+".tsv"))==digest(OUT/(table+".tsv")),"Replay "+table)
        print("All 13 original worker tables reproduced exactly.")
