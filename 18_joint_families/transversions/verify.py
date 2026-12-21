"""Check the saved comparisons. Use --numerical to repeat the paired analysis."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import csv
from hashlib import sha256
from math import isfinite
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
EXT = HERE.parent/"extension/outputs"
WORKER = "inputs code checks maps panels trials matched".split()
SUMMARY = "outcomes confusion contrasts decisions".split()
ROUTES = ("full","parents","grand","half")
MODES = ("all","current","matched","first")


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows(name,folder=OUT):
    with (folder/(name+".tsv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def sources():
    files = {path:sha for sha,path in (line.split("  ",1) for line in
             (HERE/"checksums.sha256").read_text().splitlines())}
    check(files.keys()=={str(p.relative_to(HERE)) for p in OUT.glob("*.tsv")}==
          {f"outputs/{t}.tsv" for t in WORKER+SUMMARY},"Table inventory")
    for name,sha in files.items():
        check(digest(HERE/name)==sha,"Changed table "+name)
    for r in rows("code"):
        check(digest(HERE/r["file"])==r["sha256"],"Changed "+r["file"])
    inherited = rows("inputs",EXT)
    inputs = rows("inputs")
    check(inputs[:len(inherited)]==inherited,"Inherited sources")
    for r in inputs:
        key = r["input_id"]
        if key.startswith(("03_","06_","08_","18_")):
            p = HERE.parents[1]/key
            check(digest(p)==r["sha256"] and p.stat().st_size==int(r["size_bytes"]),"Changed "+key)
    tests = rows("checks")
    check(len({r["test"] for r in tests})==17 and all(r["passed"]=="1" and
          (r["max_error"]=="NA" or 0<=float(r["max_error"])<1e-6) for r in tests),"Controls")


def maps():
    panels = {(int(r["template"]),r["mode"]):r for r in rows("panels")}
    prior = {r["trio"]:r for r in rows("cache",EXT)}
    check(len(panels)==12,"Panel count")
    size = {k:int(v["sites"]) for k,v in panels.items()}
    for i,row,old in zip(range(4),rows("maps"),rows("templates",EXT),strict=True):
        check(row["template"]==old["template"]==str(i) and row["trio"]==old["trio"] and
              row["original_payload"]==old["payload"] and row["checked"]=="15","Template replay")
        base = prior[row["trio"]]
        first = panels[i,"first"]
        current = panels[i,"current"]
        check(size[i,"all"]==int(base["evaluation"]) and size[i,"current"]==int(base["tv"])
              and size[i,"first"]==int(first["shared_current"])+int(row["added"])
              and int(first["shared_current"])<=size[i,"current"] and
              all(x["sites"]==x["transversions"] for x in (first,current)),"Map overlap")
    needed = {(draw,rep) for draw in range(1024) for rep in range(1,9)}
    for r in rows("matched"):
        i,rep = int(r["draw"]),int(r["rep"])
        needed.remove((i,rep))
        check(int(r["template"])==i%4 and int(r["sites"])==size[i%4,"current"] and
              .05<=float(r["median_cm"])<=float(r["p95_cm"])<=float(r["largest_cm"]),
              "Matched map")
    check(not needed,"Missing random selections")
    return size


def order(rows):
    # Independently reconstruct the targeting choice at each exposed end.
    left = 1
    result = [left]
    for n in range(3,6):
        def priority(x):
            margin,calls = rows[x]
            return (margin if margin>2 else 0,calls,-x)
        selected = max((x for x in (left-1,left+n) if 0<=x<6),key=priority)
        left = min(left,selected)
        result.append(left)
    return result


def measurements(size):
    baseline = {(int(r["draw"]),int(r["n"]),int(r["left"]),r["mode"]):r for r in rows("trials",EXT)}
    candidates = defaultdict(dict)
    for r in rows("nominations",EXT):
        candidates[int(r["draw"])][int(r["person"])] = (float(r["margin"]),int(r["overlap"]))
    choices = {i:order(v) for i,v in candidates.items()}
    seen = {}
    results = defaultdict(Counter)
    for r in rows("trials"):
        i,n,left,mode,rep = int(r["draw"]),int(r["n"]),int(r["left"]),r["mode"],int(r["rep"])
        ref = baseline[i,n,left,"tv" if mode=="current" else "all"]
        check(choices[i][n-3]==left and mode in MODES and
              (1<=rep<=8 if mode=="matched" else rep==0) and
              all(r[k]==ref[k] for k in ("history","truth","template")),"Comparison identity")
        if mode in ("all","current"):
            check(max(abs(float(r[k])-float(ref[k])) for k in ROUTES)<1e-6,"Reference scores")
        key = i,n,mode,rep
        count = int(r["informative"])
        possible = size[i%4,"current" if mode=="matched" else mode]
        check(key not in seen and 0<count<=possible and (n<6 or count==possible),"Informative sites")
        seen[key] = count
        scores = {k:float(r[k]) for k in ROUTES}
        check(all(isfinite(x) for x in scores.values()),"Invalid score")
        peak = max(scores.values())
        truth = r["truth"]
        top = [k for k,v in scores.items() if peak-v<=.00001]
        kept = [k for k,v in scores.items() if peak-v<=2.]
        for group in ("overall",truth,"map_"+r["template"]):
            a = results[group,mode,n]
            w = .125 if mode=="matched" else 1.
            a["families"] += w
            a["correct"] += w*(top==[truth])
            a["resolved"] += w*(kept==[truth])
            a["unresolved"] += w*(len(kept)>1)
            a["excluded"] += w*(truth not in kept)
            a["false_single"] += w*(len(kept)==1 and truth not in kept)
    check(len(seen)==1024*4*11,"Fit inventory")
    check(all(seen[i,n,"current",0]==seen[i,n,"matched",j] for i in range(1024)
              for n in range(3,7) for j in range(1,9)),"Matched availability")
    return results


def summaries(results):
    balanced = {}
    for r in rows("outcomes"):
        name,m,n = r["group"],r["mode"],int(r["n"])
        if name=="ambiguous":
            check(int(r["families"])==631,"Ambiguous subset")
            continue
        actual = results[name,m,n]
        check(actual and all(float(r[k])==v for k,v in actual.items()),"Outcome counts")
        if name=="overall":
            group = [results[k,m,n] for k in ROUTES]
            rate = 100*mean(v["correct"]/v["families"] for v in group)
            check(abs(rate-float(r["balanced_pct"]))<1e-6,"Balanced accuracy")
            balanced[m,n] = rate
    check(len(balanced)==16,"Balanced curves")
    for r in rows("contrasts"):
        n,m,b = int(r["n"]),r["test"],r["base"]
        if r["metric"]=="balanced":
            change = balanced[m,n]-balanced[b,n]
        else:
            change = 100*(float(r["increased"])-float(r["decreased"]))/int(r["families"])
        check(abs(change-float(r["change_pp"]))<1e-6 and
              float(r["low_pp"])<=float(r["high_pp"]),"Paired difference")
    a,b,c = rows("decisions")
    check((a["passed"]=="1")==(-2<=float(a["low_pp"])<=float(a["high_pp"])<=2)
          and (b["passed"]=="1")==(float(b["change_pp"])>=2 and float(b["low_pp"])>0)
          and (c["passed"]=="1")==(float(c["change_pp"])<=2),"Registered decisions")


def replay(directory):
    subset = {16*h+h%16 for h in range(64)}
    for name in WORKER:
        original = rows(name)
        if name in ("matched","trials"):
            original = [r for r in original if int(r["draw"]) in subset]
        check(original==rows(name,directory),"Changed replay "+name)
    print("Repeated measurements match for 64 histories across all four maps.")


def numerical():
    import analyze
    import paired
    import controls
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        tests = controls.tests(paired.model.pilot.engine(folder))
        check([r["test"] for r in tests]+paired.tests()==[r["test"] for r in rows("checks")],"Numerical tests")
        analyze.derive(OUT,folder)
        for name in SUMMARY:
            check(digest(folder/(name+".tsv"))==digest(OUT/(name+".tsv")),"Derived "+name)
    print("Repeated all 17 numerical and selection tests and regenerated the four analysis tables.")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--numerical",action="store_true")
    parser.add_argument("--audit",type=Path)
    args = parser.parse_args()
    sources()
    summaries(measurements(maps()))
    print("Checked public sources, four template maps, 8,192 matched selections and 45,056 family fits.")
    if args.audit:
        replay(args.audit)
    if args.numerical:
        numerical()
