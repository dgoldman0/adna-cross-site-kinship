"""Audit the saved three-to-six-person comparison without accessing the genotypes."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
PREV = HERE.parent/"outputs"
PEOPLE = HERE.parents[1]/"08_joint_pedigrees/moedling/outputs"
WORKER = "cache checks chromosomes code control histories identity inputs nominations options roster scores screen templates trials".split()
DERIVED = "assessment balanced choice comparisons decisions observed sensitivity simulation".split()
MODES = ("all","tv")
ROUTES = ("full","grand","half","parents")


def check(ok,message):
    if not ok:
        raise ValueError(message)


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def rows(table,folder=OUT):
    with (folder/(table+".tsv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compare(directory,tables):
    for table in tables:
        name = table+".tsv"
        check(digest(directory/name)==digest(OUT/name),"Replay changed "+name)


def manifest():
    hashes = {name:sha for sha,name in (line.split("  ",1) for line in
              (HERE/"checksums.sha256").read_text().splitlines())}
    check(hashes.keys()=={f"outputs/{t}.tsv" for t in WORKER+DERIVED}==
          {str(p.relative_to(HERE)) for p in OUT.glob("*.tsv")},"Table inventory")
    for path,sha in hashes.items():
        check(digest(HERE/path)==sha,"Changed "+path)
    for directory in (OUT,PREV):
        for r in rows("code",directory):
            check(digest(directory.parent/r["file"])==r["sha256"],"Worker changed "+r["file"])
    inherited = rows("inputs",PREV)
    inputs = rows("inputs")
    check(inputs[:len(inherited)]==inherited and len(inputs)==22,"Public input crosswalk")
    for r in inputs:
        name = r["input_id"]
        if name.startswith(("03_","06_","08_","18_")):
            path = HERE.parents[1]/name
            check(digest(path)==r["sha256"] and path.stat().st_size==int(r["size_bytes"]),
                  "Changed dependency "+name)
    for name,count in (("checks",13),("control",5)):
        tests = rows(name)
        check(len({r["test"] for r in tests})==len(tests)==count and
              all(0<=float(r["max_error"])<1e-6 for r in tests),"Numerical record "+name)


def cohort_check():
    people = {p["person"]:p for p in rows("people",PEOPLE)}
    original = {p["path"].rsplit("-",1)[0]:p for p in rows("paths",PREV) if p["primary"]=="1"}
    edges = {tuple(sorted((p["a"],p["b"]))) for p in rows("source",PREV) if p["classification"]=="pc"}
    options = defaultdict(list)
    for p in rows("options"):
        ids = p["candidate"].split("-")
        trio = p["trio"]
        check(len(set(ids))==6 and trio in p["candidate"] and trio in original,"Candidate identities")
        check(all(tuple(sorted(x)) in edges for x in zip(ids,ids[1:])),"Missing parent-child edge")
        counts = [int(people[x]["markers"]) for x in ids]
        two = ids[0]!=trio.split("-")[0] and ids[-1]!=trio.split("-")[-1]
        check(int(p["minimum"])==min(counts)>=50000 and sum(counts)==int(p["total"]) and
              int(p["two_sided"])==two,"Candidate ranking inputs")
        options[trio].append(((not two,-min(counts),-sum(counts),p["candidate"]),p["selected"]))
    roster = {r["trio"]:r for r in rows("roster")}
    check(roster.keys()==original.keys() and len(roster)==53 and len(rows("options"))==346,"Roster")
    ready = {}
    for trio,r in roster.items():
        check(r["target"]==original[trio]["target"] and r["component"]==original[trio]["component"]
              and int(r["choices"])==len(options[trio]),"Target changed")
        if not options[trio]:
            check(r["path"]=="NA","Extension absent")
            continue
        ranked = sorted(options[trio])
        check([v for k,v in ranked]==["1"]+["0"]*(len(ranked)-1),"Selection")
        ids = r["path"].split("-")
        start = int(r["start"])
        check(start in (0,1) and ids[start:start+3] in (trio.split("-"),trio.split("-")[::-1])
              and ranked[0][0][-1] in (r["path"],"-".join(ids[::-1])),"Trio location")
        check(all(len({people[x][k] for x in ids})==6 for k in ("person","assay","specimen")),
              "Duplicate specimen")
        ready[trio] = r
    check(Counter(r["start"] for r in ready.values())=={"1":19,"0":12} and
          Counter(r["target"] for r in ready.values())=={"full":10,"second":14,"parents":7} and
          Counter(r["component"] for r in ready.values())=={"MGS016":27,"MGS100":4},"Cohort composition")
    expected = {(t,a,b) for t,r in ready.items() for a,b in combinations(r["path"].split("-"),2)}
    identity = rows("identity")
    check(len(identity)==len(expected)==465 and {(r["trio"],r["a"],r["b"]) for r in identity}==expected,
          "Identity coverage")
    for r in identity:
        check(r["status"]=="usable" and int(r["minimum"])>0 and int(r["min_reference_pairs"])>0
              and max(float(r[f"chr{i}"]) for i in range(1,23))>.65,"Identity screen")
    cache = {r["trio"]:r for r in rows("cache")}
    check(cache.keys()==ready.keys() and all(r["replay"]=="1" and int(r["screening"])>0
          and 0<int(r["tv"])<=int(r["evaluation"]) for r in cache.values()),"Map replay")
    release = sha256((digest(OUT/"inputs.tsv")+digest(OUT/"code.tsv")).encode()).hexdigest()
    both = sorted((r for r in ready.values() if r["start"]=="1"),key=lambda r:(int(r["minimum"]),r["path"]))
    for i,r in zip(range(4),rows("templates"),strict=True):
        source = both[i*(len(both)-1)//3]
        check(all(r[k]==source[k] for k in ("trio","path","minimum")) and r["release"]==release
              and int(r["template"])==i and cache[r["trio"]]["payload"]==r["payload"],"Map selection")
    return ready


def measurement_check(ready):
    histories = defaultdict(list)
    for h in rows("histories"):
        histories[int(h["n"])].append(h["name"])
    check({n:len(set(v)) for n,v in histories.items()}=={3:5,4:12,5:28,6:64},"History counts")
    def validate(r):
        draw = int(r["draw"])
        h = histories[6][draw//16]
        directions,full = h.split("_")
        truth = {"LR":"full" if "1" in full else "half","RL":"parents","LL":"grand","RR":"grand"}
        check(0<=draw<1024 and r["history"]==h and r["truth"]==truth[directions[1:3]]
              and int(r["template"])==draw%4 and int(r["seed"])==18262026+draw,"Draw labels")
    for key,source,table in [("trio","screen","scores"),("draw","nominations","trials")]:
        starts = ({t:int(r["start"]) for t,r in ready.items()} if key=="trio" else
                  {str(i):1 for i in range(1024)})
        candidates = {(t,x,x+2 if x<start else x-2) for t,start in starts.items()
                      for x in range(6) if not start<=x<start+3}
        for r in rows(source):
            if key=="draw":
                validate(r)
            candidates.remove((r[key],int(r["person"]),int(r["other"])))
            check(isfinite(float(r["margin"])) and int(r["overlap"])>=0,"Screen")
        check(not candidates,"Incomplete screen")
        cells = {(t,n,j,mode) for t,start in starts.items() for n in range(3,7)
                 for j in range(7-n) if j<=start and j+n>=start+3 for mode in MODES}
        if key=="trio":
            chrom = {(t,n,j,mode,h) for t,n,j,mode in cells for h in histories[n]}
            columns = {f"chr{i}" for i in range(1,23) if i not in (1,6,11,16,21)}
            for r in rows("chromosomes"):
                chrom.remove((r["trio"],int(r["n"]),int(r["left"]),r["mode"],r["model"]))
                check({k for k in r if k.startswith("chr")}==columns and
                      all(isfinite(float(r[k])) for k in columns),"Evaluation chromosomes")
            check(not chrom,"Chromosome coverage")
        for r in rows(table):
            if key=="draw":
                validate(r)
            cells.remove((r[key],int(r["n"]),int(r["left"]),r["mode"]))
            check(all(isfinite(float(r[k])) for k in ROUTES),"Nonfinite score")
        check(not cells,"Missing stage or alternative")


def outcomes():
    sims = rows("simulation")
    levels = {(r["initial"],r["mode"],r["rule"],int(r["n"])):r for r in sims if r["subset"]=="overall"}
    for mode,count,resolved,wrong,positive in [("all",350,[0,106,192,228],[0,5,6,4],[24,24,23,24]),
                                              ("tv",631,[0,112,185,242],[0,6,6,6],[19,22,24,24])]:
        for n in range(3,7):
            r = levels["ambiguous",mode,"targeted",n]
            check([int(r[k]) for k in ("families","resolved","false_single")]==
                  [count,resolved[n-3],wrong[n-3]],"Ambiguity outcomes")
            records = [v for v in rows("assessment") if v["mode"]==mode and v["rule"]=="targeted"
                       and int(v["n"])==n and v["truth"]!="parents"]
            check(len(records)==24 and sum(int(v["correct"]) for v in records)==positive[n-3],
                  "Mödling agreement")
            if n==6:
                check(all(v["top_stable"]=="17" for v in records) and r["different"]=="0","Final stage")
    for r in rows("balanced"):
        rates = [int(v["correct"])/int(v["families"]) for v in sims if v["subset"].startswith("truth_")
                 and v["initial"]=="all" and all(r[k]==v[k] for k in ("mode","rule","n"))]
        check(len(rates)==4 and abs(100*mean(rates)-float(r["accuracy_pct"]))<1e-6,"Balanced accuracy")
    for d in rows("decisions"):
        mode,n = d["mode"],int(d["n"])
        a = levels["ambiguous",mode,"targeted",n]
        b = levels["ambiguous",mode,"coverage",n] if d["test"]=="order" else levels["ambiguous",mode,"targeted",3]
        gain,excl = [100*(int(a[k])-int(b[k]))/int(a["families"]) for k in ("resolved","excluded")]
        enough = gain>=2 if d["test"]=="order" else (gain>=5 if mode=="all" else gain>0)
        check(abs(gain-float(d["resolution_change_pp"]))<1e-6 and abs(excl-float(d["exclusion_change_pp"]))<1e-6
              and (enough and excl<=2)==(d["passed"]=="1")== (n!=5),"Decision test")


def numerical():
    # Load the local report before pathmodel exposes the pilot's module of the same name.
    import report
    import pathmodel
    import cohort
    import controls
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        tests = controls.tests(pathmodel.pilot.engine(root))
        check([r["test"] for r in tests]==[r["test"] for r in rows("checks")],"Control inventory")
        people = {p["person"]:p for p in rows("people",PEOPLE)}
        selected,options = cohort.options(rows("paths",PREV),rows("source",PREV),people)
        for table,items in (("roster",selected),("options",options)):
            check([{k:str(v) for k,v in r.items()} for r in items]==rows(table),"Path enumeration "+table)
        report.derive(OUT,root/"derived")
        compare(root/"derived",DERIVED)
    print("Passed 13 numerical controls, full path enumeration and regeneration of all 8 summaries.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numerical",action="store_true")
    parser.add_argument("--replay",type=Path)
    args = parser.parse_args()
    manifest()
    measurement_check(cohort_check())
    outcomes()
    print("Verified 23 tables, 31 Mödling targets, 465 pair checks, 1,024 simulations and decision rules.")
    if args.replay:
        compare(args.replay,WORKER)
        print("All 15 worker tables match the measurement replay byte for byte.")
    if args.numerical:
        numerical()
