"""Offline audit of the recorded-family transversion comparison."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import csv
from hashlib import sha256
from itertools import combinations
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PILOT = HERE.parents[1]
OUT = HERE/"outputs"
EXT = PILOT/"extension/outputs"
WORKER = "inputs code checks roster panels scores chromosomes".split()
TABLES = WORKER+["assessment","summary"]
MODES = ("all","current","first")
ROUTES = ("parents","full","half","grand")
CHROM = [f"chr{c}" for c in range(1,23) if c not in (1,6,11,16,21)]


def check(condition,text):
    if not condition:
        raise ValueError(text)


def rows(table,directory=OUT):
    with (directory/(table+".tsv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def compare(directory,names):
    for name in names:
        path = name+".tsv"
        check(digest(directory/path)==digest(OUT/path),"Changed replay "+path)


def inventory():
    hashes = {p:s for s,p in (r.split("  ",1) for r in (HERE/"checksums.sha256").read_text().splitlines())}
    check(hashes.keys()=={str(p.relative_to(HERE)) for p in OUT.glob("*.tsv")}==
          {"outputs/"+t+".tsv" for t in TABLES},"Table inventory")
    for p,sha in hashes.items():
        check(digest(HERE/p)==sha,"Changed "+p)
    for r in rows("code"):
        check(digest(HERE/r["file"])==r["sha256"],"Changed "+r["file"])
    parent = rows("inputs",HERE.parent/"outputs")
    inputs = rows("inputs")
    check(inputs[:len(parent)]==parent and len({r["input_id"] for r in inputs})==len(inputs),
          "Original sources")
    for r in inputs:
        name = r["input_id"]
        if name.startswith(("03_","06_","08_","18_")):
            p = PILOT.parent/name
            check(p.stat().st_size==int(r["size_bytes"]) and digest(p)==r["sha256"],"Input "+name)
    tests = rows("checks")
    check(len(tests)==17 and all(r["max_error"]=="NA" or 0<=float(r["max_error"])<1e-6
          for r in tests),"Controls")


def cohort_check():
    original = {r["path"].rsplit("-",1)[0]:r for r in rows("paths",PILOT/"outputs") if r["primary"]=="1"}
    extended = {r["trio"]:r for r in rows("roster",EXT)}
    selected = {(r["case"],int(r["n"])):int(r["left"]) for r in rows("assessment",EXT)
                if r["rule"]=="targeted" and r["mode"]=="all"}
    payload,identity = {},defaultdict(set)
    for path,field in ((PILOT/"outputs","path"),(EXT,"trio")):
        payload.update({r[field]:r["payload"] for r in rows("cache",path)})
        for r in rows("identity",path):
            if r["status"]=="usable" and int(r["minimum"])>0 and max(float(r[f"chr{i}"]) for i in range(1,23))>.65:
                identity[r[field]].add((r["a"],r["b"]))
    roster = {r["trio"]:r for r in rows("roster")}
    check(original.keys()==extended.keys()==roster.keys() and len(roster)==53,"Targets")
    used = set()
    for key,r in roster.items():
        maximum = 4 if extended[key]["path"]=="NA" else 6
        expected = original[key] if maximum==4 else extended[key]
        check(int(r["maximum"])==maximum and all(r[k]==expected[k] for k in ("target","component","path")),
              "Target or path")
        ids = r["path"].split("-")
        start = [selected[key,n] if maximum==6 else 0 for n in range(3,maximum+1)]
        check(list(map(int,r["starts"].split(",")))==start,"Fixed order")
        target = tuple(sorted(key.split("-")[::2]))
        check(target not in used and len(set(ids))==maximum,"Repeated identity")
        used.add(target)
        label = r["path"] if maximum==4 else key
        check(payload[label]==r["original_payload"] and identity[label]==set(combinations(ids,2))
              and len(identity[label])==int(r["pairs"]),"Map or pair checks")
    check(sum(int(r["pairs"]) for r in roster.values())==597 and
          Counter((r["maximum"],r["target"]) for r in roster.values())==
          {("6","full"):10,("6","second"):14,("6","parents"):7,
           ("4","full"):8,("4","second"):9,("4","parents"):5},"Cohorts")
    return roster


def audit(roster):
    panels = {(r["trio"],r["mode"]):r for r in rows("panels")}
    check(len(panels)==159,"Marker sets")
    for key,r in roster.items():
        full,old,first = (panels[key,m] for m in MODES)
        check(full["transversions"]==old["sites"]==old["transversions"]
              and first["sites"]==first["transversions"] and int(first["sites"])==
              int(r["added"])+int(first["shared_current"]) and int(first["shared_current"])<=int(old["sites"]),
              "Transversion counts")
    expected = {(k,n,m) for k,r in roster.items() for n in range(3,int(r["maximum"])+1) for m in MODES}
    def cell(r):
        return r["trio"],int(r["n"]),r["mode"]
    history = defaultdict(set)
    for r in rows("histories",EXT):
        history[int(r["n"])].add(r["name"])
    seen = defaultdict(set)
    for r in rows("chromosomes"):
        k,n,m = cell(r)
        check({c for c in r if c.startswith("chr")}==set(CHROM) and all(isfinite(float(r[c])) for c in CHROM),
              "Evaluation partition")
        check(r["model"] not in seen[k,n,m],"Repeated history")
        seen[k,n,m].add(r["model"])
    check(seen.keys()==expected and all(v==history[k[1]] for k,v in seen.items()),"History coverage")
    assessed = {cell(r):r for r in rows("assessment")}
    check(assessed.keys()==expected,"Assessments")
    for r in rows("scores"):
        k,n,m = cell(r)
        expected.remove((k,n,m))
        t = assessed[k,n,m]
        check(int(r["left"])==int(roster[k]["starts"].split(",")[n-3]) and
              0<int(r["informative"])<=int(panels[k,m]["sites"]),"View")
        check((m=="first" and r["max_error"]=="NA") or
              (m!="first" and float(r["max_error"])<1e-6),"Archived scores")
        s = {x:float(r[x]) for x in ROUTES}
        top = max(s.values())
        kept = sorted(x for x in s if top-s[x]<=2)
        s["second"] = max(s.pop("grand"),s.pop("half"))
        check(t["routes"]==",".join(kept) and t["top"]==",".join(sorted(x for x in s if top-s[x]<=.00001))
              and t["retained"]==",".join(sorted(x for x in s if top-s[x]<=2)),"Degree or route")
        check((t["correct"]=="1")==(t["top"]==roster[k]["target"]) and
              (t["resolved"]=="1")==(t["retained"]==roster[k]["target"]),"Agreement")
    check(not expected,"Missing fit")
    result = {(int(r["maximum"]),r["group"],int(r["n"]),r["mode"]):r for r in rows("summary") if r["subset"]=="all"}
    for (size,kind,n,m),row in result.items():
        data = [t for t in assessed.values() if int(t["maximum"])==size and t["group"]==kind and
                int(t["n"])==n and t["mode"]==m]
        check(len(data)==int(row["targets"]) and all(sum(int(t[k]) for t in data)==int(row[k])
              for k in ("correct","resolved","excluded","false_single","gained","lost","changed_routes")),
              "Outcome summary")
    for size,kind,old,first in [(6,"positive",[19,22,24,24],[22,24,24,24]),
                                (6,"background",[7,7,6,7],[7,7,6,6]),
                                (4,"positive",[17,17],[17,17]),(4,"background",[5,5],[5,5])]:
        for mode,values in (("current",old),("first",first)):
            check([int(result[size,kind,n,mode]["correct"]) for n in range(3,size+1)]==values,"First choices")
    check(all(assessed["MGS080-MGS060-MGS055",4,m]["models"]=="LLR_1" for m in MODES),
          "Grandmother control")
    check(all(assessed[k,6,"first"]["routes"]==assessed[k,6,"all"]["routes"]
              for k,r in roster.items() if r["maximum"]=="6"),"Six-person alternatives")
    check(assessed["MGS413-MGS289-MGS323",6,"first"]["top_stable"]=="17"
          and assessed["MGS039-MGS053-MGS253",3,"first"]["false_single"]=="1","Discordances")


def numerical():
    import score
    import summarize
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        checks = score.controls.tests(score.model.pilot.engine(folder))
        check([r["test"] for r in checks]+score.paired.tests()==[r["test"] for r in rows("checks")],
              "Numerical control inventory")
        specs = {r["trio"]:r for r in score.cases()}
        baseline = score.references()
        for r in rows("scores"):
            if r["mode"]=="first":
                continue
            meta = specs[r["trio"]]
            key = meta["trio"] if meta["maximum"]==6 else meta["path"]
            old = baseline[key,int(r["n"]),int(r["left"]),"tv" if r["mode"]=="current" else "all"]
            check(max(abs(old[k]-float(r[k])) for k in ROUTES)<1e-6,"Reference projection")
        summarize.derive(OUT,folder)
        compare(folder,["assessment","summary"])
    print("Repeated 17 controls, verified 336 archived fits and regenerated summaries with chromosome omissions.")


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--numerical",action="store_true")
    p.add_argument("--replay",type=Path)
    args = p.parse_args()
    inventory()
    audit(cohort_check())
    print("Verified 53 target pairs, 597 pair audits and all 504 fits.")
    if args.replay:
        compare(args.replay,WORKER)
        print("All seven worker tables reproduced byte for byte.")
    if args.numerical:
        numerical()
