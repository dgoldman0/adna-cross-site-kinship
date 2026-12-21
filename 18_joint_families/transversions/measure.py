"""Replay the six-person study and compare transversion filters on the same families."""
from argparse import ArgumentParser
from multiprocessing import get_context
from pathlib import Path
import platform
from tempfile import TemporaryDirectory
from time import monotonic
import numpy as np

import paired
from paired import EXT,HERE,model,previous,require
import controls
import cohort
from sources import digest,fingerprint,read,write,observations

ROOT = HERE.parents[1]
VERSION = "5919275a7d2416c459ca5a596211c948f4ef32d4"
BASE = EXT/"outputs"


def saved(table):
    return read(BASE/(table+".tsv"))


def matches(a,b):
    return [{k:str(v) for k,v in r.items()} for r in a]==b


def inventory(args):
    rows = cohort.inventory(args)
    require(matches(rows,saved("inputs")),"Pilot or source digest")
    for directory in (EXT,EXT.parent):
        for row in read(directory/"outputs/code.tsv"):
            require(digest(directory/row["file"])==row["sha256"],"Changed "+row["file"])
    archived = {path:sha for sha,path in (line.split("  ",1) for line in
                (EXT/"checksums.sha256").read_text().splitlines())}
    files = [EXT/name for name in ("DESIGN.md","pathmodel.py","controls.py","cohort.py",
             "report.py","checksums.sha256")]+[EXT.parent/"births.py",EXT.parent/"outputs/code.tsv"]
    for name in ("inputs","code","trials","templates","roster","options","identity","nominations"):
        filename = "outputs/"+name+".tsv"
        require(digest(EXT/filename)==archived[filename],"Changed "+name)
        files.append(EXT/filename)
    return rows+[dict(input_id=str(p.relative_to(ROOT)),public_source_accession="Study 18 at "+VERSION,
                      size_bytes=p.stat().st_size,sha256=digest(p)) for p in files]


def prepare(args):
    ready,options,archive = cohort.reconstruct(args)
    require(matches(ready,saved("roster")) and matches(options,saved("options")),"Path selection")
    expected = saved("templates")
    checks = previous.groups(saved("identity"),"trio")
    maps,records,panels = [],[],[]
    for i,t in enumerate(cohort.templates([r for r in ready if r["choices"]])):
        ids = t["path"].split("-")
        data,pos,refs = observations(archive,ids)
        item = expected[i]
        require(item["trio"]==t["trio"] and item["path"]==t["path"] and
                item["payload"]==fingerprint(data),"Template identity")
        actual = [dict(trio=t["trio"],**r) for r in cohort.identity(archive,ids,pos,refs)]
        require(matches(actual,checks[t["trio"],]) and len(actual)==15 and
                all(q["status"]=="usable" for q in actual),"Template identity checks")
        union,selectors,detail = paired.combine(archive,ids,data,pos,refs)
        maps.append((data,union,selectors,paired.Matched(union,selectors),
                     list(paired.blocks(union,len(pos)))))
        records.append(dict(template=i,trio=t["trio"],reference=len(refs),checked=len(actual),
                            original_payload=item["payload"],**detail))
        for mode,idx in selectors.items():
            both = np.intersect1d(idx,selectors["current"],assume_unique=True)
            panels.append(dict(template=i,mode=mode,**paired.gap_stats(union,idx),
                               shared_current=len(both),all_six=int((union["calls"][idx]<2).all(axis=1).sum())))
    return maps,records,panels


def measure(draw):
    template = draw%4
    h = model.paths(6)[draw//16]
    old,data,selectors,matched,groups = MAPS[template]
    n_old = len(old["chrom"])
    calls = paired.simulate(h,data,n_old,draw,groups)
    original = model.simulate(h,old,np.random.default_rng(model.SEED+draw))
    require(np.array_equal(calls[:n_old],original),"Changed original simulation")
    windows = ORDERS[draw]
    labels = dict(draw=draw,template=template,history=h.name,truth=h.route(1))
    trials,layouts = [],[]
    def score(mode,rep,idx):
        for n,left in windows.items():
            observed = calls[:,left:left+n]
            values = model.kernel(n).fit(FN,data,observed,idx).sum(axis=1)
            routes = model.routes(values,1-left,n)
            scores = {k:round(float(routes[k]),8) for k in model.ROUTES}
            if mode in ("all","current"):
                ref = TRIALS[draw,n,left,"tv" if mode=="current" else "all"]
                require(all(str(v)==ref[k] for k,v in labels.items()) and
                        max(abs(scores[k]-float(ref[k])) for k in scores)<1e-6,"Archived scores")
            count = int(((observed[idx]<2).sum(axis=1)>=2).sum())
            trials.append(dict(**labels,mode=mode,rep=rep,n=n,left=left,informative=count,**scores))

    for mode,idx in selectors.items():
        score(mode,0,idx)
    for rep in range(1,paired.REPEATS+1):
        idx = matched.sample(draw,rep)
        layouts.append(dict(draw=draw,template=template,rep=rep,**paired.gap_stats(data,idx)))
        score("matched",rep,idx)
    return trials,layouts


def main(args):
    global FN,MAPS,ORDERS,TRIALS
    start = monotonic()
    def log(*items):
        print(round(monotonic()-start,2),"s",*items,flush=True)
    def save(name,table):
        write(args.out/(name+".tsv"),table)
    log(platform.python_version(),np.__version__,"workers",args.workers)
    args.out.mkdir(parents=True,exist_ok=False)
    save("inputs",inventory(args))
    save("code",(dict(file=p,sha256=digest(HERE/p)) for p in ("DESIGN.md","paired.py","measure.py")))
    require(Path(previous.__file__).resolve()==EXT/"report.py","Unexpected order function")
    ORDERS = {int(k):previous.order(rows,1,"targeted") for (k,),rows in
              previous.groups(saved("nominations"),"draw").items()}
    TRIALS = {(int(r["draw"]),int(r["n"]),int(r["left"]),r["mode"]):r for r in saved("trials")}
    with TemporaryDirectory(dir=args.out) as temp:
        FN = model.pilot.engine(Path(temp))
        control = controls.tests(FN)
        save("checks",[dict(test=r["test"],max_error=r["max_error"],passed=1) for r in control]+
             [dict(test=k,max_error="NA",passed=1) for k in paired.tests()])
        MAPS,records,panels = prepare(args)
        save("maps",records)
        save("panels",panels)
        log("verified maps and controls",[(r["mode"],r["sites"]) for r in panels])
        for n in range(3,7):
            model.kernel(n).prepare()
        draws = [16*h+h%16 for h in range(64)] if args.audit else range(1024)
        trials,matched = [],[]
        with get_context("fork").Pool(args.workers) as pool:
            for j,(scores,layouts) in enumerate(pool.imap(measure,draws),1):
                trials.extend(scores)
                matched.extend(layouts)
                if j==16 or j%64==0:
                    log(j,"of",len(draws),"families")
        save("trials",trials)
        save("matched",matched)
        log("finished",len(trials),"fits",len(matched),"matched layouts")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    for key in ("archive","recovery","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    parser.add_argument("--workers",type=int,choices=range(1,17),default=12)
    parser.add_argument("--audit",action="store_true",help="Replay a fixed draw from each history")
    main(parser.parse_args())
