"""Paired, deterministic measurement of the recorded Study 18 targets."""
from argparse import ArgumentParser
from collections import defaultdict
from multiprocessing import get_context
from pathlib import Path
import platform
import sys
from tempfile import TemporaryDirectory
from time import monotonic
import numpy as np

HERE = Path(__file__).resolve().parent
CAL = HERE.parent
PILOT = CAL.parent
sys.path.insert(0,str(CAL))
import measure as calibration
import paired
from paired import model,previous,require,sources,EXT
import cohort
import controls
from sources import read,write,digest

VERSION = "10321742ae1debfd032604915e16ef0cdb4d449b"
COLUMNS = tuple(f"chr{c}" for c in range(1,23) if c not in model.SCREEN)


def old(folder,name):
    return read(folder/"outputs"/(name+".tsv"))


def inventory(args):
    inputs = calibration.inventory(args)
    require(calibration.matches(inputs,old(CAL,"inputs")),"Changed calibration dependencies")
    files = [CAL/"outputs/inputs.tsv",CAL/"outputs/code.tsv",PILOT/"checksums.sha256"]
    for r in old(CAL,"code"):
        f = CAL/r["file"]
        require(digest(f)==r["sha256"],"Calibration source "+r["file"])
        files.append(f)
    for directory,names in [(PILOT,("identity","cache","histories")),
                            (EXT,("cache","screen","chromosomes","assessment"))]:
        hashes = {path:sha for sha,path in (s.split("  ",1) for s in
                  (directory/"checksums.sha256").read_text().splitlines())}
        for name in names:
            file = "outputs/"+name+".tsv"
            require(digest(directory/file)==hashes[file],"Changed prior "+name)
            files.append(directory/file)
    for p in files:
        inputs.append(dict(input_id=str(p.relative_to(PILOT.parent)),public_source_accession="Study 18 at "+VERSION,
                           size_bytes=p.stat().st_size,sha256=digest(p)))
    return inputs


def cases():
    records = {r["path"].rsplit("-",1)[0]:r for r in old(PILOT,"paths") if r["primary"]=="1"}
    screens = previous.groups(old(EXT,"screen"),"trio")
    choices = {(r["case"],int(r["n"])):int(r["left"]) for r in old(EXT,"assessment")
               if r["mode"]=="all" and r["rule"]=="targeted"}
    rows = []
    for r in old(EXT,"roster"):
        key = r["trio"]
        prior = records[key]
        require(all(r[k]==prior[k] for k in ("component","target")),"Target changed")
        if r["path"]=="NA":
            path = prior["path"]
            order = {3:0,4:0}
        else:
            path = r["path"]
            order = previous.order(screens[key,],int(r["start"]),"targeted")
            require(all(choices[key,n]==left for n,left in order.items()),"Order changed")
        ids = path.split("-")
        require(ids[order[3]:order[3]+3] in (key.split("-"),key.split("-")[::-1]),"Target orientation")
        rows.append(dict(trio=key,path=path,component=r["component"],target=r["target"],
                         maximum=len(ids),starts=",".join(map(str,order.values()))))
    require(len(rows)==len(records)==53,"Target inventory")
    return rows


def rebuild(args,roster):
    labels,people,source,paths = sources.select(args)
    selected,options = cohort.options(paths,source,people)
    for name,items,directory in [("source",source,PILOT),("paths",paths,PILOT),
                                 ("roster",selected,EXT),("options",options,EXT)]:
        require(calibration.matches(items,old(directory,name)),"Selection mismatch "+name)
    for row in roster:
        ids = row["path"].split("-")
        for k in ("person","specimen","assay"):
            require(len({people[x][k] for x in ids})==len(ids),"Duplicated "+k)
    return sources.decode(args,labels,people,[r["path"] for r in roster])


def references():
    # Project both archived fits onto the same 17 evaluation chromosomes.
    # The quartet worker retained twelve rows even with the fourth person masked.
    saved = defaultdict(dict)
    roles = {r["history"]:r["route"] for r in old(PILOT,"histories")}
    for r in old(PILOT,"scores"):
        if r["view"]=="pair":
            continue
        key = r["path"],{"trio":3,"four":4}[r["view"]],0,r["mode"]
        route = roles[r["history"]]
        value = sum(float(r[c]) for c in COLUMNS)
        saved[key][route] = max(value,saved[key].get(route,-np.inf))
    info = {r["trio"]:int(r["start"]) for r in old(EXT,"roster") if r["path"]!="NA"}
    names = {h.name:h for n in range(3,7) for h in model.paths(n)}
    for r in old(EXT,"chromosomes"):
        left = int(r["left"])
        key = r["trio"],int(r["n"]),left,r["mode"]
        route = names[r["model"]].route(info[r["trio"]]-left)
        value = sum(float(r[c]) for c in COLUMNS)
        saved[key][route] = max(value,saved[key].get(route,-np.inf))
    return dict(saved)


def path_fit(record):
    ids = record["path"].split("-")
    maximum,key = record["maximum"],record["trio"]
    starts = list(map(int,record["starts"].split(",")))
    label = key if maximum==6 else record["path"]
    original,pos,refs = sources.observations(ARCHIVE,ids)
    payload = sources.fingerprint(original)
    require(CACHE[label]==payload,"Changed original map "+key)
    if maximum==6:
        audit = [dict(trio=key,**r) for r in cohort.identity(ARCHIVE,ids,pos,refs)]
    else:
        audit = [dict(path=label,**r) for r in sources.identity(ARCHIVE,ids,pos,refs)]
    require(calibration.matches(audit,AUDITS[label,]) and all(r["status"]=="usable" for r in audit),
            "Identity check "+key)
    data,selectors,details = paired.combine(ARCHIVE,ids,original,pos,refs)
    panels,checks,contributions = [],[],[]
    current = selectors["current"]
    for mode,idx in selectors.items():
        panels.append(dict(trio=key,mode=mode,**paired.gap_stats(data,idx),
            shared_current=len(np.intersect1d(idx,current,assume_unique=True))))
        for n,left in enumerate(starts,3):
            calls = data["calls"][:,left:left+n]
            fit = model.kernel(n).fit(FN,data,calls,idx)
            require(not fit[:,np.array(model.SCREEN)-1].any(),"Leaked screening positions")
            routes = model.routes(fit.sum(axis=1),starts[0]-left,n)
            error = "NA"
            if mode!="first":
                baseline = BASELINE[label,n,left,"tv" if mode=="current" else "all"]
                error = max(abs(float(routes[t])-baseline[t]) for t in model.ROUTES)
                require(error<1e-6,"Old score mismatch "+key)
            cell = dict(trio=key,mode=mode,n=n,left=left)
            checks.append(dict(**cell,informative=int(((calls[idx]<2).sum(axis=1)>=2).sum()),
                               max_error=error,**{t:round(float(routes[t]),8) for t in model.ROUTES}))
            for h,row in zip(model.paths(n),fit,strict=True):
                contributions.append(dict(**cell,model=h.name,
                    **{c:round(float(row[int(c[3:])-1]),10) for c in COLUMNS}))
    return dict(roster=[dict(**record,pairs=len(audit),reference=len(refs),original_payload=payload,**details)],
                panels=panels,scores=checks,chromosomes=contributions)


def main(args):
    global ARCHIVE,FN,BASELINE,CACHE,AUDITS
    begin = monotonic()
    def log(*message):
        print(round(monotonic()-begin,2),"s",*message,flush=True)
    def save(name,items):
        write(args.out/(name+".tsv"),items)
    args.out.mkdir(parents=True,exist_ok=False)
    log(platform.python_version(),np.__version__,"workers",args.workers)
    save("inputs",inventory(args))
    save("code",(dict(file=f,sha256=digest(HERE/f)) for f in ("DESIGN.md","score.py")))
    roster = cases()
    ARCHIVE = rebuild(args,roster)
    BASELINE = references()
    CACHE,AUDITS = {},{}
    for directory,field in ((PILOT,"path"),(EXT,"trio")):
        CACHE.update({r[field]:r["payload"] for r in old(directory,"cache")})
        AUDITS.update(previous.groups(old(directory,"identity"),field))
    log("reconstructed",len(roster),"targets")
    with TemporaryDirectory(dir=args.out) as tmp:
        FN = model.pilot.engine(Path(tmp))
        tests = controls.tests(FN)
        save("checks",tests+[dict(test=t,max_error="NA") for t in paired.tests()])
        for n in range(3,7):
            model.kernel(n).prepare()
        data = defaultdict(list)
        with get_context("fork").Pool(args.workers) as pool:
            for i,result in enumerate(pool.imap(path_fit,roster),1):
                for k,v in result.items():
                    data[k].extend(v)
                if i%16==0:
                    log(i,"paths")
        for name,items in data.items():
            save(name,items)
        log("finished",len(data["scores"]),"fits")


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    for key in ("archive","recovery","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--workers",type=int,default=8,choices=range(1,17))
    main(p.parse_args())
