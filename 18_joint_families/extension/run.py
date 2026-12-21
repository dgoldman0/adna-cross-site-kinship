"""Measure every eligible nested subpath. Keep simulated and real answers separate."""
from argparse import ArgumentParser
from collections import defaultdict
from multiprocessing import get_context
from pathlib import Path
import platform
from tempfile import TemporaryDirectory
from time import monotonic
from hashlib import sha256

import numpy as np
import pathmodel as m
import controls
import cohort
from sources import read,write,digest,require,observations,CONTROL


def screen(data,calls,start):
    keep = np.isin(data["chrom"],m.SCREEN)
    choices = []
    for x in [i for i in range(6) if not start<=i<start+3]:
        y = x+2 if x<start else x-2
        view = calls[:,[x,(x+y)//2,y]].copy()
        view[:,1]=2
        count = int(((view[keep,0]<2)&(view[keep,2]<2)).sum())
        scores = m.routes(m.kernel(3).fit(FN,data,view,keep).sum(axis=1),0,3)
        margin = scores["full"]-max(value for key,value in scores.items() if key!="full")
        choices.append(dict(person=x,other=y,overlap=count,margin=round(margin,8)))
    return choices


def subpaths(start):
    for n in range(3,7):
        for left in range(max(0,start+3-n),min(6-n,start)+1):
            yield n,left


def evaluate(data,calls,start,real):
    evidence = screen(data,calls,start)
    keep = ~np.isin(data["chrom"],m.SCREEN)
    scores,chrom = [],[]
    for n,left in subpaths(start):
        for mode,mask in (("all",keep),("tv",keep&data["tv"])):
            marker_calls = calls[:,left:left+n]
            fit = m.kernel(n).fit(FN,data,marker_calls,mask)
            values = fit.sum(axis=1)
            groups = m.routes(values,start-left,n)
            label = dict(mode=mode,n=n,left=left)
            scores.append(dict(**label,**{key:round(groups[key],8) for key in m.ROUTES}))
            if real:
                for h,row in zip(m.paths(n),fit,strict=True):
                    chrom.append(dict(**label,model=h.name,**{f"chr{i}":round(v,10)
                                      for i,v in enumerate(row,1) if i not in m.SCREEN}))
    return evidence,scores,chrom


def real(meta):
    ids = meta["path"].split("-")
    data,pos,refs = observations(ARCHIVE,ids)
    tests = cohort.identity(ARCHIVE,ids,pos,refs)
    label = dict(trio=meta["trio"])
    records = dict(identity=[dict(**label,**r) for r in tests])
    if any(r["status"]!="usable" for r in tests):
        return records
    key = cohort.key(RELEASE,ids,ARCHIVE,refs)
    file = CACHE/(meta["trio"]+".npz")
    sig,reloaded = cohort.cached(file,key,data)
    result = evaluate(data,data["calls"],meta["start"],True)
    require(result==evaluate(reloaded,reloaded["calls"],meta["start"],True),"Cache scores differ")
    for name,rows in zip(("screen","scores","chromosomes"),result,strict=True):
        records[name]=[dict(**label,**r) for r in rows]
    keep = ~np.isin(data["chrom"],m.SCREEN)
    records["cache"] = [dict(**label,key=key,payload=sig,bytes=file.stat().st_size,
                              screening=int((~keep).sum()),evaluation=int(keep.sum()),
                              tv=int((keep&data["tv"]).sum()),all_six=int(((data["calls"][keep]<2).sum(axis=1)==6).sum()),
                              reference=len(refs),replay=1)]
    return records


def simulate(i):
    h = m.paths(6)[i//16]
    data = MAPS[i%4]
    seed = m.SEED+i
    calls = m.simulate(h,data,np.random.default_rng(seed))
    screen_rows,scores,_ = evaluate(data,calls,1,False)
    label = dict(draw=i,seed=seed,template=i%4,history=h.name,truth=h.route(1))
    return {"nominations":[dict(**label,**r) for r in screen_rows],
            "trials":[dict(**label,**r) for r in scores]}


def main(args):
    global FN,ARCHIVE,RELEASE,CACHE,MAPS
    begin = monotonic()
    def log(*text):
        print(round(monotonic()-begin,2),"s",*text,flush=True)
    def store(name,rows):
        write(args.out/(name+".tsv"),rows)
    def parallel(fn,items):
        result = defaultdict(list)
        with get_context("fork").Pool(args.workers) as pool:
            for i,measurements in enumerate(pool.imap(fn,items),1):
                for key,records in measurements.items():
                    result[key].extend(records)
                if i in (16,64) or i%128==0:
                    log(fn.__name__,i,"of",len(items))
        for name,values in result.items():
            store(name,values)
        return result

    args.out.mkdir(parents=True,exist_ok=False)
    CACHE = args.cache
    CACHE.mkdir(parents=True,exist_ok=False)
    store("inputs",cohort.inventory(args))
    store("code",(dict(file=name,sha256=digest(m.HERE/name)) for name in
                  ("run.py","pathmodel.py","cohort.py","controls.py","DESIGN.md")))
    RELEASE = sha256((digest(args.out/"inputs.tsv")+digest(args.out/"code.tsv")).encode()).hexdigest()
    log(platform.python_version(),np.__version__,"workers",args.workers)
    with TemporaryDirectory(dir=CACHE) as tmp:
        FN = m.pilot.engine(Path(tmp))
        store("checks",controls.tests(FN))
        selected,options,ARCHIVE = cohort.reconstruct(args)
        store("roster",selected)
        store("options",options)
        ready = [r for r in selected if r["choices"]]
        log("candidate paths",len(options),"selected",len(ready))
        for n in range(3,7):
            m.kernel(n).prepare()
        log("exact emission tables prepared")
        store("histories",(dict(n=n,name=h.name,states=int(np.diff(m.kernel(n).start)[i]),
                                parents=",".join(str(p)+">"+str(x) for x,pp in h.pedigree for p in pp))
                           for n in range(3,7) for i,h in enumerate(m.paths(n))))
        # For this control use the original instrument and all 22 chromosomes.
        example,_,_ = observations(ARCHIVE,CONTROL)
        control = controls.control(FN,example)
        original = {r["history"]:r for r in read(m.PILOT/"outputs/scores.tsv")
                    if r["path"]=="-".join(CONTROL) and r["mode"]=="all" and r["view"]=="four"}
        actual = m.pilot.fit(FN,example,example["calls"],slice(None),"four")
        error = max(abs(row[i]-float(original[h.name]["chr"+str(i+1)]))
                    for row,h in zip(actual,m.pilot.MODELS) for i in range(22))
        require(error<1e-6,"Archived control changed")
        store("control",control+[dict(test="original_archive",max_error=error)])
        results = parallel(real,ready)
        cache = {q["trio"]:q for q in results["cache"]}
        templates = cohort.templates([r for r in ready if r["trio"] in cache])
        log("usable paths",len(cache),"templates",[t["path"] for t in templates])
        store("templates",(dict(template=i,path=t["path"],trio=t["trio"],minimum=t["minimum"],
                                payload=cache[t["trio"]]["payload"],release=RELEASE)
                           for i,t in enumerate(templates)))
        MAPS = []
        for r in templates:
            with np.load(CACHE/(r["trio"]+".npz"),allow_pickle=False) as z:
                data = {k:z[k] for k in cohort.src.FIELDS}
                require(cohort.src.fingerprint(data)==cache[r["trio"]]["payload"],"Map payload")
                MAPS.append(data)
        del ARCHIVE
        parallel(simulate,range(1024))
        log("complete")


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    for arg in ("archive","recovery","out","cache"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--workers",type=int,choices=range(1,17),default=8)
    main(p.parse_args())
