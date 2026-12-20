"""Offline reference experiment. Only compact aggregate measurements leave this worker."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import platform

import numpy as np

import births
import checks
import model as m
import sources as src
from sources import digest, require, write

SEED = 18052026


def maps(data):
    return {"all":slice(None),"tv":data["tv"]}


def measure(path):
    ids = tuple(path.split("-"))
    data,pos,refs = src.observations(ARCHIVE,ids)
    audit = [dict(path=path,**r) for r in src.identity(ARCHIVE,ids,pos,refs)]
    if any(r["status"]!="usable" for r in audit):
        return {"identity":audit}
    # Bind the observation cache to input, preparation and scorer digests.
    assays = [ARCHIVE.people[x]["assay"] for x in ids]
    key = sha256(repr((RELEASE,path,assays,refs,"study8-spacing-0.05",m.ERROR)).encode()).hexdigest()
    file = CACHE/(path+".npz")
    sig = src.save(file,data,key)
    again = src.load(file,key,sig)
    scores,coverage = [],[]
    for mode,keep in maps(data).items():
        for view,columns in m.VIEWS.items():
            original = m.fit(FN,data,data["calls"],keep,view)
            replay = m.fit(FN,again,again["calls"],maps(again)[mode],view)
            require(np.array_equal(original,replay),"Replay mismatch")
            n = (data["calls"][keep][:,columns]<2).sum(axis=1)
            coverage.append(dict(path=path,mode=mode,view=view,sites=len(n),
                                 informative=int(sum(n>=2)),four=int(sum(n==4)),exact=1))
            for h,vector in zip(m.MODELS,original,strict=True):
                scores.append(dict(path=path,mode=mode,view=view,history=h.name,
                                   **{"chr"+str(k):round(x,10) for k,x in enumerate(vector,1)}))
    return {"identity":audit,"scores":scores,"coverage":coverage,
            "cache":[dict(path=path,key=key,payload=sig,representatives=len(refs),size_bytes=file.stat().st_size)]}


def simulate(index):
    h = m.MODELS[index//64]
    seed = SEED+index
    calls,other = m.draw(h,TEMPLATE,np.random.default_rng(seed))
    label = dict(draw=index,seed=seed,history=h.name,truth=h.route)
    result = dict(trials=[],calendar=[])
    all_scores = {}
    for mode,keep in {**maps(TEMPLATE),"tenth":slice(None,None,10),"substitute":slice(None)}.items():
        if mode=="substitute":
            calls = calls.copy()
            calls[:,3] = np.where(calls[:,3]==2,2,other)
        for view in (["four"] if mode=="substitute" else m.VIEWS):
            scores = m.fit(FN,TEMPLATE,calls,keep,view).sum(axis=1).round(9)
            if mode=="all":
                all_scores[view] = scores
            result["trials"].append(dict(**label,mode=mode,view=view,
                                        **{p.name:v for p,v in zip(m.MODELS,scores,strict=True)}))
    for lo,hi in [(12,60),(18,40)]:
        rng = np.random.default_rng([seed,lo,hi])
        b,c,d = births.generate(h,rng,lo,hi)
        for view in ("calendar","trio","four"):
            scores = all_scores.get(view,np.zeros(len(m.MODELS)))
            result["calendar"].append(dict(**label,lags=f"{lo}-{hi}",view=view,b=b,c=c,d=d,
                                            **births.predict(c,d,scores)))
    return result


def parallel(function,items,workers):
    # Linux fork shares the read-only genotype and lookup arrays.
    result = defaultdict(list)
    with get_context("fork").Pool(workers) as pool:
        for part in pool.imap(function,items):
            for key,rows in part.items():
                result[key].extend(rows)
    return result


def run(args):
    global ARCHIVE, FN, CACHE, RELEASE, TEMPLATE
    start = monotonic()
    args.out.mkdir(parents=True,exist_ok=False)
    CACHE = args.cache
    CACHE.mkdir(parents=True,exist_ok=False)
    def put(name,values):
        write(args.out/(name+".tsv"),values)
    def log(*values):
        print(round(monotonic()-start,2),"s",*values,flush=True)
    inputs = src.sources(args)
    put("inputs",inputs)
    provenance = []
    for name in ("DESIGN.md","run.py","checks.py","model.py","births.py","sources.py","forward.cpp"):
        provenance.append(dict(file=name,sha256=digest(m.HERE/name)))
    put("code",provenance)
    RELEASE = sha256((digest(args.out/"inputs.tsv")+digest(args.out/"code.tsv")).encode()).hexdigest()
    put("histories",(dict(history=h.name,route=h.route,states=len(s),
                          links=",".join(p+">"+x for x,pp in h.pedigree for p in pp))
                     for h,s in zip(m.MODELS,m.STATES,strict=True)))
    labels,people,source_rows,paths = src.select(args)
    put("source",source_rows)
    put("paths",paths)
    # The worker receives IDs once. Target labels never enter the scorer.
    selected = m.unique_paths(r["path"] for r in paths if r["primary"] or r["control"])
    log("source paths",len(paths),"selected",len(selected),"Python",platform.python_version(),"NumPy",np.__version__)
    with TemporaryDirectory(dir=CACHE) as tmp:
        FN = m.engine(Path(tmp))
        put("checks",checks.tests(FN,Path(tmp)))
        log("numerical checks passed")
        ARCHIVE = src.decode(args,labels,people,selected)
        log("decoded",len(ARCHIVE.data),"assays")
        real = parallel(measure,selected,args.workers)
        for name,rows in real.items():
            put(name,rows)
        successful = {r["path"]:r for r in real["cache"]}
        first = next(r["path"] for r in paths if r["primary"] and r["path"] in successful)
        item = successful[first]
        TEMPLATE = src.load(CACHE/(first+".npz"),item["key"],item["payload"])
        log("scored",len(successful),"template",first,len(TEMPLATE["cm"]),"markers")
        put("template",[dict(path=first,release=RELEASE,payload=item["payload"],seed=SEED,per_history=64)])
        del ARCHIVE
        trials = parallel(simulate,range(64*len(m.MODELS)),args.workers)
        for name,rows in trials.items():
            put(name,rows)
        log("completed",len(trials["trials"]),"views")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("archive","recovery","out","cache"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--workers",type=int,choices=range(1,17),default=4)
    run(parser.parse_args())
