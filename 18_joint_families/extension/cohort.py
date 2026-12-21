"""Rebuild the prior roster and choose nested extensions without score access."""
from collections import defaultdict
from itertools import combinations
from hashlib import sha256
import numpy as np
from pathmodel import HERE,PILOT,require
import sources as src
from sources import read,write,digest

BASELINE = "c064137d5c10695af10595f892ff191af13ead26"


def inventory(args):
    inputs = src.sources(args)
    files = ["sources.py","model.py","forward.cpp","checks.py","outputs/paths.tsv",
             "outputs/source.tsv","outputs/scores.tsv","outputs/inputs.tsv"]
    for name in files:
        path = PILOT/name
        inputs.append(dict(input_id="18_joint_families/"+name,public_source_accession="Study 18 at "+BASELINE,
                           size_bytes=path.stat().st_size,sha256=digest(path)))
    return inputs


def options(paths,evidence,people):
    graph = defaultdict(set)
    for r in evidence:
        if r["classification"]=="pc":
            graph[r["a"]].add(r["b"])
            graph[r["b"]].add(r["a"])
    def extend(ids):
        if len(ids)==6:
            yield ids
            return
        for x in graph[ids[0]]-set(ids):
            yield from extend((x,)+ids)
        for x in graph[ids[-1]]-set(ids):
            yield from extend(ids+(x,))
    result,choices = [],[]
    for r in paths:
        if int(r["primary"])!=1:
            continue
        first = tuple(r[k] for k in "abc")
        def priority(t):
            amounts = [int(people[x]["markers"]) for x in t]
            return (int(t.index(first[0]) in (0,3)),-min(amounts),-sum(amounts),t)
        candidates = sorted(set(extend(first)),key=priority)
        base = dict(trio="-".join(first),component=r["component"],target=r["target"])
        for i,t in enumerate(candidates):
            one_sided,minimum,total,_ = priority(t)
            choices.append(dict(**base,candidate="-".join(t),two_sided=1-one_sided,
                                minimum=-minimum,total=-total,selected=int(i==0)))
        if not candidates:
            result.append(dict(**base,choices=0,path="NA",start="NA",minimum="NA"))
            continue
        top = candidates[0]
        flip = top.index(first[0])>1
        chosen = top[::-1] if flip else top
        start = min(chosen.index(first[0]),chosen.index(first[2]))
        result.append(dict(**base,choices=len(candidates),path="-".join(chosen),
                           start=start,minimum=-priority(top)[1]))
    return result,choices


def reconstruct(args):
    labels,people,source,paths = src.select(args)
    for name,values in (("source",source),("paths",paths)):
        require([{k:str(v) for k,v in r.items()} for r in values]==read(PILOT/"outputs"/(name+".tsv")),
                "Source ledger mismatch "+name)
    selected,choices = options(paths,source,people)
    ordered = [r["path"] for r in selected if r["choices"]]+["-".join(src.CONTROL)]
    archive = src.decode(args,labels,people,ordered)
    return selected,choices,archive


def identity(archive,ids,pos,refs):
    # Use the pilot's per-chromosome mismatch calculation without changing
    # any marker or reference. These blocks cover all fifteen pairs.
    found = {}
    for indices in [(0,1,2,3),(0,1,4,5),(2,3,4,5)]:
        block = [ids[i] for i in indices]
        for r in src.identity(archive,block,pos,refs):
            key = r["a"],r["b"]
            require(found.setdefault(key,r)==r,"Inconsistent identity measurement")
    require(set(found)==set(combinations(ids,2)),"Incomplete chromosome checks")
    return list(found.values())


def cached(file,key,obs):
    require(obs["calls"].shape==(len(obs["chrom"]),6) and np.isin(obs["calls"],(0,1,2)).all(),
            "Six-person data shape")
    src.validate(dict(obs,calls=obs["calls"][:,:4]))
    sig = src.fingerprint(obs)
    with file.open("xb") as f:
        np.savez(f,key=key,digest=sig,**obs)
    with np.load(file,allow_pickle=False) as f:
        require(str(f["key"])==key and str(f["digest"])==sig,"Stale observations")
        loaded = {k:f[k] for k in src.FIELDS}
    require(src.fingerprint(loaded)==sig and all(np.array_equal(obs[k],loaded[k]) for k in obs),
            "Ordered marker replay")
    return sig,loaded


def key(release,ids,archive,refs):
    return sha256(repr((release,ids,[archive.people[x]["assay"] for x in ids],refs)).encode()).hexdigest()


def templates(usable):
    eligible = sorted((r for r in usable if r["start"]==1),key=lambda r:(r["minimum"],r["path"]))
    selected = [eligible[i*(len(eligible)-1)//3] for i in range(4)]
    require(len(set(r["path"] for r in selected))==4,"Insufficient two-sided maps")
    return selected
