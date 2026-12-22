"""Genome-wide blind retrieval and a separate, preselected Armenian region."""
import argparse
from collections import Counter, defaultdict
import multiprocessing as mp
from pathlib import Path
import sys
from time import monotonic

import numpy as np

from freeze import OLD, OUT, ROOT, read, require, write
from model import GENETIC, METHODS, SCORES, passes, ratios, scores, simulate

sys.path[:0] = [str(ROOT/"02_pacific"), str(ROOT/"03_adaptive_kinship/followup")]
from archive import full_map, single_calls
from prepare import stream_aadr
from adaptive_kinship.panels import digest

ARM = ("lake_sevan","I14619","I14617")
FOCUS = "I14601"
UNCLE = "I14065"
WIDTH = 12
NAMES = ("ts","tv")
SEED = 20261222


def get_data(archive, people):
    files = read(OUT/"inputs.tsv")[:4]
    paths = [archive/r["input_id"] for r in files]
    for path, r in zip(paths,files,strict=True):
        require(path.stat().st_size==int(r["size_bytes"]) and digest(path)==r["sha256"],
                "Archive mismatch " + path.name)
    _, ind, snp, geno = paths
    names = [r.split()[0] for r in ind.read_text().splitlines()]
    by = {}
    for r in people:
        i = int(r["source_row"])
        require(names[i]==r["genetic_id"], "Unexpected assay "+names[i])
        by[i] = dict(source_row=i,genetic_id=names[i])
    with snp.open() as f:
        n = sum(1 for line in f)
    raw = stream_aadr(geno,len(names),n,list(by.values()))
    return raw, full_map(snp)


def columns(values):
    return {k:round(float(v),8) for k,v in zip(SCORES,values,strict=True)}


def mask(mapdata):
    return ~((mapdata.chrom==17) & (mapdata.bp>=41000000) & (mapdata.bp<=47000000))


def excluded(name,p,c,x,held):
    return any((name,*sorted((i,x))) in held for i in (p,c))


def reference(g, ids):
    zeros = np.zeros(g[ids[0]].shape,dtype=np.int16)
    ones = zeros.copy()
    for who in ids:
        zeros += (g[who]==0)
        ones += (g[who]==1)
    return zeros,ones


def prepare(anchor, g, smap, counts):
    _, parent,child = anchor
    a,b = g[parent],g[child]
    # 32 bins exceed the length of the longest human autosome at this resolution.
    # Six near-telomere map positions precede the registered origin of zero.
    valid = mask(smap) & (smap.cm>=0) & (a<2) & (b<2)
    idx = np.flatnonzero(valid)
    high, low = np.zeros(23), np.full(23,np.inf)
    np.maximum.at(high,smap.chrom,smap.cm)
    np.minimum.at(low,smap.chrom,smap.cm)
    chrom, cm = smap.chrom[idx], smap.cm[idx]
    bin_index = np.floor(cm/WIDTH+1e-10).astype(int)
    require(bin_index.min()>=0 and bin_index.max()<32, "Unexpected marker map")
    ok = (bin_index*WIDTH >= low[chrom]) & ((bin_index+1)*WIDTH <= high[chrom])
    idx = idx[ok]
    cell = (chrom[ok]*32 + bin_index[ok])*2 + smap.tv[idx]
    a,b = a[idx], b[idx]
    # Precompute both possible candidate alleles. A missing observation contributes nothing.
    zero = counts[0][idx] - (a==0) - (b==0)
    one = counts[1][idx] - (a==1) - (b==1)
    support = np.zeros((len(idx),3), dtype=bool)
    table = np.zeros((len(idx),3,len(SCORES)))
    for x in (0,1):
        z,o = zero-(x==0),one-(x==1)
        valid = (z>=2)&(o>=2)&(z+o>=14)
        support[valid,x] = True
        f = (o[valid]+.5)/(z[valid]+o[valid]+1)
        table[valid,x] = ratios(f,a[valid],b[valid],x)
    return idx,cell,support,table


def windows(x, prep):
    idx, cell, support, table = prep
    seen = np.flatnonzero(x[idx]<2)
    seen = seen[support[seen,x[idx[seen]]]]
    cells = cell[seen]
    n = np.bincount(cells,minlength=23*32*2).reshape(-1,2)
    ok = np.flatnonzero((n[:,0]>=120)&(n[:,1]>=35))
    if not len(ok):
        return []
    v = table[seen,x[idx[seen]]]
    totals = np.stack([np.bincount(cells,weights=col,minlength=n.size)
                       for col in v.T],axis=1).reshape(len(n),2,-1)
    ranked = scores(totals[ok,0])
    out = []
    for i,method in enumerate(METHODS):
        best = ranked[:,i].argmax()
        key = ok[best]
        ts,tv = totals[key]
        r = dict(method=method, eligible=len(ok), chrom=key//32, start_cm=key%32*WIDTH,
                 n_ts=n[key,0], n_tv=n[key,1], score=round(float(ranked[best,i]),8),
                 checked=int(passes(tv)), stringent=int(passes(tv,True)))
        for name,values in zip(NAMES,(ts,tv),strict=True):
            r.update({name+"_"+k:v for k,v in columns(values).items()})
        out.append(r)
    return out


def selected_region(g, smap, roster, held):
    name,parent,child = ARM
    rng = np.random.default_rng(SEED)
    area = (smap.chrom==18)&(smap.cm>=40.94)&(smap.cm<=89.75)
    loc = smap.cm[area]
    cls = smap.tv[area].astype(int)
    calls = {k:v[area] for k,v in g.items()}
    a,b = calls[parent],calls[child]
    results, trials = [],[]
    for source in ("panel","outside_site"):
        ids = [i for i in g if source=="panel" or roster[i]["site"]!=roster[parent]["site"]]
        zero,one = reference(calls,ids)
        for who in (parent,child):
            if who in ids:
                zero -= calls[who]==0
                one -= calls[who]==1
        for target,x in sorted(calls.items()):
            if target in ARM or excluded(*ARM,target,held):
                continue
            z = zero-(x==0) if target in ids else zero
            o = one-(x==1) if target in ids else one
            valid = (a<2)&(b<2)&(x<2)&(z>=2)&(o>=2)&(z+o>=14)
            f = (o+.5)/(z+o+1)
            for part,lo,hi in (("core",45.23,57.23),("span",40.94,89.75)):
                keep = valid&(loc>=lo)&(loc<=hi)
                for j,tag in enumerate(NAMES):
                    take = keep&(cls==j)
                    if not take.any():
                        continue
                    q = f[take]
                    v = ratios(q,a[take],b[take],x[take])
                    quarters = np.minimum(3,((loc[take]-lo)*4/(hi-lo)).astype(int))
                    base = dict(reference=source, region=part, markers=tag, target=target)
                    for omit in range(5 if (target==FOCUS and part=="span") else 1):
                        keep_v = v if not omit else v[quarters!=omit-1]
                        total = keep_v.sum(axis=0)
                        results.append(dict(**base, omit=omit, n=len(keep_v),
                                            checked=int(passes(total)), stringent=int(passes(total,True)),
                                            **columns(total)))
                    if target==FOCUS and source=="panel":
                        for trial in simulate(rng,q,a[take],b[take]):
                            trials.append(dict(region=part,markers=tag,n=len(q),**trial))
    return results,trials


def init_worker(g, smap, counts, held):
    global context
    context = g,smap,counts,held


def scan_anchor(anchor):
    g,smap,counts,held = context
    group,parent,child = anchor
    prep = prepare(anchor,g,smap,counts)
    peaks, skipped = [],Counter()
    for who in sorted(g):
        if who in (parent,child):
            continue
        if excluded(group,parent,child,who,held):
            skipped["held"]+=1
            continue
        result = windows(g[who],prep)
        if not result:
            skipped["low"]+=1
        for v in result:
            peaks.append(dict(panel=group,parent=parent,child=child,target=who,**v))
    record = dict(panel=group,parent=parent,child=child,eligible=len(g)-2,held=skipped["held"],
                  low=skipped["low"], scorable=len(peaks)//len(METHODS))
    print(group,parent,child,"scorable",record["scorable"],flush=True)
    return record, peaks


def run(archive, out, jobs):
    out.mkdir(exist_ok=False,parents=True)
    t = monotonic()
    anchors = [(r["panel"],r["parent"],r["child"]) for r in read(OUT/"anchors.tsv") if r["included"]=="1"]
    held = {(r["panel"],r["a"],r["b"]) for r in read(OUT/"labels.tsv") if r["evidence"]=="hold"}
    groups = sorted({k[0] for k in anchors})
    people = [r for r in read(OLD/"people.tsv") if r["panel"] in groups]
    raw,smap = get_data(archive,people)
    print("Verified inputs and public archive",round(monotonic()-t,1),flush=True)
    reports,peaks,inventory = [],[],[]
    for name in groups:
        rows = [r for r in people if r["panel"]==name]
        roster = {r["master_id"]:r for r in rows}
        require(len(roster)==len(rows), "Duplicate master ID")
        g = single_calls([r for r in rows if r["damage"]=="0"],raw,smap)
        for who, r in sorted(roster.items()):
            reason = "damage" if r["damage"]=="1" else "eligible" if who in g else "diploid"
            inventory.append(dict(panel=name,person=who,reason=reason))
        tasks = []
        for panel,p,c in anchors:
            if panel!=name:
                continue
            if p in g and c in g:
                tasks.append((panel,p,c))
            else:
                reports.append(dict(panel=name,parent=p,child=c,eligible=0,held=0,low=0,scorable=0))
        counts = reference(g,sorted(g))
        with mp.get_context("fork").Pool(min(jobs,len(tasks)) or 1,init_worker,(g,smap,counts,held)) as pool:
            for report, hits in pool.map(scan_anchor,tasks,chunksize=1):
                reports.append(report)
                peaks.extend(hits)
        if name==ARM[0]:
            region,sim = selected_region(g,smap,roster,held)
            write(out/"region.tsv",region)
            write(out/"simulation.tsv",sim)
        print(name,"elapsed seconds",round(monotonic()-t,1),flush=True)
    for filename,rows in (("inventory",inventory),("coverage",reports),("peaks",peaks)):
        write(out/(filename+".tsv"),rows)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--workers",type=int,choices=range(1,5),default=3)
    args = ap.parse_args()
    run(args.archive,args.out,args.workers)
