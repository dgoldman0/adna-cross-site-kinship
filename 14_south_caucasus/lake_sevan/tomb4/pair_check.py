"""Apply the existing read scanner and coverage-matched pedigree checks."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations

import numpy as np

from preprocess import A, B, C, BASE, PAIRS, TRIO, read, require, write
from pedigree import (distances, experiments, features, matched_controls, summarize,
                      tail, vector)
from pedigree_scan import comparisons
import pedigree_model as pm


def scans(lib, p, samples, refs, grid, out):
    old = {(r["a"],r["b"]):r for r in read(BASE/"measures.tsv") if r["mode"] == "all"}
    tables, spans, focal = {}, [], []
    for name,(a,b) in PAIRS.items():
        def obs(*args, **kwargs):
            return pm.observation(lib, p, grid, refs, *args, **kwargs)
        x,y = samples[a], samples[b]
        main, tv = obs(x,y), obs(x,y,tv=True)
        single = obs(p.data[a],p.data[b])
        if name == "BC":
            focal = [main,tv,single]
        conditions = {"reads":(main,10), "tv":(tv,10), "single":(single,10),
                      "sparse":(obs(x,y,gap=.04),10), "cost8":(main,8), "cost12":(main,12)}
        for arm,(s,cost) in conditions.items():
            path, stats = pm.infer(lib,grid,s.score,cost)
            pieces = list(pm.segments(grid,path))
            overlap = 0.
            for c,lo,hi,i,j in pieces:
                inside = max(0., min(195.5,hi)-max(13.,lo)) if c == 5 else 0.
                overlap += inside
                spans.append(dict(pair=name,arm=arm,chrom=c,start_cm=lo,end_cm=hi,
                                  markers=int(s.counts[i:j].sum()),overlap5=inside))
            row = dict(pair=name,arm=arm,cost=cost,markers=len(s.idx),segments=len(pieces),
                       overlap5=overlap,**stats)
            tables[name,arm] = row
            if arm == "single":
                prior = old[tuple(sorted((a,b)))]
                require(all(float(prior[k]) == row[k] for k in (*pm.FIELDS,"markers","segments")),
                        "Original scan changed "+name)
    write(out,"scans",tables.values())
    write(out,"segments",spans)
    for mode in ("reads","tv"):
        require(tables["AB",mode]["total8"] > tables["AC",mode]["total8"], "Mother–son control")
    return focal, [r for r in tables.values() if r["pair"] == "BC"]


def calibrate(lib, p, refs, grid, focal, rows, out, workers, start):
    members = sorted(set(p.data)-set(TRIO))
    labels = {(r["a"],r["b"]):"parent" if r["parent"]!="unknown" else "degree2or3"
              for r in read(BASE/"relationships.tsv") if r["a"] in members and r["b"] in members}
    require(len(members) == 49 and len(labels) == 5, "Control selection")
    for q in combinations(("I18470","I18481","I19321"),2):
        labels.setdefault(q,"linked")
    families = {k:r["family"] for k,r in p.people.items()}
    selected = [k for k in p.refs.values() if k not in TRIO]
    require(len(selected) == 44, "Focal exclusion")
    local, bg, proxy, controls = comparisons(lib, p, grid, p.data, families, members, labels,
                                             selected, refs, workers)
    require(len(bg) == len(proxy) == 1169, "Background selection")
    controls = [(r,obs) for r,obs in controls if r["group"] != "linked"]
    require(len(controls) == 5, "Control panel")
    write(out,"local",local)
    tables = dict(scans=rows, local=local)
    with ThreadPoolExecutor(workers) as pool:
        sims,tables["transmission"],tables["banks"] = experiments(pool,lib,grid,focal,bg,proxy,start)
        summarize(pool,tables,sims)
        matched_controls(pool,lib,grid,controls,bg,proxy,tables,(features,vector,distances,tail))
    for key in ("transmission","banks","fits","confusion","controls","matched"):
        write(out,key,tables[key])
