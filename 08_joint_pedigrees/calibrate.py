"""Paired power and false-preference checks at the actual Guam availability pattern."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import numpy as np

SEED = 82061
DRAWS = 64
CUTS = (100,10,1)


def simulate_controls(fn, obs, workers, draws=DRAWS):
    from genetic_network.pedigrees.families import families
    from joint.inference import compare, winners
    from joint.model import simulate, states
    options = {f.name:f for f in families()}
    grid = {}
    for d in (1,2,3,4):
        names = [f"descent_{d}_{d}",f"separate_{d}_{d}","unrelated"]
        if d==1:
            names.append("parent_siblings")
        grid[d] = [options[n] for n in names]
        for f in grid[d]:
            states(f)
    matrix = obs.matrix()
    available = obs.calls<2

    def trial(job):
        d,k,draw = job
        models = grid[d]
        truth = models[k]
        rng = np.random.default_rng([SEED,d,k,draw])
        calls = simulate(truth,obs.chrom,obs.cm,obs.ones,obs.zeros,available,rng)
        selector = rng.random(len(obs.cm))*100
        result = []
        for pct in CUTS:
            mask = selector<pct
            sample = replace(obs.subset(mask),calls=calls[mask])
            for view,sizes,s in compare(fn,sample,matrix[mask],models):
                row = dict(steps=d,truth=truth.kind,draw=draw,pct=pct,view=view,**sizes)
                for model in ("descent","separate","unrelated","parent_siblings"):
                    key = model if model in ("unrelated","parent_siblings") else f"{model}_{d}_{d}"
                    row[model] = s.get(key,"NA")
                row["best"] = ",".join(options[name].kind for name in winners(s)) or "missing"
                result.append(row)
        return result

    jobs = [(d,k,i) for d in grid for k in range(len(grid[d])) for i in range(1,draws+1)]
    with ThreadPoolExecutor(workers) as pool:
        for i,rows in enumerate(pool.map(trial,jobs),1):
            if i%64==0:
                print(f"Gene drops {i}/{len(jobs)}",flush=True)
            yield from rows


def summarize(trials):
    data = defaultdict(dict)
    for r in trials:
        q = (r["steps"],r["truth"],r["pct"])
        data[q].setdefault(int(r["draw"]),{})[r["view"]] = r
    def decision(r):
        if r["descent"]=="NA":
            return "missing"
        delta = float(r["descent"])-float(r["separate"])
        return "tie" if abs(delta)<=.00001 else "descent" if delta>0 else "separate"
    for (d,truth,pct),rows in data.items():
        for view in ("direct","arms","joint"):
            results = [decision(p[view]) for p in rows.values()]
            yield dict(steps=d,truth=truth,pct=pct,view=view,draws=len(rows),
                       sites=round(sum(int(p[view]["sites"]) for p in rows.values())/len(rows),1),
                       descent=results.count("descent"),separate=results.count("separate"),
                       tied=results.count("tie"),missing=results.count("missing"),
                       unique_truth=sum(p[view]["best"]==truth for p in rows.values()),
                       best_tied=sum("," in p[view]["best"] for p in rows.values()),
                       unique_descent=sum(p[view]["best"]=="descent" for p in rows.values()),
                       new_descent=sum(decision(p[view])=="descent" and decision(p["direct"]) in
                                       ("tie","separate") for p in rows.values()),
                       lost_descent=sum(decision(p[view]) in ("tie","separate") and
                                        decision(p["direct"])=="descent" for p in rows.values()))
