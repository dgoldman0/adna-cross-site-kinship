"""Measure a registered set of disconnected pairs on the pinned public grid."""
import argparse
from collections import Counter
from functools import partial
import hashlib
import multiprocessing as mp
from pathlib import Path
import resource
import sys
import tempfile
import time

import numpy as np

from plan import BASE, GRID, HERE, MATRIX, MED, OUT, ROSTER, check, digest, read, save
from bridges import key

sys.path.insert(0, str(HERE.parent/"03_adaptive_kinship"))
from adaptive import PILOT_FILE, PILOT_HASH, REASONS, apply_quality, cross_fit
from background_measures import plan as sample_plan
from background_peers import compile_peers, select, profiles
from panels import Panel, moments
from regional import compiler, regional_fit
from stability import RUN_FIELDS, inspect, worker_pool, execute

START = time.monotonic()


def log(*args):
    print(round(time.monotonic()-START, 1), "s", *args, flush=True)


def load(matrix, rows, tech):
    check(digest(matrix) == MATRIX, "Public archive digest")
    order = [r["genetic_id"] for r in read(BASE/ROSTER)]
    names = [p["genetic_id"] for p in rows]
    check(len(set(names)) == 387 and names == sorted(names), "Profile order")
    extended = names + [r["second"] for r in tech]
    check(len(set(extended)) == len(extended), "Technical names")
    with np.load(matrix, allow_pickle=False) as z:
        check(z["genetic_id"].tolist() == order, "Public archive order")
        chrom, bp, tv, cm = [z[s] for s in ("chrom", "bp37", "is_tv", "cm")]
        for arr, r in zip((chrom,bp,tv,cm), read(BASE/GRID), strict=True):
            check(hashlib.sha256(arr.tobytes()).hexdigest() == r["sha256"], r["source"])
        packed = z["packed_mat"][[order.index(i) for i in extended]]
    check(packed.shape == (394, (len(chrom)+3)//4) and packed.dtype == np.uint8, "Matrix shape")
    cm = cm.astype(float)
    if cm.max() < 10:
        cm *= 100
    check(200 < cm[chrom == 1].max() < 350 and set(chrom) == set(range(1,23))
          and np.all(np.diff(chrom) >= 0) and np.all(np.diff(cm)[np.diff(chrom) == 0] >= 0),
          "Genetic map")
    g = np.empty((len(extended), packed.shape[1]*4), np.uint8)
    for i in range(4):
        g[:, i::4] = (packed >> (6-2*i)) & 3
    g = g[:, :len(bp)]
    called = np.zeros(len(bp), int)
    dose = np.zeros_like(called)
    for row in g[:len(rows)]:
        called += row != 3
        dose += np.where(row == 3, 0, row)
    freq = dose/(2*np.maximum(1, called))
    hs = 2*freq*(1-freq)
    use = (called >= 50) & (hs >= .02)
    use &= ~(((chrom == 6) & (bp >= 25000000) & (bp <= 35000000)) |
             ((chrom == 8) & (bp >= 7000000) & (bp <= 13000000)))
    raw = (np.ascontiguousarray(g[:,use]), chrom[use], tv[use], hs[use])
    use &= chrom != 18
    p = Panel(rows, np.ascontiguousarray(g[:len(rows),use]), chrom[use], cm[use],
              tv[use], freq[use], hs[use], 50, [dict(sha256=MATRIX)], bp[use])
    check(18 not in p.chrom and len(set(p.chrom)) == 21, "Chromosome holdout")
    return p, raw, {a:k for k,a in enumerate(extended)}


# A separate all-autosome check uses only directly observed public alleles.
def recount(ij):
    i,j = ij
    g, chrom, tv, hs = RAW
    a, b = g[i], g[j]
    mask = (a != 3) & (b != 3)
    c, trans, exp = chrom[mask], tv[mask], hs[mask]
    x, y = a[mask]*.5, b[mask]*.5
    diff = x + y - 2*x*y
    rows = []
    for selected in (slice(None), trans):
        counts, observed, expected = [np.bincount(c[selected], weights=w, minlength=23)
                                      for w in (None, diff[selected], exp[selected])]
        keep = np.arange(23) != 18
        rows.append((int(counts[keep].sum()), observed[keep].sum(),
                     observed.sum()/expected.sum() if expected.sum() else None))
        if selected is not trans:
            ratios = [o/e if e >= 30 else None for o,e in zip(observed[1:],expected[1:])]
    flag = (all(v is not None and abs(v-.50) < .12 for v in ratios)
            or any(r is not None and r < .62 for _,_,r in rows))
    return rows, dict(identity=int(flag), raw=rows[0][2], raw_tv=rows[1][2],
                      chromosomes=",".join("NA" if r is None else f"{r:.5f}" for r in ratios))


def audit(p, raw, ix, sums, cases, tech, workers, out):
    global RAW
    RAW = raw
    pairs = [(ix[r["a"]],ix[r["b"]]) for r in cases]
    controls = [(ix[r["first"]],ix[r["second"]]) for r in tech]
    with mp.get_context("fork").Pool(workers) as pool:
        counts = pool.map(recount, pairs+controls, chunksize=8)
    RAW = None
    totals = sums.sum(0, dtype=float)
    checks = []
    for (i,j), r, (c, report) in zip(pairs, cases, counts[:len(pairs)], strict=True):
        for mode,(n,miss,_) in enumerate(c):
            check((n,miss) == tuple(totals[mode,:2,i,j]), (i,j,mode,n,miss))
        checks.append(dict(a=r["a"],b=r["b"], **report))
    for r, (c, report) in zip(tech, counts[len(pairs):], strict=True):
        checks.append(dict(a=r["first"], b=r["second"], **report))
    save(out/"identity.tsv", checks)
    log("Paired counts verified", len(pairs), "technical repeats held",
        sum(r["identity"] for r in checks[len(pairs):]))
    return checks[:len(pairs)]


def remove_chromosome(p, fit, d, k, chrom):
    i, j = int(d["i"][k]), int(d["j"][k])
    a, b = p.g[i], p.g[j]
    mask = (a != 3) & (b != 3) & (p.chrom != chrom)
    row = dict(chrom=chrom)
    for mode, flag in enumerate(("all", "tv")):
        if mode:
            mask &= p.tv
        x, y = a[mask]*.5, b[mask]*.5
        folds = (p.chrom[mask]-1)%3
        predicted = p.hs[mask]*fit.predictions[folds,mode,i,j]*d["factor"][mode,k,d["index"][mask]]
        row[flag+"_n"] = len(x)
        row[flag+"_expected"] = float(predicted.sum())
        row[flag+"_observed"] = float((x+y-2*x*y).sum())
    return row


def peer_table(p, fit, d, records, joint, pilot, workers):
    """Measure the chosen donors, repeating selection if a donor fails identity."""
    sample, _, _ = sample_plan(p, d)
    if not joint:
        return [], profiles(fit)[0]
    compiled = compile_peers()
    while True:
        (_, _, donors), family, _ = select(compiled, np.array(joint), sample,
                                           np.zeros(len(sample), bool), records, fit, d)
        unknown = sorted(set(donors[donors>=0].tolist())-records.keys())
        if not unknown:
            break
        log("Additional matched measurements", len(unknown))
        with worker_pool("bridges",p,fit,d,pilot,workers) as pool:
            more = pool.map(partial(inspect,background=True), unknown, chunksize=4)
        records.update({r["index"]:r for r in more})
    def names(k):
        return [p.rows[d[s][k]]["genetic_id"] for s in ("i","j")]
    rows = []
    for k, group in zip(joint,donors,strict=True):
        a,b = names(k)
        for t in group[group >= 0]:
            x,y = names(t)
            rows.append(dict(a=a,b=b,x=x,y=y,ticks=records[t]["retained"]))
    return rows, family


def run(matrix, workers, out, reverse):
    check(digest(PILOT_FILE) == PILOT_HASH, "Stage 2 engine")
    people = read(OUT/"people.tsv")
    cases = read(OUT/"plan.tsv")
    tech = read(BASE/(MED+"duplicates.tsv"))
    check(len(cases) == 3004 and len(tech) == 7, "Targets and repeat controls")
    rows = [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], damage=r["damage"])
            for r in people]
    p, raw, ix = load(matrix, rows, tech)
    log("Masked marker grid", len(p.chrom), int(p.tv.sum()), "transversions")
    sums = moments(p)
    fit = cross_fit(sums)
    apply_quality(fit, rows)
    save(out/"quality.tsv", fit.quality)
    save(out/"setup.tsv", [dict(people=len(rows), markers=len(p.chrom), transversions=int(p.tv.sum()),
                               eligible=int(np.triu(fit.reason==0,1).sum()))])
    log("Genome-wide fit", Counter(REASONS[fit.reason[ix[r["a"]],ix[r["b"]]]] for r in cases))
    ids = audit(p, raw, ix, sums, cases, tech, workers, out)
    del raw
    with tempfile.TemporaryDirectory() as tmp:
        d, _ = regional_fit(p, sums, fit, compiler(tmp))
    lookup = {(int(i),int(j)):k for k,(i,j) in enumerate(zip(d["i"],d["j"]))}
    target = []
    scores = {}
    for r, identity in zip(cases, ids, strict=True):
        a,b = r["a"], r["b"]
        i,j = sorted((ix[a],ix[b]))
        k = lookup.get((i,j))
        code = int(fit.reason[i,j])
        check((k is not None) == (code == 0), "Regional status")
        rec = dict(a=a,b=b,status=REASONS[code], n=int(fit.overlap[0,i,j]),
                   tv=int(fit.overlap[1,i,j]), identity=identity["identity"])
        scores[key(a,b)] = rec
        if k is None:
            rec.update({name:"NA" for name in
                        "ratio ratio_tv z z_tv ordinary wider alleles joint ticks baseline votes".split()})
            continue
        target.append(k)
        ratio, ratio_tv = map(float,d["ratio"][:,k])
        z, z_tv = map(float,d["z"][:,k])
        rec.update(ratio=ratio,ratio_tv=ratio_tv,z=z,z_tv=z_tv,ordinary=int(d["trigger"][k]),
                   wider=int(z >= 1.5 and z_tv >= .5))
    log("Direct segment tests",len(target),"reverse order",reverse)
    sequence = target[::-1] if reverse else target
    with worker_pool("bridges",p,fit,d,PILOT_FILE,workers) as pool:
        records = {r["index"]:r for r in pool.imap(partial(inspect, background=True),sequence,chunksize=4)}
    joint = [k for k in target if records[k]["joint"]]
    log("Joint positives including controls",len(joint))
    for k,r in records.items():
        rec = scores[key(*(rows[d[s][k]]["genetic_id"] for s in ("i","j")))]
        rec.update(alleles=r["original"], joint=r["joint"], ticks=r["retained"],
                   baseline=r["intervals"], votes=r["votes"])
    columns = "a b status n tv identity ratio ratio_tv z z_tv ordinary wider alleles joint ticks baseline votes"
    save(out/"scores.tsv",list(scores.values()),columns.split())
    draws, drops = [], []
    batch = execute("bridges",p,fit,d,joint,PILOT_FILE,workers,reverse=not reverse)
    for k,(rec,sel,_,_) in zip(joint,batch,strict=True):
        check(rec["baseline"] == records[k]["intervals"] and
              rec["priority_votes"] == records[k]["votes"], "Order reversal")
        draws.extend(sel)
        for chrom in sorted({int(s.split(":")[0]) for s in rec["baseline"].split(",")}):
            drops.append(dict(a=rec["id1"],b=rec["id2"],**remove_chromosome(p,fit,d,k,chrom)))
    save(out/"draws.tsv",draws,RUN_FIELDS)
    save(out/"without.tsv",drops,"a b chrom all_n all_expected all_observed tv_n tv_expected tv_observed".split())
    donors,family = peer_table(p,fit,d,records,joint,PILOT_FILE,workers)
    save(out/"references.tsv",donors,"a b x y ticks".split())
    save(out/"families.tsv",[dict(id=r["genetic_id"],group=f) for r,f in zip(rows,family,strict=True)])
    log("Finished. Parent peak RSS (KiB)",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("matrix",type=Path)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--workers",type=int,default=4,choices=range(1,5))
    cli.add_argument("--reverse",action="store_true",help="Reverse segment task order for a reproducibility check")
    args = cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    run(args.matrix,args.workers,args.out,args.reverse)
