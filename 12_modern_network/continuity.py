"""Count exact window continuations and calibrate with whole-person reassignments."""
from collections import defaultdict
from decimal import Decimal as D
from functools import lru_cache
from pathlib import Path
from random import Random
import sys
import time

from background import DRAWS, distribution
from tables import WORK, check, digest, pair, read, rows, save

CODES = [f"{prefix}{i:04}" for prefix,n in (("A",1449),("B",467)) for i in range(n)]
BITS = {x: 1 << i for i,x in enumerate(CODES)}
A_MASK = (1 << 1449)-1


def assignments(people):
    grouped = defaultdict(list)
    for i,r in enumerate(people):
        grouped[int(r["block"])].append(i)
    groups = [grouped[i] for i in range(len(grouped))]
    # An independent stream for the new blocks preserves every old draw.
    old, extra = Random(1348), Random("1348:extension")
    yield list(range(len(people)))
    for _ in range(DRAWS):
        order = list(range(len(people)))
        for i, g in enumerate(groups):
            if len(g) > 1:
                dest = g.copy()
                (old if i < 10 else extra).shuffle(dest)
                for a,b in zip(g, dest):
                    order[a] = b
        yield order


def span(r):
    return (int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]), D(r["start_cm"]), D(r["end_cm"]))


def make_routes(people, windows):
    index = {r["person"]: i for i,r in enumerate(people)}
    edges = defaultdict(list)
    parents = {}
    for r in rows("arms"):
        if r["evidence"] == "parent_child":
            parents[pair(r["a"], r["b"])] = r["parent"]
    for r in rows("spans"):
        c, x, y, l, h = span(r)
        a, b = r["a"], r["b"]
        parent = parents.get(pair(a,b))
        for u,v in [(a,b), (b,a)]:
            rule = ((-180, 180),)
            if parent:
                rule = tuple(lag for possible, lag in [(u, (12,60)), (v, (-60,-12))]
                             if parent in (possible, "unknown"))
            edges[index[u], c].append((index[v], x, y, l, h, rule, r["ref"]))
    mean = [D(r["mean"]) for r in people]
    years = [(int(r["early"])-100, int(r["late"])) if r["date"] != "hold" else None for r in people]

    @lru_cache(None)
    def routes(origin, window):
        c, x, y, l, h = windows[window]
        todo = [((origin,), x, y, l, h, True, [years[origin]] if years[origin] else [], ())]
        result = []
        while todo:
            path, x, y, l, h, backward, options, refs = todo.pop()
            k = path[-1]
            for j, a, b, m, n, rule, ref in edges[k,c]:
                u, v, lo, hi = max(x,a), min(y,b), max(l,m), min(h,n)
                if j in path or u >= v or hi-lo < 4:
                    continue
                ordered = backward and mean[j] <= mean[k]
                good = []
                if years[j]:
                    start, end = years[j]
                    good = [(max(start, r+i), min(end, s+t)) for r,s in options for i,t in rule
                            if max(start, r+i) <= min(end, s+t)]
                if not (good or ordered):
                    continue
                extended = path + (j,)
                result.append((extended, ordered, bool(good), u, v, lo, hi, refs + (ref,)))
                todo.append((extended, u, v, lo, hi, ordered, good, refs + (ref,)))
        return result
    return routes


def compute(prepared):
    start = time.monotonic()
    for r in rows("inputs"):
        if r["input_id"] in ("prepared/windows.tsv","prepared/all.tsv"):
            check(digest(prepared/r["input_id"].split("/")[1]) == r["sha256"], "modern grid")
    windows = read(prepared/"windows.tsv")
    save("windows", [{k:v for k,v in r.items() if k not in ("left","mid","right")} for r in windows])
    windows = {r["window"]: span(r) for r in windows}
    people, entries = rows("people"), rows("entries")
    names = [r["person"] for r in people]
    idx = {x:i for i,x in enumerate(names)}
    codes = read(prepared/"all.tsv")
    partners = defaultdict(set)
    seeds = {r["seed"]: r for r in codes}
    for s in codes:
        partners[s["a"]].add(s["b"])
        partners[s["b"]].add(s["a"])
    check(len(partners) == 1687 and set(partners) <= set(CODES), "modern register")
    route = make_routes(people, windows)
    kept = {(r["seed"],r["person"]) for r in rows("local")}
    bundles, blocks = defaultdict(list), defaultdict(list)
    for i,r in enumerate(people):
        blocks[int(r["block"])].append(i)
    for r in entries:
        check(all(seeds[r["seed"]][f] == r[f] for f in ["a","b","window","chrom","grid"]), r["seed"])
        bundles[idx[r["person"]]].append((r["seed"], r["window"], BITS[r["a"]]|BITS[r["b"]]))
    by_seed = [{s for s,_,_ in bundles[i]} for i in range(len(people))]
    kept_seed = [{s for s in by_seed[i] if not people[i]["family"] or (s,names[i]) in kept}
                 for i in range(len(people))]
    masks = {}
    witnesses = []
    strong = {}
    for i,r in enumerate(people):
        block = int(r["block"])
        for target in blocks[block]:
            original = block < 10
            pac = bool(r["family"])
            order = feasible = retained = more = earlier = kept_more = kept_early = 0
            also = []
            for s,w,bits in bundles[i]:
                for path, strict, valid, x, y, l, h, refs in route(target, w):
                    end = path[-1]
                    if strict:
                        order |= bits
                    before = int(people[end]["late"]) < int(people[target]["early"])
                    if valid:
                        feasible |= bits
                        if s in kept_seed[i]:
                            retained |= bits
                            if len(path) >= 3:
                                kept_more |= bits
                            if before:
                                kept_early |= bits
                        if len(path) >= 3:
                            more |= bits
                        if before:
                            earlier |= bits
                        also.append((end, s, bits))
                    if i == target:
                        witnesses.append(dict(seed=s, a=seeds[s]["a"], b=seeds[s]["b"], window=w,
                            path=">".join(names[j] for j in path), steps=len(path)-1, ordered=int(strict),
                            feasible=int(valid), retained=int(s in kept_seed[i]), older=int(before),
                            destination=int(s in by_seed[end]), destination_retained=int(s in kept_seed[end]),
                            start_bp=x, end_bp=y, start_cm=l, end_cm=h, refs=",".join(refs)))
            if also:
                strong[i,target] = also
            masks[i,target] = (order, feasible, retained, more, earlier, original, pac,
                               kept_more, kept_early)
    save("continuations", witnesses, folder=WORK)
    print(len(witnesses), "path witnesses", len(strong), "nonempty placements")
    counts, observed = defaultdict(list), {}
    for draw, perm in enumerate(assignments(people)):
        old = old_joint = ordered = joint = local = multi = early = west = pacific = both = dual = 0
        retained_multi = retained_early = 0
        inverse = [0]*len(people)
        for i,j in enumerate(perm):
            inverse[j] = i
        for i,j in enumerate(perm):
            a,b,c,d,e,original,pac,f,g = masks[i,j]
            retained_multi |= f
            retained_early |= g
            ordered |= a
            joint |= b
            local |= c
            multi |= d
            early |= e
            if original:
                old |= a
                old_joint |= b
            if pac:
                pacific |= b
            else:
                west |= b
            for end,s,bits in strong.get((i,j), ()):
                donor = inverse[end]
                if s in by_seed[donor]:
                    both |= bits
                    if s in kept_seed[i] and s in kept_seed[donor]:
                        dual |= bits
        tests = dict(original_mean=old, original_joint=old_joint, full_mean=ordered,
                     full_joint=joint, retained_joint=local, non_pacific=west, pacific=pacific,
                     two_or_more_links=multi, wholly_earlier=early, both_direct=both,
                     retained_both_direct=dual, full_behar=joint&A_MASK, full_bray=joint&~A_MASK,
                     retained_behar=local&A_MASK, retained_bray=local&~A_MASK,
                     retained_two_links=retained_multi, retained_earlier=retained_early)
        if not draw:
            observed = tests
        for k, mask in tests.items():
            counts[k].append(mask.bit_count())
        for name, a,b in [("dates_original",old_joint,old),("dates_full",joint,ordered),
                          ("extra_origins",joint,old_joint),("extra_origins_retained",local,old_joint)]:
            counts[name].append(a.bit_count()-b.bit_count())
    summary = [distribution(k,"participants",v[0],v[1:]) for k,v in counts.items()]
    old = summary[0]
    check((old["observed"],old["mean"],old["as_large"]) == (122,"110.3196",2253), old)
    save("continuity", summary)
    save("participants", [dict(person=x, partners=len(partners[x]),
                               **{k:int(bool(v & BITS[x])) for k,v in observed.items()})
                          for x in CODES])
    print("Reproduced previous result.", round(time.monotonic()-start,1), "s")


if __name__ == "__main__":
    compute(Path(sys.argv[1]))
