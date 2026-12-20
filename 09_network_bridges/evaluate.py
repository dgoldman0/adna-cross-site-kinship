"""Review all tiers from compact measurements. No genotype files are needed."""
from collections import Counter, defaultdict
from decimal import Decimal
import sys

from bridges import key
from plan import HERE, OUT, check, read, save

sys.path.insert(0, str(HERE.parent/"03_adaptive_kinship"))
from stability_rules import ARMS, DRAWS, MAJORITY, WIDTH, encode, frequencies


def spans(s):
    if s == "none":
        return []
    return [(int(c), int(Decimal(u)*100), int(Decimal(v)*100))
            for c,u,v in (t.split(":") for t in s.split(","))]


def retained(anchor, draws):
    return sum(len_ for draw in draws for c,a,b in anchor for t,x,y in draw if t == c
               and (len_ := min(b,y)-max(a,x)) >= WIDTH)


def majority(anchor, samples):
    """Sweep all distinct eligible starts in 0.01 cM units, requiring both methods."""
    events = defaultdict(Counter)
    for m, repeats in samples.items():
        for draw in repeats:
            for c,a,b in anchor:
                for t,x,y in draw:
                    lo, hi = max(a,x), min(b,y)-WIDTH
                    if c == t and lo <= hi:
                        events[c,lo][m] += 1
                        events[c,hi+1][m] -= 1
    counts, result = Counter(), {}
    for (c,x), change in sorted(events.items()):
        counts.update(change)
        if min(counts[m] for m in ARMS) >= MAJORITY:
            result.setdefault(c,(c,x,x+WIDTH))
    check(not any(counts.values()), "Nonzero terminal votes")
    return result


def evidence(sc, draws, refs, drops, families):
    pair = key(sc["a"],sc["b"])
    anchor = spans(sc["baseline"])
    check(bool(anchor) and all(c != 18 and y-x >= WIDTH for c,x,y in anchor), pair)
    subsets = {}
    for m in ARMS:
        rows = sorted((r for r in draws if r["arm"] == m), key=lambda r:int(r["draw"]))
        check([int(r["draw"]) for r in rows] == list(range(1,DRAWS+1)), pair)
        subsets[m] = [spans(r["intervals"]) for r in rows]
    check(len(draws) == 2*DRAWS, pair)
    votes = {m:frequencies(anchor,values)[0]["votes"] for m,values in subsets.items()}
    check(votes["priority"] == int(sc["votes"]) and
          retained(anchor,subsets["priority"]) == int(sc["ticks"]), "Draw replay")
    seen = {families[a] for a in pair}
    for r in refs:
        groups = {families[r[c]] for c in ("x","y")}
        check(len(groups) == 2 and not seen.intersection(groups), "Reused family")
        seen.update(groups)
    n = len(refs)
    check(n <= 64, "Donor limit")
    ge = sum(int(r["ticks"]) >= int(sc["ticks"]) for r in refs)
    rank = round((1+ge)/(1+n),8) if n >= 6 else "NA"
    qualified = n >= 19 and 20*(1+ge) <= 1+n
    both = majority(anchor,subsets)
    check(set(drops) == {c for c,_,_ in anchor}, "Chromosome omissions")
    passed = [span for c,span in both.items() if all(float(drops[c][m+"_expected"]) >
              float(drops[c][m+"_observed"]) for m in ("all","tv"))]
    return dict(priority=votes["priority"],density=votes["density"],peers=n,ge=ge,rank=rank,
                exceptional=int(qualified),common=encode(both.values()),outside=encode(passed))


def earlier(r):
    if r["segments"] != "none":
        return "segments"
    if r["saved"] != "none":
        return "screen"
    return "roster" if r["scope"] != "none" else "unlocated"


def evaluate(folder):
    draws, refs, drops = defaultdict(list), defaultdict(list), defaultdict(dict)
    for r in read(folder/"draws.tsv"):
        draws[key(r["id1"],r["id2"])].append(r)
    for r in read(folder/"references.tsv"):
        refs[key(r["a"],r["b"])].append(r)
    for r in read(folder/"without.tsv"):
        drops[key(r["a"],r["b"])][int(r["chrom"])] = r
    families = {r["id"]:r["group"] for r in read(folder/"families.tsv")}
    results = []
    for r,s in zip(read(folder/"plan.tsv"), read(folder/"scores.tsv"), strict=True):
        a,b = r["a"],r["b"]
        pair = key(a,b)
        check((a,b) == (s["a"],s["b"]), "Plan alignment")
        scored = s["status"] == "scored"
        hold = r["skeleton_hold"] == "1" or s["identity"] == "1" or s["alleles"] == "check_identity"
        if scored:
            ratio,tv,z,z_tv = (float(s[v]) for v in ("ratio","ratio_tv","z","z_tv"))
            hold |= min(ratio,tv) < .62
            check((z>=4.43 and z_tv>=2 and ratio<=.95) == bool(int(s["ordinary"])),pair)
            check((z>=1.5 and z_tv>=.5) == bool(int(s["wider"])),pair)
        metrics = dict(priority="NA",density="NA",peers="NA",ge="NA",rank="NA",
                       exceptional=0,common="none",outside="none")
        joint = s["joint"] == "1"
        if joint:
            metrics = evidence(s,draws.pop(pair),refs.pop(pair,[]),drops.pop(pair),families)
        ordinary = s["ordinary"] == "1" and scored and not hold
        stable = joint and metrics["priority"] >= MAJORITY
        automatic = stable and bool(metrics["exceptional"]) and s["wider"] == "1" and not hold
        proposed = automatic and metrics["outside"] != "none" and r["band"] == "near"
        results.append(dict(a=a,b=b,kind=r["kind"],band=r["band"],prior=earlier(r),
                            status="identity" if hold else s["status"],
                            genome=int(ordinary),wider=s["wider"] or "NA",joint=s["joint"] or "NA",
                            stable=int(stable) if scored else "NA",**metrics,
                            automatic=int(automatic),graph=int(proposed)))
    check(not draws and not refs and not drops, "Unmatched evidence")
    return results


def summaries(rows):
    for field in ("all","band","kind","prior"):
        for value in sorted({r.get(field,"target") for r in rows if r["kind"] != "control"}):
            part = [r for r in rows if r["kind"] != "control" and r.get(field,"target") == value]
            yield dict(group=field,value=value,planned=len(part),
                       scored=sum(r["status"] == "scored" for r in part),
                       **{c:sum(str(r[c]) == "1" for r in part)
                          for c in ("genome","wider","joint","stable","automatic","graph")})


if __name__ == "__main__":
    results = evaluate(OUT)
    save(OUT/"results.tsv",results)
    save(OUT/"summary.tsv",list(summaries(results)))
