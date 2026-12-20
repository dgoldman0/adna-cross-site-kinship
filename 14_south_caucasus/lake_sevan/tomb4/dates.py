"""Count compatible joint birth assignments for the exact twenty recorded graphs."""
from itertools import accumulate, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cohort import TRIO, read, require

BASE = Path(__file__).resolve().parents[1]/"outputs"


def bounds(edges):
    # Projection of integer difference constraints. The shortest path i->j
    # gives the tight upper bound on the birth year of j minus that of i.
    vertices = sorted(set("ABC").union(*(set(e) for e in edges)))
    limit = {(i,j): (0 if i==j else float("inf")) for i in vertices for j in vertices}
    for i,j in edges:
        limit[i,j] = 60
        limit[j,i] = -12
    for k,i,j in product(vertices, repeat=3):
        limit[i,j] = min(limit[i,j], limit[i,k]+limit[k,j])
    require(all(limit[k,k] == 0 for k in vertices), "Impossible pedigree")
    return limit


def compatible(limit, times):
    a,b,c = times
    prefix = list(accumulate(c.weights,initial=0))
    n = 0
    for av,x in enumerate(a.weights, a.first):
        for bv,y in enumerate(b.weights, b.first):
            if -limit["B","A"] <= bv-av <= limit["A","B"]:
                lo = max(c.first, av-limit["C","A"], bv-limit["C","B"])
                hi = min(c.last, av+limit["A","C"], bv+limit["B","C"])
                if lo <= hi:
                    n += x*y*(prefix[hi-c.first+1]-prefix[lo-c.first])
    return n


def calendar():
    from genetic_network.chronology import Birth, chain_mass, forward
    people = {r["master_id"]:r for r in read(BASE/"people.tsv")}
    sources = {r["master_id"]:r for r in read(BASE/"source_review.tsv")}
    dates = [(int(people[k]["early"]),int(people[k]["late"])) for k in TRIO]
    original = [tuple(-int(y) for y in sources[k]["original_date"].split()[0].split("-")) for k in TRIO]
    models = read(BASE/"models.tsv")
    for name,years in (("archive",dates),("publication",original)):
        for lo,hi in ((0,100),(15,60)):
            times = tuple(Birth.observed(x,y,lo,hi) for x,y in years)
            total = times[0].size*times[1].size*times[2].size
            given = chain_mass(times[:2],(forward(),))*total
            require(given.denominator == 1 and given > 0, "Mother and son")
            for r in models:
                edges = [tuple(x.split(">")) for x in r["transmissions"].split(",") if x != "none"]
                denominator = int(given) if ("A","B") in edges else total
                accept = compatible(bounds(edges),times)
                require(0 <= accept <= denominator, "Assignment count")
                if name == "archive" and lo == 0:
                    require((accept > 0) == (r["dates"] == "1"), "Birth feasibility changed")
                yield dict(source=name,age_min=lo,age_max=hi,model=r["model"],all_assignments=total,
                           denominator=denominator,compatible=accept,fraction=round(accept/denominator,10))
