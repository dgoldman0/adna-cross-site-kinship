"""Offline, standard-library audit of the released evidence and observed statistics."""
from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache
from hashlib import sha256
from itertools import combinations

from tables import HERE, MERGED, OUT, check, digest, pair, rows

INPUTS = "ec4db7e0c35aa16ace099695555f158183b0ab12bec1a7b274c83c19ce46a8ba"
RECORD = "4a5b3927a3d18708a3e639f373d24435ae8b66bcf54bf073963cb3b4d8fae940"


def lock():
    return sha256("".join(p.name+":"+digest(p)+"\n" for p in sorted(OUT.glob("*.tsv"))).encode()).hexdigest()


def sources():
    check(digest(OUT/"inputs.tsv") == INPUTS, "source register")
    for r in rows("inputs"):
        key, path = r["input_id"].split("/",1)
        check(len(r["sha256"]) == 64 and r["public_source_accession"], path)
        if key == "study":
            check(digest(HERE.parent/path) == r["sha256"], path)
        if path == "merged.jsonl":
            check(r["sha256"] == MERGED, path)
    aligned = rows("alignment")
    check(sum(int(r["source_rows"]) for r in aligned) == 501 and
          sum(int(r["exact_nonmissing"]) for r in aligned) == 372057301, "genotype order")
    for name in ("continuity","family_calibration","reach_calibration","site_check","exchange","bridge_check"):
        for r in rows(name):
            check(int(r["draws"]) == 9999 and 0 <= int(r["as_large"]) <= 9999 and
                  int(r["low"]) <= int(r["high"]) and
                  Decimal(r["upper_tail"]) == Decimal(int(r["as_large"])+1)/10000, name)


def endpoints(entries):
    return {r[k] for r in entries for k in ("a","b")}


def direct(P, E, L):
    check(len(P) == 507 and sum(bool(r["family"]) for r in P.values()) == 120, "roster")
    check(len(E) == 25653 and len(L) == 696, "entry counts")
    counts, tested = Counter(), Counter()
    for model, rows_ in [("frozen",E), ("local",L)]:
        seen = set()
        for r in rows_:
            k = (r["seed"],r["person"])
            check(k not in seen and r["person"] in P and r["a"] < r["b"] and
                  r["grid"] == r["a"][0]+r["b"][0], k)
            check(float(r["minimum_z"]) >= 2.5 and float(r["minimum_tv_z"]) > 0
                  and min(float(r[x]) for x in ("gain","tv_gain")) > 0
                  and float(r["peak_min"]) >= .5, k)
            seen.add(k)
            counts[model,r["grid"],r["person"]] += 1
    for r in rows("opportunities"):
        k = r["model"],r["grid"],r["person"]
        n,a,b,e = [int(r[x]) for x in ("tried","adequate","both","entries")]
        check(n >= a >= b >= e == counts[k], k)
        tested[k[0],"tried"] += n
        tested[k[0],"adequate"] += a
    check(tested == {("frozen","tried"):20946705,("frozen","adequate"):19282076,
                     ("local","tried"):4957800,("local","adequate"):3857721}, "testability")
    for r in rows("controls"):
        check(int(r["sampled"]) >= int(r["adequate"]) >= int(r["planted"]) >
              int(r["original"]), r)
    keys = {(r["seed"],r["person"]) for r in L}
    retained = [r for r in E if not P[r["person"]]["family"] or (r["seed"],r["person"]) in keys]
    cohorts = dict(full=E, retained=retained, pacific_local=L,
                   original=[r for r in E if int(P[r["person"]]["block"]) < 10],
                   pacific=[r for r in E if P[r["person"]]["family"]],
                   other=[r for r in E if not P[r["person"]]["family"]],
                   pacific_retained=[r for r in retained if P[r["person"]]["family"]])
    for r in rows("direct"):
        g = cohorts[r["test"]]
        ids = {v["person"] for v in g}
        check((len(g),len(endpoints(g)),len(ids),len({P[i]["component"] for i in ids}),
               sum(int(P[t["person"]]["block_size"])>1 for t in g)) ==
              tuple(int(r[k]) for k in ("entries","participants","people","components","movable")), r)
    return cohorts


def graph(P, cohorts):
    arms = {pair(r["a"],r["b"]):r for r in rows("arms")}
    check(len(arms) == 234 and sum(bool(int(r["spans"])) for r in arms.values()) == 180, "arms")
    adj = defaultdict(set)
    for x,y in arms:
        adj[x].add(y)
        adj[y].add(x)
    for x in P:
        seen, todo = set(), [x]
        while todo:
            i = todo.pop()
            if i not in seen:
                seen.add(i)
                todo.extend(adj[i])
        check(len(seen) == int(P[x]["size"]) and all(P[i]["component"] == P[x]["component"] for i in seen), x)

    @lru_cache(None)
    def valid(path):
        # Work backwards from the destination, retaining compatible birth ranges.
        if any(P[x]["date"] != "burial" for x in path):
            return False
        def bounds(x):
            return int(P[x]["early"])-100,int(P[x]["late"])
        ranges = [bounds(path[-1])]
        for a,b in reversed(list(zip(path,path[1:]))):
            info = arms[pair(a,b)]
            lag = [(-180,180)]
            if info["evidence"] == "parent_child":
                lag = []
                if info["parent"] != b:
                    lag.append((-60,-12))
                if info["parent"] != a:
                    lag.append((12,60))
            lo, hi = bounds(a)
            options = [(max(lo,x+m),min(hi,y+n)) for x,y in ranges for m,n in lag]
            ranges = [(x,y) for x,y in options if x <= y]
        return bool(ranges)

    routes = {(r["a"],r["b"]): r for r in rows("routes")}
    check(len(routes) == 717, "route count")
    paths = defaultdict(set)
    frontier = {(x,) for x in P}
    for depth in range(1,4):
        frontier = {(*p,x) for p in frontier for x in adj[p[-1]] if x not in p}
        for p in frontier:
            k = (p[0],p[-1])
            if k[0] < k[1] and (not paths[k] or len(next(iter(paths[k]))) == len(p)):
                paths[k].add(p)
    check(paths.keys() == routes.keys(), "reachability")
    for k,v in paths.items():
        good = [p for p in v if valid(p)]
        two = any(set(p[1:-1]).isdisjoint(q[1:-1]) for p,q in combinations(good,2))
        r = routes[k]
        check((len(v),len(good),int(two),len(next(iter(v)))-1) ==
              tuple(int(r[x]) for x in ("shortest","feasible","disjoint","steps")), k)
    for r in rows("reach"):
        donors = defaultdict(set)
        for e in cohorts[r["test"]]:
            donors[e["person"]].update([e["a"],e["b"]])
        found, disjoint, older = set(), set(), set()
        for v in routes.values():
            if int(v["steps"]) > int(r["steps"]) or not int(v["feasible"]):
                continue
            for a,b in [(v["a"],v["b"]),(v["b"],v["a"])]:
                comps = {(x,b) for x in donors[a] - donors[b]}
                found |= comps
                if int(v["disjoint"]):
                    disjoint |= comps
                if int(P[b]["late"]) < int(P[a]["early"]):
                    older |= comps
        check((len(found),len(disjoint),len(older),len({x for x,_ in found}),len({b for _,b in found})) ==
              tuple(int(r[k]) for k in ("cumulative","disjoint","earlier","participants","targets")),r)
    return valid


def intervals(P, cohorts, valid):
    def bounds(r):
        return int(r["start_bp"]),int(r["end_bp"]),Decimal(r["start_cm"]),Decimal(r["end_cm"])
    windows = {r["window"]:r for r in rows("windows")}
    segments = defaultdict(list)
    for r in rows("spans"):
        for a,b in [(r["a"],r["b"]),(r["b"],r["a"])]:
            segments[a,r["chrom"]].append((b,bounds(r)))
    actual = {(r["seed"],r["origin"],r["target"]): r for r in rows("continuations")}
    check(len(actual) == 16524, "continuation count")
    original = {(r["seed"],r["person"]) for r in cohorts["original"]}
    retained = {(r["seed"],r["person"]) for r in cohorts["retained"]}
    all_hits = {(r["seed"],r["person"]) for r in cohorts["full"]}
    counts = defaultdict(set)
    historical = 0
    for r in cohorts["full"]:
        a, s, c = r["person"],r["seed"],r["chrom"]
        w = windows[r["window"]]
        check(c == w["chrom"], s)
        totals = defaultdict(Counter)
        def follow(p, span, ordered):
            x,y,l,h = span
            for next_,(u,v,b,e) in segments[p[-1],c]:
                if next_ in p or x >= v or y <= u or min(h,e)-max(l,b) < 4:
                    continue
                q = (*p,next_)
                order = ordered and Decimal(P[next_]["mean"]) <= Decimal(P[p[-1]]["mean"])
                ok = valid(q)
                if ok or order:
                    t = totals[next_]
                    t["feasible"] += ok
                    t["ordered"] += order
                    t["multi"] |= int(ok and len(q)>2)
                    follow(q, (max(x,u),min(y,v),max(l,b),min(h,e)), order)
        follow((a,),bounds(w),True)
        for target,t in totals.items():
            z = actual.pop((s,a,target))
            both = (s,target) in all_hits
            survives = (s,a) in retained
            earlier = int(P[target]["late"]) < int(P[a]["early"])
            check(all(t[k] == int(z[k]) for k in ("feasible","ordered","multi")) and
                  (both,survives,earlier,(s,target) in retained) ==
                  tuple(bool(int(z[k])) for k in ("destination","retained","older","destination_retained")), z)
            if (s,a) in original:
                historical += t["ordered"]
            for key, keep in dict(original_mean=(s,a) in original and t["ordered"],
                                  original_joint=(s,a) in original and t["feasible"],
                                  full_mean=t["ordered"],full_joint=t["feasible"],
                                  retained_joint=survives and t["feasible"],two_or_more_links=t["multi"],
                                  wholly_earlier=earlier and t["feasible"],both_direct=both and t["feasible"],
                                  retained_both_direct=survives and (s,target) in retained and t["feasible"],
                                  retained_earlier=survives and earlier and t["feasible"],
                                  retained_two_links=survives and t["multi"]).items():
                if keep:
                    counts[key].update([r["a"],r["b"]])
    check(not actual and historical == 110, "archived directed paths")
    # Distinguish following a link to a new person from finding another
    # window at a person already matched through some modern partner.
    for label, expected in [("full",(4561,704,101,74,64,8)), ("retained",(476,263,75,4,4,1))]:
        direct = {(r[k],r["person"]) for r in cohorts[label] for k in ("a","b")}
        new, early = set(), set()
        for r in rows("continuations"):
            if int(r["feasible"]) and (label == "full" or int(r["retained"])):
                for k in ("a","b"):
                    candidate = r[k],r["target"]
                    if candidate not in direct:
                        new.add(candidate)
                        if int(r["older"]):
                            early.add(candidate)
        def sizes(g):
            return len(g),len({x for x,_ in g}),len({y for _,y in g})
        check(sizes(new)+sizes(early) == expected,label)
    part = rows("participants")
    check(len(part) == 1916 and sum(int(r["partners"])==0 for r in part)==229,"modern roster")
    cal = {r["test"]:r for r in rows("continuity")}
    for k,g in counts.items():
        check({r["person"] for r in part if r[k] == "1"} == g and len(g) == int(cal[k]["observed"]), k)
    check(cal["original_mean"]["as_large"]=="2253" and cal["full_joint"]["as_large"]=="969",
          "registered reference")


def family(cohorts):
    aggregate = defaultdict(set)
    for label,source in [("recorded","full"),("recorded_retained","retained"),("prior","full")]:
        people = defaultdict(list)
        for e in cohorts[source]:
            people[e["person"]].append(e)
        for r in rows("family_results"):
            if r["test"] != label:
                continue
            evidence = defaultdict(list)
            for i in r["members"].split(","):
                for e in people[i]:
                    for x in (e["a"],e["b"]):
                        evidence[x].append(e)
            observed = Counter()
            for x, g in evidence.items():
                first = min(g,key=lambda e: (-float(e["minimum_z"]),-float(e["gain"]),e["person"],e["seed"]))
                rest = [e for e in g if e["person"] != first["person"]]
                for k, condition in [("any",True),("remaining",rest),
                                     ("different_chromosome",any(e["chrom"] != first["chrom"] for e in rest)),
                                     ("same_pair_window", len({e["seed"] for e in g}) < len(g))]:
                    if condition:
                        aggregate[label,k].add(x)
                        observed[k] += 1
            check(all(observed[k] == int(r[k]) for k in
                      ["any","remaining","different_chromosome","same_pair_window"]),r)
    for r in rows("family_calibration"):
        k = (r["test"],r["measure"])
        if k in aggregate:
            check(int(r["observed"]) == len(aggregate[k]),r)


def bridges(P, cohorts):
    shared = {(r["model"],r["seed"]):r for r in rows("shared_starts")}
    for model, comparison in [("frozen","full"),("retained","retained")]:
        groups = defaultdict(list)
        for r in cohorts[comparison]:
            groups[r["seed"]].append(r)
        cases = Counter()
        for s,g in groups.items():
            for u,v in combinations(g,2):
                a,b = pair(u["person"],v["person"])
                if P[a]["component"] != P[b]["component"]:
                    check((model,s) in shared, s)
                    kind = ("interpanel" if bool(P[a]["family"]) != bool(P[b]["family"])
                            else "pacific" if P[a]["family"] else "other")
                    connected = int(min(int(P[a]["size"]),int(P[b]["size"])) > 1)
                    cases[kind,connected,u["window"],a,b] += 1
        expected = Counter((k,v) for k,v,_,_,_ in cases)
        for r in rows("markers"):
            if r["model"] == model:
                check(expected.pop((r["panel"],int(r["linked"]))) == int(r["tried"]),r)
        check(not expected, "marker groups")
    marker = rows("marker_retained")
    for r in marker:
        check(cases[r["panel"],int(r["linked"]),r["window"],r["a"],r["b"]] == int(r["retained"])
              and int(r["n"])>=100 and int(r["tv"])>=20 and float(r["z"])>=3 and float(r["ztv"])>=2
              and min(float(r["gain"]),float(r["tv_gain"]))>0, r)
    check(len(marker) == 2640 and sum(int(r["observed"]) for r in rows("bridge_cells"))==24,
          "reserved markers")


if __name__ == "__main__":
    sources()
    people = {r["person"]:r for r in rows("people")}
    groups = direct(people, rows("entries"), rows("local"))
    possible = graph(people, groups)
    intervals(people, groups, possible)
    family(groups)
    bridges(people, groups)
    check(lock() == RECORD, "compact output digests")
    print("Study 12 verified. 507 histories, 1,916 participants, 20,946,705 comparisons.")
