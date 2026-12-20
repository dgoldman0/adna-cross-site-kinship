"""Check the saved study with Python alone. Optionally replay with the pinned engine."""
import argparse
from collections import Counter, defaultdict, deque
from itertools import combinations, pairwise, product
import json
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory

from study import HERE, ROOT, PAC, NINE, CODE, MERGED, TABLES, digest, key, read, require

OUT = HERE/"outputs"


def table(name):
    return read(OUT/(name+".tsv"))


def graph():
    records = table("inputs")
    files = {r["input_id"]:r for r in records}
    require(files["genetic_network"]["sha256"]==CODE and files["merged.jsonl"]["sha256"]==MERGED,"Code or panel")
    for f in TABLES:
        info = files[f.relative_to(ROOT).as_posix()]
        require(info["sha256"]==digest(f) and int(info["size_bytes"])==f.stat().st_size,f.name)
    edges = {(r["a"],r["b"]):r["panel"] for r in read(NINE/"links.tsv")}
    adj = {r["id"]:set() for r in read(NINE/"nodes.tsv")}
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    require(len(adj)==507 and len(edges)==180 and sum(not n for n in adj.values())==403,"Topology")
    return adj,edges


def distances(adj,x,removed=(),years=None):
    dist = {x:0}
    todo = deque([x])
    while todo:
        a = todo.popleft()
        for b in adj[a]:
            if b in dist or (a in removed and b in removed) or (years and years[a]<years[b]):
                continue
            dist[b] = dist[a]+1
            todo.append(b)
    return dist


def calendars(adj):
    people = {r["genetic_id"]:r for r in read(NINE/"people.tsv")}
    pac = {r["person"]:r for r in read(PAC/"people.tsv")}
    years = {x:float(r["mean_ce"]) for x,r in people.items()}
    years.update({x:float(r["date_ce"]) for x,r in pac.items()})
    bounds = {r["person"]:r for r in table("calendar")}
    dates = {r["person"]:r for r in table("dates")}
    require(years.keys()==adj.keys()==bounds.keys()==dates.keys(),"Date IDs")
    for x,r in dates.items():
        require(r["release"]==MERGED and (r["age_min"],r["age_max"])==("0","100"),"Calendar provenance")
        if x in people:
            low,high = int(people[x]["lo"]),int(people[x]["hi"])
        else:
            low,high = map(int,pac[x]["full_date"].split()[0].split("-"))
        require(low==int(r["early"]) and high==int(r["late"]),x)
        if x in ("GRO021.TW","RKF074.AG"):
            require(bounds[x]["kind"]=="hold" and bounds[x]["earliest"]=="NA",x)
        else:
            require((int(bounds[x]["earliest"]),int(bounds[x]["latest"]))==(low-100,high),x)
    return years


def network(adj,edges,years):
    expect = {(x,y):d-1 for x in adj for y,d in distances(adj,x).items() if x<y and d>1}
    choices = table("candidates")
    require(len(choices)==len(expect)==645,"Candidate set size")
    require({(r["a"],r["b"]):int(r["intermediaries"]) for r in choices}==expect,"Shortest distances")
    paths = defaultdict(set)
    for r in table("paths"):
        p = tuple(json.loads(r["path"]))
        edge = r["a"],r["b"]
        require((p[0],p[-1])==edge and len(set(p))==len(p)==expect[edge]+2 and p not in paths[edge],edge)
        require(all(y in adj[x] for x,y in pairwise(p)),edge)
        for k in ("forward_mass","reverse_mass","joint_mass"):
            require(0<=float(r[k])<=1,"Temporal probability")
        if float(r["continuous_cm"])>0:
            require(float(r["continuous_cm"])>=4 and int(r["start_bp"])<int(r["end_bp"]) and
                    len(json.loads(r["references"]))==len(p)-1,"Continuous interval")
        paths[edge].add(p)
    for r in choices:
        ps = paths[r["a"],r["b"]]
        separate = any(set(p[1:-1]).isdisjoint(q[1:-1]) for p,q in combinations(ps,2))
        require(int(r["shortest_paths"])==len(ps) and int(r["disjoint"])==separate and
                tuple(json.loads(r["best_path"])) in ps,"Route summary")
    hidden = table("hidden")
    require(len(hidden)==180 and {(r["a"],r["b"]):r["source"] for r in hidden}==edges,"Hidden set")
    for r in hidden:
        a,b = edge = r["a"],r["b"]
        d = distances(adj,a,edge).get(b)
        t = [dd[y] for x,y in (edge,edge[::-1]) if y in (dd:=distances(adj,x,edge,years))]
        require(r["directed"]==(str(min(t)-1) if t else "NA") and
                r["minimum"]==(str(d-1) if d else "NA"),"Hidden reach")
        if d:
            p = json.loads(r["best_path"])
            require(len(p)==d+1 and p[0]==a and p[-1]==b and
                    all(y in adj[x] and {x,y}!=set(edge) for x,y in pairwise(p)),edge)
        for rank in ("evidence_rank","rank"):
            value = r[rank]
            credit = 0
            if d and d<=3:
                credit = min(1,max(0,(26-int(value))/int(r[rank+"_ties"])))
            else:
                require(value=="NA","Out-of-range rank")
            require(credit==float(r[rank+"_credit"]),"Review credit")
    require(sum(r["matches_hidden"]=="1" for r in hidden)==87 and
            all(r["minimum"]=="1" or r["matches_hidden"]=="0" for r in hidden),"Hidden segments")
    require(isclose(sum(float(r["evidence_rank_credit"]) for r in hidden),185/3)
            and sum(float(r["rank_credit"]) for r in hidden)==61,"Fixed review capacity")
    by_id = {x:group for edge,group in edges.items() for x in edge}
    summary = table("summary")
    require(len(summary)==16,"Summary rows")
    for r in summary:
        name = r["source"]
        subset = [h for h in hidden if name=="pooled" or h["source"]==name]
        limit = 507 if r["maximum"]=="all" else int(r["maximum"])
        targets = [c for c in choices if int(c["intermediaries"])<=limit and
                   (name=="pooled" or by_id[c["a"]]==name)]
        def close(person, field):
            return person[field]!="NA" and int(person[field])<=limit
        hits = [h for h in subset if close(h,"minimum")]
        require([int(r[k]) for k in ("candidates","disjoint","tested","recovered","directed","matched")]==
                [len(targets),sum(int(t["disjoint"]) for t in targets),len(subset),len(hits),
                 sum(close(h,"directed") for h in subset),sum(int(h["matches_hidden"]) for h in hits)],name)
        if limit==2:
            require(all(isclose(float(r["first25_"+k]),sum(float(h[j+"_credit"]) for h in hits))
                        for k,j in (("dated","rank"),("evidence","evidence_rank"))),name)


def block(r):
    return r["hidden_a"],r["hidden_b"]


def families(adj,edges):
    p = {r["person"]:r for r in read(PAC/"people.tsv")}
    data = {(r["mode"],*key(r)):float(r["total8"]) for r in read(PAC/"pairs.tsv")}
    def check(r,left,right):
        cells = {(x,y):data[r["mode"],*sorted((x,y))] for x,y in product(left,right)}
        chosen = min(cells,key=lambda k:(-cells[k],sorted(k)))
        require(chosen==(r["a"],r["b"]) and float(r["maximum"])==cells[chosen] and
                int(r["cells"])==len(cells),"Strongest observed pair")
        for field,remaining in (("mean_without_max",[v for k,v in cells.items() if k!=chosen]),
                                ("mean_without_people",[v for k,v in cells.items() if set(k).isdisjoint(chosen)])):
            require(isclose(float(r[field]),sum(remaining)/len(remaining)) if remaining else r[field]=="NA",field)
    bridges = {e for e,group in edges.items() if group=="pacific" and e[1] not in distances(adj,e[0],e)}
    sides,peers = defaultdict(set),defaultdict(list)
    for r in table("members"):
        sides[block(r),r["side"]].add(r["person"])
    for r in table("peers"):
        peers[block(r),r["mode"]].append(r)
    groups = table("groups")
    require(len(groups)==63 and {(block(r),r["mode"]) for r in groups}==
            set(product(bridges,("all","ts","tv"))),"Control coverage")
    for r in groups:
        e = block(r)
        left,right = sides[e,"left"],sides[e,"right"]
        require({frozenset(left),frozenset(right)}=={frozenset(distances(adj,x,e)) for x in e},e)
        require(len(left)==int(r["left"]) and len(right)==int(r["right"]) and len(left)>=len(right),e)
        check(r,left,right)
        require(int(r["strongest_hidden"])==({r["a"],r["b"]}==set(e)),e)
        tree = json.loads(r["tree"])
        require(tree[0]==[r["a"],r["b"]] and len(tree)==len(left)+len(right)-1,e)
        seen = set(tree[0])
        for x,y in tree[1:]:
            require(x in seen and y not in seen and y in adj[x] and {x,y}!=set(e),e)
            seen.add(y)
        require(seen==left|right and 0<=float(r["tree_mass"])<=float(r["pair_mass"])<=1,e)
        controls = peers[e,r["mode"]]
        blocked = {p[x]["family"] for x in left|right}
        require(len(controls)==int(r["substitutes"]),"Rank resolution")
        for c in controls:
            group = set(json.loads(c["group"]))
            other = {p[x]["family"] for x in group}
            require(len(group)==len(right) and not other&blocked and
                    {p[x]["island"] for x in right}=={p[x]["island"] for x in group},e)
            blocked.update(other)
            check(c,left,group)
        for field in ("maximum","mean_without_max","mean_without_people"):
            if controls and r[field]!="NA":
                rank = 1+sum(float(c[field])>=float(r[field]) for c in controls)
                require(int(r[field+"_rank"])==rank and float(r[field+"_fraction"])==rank/(1+len(controls)),field)
            else:
                require(r[field+"_rank"]==r[field+"_fraction"]=="NA",field)
    require(Counter(r["mode"] for r in groups if r["strongest_hidden"]=="1")==
            {"all":21,"ts":21,"tv":18},"Marker comparisons")
    require(sorted(int(r["substitutes"]) for r in groups if r["mode"]=="all" and r["right"]!="1")
            ==[0,2,3],"Group contrast")
    for mode in ("all","ts","tv"):
        case, = [r for r in groups if r["hidden_b"]=="I24613.AG" and r["mode"]==mode]
        require(case["pooled_triggers"]==case["late_triggers"]=="0" and case["substitutes"]=="20"
                and case["mean_without_max_rank"]=="1","Guam residual")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",type=Path)
    cli.add_argument("--collection",type=Path)
    args = cli.parse_args()
    adj,edges = graph()
    network(adj,edges,calendars(adj))
    families(adj,edges)
    print("Verified 507 calendars, 645 pairs, 180 masked links and all 63 split-by-scan comparisons.")
    if args.builder or args.collection:
        require(args.builder and args.collection,"Supply both external inputs")
        from run import run
        with TemporaryDirectory() as directory:
            other = Path(directory)/"reverse"
            run(args.builder,args.collection,other,True)
            require({f.name:digest(f) for f in other.iterdir()}==
                    {f.name:digest(f) for f in OUT.iterdir()},"Replay changed")
        print("Reverse replay reproduced every table byte for byte.")


if __name__=="__main__":
    main()
