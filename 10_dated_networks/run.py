"""Replay the registered masked searches from compact public records."""
import argparse
from copy import copy
from itertools import pairwise,product
import json
from pathlib import Path
from time import monotonic

from study import setup, cohort, calendar_rows, require


def directed(panel, edge):
    from genetic_network.engine import routes
    trial = copy(panel)
    trial.links = [r for r in panel.links if {r.a,r.b} != set(edge)]
    return min((len(r.people)-2 for start in edge for r in routes(trial,{},root=start)
                if r.last in edge and r.last!=start),default="NA")


def recovered_interval(original, routes):
    """Only after hiding and ranking, test every shared interval against the original."""
    from genetic_network.reconsider import pair
    for r in routes:
        intervals = [v.span for v in original.links[pair(r["a"],r["b"])]]
        for a,b in pairwise(json.loads(r["path"])):
            intervals = [common for s in intervals for link in original.links[pair(a,b)]
                         if (common:=s.intersect(link.span,original.panel.minimum))]
            if not intervals:
                break
        if intervals:
            return 1
    return 0


def masked(panel, source, times, reverse):
    from genetic_network.pedigrees.chains import search
    from genetic_network.pedigrees.search import Layer
    original = Layer(panel)
    cache = {}
    results = []
    for edge in sorted(source,reverse=reverse):
        g = Layer(panel,hide=[edge])
        require(not g.links.get(edge) and edge[1] not in g.adj[edge[0]],"Hidden edge")
        # Deleting one link cannot change the observations along any surviving path.
        rows, routes = search(g,times,2,cache=cache)
        hit = next((r for r in rows if (r["a"],r["b"])==edge),None)
        if hit:
            witness = [r for r in routes if (r["a"],r["b"])==edge]
        else:
            extra,witness = search(g,times,None,endpoints=edge,cache=cache)
            hit = extra[0] if extra else {}
        record = dict(a=edge[0],b=edge[1],source=source[edge],minimum=hit.get("intermediaries","NA"),
                      directed=directed(panel,edge), choices=len(rows), paths=len(witness),
                      disjoint=hit.get("disjoint",0), joint_mass=hit.get("joint_mass","NA"),
                      continuous=hit.get("continuous_cm","NA"), best_path=hit.get("best_path","NA"))
        for field in ("evidence_rank","rank"):
            rank = ties = "NA"
            credit = 0
            if hit and hit["intermediaries"]<=2:
                rank = hit[field]
                ties = sum(r[field]==rank for r in rows)
                credit = min(1,max(0,(26-rank)/ties))
            record.update({field:rank,field+"_ties":ties,field+"_credit":credit})
        record["matches_hidden"] = recovered_interval(original,witness)
        results.append(record)
    return sorted(results,key=lambda r:(r["a"],r["b"]))


def summarize(candidates,hidden,people):
    for group in ["pooled","jewish","mediterranean","pacific"]:
        pairs = [r for r in candidates if group=="pooled" or people[r["a"]]==group]
        tests = [r for r in hidden if group=="pooled" or r["source"]==group]
        for k in (1,2,3,"all"):
            def eligible(v):
                return v!="NA" and (k=="all" or v<=k)
            subset = [r for r in pairs if eligible(r["intermediaries"])]
            hits = [r for r in tests if eligible(r["minimum"])]
            yield dict(source=group,maximum=k,candidates=len(subset),
                       disjoint=sum(r["disjoint"] for r in subset),tested=len(tests),recovered=len(hits),
                       directed=sum(eligible(r["directed"]) for r in tests),
                       matched=sum(r["matches_hidden"] for r in hits),
                       first25_evidence=sum(r["evidence_rank_credit"] for r in hits) if k==2 else "NA",
                       first25_dated=sum(r["rank_credit"] for r in hits) if k==2 else "NA")


def family_checks(panel, people, scores, screens, links, times, reverse):
    from genetic_network.pedigrees.groups import compare, component
    from genetic_network.pedigrees.search import Layer
    from genetic_network.reconsider import pair
    cov = {x:dict(family=r["family"],stratum=r["island"],markers=r["markers"]) for x,r in people.items()}
    results,donors,members = [],[],[]
    for edge in sorted(links,reverse=reverse):
        trial = Layer(panel,hide=[edge])
        if edge[1] in component(trial.adj,edge[0]):
            continue
        comparisons, background, sides = compare(trial,times,edge,scores,cov)
        left,right = [[r["person"] for r in sides if r["side"]==s] for s in ("left","right")]
        pairs = {pair(a,b) for a,b in product(left,right)}
        require(pairs.intersection(links)=={edge},"Expected a single recorded bridge")
        identity = dict(hidden_a=edge[0],hidden_b=edge[1])
        counts = dict(pooled_triggers=len(pairs & screens[0]),late_triggers=len(pairs & screens[1]))
        for r in comparisons:
            results.append(dict(**identity,**counts,strongest_hidden=int(pair(r["a"],r["b"])==edge),**r))
        donors.extend(dict(**identity,**r) for r in background)
        members.extend(dict(**identity,**r) for r in sides)
    def order(r):
        return (r["hidden_a"],r["hidden_b"],r.get("mode",""),r.get("group",""),r.get("person",""))
    return [sorted(table,key=order) for table in (results,donors,members)]


def run(builder,collection,out,reverse=False):
    start = monotonic()
    require(not out.exists(),"Use a fresh output directory")
    panel,pacific,records,source = setup(builder,collection)
    from genetic_network.chronology import calendar, inventory
    from genetic_network.pedigrees.chains import search, FIELDS, PATH
    from genetic_network.pedigrees.search import Layer
    from genetic_network.workflow import export
    people, scores, screens, links = cohort(pacific)
    dates = list(calendar_rows(panel,people))
    times,audit = calendar(panel.people,dates=dates,release=panel.digest)
    require({p for p,t in times.items() if t is None}=={"GRO021.TW","RKF074.AG"},"Date holds")
    graph = Layer(panel)
    candidates, paths = search(graph,times,None)
    main = [r for r in candidates if r["intermediaries"]<=2]
    require(main==search(graph,times)[0],"Default depth")
    hidden = masked(panel,source,times,reverse)
    groups = {}
    for edge,name in source.items():
        for x in edge:
            require(groups.setdefault(x,name)==name,"Cross-map link")
    summary = list(summarize(candidates,hidden,groups))
    families,donors,sides = family_checks(pacific,people,scores,screens,links,times,reverse)
    export({"inputs":(records,None),"dates":(dates,None),"calendar":(list(inventory(times,audit)),None),
            "candidates":(candidates,FIELDS),"paths":(paths,PATH),"hidden":(hidden,None),
            "summary":(summary,None),"groups":(families,None),"peers":(donors,None),
            "members":(sides,None)},out)
    print(f"{len(candidates)} candidate pairs, {len(hidden)} hidden links, "
          f"{len(families)//3} Pacific splits in {monotonic()-start:.2f} seconds.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",required=True,type=Path)
    cli.add_argument("--collection",required=True,type=Path)
    cli.add_argument("--out",required=True,type=Path)
    cli.add_argument("--reverse",action="store_true")
    run(**vars(cli.parse_args()))
