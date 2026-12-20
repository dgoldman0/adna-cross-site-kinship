"""Replay the third-person search without writing to a portable release."""
import argparse
from collections import Counter
from pathlib import Path

from bridges import between, components, graph, key, overlay, suggestions
from plan import MERGED, OUT, POSITIVE, check, digest, read, save

OTHER = {
    "alternatives/jewish-exploratory.jsonl": "7008c5f73e510d18d3b136a9e95cf1049d30defce9327dc886de154d3df40607",
    "context/merged/pedigrees.jsonl": "974532a5a692a45a6ddcb60ee6de56fa7a8d874cfd5d50e3d362e26f697b5a1a",
}


def scenarios(folder, additions, controls):
    yield "main", []
    yield "main_test", additions
    yield "short", folder["short"]
    yield "short_test", folder["short"] + additions
    yield "control", controls
    # A separate diagnostic uses both archived relationships even when
    # automatic recovery falls short. Neither outer endpoint is supplied.
    yield "recorded", [key(*p) for p in POSITIVE[1:3]]


def summarize(members, edges, variants, additions, controls):
    base = graph(members, edges)
    original = suggestions(base)
    rows, follow = [], []
    dictionaries = {}
    for name, new in scenarios(variants, additions, controls):
        adj = overlay(base,new)
        paths = suggestions(adj)
        dictionaries[name] = paths
        group = set(components(adj).values())
        old = dictionaries[name[:-5]] if name.endswith("_test") else original
        targets = list(between(members,adj,"mediterranean","jewish"))
        counts = Counter(t[2] for t in targets)
        for a,b in sorted(paths.keys()-old.keys()):
            for person in sorted(paths[a,b]):
                follow.append(dict(scenario=name,a=a,via=person,b=b))
        rows.append(dict(scenario=name, additions=len(new), components=len(group),
                         isolated=sum(not v for v in adj.values()), candidates=len(targets),
                         groups=counts["groups"], extension=counts["extension"], isolates=counts["isolates"],
                         suggestions=len(paths), trios=sum(map(len,paths.values())),
                         new_pairs=len(paths.keys()-old.keys()), removed=len(old.keys()-paths.keys())))
    return rows,follow


def variants_and_arms(folder):
    return {label: [(r["a"],r["b"]) for r in read(folder/"extra.tsv") if r["set"] == label]
            for label in ("short","context")}


def decisions(folder):
    calls = read(folder/"results.tsv")
    both = {key(*p) for p in POSITIVE[1:3]}
    hits = [key(r["a"],r["b"]) for r in calls if r["graph"] == "1"]
    return ([p for p in hits if p not in {key(*r) for r in POSITIVE}], [p for p in hits if p in both])


def replay(base, out, complete):
    from genetic_network.model import Panel, decode
    from genetic_network.pedigrees.search import Layer

    for filename,sha in OTHER.items():
        check(digest(base/filename) == sha, filename)
    panel = Panel.read(base/"merged.jsonl")
    check(panel.digest == MERGED, "Merged release")
    extended = Panel.read(base/"alternatives/jewish-exploratory.jsonl")
    records = [decode(r) for r in (base/"context/merged/pedigrees.jsonl").read_text().splitlines()]
    members = {k: set(r["networks"]) for k,r in panel.people.items()}
    check(extended.people.keys() == {k for k,v in members.items() if "jewish" in v}, "Historical profiles")
    check(all(panel.people[i][k] == r[k] for i,r in extended.people.items()
              for k in ("date","site","assay","mean_ce")), "Version identity")
    edges = {key(l.a,l.b) for l in panel.links}
    main = {(key(l.a,l.b),l.span) for l in panel.links if l.ref.startswith("jewish/")}
    alt = {(key(l.a,l.b),l.span) for l in extended.links}
    check(main <= alt, "Changed primary intervals")
    short = sorted({p for p,_ in alt}-edges)
    check(len(short) == 4 and len(alt-main) == 5, "Short sensitivity")
    context = Layer(panel,records)
    extra = sorted({key(i,j) for i,v in context.adj.items() for j in v}-edges)
    variants = {"short":short,"context":extra}
    save(out/"extra.tsv",[dict(set=label,a=a,b=b) for label,links in variants.items() for a,b in links])
    save(out/"sensitivity_inputs.tsv",[dict(file=f,sha256=v) for f,v in OTHER.items()])
    additions,controls = decisions(OUT) if complete else ([],[])
    results,follow = [],[]
    for mode, reg, links in (("measured",[],edges),("with_context",records,edges | set(extra))):
        summaries,questions = summarize(members,links,variants,additions,controls)
        for (s,new), row in zip(scenarios(variants,additions,controls),summaries,strict=True):
            # Alternative links are adjacency only. Never intersect maps or promote a discovered arm.
            evidence = [dict(kind="arm",a=a,b=b,source="Study 9 adjacency test",release=panel.digest,
                             evidence="recorded" if s == "recorded" else "screen_segment",
                             markers=None,detection=None,
                             copy="unknown",parent="unknown") for a,b in new]
            trial = Layer(panel,reg + evidence)
            expected = suggestions(overlay(graph(members,links),new))
            actual = {(r["a"],r["b"],r["c"]) for r in trial.rank(via="*")}
            check(actual == {(a,b,c) for (a,c),v in expected.items() for b in v}, s)
            results.append(dict(mode=mode,**row))
        follow.extend(dict(mode=mode,**q) for q in questions)
    save(out/"networks.tsv",results)
    save(out/"questions.tsv",follow,"mode scenario a via b".split())
    print("Reconciled every third-person suggestion with the discovery engine.")
    for r in results[:6]:
        print(r)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collection",type=Path)
    cli.add_argument("--out",type=Path,default=OUT)
    cli.add_argument("--preview",action="store_true")
    args = cli.parse_args()
    replay(args.collection,args.out,not args.preview)
