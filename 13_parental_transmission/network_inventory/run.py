"""Reconcile all registered parent–child records and inventory family interval overlaps."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from interval_review import AADR, K3, archive, cli, local, read, registry, write


def representations(anno, ind, pins):
    manifest = K3/"outputs/inputs.tsv"
    local(manifest, pins)
    h = {r["input_id"]: r["sha256"] for r in read(manifest)}
    for p in (anno, ind):
        archive(p, p.name, AADR, pins, h[p.name])
    ids = {line.split()[0] for line in ind.read_text().splitlines()}
    person, passes = {}, defaultdict(set)
    with anno.open(encoding="utf-8-sig") as f:
        data = csv.reader(f, delimiter="\t")
        header = next(data)
        ident, assay, assessment = (header.index(x) for x in ("Individual ID", "Data type", "ASSESSMENT"))
        for row in data:
            if row[ident] in ("", ".."):
                continue
            assert row[0] not in person
            person[row[0]] = row[ident]
            if row[0] in ids and row[assay]=="Shotgun.diploid" and row[assessment]=="Pass":
                passes[row[ident]].add(row[0])
    return {g: ",".join(sorted(passes[p])) or "none" for g,p in person.items()}


def components(edges):
    graph = defaultdict(set)
    for a,b in edges:
        graph[a].add(b)
        graph[b].add(a)
    groups = {}
    for a in graph:
        if a not in groups:
            group, todo = set(), [a]
            while todo:
                g = todo.pop()
                if g not in group:
                    group.add(g)
                    todo.extend(graph[g]-group)
            groups.update(dict.fromkeys(group, frozenset(group)))
    return groups


def intersections(ids, links, held, kin, evidence):
    by_source = defaultdict(list)
    for g in ids:
        for who, r in links[g]:
            if who in ids:
                continue
            by_source[r["kind"], who, r["map_id"], r["span"][0]].append((g, r))
    for (kind,who,grid,ch), items in sorted(by_source.items()):
        for (a,r),(b,s) in combinations(items, 2):
            if a == b:
                continue
            x,y = r["span"], s["span"]
            left, right = max(x[1],y[1]), min(x[2],y[2])
            start, end = max(Decimal(x[3]),Decimal(y[3])), min(Decimal(x[4]),Decimal(y[4]))
            if right < left or end-start < 4:
                continue
            annotations = {}
            for suffix, member in (("a",a), ("b",b)):
                records = sorted(evidence.get(frozenset((member,who)), ())) if kind=="link" else []
                annotations["evidence_"+suffix] = " | ".join(k for k,_ in records) or "."
                annotations["citation_"+suffix] = " | ".join(s for _,s in records) or "."
            yield dict(kind=kind, outside=who, member_a=a, member_b=b,
                       source_a=r.get("ref",r.get("seed")), source_b=s.get("ref",s.get("seed")),
                       map_id=grid, chrom=ch, start_bp=left, end_bp=right, start_cm=start, end_cm=end,
                       length_cm=end-start, family_component=int(who in kin),
                       any_hold=int(bool(held.intersection((*ids,who)))), **annotations)


def run(args):
    assert __debug__
    pins = []
    for path in (HERE/"DESIGN.md", HERE/"run.py", HERE.parent/"interval_review.py",
                 K3/"paternal_chr2/cohort.py"):
        local(path, pins)
    arms, rel = registry(args.release, pins, ("context/merged/pedigrees.jsonl",
                         "context/merged/relationships.tsv", "merged.jsonl", "manifest.tsv"))
    direct = representations(args.anno, args.ind, pins)
    for i in ("I3388", "I3949", "I3950", "I6714"):
        assert direct[i+".SG"] == i+".DG"
    people, links, count = {}, defaultdict(list), Counter()
    with (args.release/"merged.jsonl").open() as f:
        for r in map(json.loads, f):
            kind = r["kind"]
            count[kind] += 1
            if kind=="person":
                people[r["id"]] = r
            elif kind=="link":
                links[r["a"]].append((r["b"],r))
                links[r["b"]].append((r["a"],r))
            elif kind=="entry":
                links[r["origin"]].append((",".join(sorted((r["a"],r["b"]))),r))
    sources = Counter(r["role"] for r in read(args.release/"manifest.tsv"))
    assert len(people)==count["person"] and set(links)<=set(people)
    def pc(r):
        return tuple(sorted((r["a"],r["b"])))+(r["parent"],)
    recorded = [pc(r) for r in arms if r["evidence"]=="parent_child"]
    reported = [pc(r) for r in rel if r["relationship"]=="parent_child"]
    assert Counter(recorded)==Counter(reported)
    held = {r[k] for r in arms if r["evidence"]=="hold" for k in ("a","b")}
    evidence = defaultdict(list)
    for r in arms:
        evidence[frozenset((r["a"], r["b"]))].append((r["evidence"],r["source"]))
    close = [(r["a"], r["b"]) for r in rel if r["relationship"] in ("full_sibling","parent_child")]
    groups = components(close)
    parents, children = defaultdict(set), defaultdict(list)
    for a,b,p in recorded:
        if p!="unknown":
            assert p in (a,b)
            parents[a if b==p else b].add(p)
    assert max(map(len,parents.values()))==2
    for child, pair in sorted(parents.items()):
        if len(pair)==2:
            children[tuple(sorted(pair))].append(child)
    families, quartets, hits = [], [], []
    for pair, kids in sorted(children.items()):
        ids = [*pair,*kids]
        assays = [direct.get(g,"unknown") for g in ids]
        families.append(dict(parent1=pair[0], parent2=pair[1], children=",".join(kids),
            children_count=len(kids), panels=",".join(sorted({x for g in ids for x in people[g]["root_in"]})),
            sites=" | ".join(sorted({people[g].get("site","") for g in ids})),
            direct_by_member=";".join(assays), any_hold=int(bool(set(ids)&held))))
        for a,b in combinations(kids,2):
            key = dict(parent1=pair[0], parent2=pair[1], child1=a, child2=b)
            four = list(key.values())
            assert len(set(four))==4
            result = list(intersections(four, links, held, groups[pair[0]], evidence))
            hits.extend(dict(**key, **r) for r in result)
            known = [direct.get(g,"unknown") for g in four]
            quartets.append(dict(**key, n_diploid=sum(x not in ("unknown","none") for x in known),
                unknown=known.count("unknown"), any_hold=int(bool(set(four)&held)),
                historical=len({r["outside"] for r in result if r["kind"]=="link"}),
                modern_pairs=len({r["outside"] for r in result if r["kind"]=="entry"}),
                intersections=len(result)))
    counts = dict(main=sources["main"], evidence=sources["evidence"], people=len(people),
                  links=count["link"], modern_entries=count["entry"],
                  directed=sum(map(len,parents.values())), undirected=sum(p=="unknown" for _,_,p in recorded),
                  one_parent=sum(len(t)==1 for t in parents.values()), two_parents=sum(map(len,children.values())),
                  families=len(families), multiple=sum(len(k)>1 for k in children.values()),
                  quartets=len(quartets), direct_quartets=sum(r["n_diploid"]==4 for r in quartets),
                  overlaps=len(hits))
    print(counts)
    args.out.mkdir(parents=True, exist_ok=False)
    for name, rows in (("counts",[counts]),("families",families),("quartets",quartets),
                       ("intersections", hits),("inputs",pins)):
        write(args.out/(name+".tsv"),rows)


if __name__ == "__main__":
    run(cli("release", "anno", "ind"))
