"""Independent standard-library replay of eligibility, ranking and review selection."""
from collections import Counter, namedtuple
import csv
import gzip
from hashlib import sha256
from itertools import combinations
from math import isfinite

from index import ROOT, OUT, read, require

POLICIES = ("regional","pooled")
RULES = ("information","length","strength","carriers","random","registry","persistence")
Unit = namedtuple("Unit","key chrom start k strength info length stored gap sites")


def table(name):
    return read(OUT/(name+".tsv"))


def pair(r):
    return r["a"],r["b"]


def inputs():
    for r in table("inputs"):
        if r["public_source_accession"] == "adna-cross-site-kinship":
            p = ROOT/r["input_id"]
            require(p.stat().st_size == int(r["size_bytes"]) and
                    sha256(p.read_bytes()).hexdigest() == r["sha256"], "Changed "+r["input_id"])
    people = table("people")
    eligible = {r["master_id"]:r for r in people if r["hold"]==r["damage"]=="0"}
    require(len(people)==len({r["genetic_id"] for r in people})==1154 and len(eligible)==1145,
            "Member count")
    for r in eligible.values():
        if r["first"]!="NA":
            require(int(r["first"])+int(r["years"])+int(r["ages"])-2==int(r["last"]), "Calendar")
    counts = table("counts")
    require(sum(int(r["tests"]) for r in counts)==470027783 and
            sum(int(r["nominated"]) for r in counts)==2256436 and
            sum(int(r["windows"]) for r in counts)==len(table("grid")), "Screen totals")
    return eligible


def controls(p, blocks, holds):
    source = {r["ref"]:r for r in table("links")}
    links = table("projected")
    require(len(source)==len(links)==2817 and len(set(map(pair,links)))==248, "Registry")
    known = {pair(r) for r in table("relationships") if r["evidence"]=="parent_child"}
    require(len(known)==21, "Parent records")
    cells = {}
    for r in links:
        require(pair(r)==pair(source[r["ref"]]), "Link pair")
        if r["available"]=="1" and r["tiles"]!="-" and pair(r) not in holds:
            cells[r["ref"]] = {(*pair(r),t) for t in r["tiles"].split(",")}
    stored = table(p+"_stored")
    ref = {(*pair(r),r["tile"]):r for r in stored}
    require(len(ref)==len(stored) and set().union(*cells.values())==ref.keys(), "Interval projection")
    for k,r in ref.items():
        require(int(r["different"])==int(blocks[k[0]]!=blocks[k[1]]) and
                int(r["coverage"])>=int(r["supported"]), "Block or coverage")
    summary = []
    for mode in ("all","parent_child","outside"):
        def include(r):
            a,b = pair(r)
            if mode=="parent_child":
                return (a,b) in known
            if mode=="outside":
                return a in blocks and b in blocks and blocks[a]!=blocks[b] and (a,b) not in holds
            return True
        selected = [r for r in links if include(r)]
        result = dict(policy=p,group=mode,records=len(known) if mode=="parent_child" else "NA",
                      linked_pairs=len(set(map(pair,selected))),intervals=len(selected))
        for label,condition in [
                ("searchable",lambda r:True),
                ("covered",lambda r:r["coverage"]=="1"),
                ("nominated",lambda r:r["direct"]=="1"),
                ("recovered",lambda r:r["direct"]==r["supported"]=="1")]:
            use = [r for r in selected if any(condition(ref[i]) for i in cells.get(r["ref"],()))]
            result[label+"_intervals"]=len(use)
            result[label+"_pairs"]=len(set(map(pair,use)))
        summary.append(result)
    return summary,ref


def choose(pool, rule, single):
    def priority(x):
        if rule=="information" or rule=="registry":
            return -x.info,x.key
        if rule=="length":
            return -x.length,x.key
        if rule=="strength":
            return -x.strength,x.key
        if rule=="carriers":
            return -x.k,-x.strength,x.key
        if rule=="random":
            return sha256(x.key.encode()).digest(),x.key
        return -x.gap,-x.info,x.key
    eligible = [x for x in pool if (rule!="registry" or x.stored) and
                (rule!="persistence" or (x.sites>=2 and x.gap>0))]
    selected, used, chroms = [], set(), set()
    for x in sorted(eligible, key=priority):
        slots = {(x.chrom,t,name) for t in (x.start,x.start+4) for name in x.key.split(".",2)[2].split(",")}
        if (single and x.chrom in chroms) or used & slots:
            continue
        used.update(slots)
        chroms.add(x.chrom)
        selected.append(x.key)
        if len(selected)==12:
            break
    return selected


def audit(policy,people):
    block_table = "regional_blocks" if policy=="regional" else "blocks"
    blocks = {r["person"]:r["block"] for r in table(block_table)}
    require(blocks.keys()==people.keys(),"Family membership")
    holds = set(map(pair,table("holds")))
    for r in table("relationships"):
        a,b = pair(r)
        if a in people and b in people and (r["prior_flag"]=="1" or r["evidence"] in ("parent_child","recorded")):
            require(blocks[a]==blocks[b],"Known relatives separated")
    coverage,ref = controls(policy,blocks,holds)
    grid = {r["tile"]:(int(r["chrom"]),int(r["lo"])) for r in table("grid")}
    cliques = table(policy+"_cliques")
    totals = Counter()
    for r in cliques:
        x = {k:int(v) for k,v in r.items() if k!="tile"}
        require(x["triangles"]>=x["testable"]>=x["supported"]>=x["strict"],"Clique count")
        totals.update(x)
    support = {r["source"]:r for r in table("support") if r["policy"]==policy}
    require(totals["pairs"]==int(support["all"]["outside_family"]), "Pair-window count")
    rows = table(policy+"_shortlist")
    short = {r["key"]:r for r in rows}
    counts = Counter()
    pool,seen = [],set()
    prev = None
    with gzip.open(OUT/(policy+"_ranks.tsv.gz"), "rt", newline="") as file:
        for r in csv.DictReader(file,delimiter="\t"):
            key = r["key"]
            names = r["people"].split(",")
            k, c, start = int(r["k"]), int(r["chrom"]), int(r["start"])
            info = float(r["info"])
            require(2<=k<=4 and k==len(names)==len({blocks[n] for n in names}) and
                    names==sorted(names) and not any(x in holds for x in combinations(names,2)), "Carrier identity")
            require(r["people"] not in seen and key==f'{c}.{start}.{r["people"]}' and
                    grid[r["tile"]]==(c,start), "Duplicate or changed interval")
            seen.add(r["people"])
            require(isfinite(info) and info>=0 and (prev is None or prev<(-info,key)), "Rank order")
            prev = -info,key
            stored = all((a,b,r["tile"]) in ref for a,b in combinations(names,2))
            require(int(r["stored"])==stored and (k==2 or float(r["ts_margin"])>=0), "Stored or triple")
            dated = all(people[n]["first"]!="NA" for n in names)
            require(dated==int(r["dated"]), "Missing dates")
            counts[k]+=1
            counts["stored"]+=stored
            counts["direct"]+=int(r["direct"])
            if dated:
                gap=max(0,max(int(people[n]["first"]) for n in names)-min(int(people[n]["last"]) for n in names))
                require(gap==int(r["gap_years"]), "Calendar gap")
                pool.append(Unit(key,c,start,k,float(r["strength"]),info,int(r["run_cm"]),stored,gap,int(r["sites"])))
            if key in short:
                require(all(short[key][j]==v for j,v in r.items()),"Changed review item")
    require(counts[2]==int(support["all"]["pairs"]),"Distinct pairs")
    for rule in RULES:
        for single in (0,1):
            actual = [r for r in rows if r["rule"]==rule and int(r["single"])==single]
            require([r["key"] for r in actual]==choose(pool,rule,single) and
                    [int(r["rank"]) for r in actual]==list(range(1,len(actual)+1)),"Selection "+rule)
            require(all(all(short[r["key"]][j]==v for j,v in r.items() if j not in ("rule","single","rank"))
                        for r in actual),"Repeated review item")
    summary = dict(policy=policy,blocks=len(set(blocks.values())),pair_windows=totals["pairs"],
                   triple_windows=totals["supported"],strict_windows=totals["strict"],
                   four_windows=totals["quartets"],pairs=counts[2],triples=counts[3],quartets=counts[4],
                   dated=len(pool),stored=counts["stored"],direct=counts["direct"],reviewed=len(short))
    return rows,summary,coverage
