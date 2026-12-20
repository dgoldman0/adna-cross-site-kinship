"""Frozen public rosters, release-bound supplementary observations and masked searches."""
import csv
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PAC = BASE/"02_pacific"
NET = PAC/"network/outputs"
SCREEN = PAC/"adaptive/outputs/periods/late/screen.tsv"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
BUILDER = "9ee4489de5e950e2a5afd9d0a32fa46d65123c05"
SOURCE = "81717502ed509d086787102d18f3799689dedd0e"
CONTROLS = {"Guam": ("I24576.AG","I24517.AG","I24596.AG"),
            "Saipan": ("I24499.AG","I24297.AG","I24503.AG")}
INPUTS = [NET/name for name in ("people.tsv","relationships.tsv","panel.jsonl","identity.tsv",
                                 "inputs.tsv","pairs.tsv")] + [SCREEN]


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, data):
    data = list(data)
    require(data, f"Empty {path.name}")
    with path.open("x",encoding="utf8",newline="") as f:
        writer = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def setup(builder):
    sys.path.insert(0,str(BASE/"03_adaptive_kinship"))
    sys.path.insert(0,str(builder.resolve()))
    from genetic_network import model
    require(Path(model.__file__).resolve().parent == builder.resolve()/"genetic_network",
            "Unexpected network code")
    return model.Panel.read(NET/"panel.jsonl")


def inputs(builder):
    src = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
    for row in read(NET/"inputs.tsv"):
        if row["input_id"] in (SNP,"pacific.npz"):
            yield dict(row,public_source_accession=src if row["input_id"]==SNP else
                       src+" via "+row["public_source_accession"])
    files = [(p,str(p.relative_to(BASE)),"Public Mariana Islands network "+SOURCE) for p in INPUTS]
    for name in ("model","journal","reconsider","workflow","pedigrees/families","pedigrees/search"):
        p = builder/"genetic_network"/(name+".py")
        files.append((p,str(p.relative_to(builder)),"Genetic Network Discovery "+BUILDER))
    for p,name,source in files:
        yield dict(input_id=name, public_source_accession=source,size_bytes=p.stat().st_size,sha256=digest(p))


def key(row):
    return tuple(sorted((row["id1"],row["id2"])))


def cohort(panel):
    people = {p["person"]:p for p in read(NET/"people.tsv")}
    require(len(people)==120 and people.keys()==panel.people.keys() and not panel.reserved,"Roster")
    for field in ("skeletal_code","master_id"):
        require(len({r[field] for r in people.values() if r[field]})==120,field)
    for x,r in people.items():
        require(r["master_id"]+".AG"==x==panel.people[x]["assay"]
                and r["assessment"] in {"PROVISIONAL_PASS","Pass"}
                and all(r[f] for f in ("sex","locality","mt_haplo","y_haplo","full_date")), x)
    decisions = read(NET/"identity.tsv")
    require(len(decisions)==7140 and {key(r) for r in decisions}==set(combinations(sorted(people),2)),
            "Missing identity check")
    for r in decisions:
        require(r["status"]=="usable" and float(r["maximum"])>.65 and
                all(int(r[f"chr{i}"].split("/")[1]) > 0 for i in range(1,23)), f"Identity hold {key(r)}")
    return people


def rosters(people):
    blocked = {people[x]["family"] for trio in CONTROLS.values() for x in trio}
    reps = sorted(k for k,r in people.items() if r["island"]=="Guam" and r["representative"]=="1"
                  and r["family"] not in blocked)
    require(len(reps)==len({people[x]["family"] for x in reps}) and len(reps)>=3, "Families")
    controls = dict(CONTROLS)
    for i in range(16):
        controls[f"background{i+1:02d}"] = tuple(reps[j%len(reps)] for j in range(i*3,i*3+3))
    for i in range(8):
        controls[f"shifted{i+1:02d}"] = tuple(reps[j%len(reps)] for j in range(i*3+1,i*3+4))
    return controls


def layer(panel,people):
    records = []
    for x,r in sorted(people.items()):
        m = re.match(r"^(\d+)-(\d+) ",r["full_date"])
        require(m, x)
        records.append(dict(kind="birth",release=panel.digest,person=x,early=int(m[1])-100,
                            late=int(m[2]),sex=r["sex"],source="AADR v66.p1 burial interval, age 0 to 100"))
    pairs = {key(r):r for r in read(NET/"pairs.tsv") if r["mode"]=="all"}
    known = {key(r):r for r in read(NET/"relationships.tsv")}
    leads = {key(r):r for r in read(SCREEN) if r["call"] in ("segment","genome")
             and set(key(r)) <= people.keys()}
    for a,b in sorted(known.keys()|leads.keys()):
        p = a,b
        parent,source = "unknown", []
        if p in leads:
            r = leads[p]
            require(r["status"]=="scored" and r["score_fail"]=="none" and
                    all(float(r[f"k1_{j}_gw_{m}"]) > 0 for j in ("alt","ref") for m in ("all","tv")),p)
            kind = "lead" if r["call"]=="genome" else "screen_segment"
            source.append("Pacific later adaptive screen "+r["call"])
        if p in known:
            r = known[p]
            kind = "recorded"
            source.append("AADR v66.p1 "+r["aadr"]+" S33 "+r["s33_row"])
            roles = r["aadr"].split()
            if len(roles)==2 and ("mother" in roles[1] or "father" in roles[1]):
                kind = "parent_child"
                parent = a if roles[1].startswith(("father","mother")) else b
                # Read the role order from the original archive statement as well.
                require(f'{roles[1]}:{a.split(".")[0]}:{b.split(".")[0]}' in
                        people[a]["aadr_family_rel"], "Check parental direction")
                match = re.fullmatch(r"(\w+)-(\w+) are (\w+)-(\w+)",r["s33"])
                if not match or (match[1] if match[3] in {"father","mother"} else match[2]) != parent.split(".")[0]:
                    parent = "unknown"
                    source.append("direction unresolved against source table")
        records.append(dict(kind="arm",release=panel.digest,a=a,b=b,parent=parent,
                            evidence=kind,source=" + ".join(source),copy="unknown",detection=None,
                            markers=int(pairs[p]["markers"])))
    return records


def search(panel, records):
    from genetic_network.pedigrees.search import Layer
    ranks, feasibility, tables = [],[],{}
    for label,ids in CONTROLS.items():
        a,b,c = ids
        hide = [(a,c)]
        graph = Layer(panel,records,hide=hide)
        for mode,options in (("forward",{"via":b}), ("reverse",{"between":(a,c)})):
            rows = list(graph.rank(**options))
            match, = [r for r in rows if {r["a"],r["c"]}=={a,c} and r["b"]==b]
            ranks.append(dict(control=label,mode=mode,candidates=len(rows),rank=match["rank"],
                              ties=sum(r["rank"]==match["rank"] for r in rows),measured=match["measured"]))
            tables.setdefault(mode,[]).extend(dict(control=label,**r) for r in rows)
        for level in ("unlabelled","parent_child","directed"):
            options = [r for r in records if r["kind"]=="birth"]
            if level!="unlabelled":
                options.extend(dict(r, parent="unknown" if level=="parent_child" else r["parent"])
                               for r in records if r["kind"]=="arm")
            arms,models = Layer(panel,options,hide=hide).inspect(ids)
            if level=="directed":
                require([r["parent"] for r in arms]==([a,b] if label=="Guam" else [b,b]),"Parent roles")
            for m in models:
                feasibility.append(dict(control=label,information=level,**m))
    return dict(ranks=ranks,feasibility=feasibility,**tables)
