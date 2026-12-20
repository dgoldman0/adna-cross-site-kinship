"""Frozen public evidence, assay identities and date bounds for the dated search."""
import csv
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NINE = ROOT/"09_network_bridges/outputs"
PAC = ROOT/"02_pacific/network/outputs"
SCREENS = ROOT/"02_pacific/adaptive/outputs"
PREVIOUS = "031f568c6a50eb3365cddbb289d18896049096ab"
ENGINE = "d34c1b7079682d06f93b3def3bf88d8aef1dd5ed"
CODE = "3c74dd421250339d34ffdebfaaa6ebfc2937eeac0c838930279ce169ad649454"
MERGED = "bb4f2ccfce4f104d003531f1873fd51fb2088df532085c6f7f5bf5cf5f60a378"
TABLES = [NINE/f for f in ("nodes.tsv","people.tsv","links.tsv","inputs.tsv")]
TABLES += [PAC/f for f in ("people.tsv","relationships.tsv","pairs.tsv","identity.tsv",
                            "inputs.tsv","panel.jsonl")]
TABLES += [SCREENS/s/"screen.tsv" for s in ("pacific","periods/late")]


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def read(p):
    with p.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def key(r):
    return tuple(sorted((r["id1"],r["id2"])))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs(builder, collection):
    package = builder.resolve()/"genetic_network"
    h = sha256()
    for f in sorted(package.rglob("*.py")):
        h.update(f.relative_to(package).as_posix().encode()+b"\0"+bytes.fromhex(digest(f)))
    require(h.hexdigest()==CODE,"Use the pinned Genetic Network Discovery version")
    yield dict(input_id="genetic_network", public_source_accession="dgoldman0/genetic-network-discovery@"+ENGINE,
               size_bytes="NA",sha256=CODE)
    source, = [r for r in read(NINE/"inputs.tsv") if r["input_id"]=="merged.jsonl"]
    require(digest(collection/"merged.jsonl")==MERGED==source["sha256"],"Merged public release")
    yield source
    for row in read(PAC/"inputs.tsv"):
        if row["input_id"].startswith(("v66.p1_","2M.geno","2022_Liu","pacific.npz")):
            yield row
    for path in TABLES:
        yield dict(input_id=path.relative_to(ROOT).as_posix(),
                   public_source_accession="dgoldman0/adna-cross-site-kinship@"+PREVIOUS,
                   size_bytes=path.stat().st_size,sha256=digest(path))


def setup(builder,collection):
    records = list(inputs(builder,collection))
    sys.path.insert(0,str(builder.resolve()))
    from genetic_network import model
    require(Path(model.__file__).resolve().parent == builder.resolve()/"genetic_network","Package location")
    panel = model.Panel.read(collection/"merged.jsonl")
    pacific = model.Panel.read(PAC/"panel.jsonl")
    require(panel.digest==MERGED and len(panel.people)==507 and not panel.reserved,"Merged panel")
    require(panel.people.keys()=={r["id"] for r in read(NINE/"nodes.tsv")},"Merged ID set")
    source = {(r["a"],r["b"]):r["panel"] for r in read(NINE/"links.tsv")}
    require(len(source)==180 and source=={tuple(sorted((v.a,v.b))):panel.link_sources[v]
                                         for v in panel.links},"Merged measured pairs")
    return panel,pacific,records,source


def cohort(pacific):
    data = {r["person"]:r for r in read(PAC/"people.tsv")}
    require(data.keys()==pacific.people.keys() and len(data)==120 and not pacific.reserved,"Roster")
    for field in ("master_id","skeletal_code"):
        require(len({p[field] for p in data.values() if p[field]})==120,"Repeated identity")
    annotations = {}
    for x,r in data.items():
        require(x==r["master_id"]+".AG"==pacific.people[x]["assay"] and
                r["assessment"] in ("Pass","PROVISIONAL_PASS") and
                all(r[k] for k in ("sex","locality","mt_haplo","y_haplo","full_date")),x)
        for text in r["aadr_family_rel"].split(","):
            if ":" in text:
                label,a,b = text.split(":")
                pair = tuple(sorted((a+".AG",b+".AG")))
                if set(pair)<=data.keys():
                    require(x in pair and annotations.setdefault(pair,label)==label,"Family labels")
    known = read(PAC/"relationships.tsv")
    require(len(known)==110 and {key(r):r["aadr"] for r in known}==annotations and
            [key(r) for r in known if r["s33_row"]=="NA"]==[("I24499.AG","I24503.AG")],
            "Check public relationships and Table S33")
    links = {tuple(sorted((v.a,v.b))) for v in pacific.links}
    require(len(links)==109 and set(annotations)-links=={("I25188.AG","I25191.AG")},"Pacific graph")
    ids = read(PAC/"identity.tsv")
    expected = set(combinations(sorted(data),2))
    require(len(ids)==7140 and {key(r) for r in ids}==expected,"Identity coverage")
    for r in ids:
        require(r["status"]=="usable" and float(r["maximum"])>.65 and
                all(int(r["chr"+str(i)].split("/")[1])>0 for i in range(1,23)),key(r))
    rows = read(PAC/"pairs.tsv")
    scores = {mode:{key(r):float(r["total8"]) for r in rows if r["mode"]==mode}
              for mode in ("all","ts","tv")}
    require(len(rows)==3*7140 and all(v.keys()==expected for v in scores.values()),"Archived scans")
    screens = [{key(r) for r in read(s)} for s in TABLES[-2:]]
    return data, scores, screens, sorted(links)


def calendar_rows(panel,people):
    from genetic_network.chronology import calendar_bounds
    archive = {r["genetic_id"]:r for r in read(NINE/"people.tsv")}
    require(len(archive)==387 and archive.keys()|people.keys()==panel.people.keys(),"Date roster")
    for who,p in sorted(panel.people.items()):
        if who in people:
            r = people[who]
            require((r["full_date"],r["date_ce"])==(p["date"],p["mean_ce"]),"Pacific dates")
            lo, hi = calendar_bounds(r["full_date"])
            kind, source = "burial","AADR v66.p1 Pacific"
        else:
            r = archive[who]
            require(r["mean_ce"]==p["mean_ce"] and r["full_date"]==p["date"],"Historical dates")
            lo,hi = int(r["lo"]),int(r["hi"])
            kind = "hold" if r["dates"]=="hold" else "burial"
            source = "Study 9 "+r["dates"]+" "+r["source"]
        yield dict(release=panel.digest,person=who,kind=kind,early=lo,late=hi,
                   age_min=0,age_max=100,source=source)
