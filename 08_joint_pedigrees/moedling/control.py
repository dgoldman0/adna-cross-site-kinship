"""Select a previously released three-generation control, without using model scores."""
import csv
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from study import BASE, SNP, digest, read, require

REC = BASE/"06_kinship_benchmark/recovery"
sys.path.append(str(REC))
from sourcebook import rows

SITE = "Mödling-An der Goldenen Stiege"
A,B,C = TRIO = ("MGS055","MGS060","MGS080")
ANNO = "v66.p1_1240K.aadr.PUB.anno"
BOOK = "41586_2024_8418_MOESM3_ESM.zip"
PACK = "b45308378e031d324dccd258ddbbf7ff5a0bf547c005156a150d67ffa49bdc50"
PARENT = "b635c50dd701cfe0c7a046ebed950dd675471ff4"


def pair(a,b):
    return tuple(sorted((a,b)))


def study_input(name):
    """Study 8 recorded the original command under its then-current module name."""
    if name == "03_adaptive_kinship/joint/__main__.py":
        return BASE/"03_adaptive_kinship/joint/legacy.py"
    return BASE/name


def inventory(args):
    public = {r["input_id"]:r for r in read(REC/"outputs/inputs.tsv")}
    locked = {r["file"]:r["sha256"] for r in read(REC/"outputs/label_lock.tsv")}
    files = [(args.archive/ANNO, ANNO), (args.archive/SNP, SNP), (args.recovery/"sources"/BOOK,BOOK)]
    for path,name in files:
        require(digest(path)==public[name]["sha256"], name)
        yield public[name]
    for name,sha in [("restricted/key.tsv",locked["key.tsv"]),
                     ("restricted/controls.tsv",locked["controls.tsv"]),("coded/V0/panel.npz",PACK)]:
        path = args.recovery/name
        require(digest(path)==sha, name)
        yield dict(input_id=name,public_source_accession="Vienna recovery, public AADR v66.p1 doi:10.7910/DVN/FFIDCW",
                   size_bytes=path.stat().st_size,sha256=sha)
    for row in read(HERE.parent/"outputs/inputs.tsv"):
        if row["input_id"] in {"pacific.npz", "02_pacific/network/outputs/people.tsv"}:
            yield row
        if row["input_id"].startswith("genetic_network/"):
            require(digest(args.builder/row["input_id"])==row["sha256"],"Builder changed")
            yield row
    for path in (REC/"sourcebook.py",BASE/"03_adaptive_kinship/pedigree.cpp",
                 BASE/"03_adaptive_kinship/pedigree_model.py",HERE.parent/"calibrate.py",
                 HERE.parent/"diagnose.py",*(BASE/"03_adaptive_kinship/joint"/name for name in
                     ("__init__.py","__main__.py","inference.py","model.py","review.py")),
                 BASE/"03_adaptive_kinship/joint/forward.cpp"):
        name = str(path.relative_to(BASE))
        path = study_input(name)
        yield dict(input_id=name,public_source_accession="Study 8 at "+PARENT,
                   size_bytes=path.stat().st_size,sha256=digest(path))


def metadata(args):
    key = {r["code"]:r for r in read(args.recovery/"restricted/key.tsv") if r["pop"]=="V"}
    require(len(key)==570,"Vienna panel size")
    labels = {k:r["master"] for k,r in key.items()}
    require(len(set(labels.values()))==570,"Archive ID collision")
    by_id = {r["master"]:r for r in key.values()}
    assays = {r["assay"] for r in key.values()}
    with (args.archive/ANNO).open(encoding="utf8",newline="") as f:
        archive = {r[2]:r for r in csv.reader(f,delimiter="\t") if r[0] in assays}
    require(archive.keys()==by_id.keys(),"Unmapped primary")
    papers = {}
    for row in read(args.recovery/"restricted/controls.tsv"):
        if row["a"] in key and row["b"] in key:
            papers[pair(labels[row["a"]],labels[row["b"]])] = row
    parents, family = set(),set()
    for x,r in archive.items():
        for t in r[31].split(","):
            if t=="..":
                continue
            role,a,b = t.strip().split(":")
            if not {a,b} <= archive.keys() or a==b:
                continue
            family.add(pair(a,b))
            if role in ("1.0d mother-son","1.0d father-daughter"):
                parents.add((a,b))
            if role in ("1.0d son-mother","1.0d daughter-father"):
                parents.add((b,a))
    def eligible(trio):
        for (x,y),degree in zip(((0,1),(1,2),(0,2)),("1","1","2"),strict=True):
            r = papers.get(pair(trio[x],trio[y]),{})
            if any(r.get(m)!=degree for m in ("archive","paper","breadr")):
                return False
        return True
    candidates = [(a,b,c) for a,b in parents for p,c in parents if p==b and c!=a and eligible((a,b,c))]
    candidates.sort(key=lambda t:(-min(int(archive[x][26]) for x in t),t))
    require(candidates and candidates[0]==TRIO,"Selection changed")
    source = []
    for n,r in rows(args.recovery/"sources",4,2,3):
        lo,hi = (s.split(".")[0] for s in r["A"].split("_"))
        if pair(lo,hi) in set(combinations(TRIO,2)):
            outer = pair(lo,hi)==(A,C)
            require(r["B"]==("sec" if outer else "pc") and float(r["D"])>3 and
                    r["E"]==("Second_Degree" if outer else "First_Degree"),"Published relationship")
            source.append(dict(first=lo,second=hi,table_row=n,kin=r["B"],margin=r["D"],breadr=r["E"],
                               archive_degree=papers[pair(lo,hi)]["archive"]))
    require([r["table_row"] for r in source]==[24638,24658,26823],"Publication crosswalk")
    site = {x for x,r in by_id.items() if r["site"]==SITE}
    require(len(site)==375 and set(TRIO)<=site,"Wrong cemetery")
    require(all(by_id[x]["date"]=="650-800 CE" and by_id[x]["damage"]=="0"
                and by_id[x]["assay"]==archive[x][0] for x in site),"Site eligibility")
    people = {}
    for x in sorted(site):
        r = archive[x]
        require(r[47].upper().startswith(("PASS","PROVISIONAL_PASS","MERGE_PASS"))
                and int(r[26])>=15000 and r[15].startswith(SITE),x)
        people[x] = dict(person=x,assay=r[0],specimen=r[3],sex=r[30],mt=r[38],y=r[34],
                         date=by_id[x]["date"],site=SITE,quality=r[47],markers=int(r[26]))
    require(len({people[x]["specimen"] for x in TRIO})==3 and
            [people[x]["sex"] for x in TRIO]==list("FMF") and
            all(people[x]["quality"]=="Pass" for x in TRIO),"Focal identity")
    # The endpoint comparison is unused for forming groups and for network ranking.
    known = {k for k in family if set(k)<=site and k!=(A,C)}
    parent = {x:x for x in site}
    def root(x):
        while parent[x]!=x:
            x=parent[x]
        return x
    for x,y in sorted(papers):
        if x in site and y in site and (x,y)!=(A,C):
            parent[root(x)] = root(y)
    groups = {}
    for x in sorted(site):
        groups.setdefault(root(x),[]).append(x)
    require(len(groups)==56 and len({root(x) for x in TRIO})==1,"Reference components")
    for g,members in groups.items():
        rep = min(members,key=lambda k:(-people[k]["markers"],k))
        for x in members:
            people[x].update(family=g,representative=str(int(x==rep)),group_size=len(members))
    cases = [dict(ordered_people=" ".join(t),fewest_markers=min(people[x]["markers"] for x in t),
                  selected=int(t==TRIO)) for t in candidates]
    return labels,people,known,source,cases
