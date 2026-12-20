"""Select publication controls, check specimens and freeze the marker cache."""
from collections import defaultdict
import csv
from hashlib import sha256
from itertools import combinations
import sys

import numpy as np

from model import BASE, HERE
sys.path.insert(0,str(BASE/"08_joint_pedigrees"))
sys.path.insert(0,str(BASE/"06_kinship_benchmark/recovery"))
from sourcebook import rows
from study import read,write,digest,require,SNP
from observations import Archive

PREVIOUS = BASE/"08_joint_pedigrees/moedling/outputs"
BOOK = "41586_2024_8418_MOESM3_ESM.zip"
ANNO = "v66.p1_1240K.aadr.PUB.anno"
CONTROL = ("MGS080","MGS060","MGS055","MGS230")
FIELDS = ("chrom","bp","cm","ones","zeros","calls","tv")
STUDY = "63145dddddd99a72b5de29afd94abe924f5fa582"


def sources(args):
    expected = {r["input_id"]:r for r in read(PREVIOUS/"inputs.tsv")}
    result = []
    for path,name in ((args.archive/ANNO,ANNO),(args.archive/SNP,SNP),
                      (args.recovery/"sources"/BOOK,BOOK),
                      (args.recovery/"restricted/key.tsv","restricted/key.tsv"),
                      (args.recovery/"coded/V0/panel.npz","coded/V0/panel.npz")):
        require(digest(path)==expected[name]["sha256"],"Source mismatch "+name)
        result.append(expected[name])
    for p in [PREVIOUS/"people.tsv",PREVIOUS/"inputs.tsv",BASE/"06_kinship_benchmark/recovery/sourcebook.py",
              BASE/"08_joint_pedigrees/study.py",BASE/"08_joint_pedigrees/observations.py",
              *(BASE/"03_adaptive_kinship/joint"/f for f in
                ("__init__.py","model.py","inference.py","forward.cpp"))]:
        result.append(dict(input_id=str(p.relative_to(BASE)),public_source_accession="Study 8 inputs at "+STUDY,
                           size_bytes=p.stat().st_size,sha256=digest(p)))
    return result


def pair(a,b):
    return tuple(sorted((a,b)))


def select(args):
    people = {r["person"]:r for r in read(PREVIOUS/"people.tsv")}
    key = [r for r in read(args.recovery/"restricted/key.tsv") if r["pop"]=="V"]
    labels = {r["code"]:r["master"] for r in key}
    by_id = {r["master"]:r for r in key}
    require(len(people)==375 and len(labels)==len(by_id)==570,"Changed cohort")
    eligible = {x for x,p in people.items() if int(p["markers"])>=50000}
    assays = {p["assay"] for p in people.values()}
    with (args.archive/ANNO).open(encoding="utf8",newline="") as f:
        raw = [r for r in csv.reader(f,delimiter="\t") if r[0] in assays]
    require(len(raw)==len(assays)==len(people) and {r[2] for r in raw}==people.keys(),"Duplicate assay")
    archive = defaultdict(set)
    for r in raw:
        x = r[2]
        p = people[x]
        k = by_id[x]
        require(k["published"]==x and k["assay"]==r[0]==p["assay"] and k["damage"]=="0"
                and k["site"]==p["site"] and r[15].startswith(p["site"])
                and p["quality"].upper().startswith(("PASS","PROVISIONAL_PASS","MERGE_PASS"))
                and [p[j] for j in ("specimen","sex","mt","y","quality","markers")] ==
                [r[i] for i in (3,30,38,34,47,26)],"Identity or roster mismatch "+x)
        for term in r[31].split(","):
            if term=="..":
                continue
            _,a,b = term.strip().split(":")
            if a in eligible and b in eligible and a!=b:
                archive[pair(a,b)].add(term.strip())
    publication = {}
    for number,r in rows(args.recovery/"sources",4,2,3):
        a,b = sorted(v.split(".")[0] for v in r["A"].split("_"))
        if a in eligible and b in eligible:
            require((a,b) not in publication,"Duplicate Table S4 comparison")
            publication[a,b] = (number,r["B"],r["D"],r["E"])
    graph = {x:set() for x in eligible}
    def label(a,b):
        k = pair(a,b)
        roles = {s.split(":")[0] for s in archive.get(k,())}
        if k not in publication:
            return "missing"
        _,kin,margin,breadr = publication[k]
        if kin=="un" and breadr=="Unrelated" and not roles:
            return "parents"
        if kin not in {"pc","sib","sec"} or float(margin)<=3:
            return "uncertain"
        if roles=={"2.0d"} and kin=="sec" and breadr=="Second_Degree":
            return "second"
        if breadr=="First_Degree":
            if kin=="sib" and roles.intersection({"1.0d sisters","1.0d brothers","1.0d siblings"}):
                return "full"
            if kin=="pc" and any(s.startswith("1.0d ") and ("father" in s or "mother" in s)
                                 for s in roles):
                return "pc"
        return "conflict"
    for a,b in sorted(archive):
        if label(a,b)=="pc":
            graph[a].add(b)
            graph[b].add(a)
    components = {}
    for x in sorted(graph):
        if x not in components:
            todo = [x]
            components[x] = x
            for y in todo:
                for z in sorted(graph[y]):
                    if z not in components:
                        components[z] = x
                        todo.append(z)
    paths = [(a,b,c,d) for b in graph for c in graph[b] for a in graph[b] for d in graph[c]
             if len({a,b,c,d})==4]
    def floor(ids):
        return min(int(people[x]["markers"]) for x in ids)
    taken,groups,paths_out,needed = set(),set(),[],set()
    for ids in sorted(paths,key=lambda t:(-floor(t),t)):
        a,b,c,d = ids
        target = pair(a,c)
        klass = label(a,c)
        primary = klass in ("parents","full","second") and target not in taken
        group = components[a]
        first = primary and group not in groups
        if primary:
            taken.add(target)
            groups.add(group)
        paths_out.append(dict(path="-".join(ids),a=a,b=b,c=c,d=d,component=group,
                              fewest=floor(ids),target=klass,primary=int(primary),
                              first=int(first),control=int(ids==CONTROL)))
        needed.update(pair(x,y) for x,y in [(a,b),(b,c),(c,d),(a,c)])
    require(CONTROL in paths and label(CONTROL[0],CONTROL[2])=="second","Positive control absent")
    source_rows = []
    for a,b in sorted(needed):
        row,kin,margin,breadr = publication.get((a,b),("NA",)*4)
        source_rows.append(dict(a=a,b=b,aadr=",".join(sorted(archive[a,b])) or "none",s4_row=row,
                                kin=kin,margin=margin,breadr=breadr,classification=label(a,b)))
    return labels,people,source_rows,paths_out


def decode(args,labels,people,paths):
    a = Archive.__new__(Archive)
    needed = {x for p in paths for x in p.split("-")}
    a.decode(args.recovery/"coded/V0/panel.npz",args.archive/SNP,people,{"all":needed},labels,56)
    return a


def observations(a,ids):
    obs,pos = a.observe(ids,positions=True)
    data = {k:getattr(obs,k) for k in FIELDS if k!="bp"}
    data["bp"] = a.bp[pos]
    omit = {a.people[x]["family"] for x in ids}
    refs = sorted(x for g,x in a.refs.items() if g not in omit)
    return data,pos,refs


def identity(a,ids,pos,refs):
    # Exact joint and mismatch counts for each reference pair by chromosome.
    idx = np.triu_indices(len(refs),1)
    ratios,counts,contributing = [],[],[]
    cols = list(combinations(range(4),2))
    for c in range(1,23):
        markers = pos[a.chrom[pos]==c]
        r = np.array([a.data[x][markers] for x in refs])
        valid = (r<2).astype(float)
        common = (valid @ valid.T)[idx]
        mismatches = (r==0).astype(float) @ (r==1).astype(float).T
        # Match Study 8's nanmedian. A reference pair with no common call
        # contributes no rate. A missing chromosome in a tested pair holds it.
        measured = common>0
        require(measured.any(),"Missing reference chromosome")
        contributing.append(int(measured.sum()))
        base = np.median((mismatches+mismatches.T)[idx][measured]/common[measured])
        require(base>0,"Reference mismatch denominator")
        calls = [a.data[x][markers] for x in ids]
        row,ns = [],[]
        for i,j in cols:
            x,y = calls[i],calls[j]
            good = (x<2)&(y<2)
            ns.append(int(good.sum()))
            row.append(float((x[good]!=y[good]).mean()/base) if good.any() else 0.)
        ratios.append(row)
        counts.append(ns)
    for k,(i,j) in enumerate(cols):
        x,y = ids[i],ids[j]
        minimum = min(r[k] for r in counts)
        z = [r[k] for r in ratios]
        status = "usable"
        if a.people[x]["specimen"]==a.people[y]["specimen"]:
            status = "specimen"
        elif not minimum:
            status = "missing"
        elif max(z)<=.65:
            status = "duplicate"
        yield dict(a=x,b=y,sites=sum(r[k] for r in counts),minimum=minimum,status=status,
                   min_reference_pairs=min(contributing),
                   **{"chr"+str(c):round(v,7) for c,v in enumerate(z,1)})


def validate(data):
    require(set(data)==set(FIELDS),"Unexpected cache fields")
    n = len(data["chrom"])
    require(n and all(data[x].shape==((n,4) if x=="calls" else (n,)) for x in FIELDS)
            and np.isin(data["calls"],(0,1,2)).all() and data["tv"].dtype==bool
            and np.isfinite(data["cm"]).all(),"Bad cache arrays")
    same = np.diff(data["chrom"])==0
    require(np.all(np.diff(data["chrom"])>=0) and np.all(np.diff(data["bp"])[same]>0)
            and np.all(np.diff(data["cm"])[same]>=.05),"Duplicate or unordered sites")


def fingerprint(data):
    h = sha256()
    for k in FIELDS:
        v = np.ascontiguousarray(data[k])
        h.update(str((k,v.dtype.str,v.shape)).encode())
        h.update(v.tobytes())
    return h.hexdigest()


def save(path,data,key):
    validate(data)
    sig = fingerprint(data)
    with path.open("xb") as f:
        np.savez(f,key=key,sha256=sig,**data)
    return sig


def load(path,key,sig):
    with np.load(path,allow_pickle=False) as stored:
        require(str(stored["key"])==key and str(stored["sha256"])==sig,"Stale cache")
        result = {k:stored[k] for k in FIELDS}
    validate(result)
    require(fingerprint(result)==sig,"Payload mismatch")
    return result
