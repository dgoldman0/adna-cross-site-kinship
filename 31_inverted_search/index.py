"""Read-only historical index for a pinned Genetic Network Discovery release."""
import argparse
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OLD=ROOT/"30_family_haplotypes"
sys.path.insert(0,str(OLD))
from freeze import RELEASE, TOOLKIT, checked_release, read, require, write, source
from members import LATER

OUT=HERE/"outputs"


def extract(panel, layer, roster):
    from genetic_network.chronology import calendar
    times,notes=calendar(panel.people,layer.births)
    ids = {g:r["master_id"] for g,r in roster.items()}
    # Keep noneligible sources for the interval audit. Never score a missing assay.
    ids.update({g:g for g in panel.people.keys()-ids.keys()})
    people=[]
    for g,r in sorted(roster.items(),key=lambda z:z[1]["master_id"]):
        t=times[g]
        people.append(dict(**r,first=t.first if t else "NA",last=t.last if t else "NA",
                           years=t.years if t else "NA",ages=t.ages if t else "NA",basis=notes[g][0]))
    links=[]
    for link in sorted(panel.links,key=lambda a:(a.span,a.ref)):
        a,b=sorted((ids[link.a],ids[link.b]))
        c,i,j,x,y=link.span.values()
        links.append(dict(a=a,b=b,chrom=c,bp_lo=i,bp_hi=j,source_lo=x,source_hi=y,
                          panel=panel.link_sources[link],ref=link.ref))
    arms={}
    for pair,arm in layer.evidence.items():
        a,b=sorted(ids[g] for g in pair)
        arms[a,b]=arm["evidence"]
    flags=set()
    for cohort in ("old","later"):
        for r in read(ROOT/"29_regional_followup/outputs"/cohort/"pairs.tsv"):
            if r["trigger"]=="1":
                flags.add(tuple(sorted((r["a"],r["b"]))))
    relations=[dict(a=a,b=b,evidence=arms.get((a,b),"-"),prior_flag=int((a,b) in flags))
               for a,b in sorted(arms.keys()|flags)]
    return people,links,relations


def run(registry,toolkit,check=False):
    sys.path.insert(0,str(toolkit.resolve()))
    from genetic_network.model import Panel
    from genetic_network.lineages import read as records
    from genetic_network.pedigrees.search import Layer
    checked=checked_release(registry,RELEASE)
    header=read(OLD/"outputs/inputs.tsv")
    inputs=header[:7]
    for r in header[7:]:
        if r["public_source_accession"].endswith(TOOLKIT):
            require(sha256((toolkit/r["input_id"]).read_bytes()).hexdigest()==r["sha256"],
                    "Different toolkit "+r["input_id"])
            inputs.append(r)
    original=checked("merged.jsonl")
    sidecar=checked("context/merged/pedigrees.jsonl")
    panel=Panel.read(original)
    require(panel.build=="GRCh37" and panel.digest==inputs[4]["sha256"] and
            sha256(sidecar.read_bytes()).hexdigest()==inputs[5]["sha256"],"Release identity")
    family=records(sidecar)
    layer=Layer(panel,family)
    previous=ROOT/"29_regional_followup/outputs"
    roster={r["genetic_id"]:r for r in read(OLD/"outputs/members.tsv")}
    missing={r["person"] for r in read(previous/"excluded.tsv")}
    require(set(roster)==layer.people-missing and len(layer.people)==1160,"Roster identity")
    history=[previous/"people.tsv"]+[ROOT/d/"outputs/people.tsv" for d in LATER]
    meta={}
    for table in history:
        for r in read(table):
            g=r["genetic_id"]
            if g in roster and r["source_row"]==roster[g]["source_row"]:
                require(r["master_id"]==roster[g]["master_id"] and
                        r["assessment"] in ("Pass","PROVISIONAL_PASS","MERGE_PASS"),g)
                meta[g]=r
    require(len(meta)==1154==len({x["master_id"] for x in meta.values()}),"Unverified roster")
    known=[(r["locality"],r["skeletal_code"]) for r in meta.values()
           if r["skeletal_code"] not in ("..","n/a","")]
    require(len(known)==len(set(known)),"Repeat skeleton")
    for g,r in roster.items():
        r.update({k:meta[g][k] for k in ("assessment","sex","skeletal_code","mt","y")})
    data=extract(panel,layer,roster)
    # The validated panel stays intact. Only traversal order changes in this test.
    panel.links.reverse()
    require(data==extract(panel,Layer(panel,reversed(family)),roster),"Order sensitivity")
    require(len(data[1])==2817 and len({(r["a"],r["b"]) for r in data[1]})==248,
            "Different historical counts")
    paths=history+[previous/f for f in ("excluded.tsv","old/pairs.tsv","later/pairs.tsv")]
    paths.extend(OLD/f for f in ("outputs/members.tsv","outputs/inputs.tsv","freeze.py",
        "members.py","scan.py","model.py"))
    paths.extend(ROOT/f for f in ("registry_dates.py","02_pacific/prepare.py",
                                  "03_adaptive_kinship/followup/archive.py"))
    inputs.extend(source(str(p.relative_to(ROOT)),p,"adna-cross-site-kinship") for p in paths)
    for file,rows in zip(("people","links","relationships","inputs"),(*data,inputs),strict=True):
        write(OUT/(file+".tsv"),rows,check)
    print("Verified",len(panel.people),"people,",len(data[1]),"intervals. Reversed order agrees.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--registry",type=Path,required=True)
    ap.add_argument("--toolkit",type=Path,required=True)
    ap.add_argument("--check",action="store_true")
    a=ap.parse_args()
    run(a.registry,a.toolkit,a.check)
