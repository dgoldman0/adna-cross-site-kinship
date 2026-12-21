"""Reconcile the two public rosters, controls, and dated targets before scoring."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from cohort_east import (ROOT, OUT, LEVANT, pins, read, write, digest, require, pair, gap, km, archive_edges)
from roster import HVAR, QED

DEST = HERE/"outputs"
BASE = ROOT/"04_eastern_mediterranean/network/baseline/eastern_mediterranean/14_independent_search/outputs"
PRIOR = (BASE/"screen.tsv",BASE/"late/screen.tsv")
FITS = ("regional","eastern")
LEV = {"Bronze","Levant"}
EAST = LEV | {"Anatolia","Middle_East"}
REVISION = "f7b8f78362ea0260eecc0ad6ab42501098b24f71"


def inputs():
    rows = pins()
    files = [OUT/"people.tsv", OUT/"relationships.tsv", OUT/"neighbors.tsv", OUT/"dependencies.tsv",
             LEVANT/"people.tsv", LEVANT/"controls.tsv", *PRIOR]
    for f in files:
        rows.append(dict(input_id=str(f.relative_to(ROOT)),public_source_accession="adna-cross-site-kinship "+REVISION,
                         size_bytes=str(f.stat().st_size),sha256=digest(f)))
    return rows


def roster():
    west = [r for r in read(LEVANT/"people.tsv") if r["region"]!="peers"]
    east = [dict(r,region="Middle_East",damage="0",root="1",panel="1") for r in read(OUT/"people.tsv")
            if r["group"]=="core"]
    fields = ("master_id genetic_id source_row region panel root country site locality lat lon early late mean_ce "
              "date method sex skeletal_code element mt y assay markers assessment warnings libraries damage "
              "family_labels family representative doi accession").split()
    people = {r["master_id"]:{f:r[f] for f in fields} for r in sorted(west+east,key=lambda r:r["master_id"])}
    require(Counter(p["region"] for p in people.values()) ==
            dict(Bronze=68, Levant=26, Anatolia=90, Balkans=235, panel=5, Middle_East=137), "Regional membership")
    for key in ("master_id","source_row","genetic_id"):
        require(len({p[key] for p in people.values()})==len(west+east)==561,key)
    require(len({(p["locality"], p["skeletal_code"].casefold()) for p in people.values()})==561,"Repeated skeleton")
    libraries = [v.strip() for p in people.values() for v in p["libraries"].split(",") if v.strip() not in ("","..")]
    require(len(libraries)==len(set(libraries)), "Shared library")
    require(all(people[a]["region"]==people[b]["region"] for a,b in archive_edges(people)
                if "Middle_East" in (people[a]["region"],people[b]["region"])), "Cross-study family annotation")
    return people


def targets(people):
    prior = {tuple(sorted((r["start"],r["other"]))) for f in PRIOR for r in read(f) if r["available"]=="1"}
    earlier = {pair(r):r for r in read(OUT/"neighbors.tsv")}
    middle = {k for k,r in people.items() if r["region"]=="Middle_East"}
    plan = {}
    for x,y in product(sorted(people.keys()-middle),sorted(middle)):
        u,v = people[x],people[y]
        key = tuple(sorted((x,y)))
        years = gap(u,v)
        if u["region"] in LEV:
            if years>50:
                continue
            role = "near" if years else "repeat"
        elif years:
            continue
        else:
            role = "overlap"
        require((role=="repeat")== (key in earlier), "Study 20 overlap")
        if role=="repeat":
            require(earlier[key]["status"]=="scored", "Original score missing")
        old = tuple(sorted((u["genetic_id"],v["genetic_id"]))) in prior
        plan[key] = (role,x,y,"neighbors" if role=="repeat" else "historical" if old else "-")
    require(Counter(v[0] for v in plan.values())==dict(overlap=2301,near=185,repeat=797),"Date selection")
    controls = {pair(r) for r in read(OUT/"relationships.tsv") if r["group"]=="core"}
    controls |= {pair(r) for r in read(LEVANT/"controls.tsv")} | {QED} | HVAR
    require(len(controls)==55 and controls.isdisjoint(plan),"Positive controls")
    for a,b in controls:
        plan[a,b]=("control",a,b,"-")
    result=[]
    for (a,b),(role,x,y,old) in sorted(plan.items()):
        u,v=people[x],people[y]
        distance=km(u,v)
        clear=all(r["method"].startswith("Direct") and "WARNING" not in r["method"] for r in (u,v))
        result.append(dict(a=a,b=b,group=role,west_or_first=x,east_or_second=y,region=u["region"],
                           country=v["country"],site_1=u["site"],site_2=v["site"],
                           both_panels=int(u["panel"]=="1" or u["region"]=="Bronze") if role!="control" else "NA",
                           km="NA" if distance is None else round(distance,3),gap=gap(u,v),
                           mean_gap=abs(float(u["mean_ce"])-float(v["mean_ce"])),clear_direct=int(clear),
                           damage=max(u["damage"],v["damage"]),prior=old,
                           eastern=int({u["region"],v["region"]}<=EAST)))
    return result


def fit(people,plan,name):
    subset={k:r for k,r in people.items() if name=="regional" or r["region"] in EAST}
    pairs=[pair(r) for r in plan if name=="regional" or int(r["eastern"])]
    require((len(subset),len(pairs))=={"regional":(561,3338),"eastern":(321,1792)}[name],name)
    return subset,pairs


def prepare(out):
    people=roster()
    plan=targets(people)
    for name in FITS:
        fit(people,plan,name)
    write(out,"inputs",inputs())
    write(out,"people",people.values())
    write(out,"plan",plan)


if __name__=="__main__":
    prepare(DEST)
