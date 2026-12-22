"""Export historical metadata for the supplementary fourth-person test."""
from argparse import ArgumentParser
import sys
from pathlib import Path
from freeze import ROOT, OUT, OLD, RELEASE, read, write, checked_release, require, source

LATER = ("28_silk_road/dulan", "28_silk_road/xinjiang", "15_eurasian_steppe/xiongnu_mongolia",
         "15_eurasian_steppe/iron_age_kazakhstan")


def build(registry, toolkit, check):
    sys.path.insert(0, str(toolkit.resolve()))
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer
    from genetic_network.lineages import read as records
    files = checked_release(registry, RELEASE)
    panel = Panel.read(files("merged.jsonl"))
    layer = Layer(panel,records(files("context/merged/pedigrees.jsonl")))
    held = {x for k,r in layer.evidence.items() if r["evidence"]=="hold" for x in k}
    rows = read(OLD/"people.tsv")
    inputs = [OLD/"old/centers.tsv", OLD/"old/segments.tsv"]
    for d in LATER:
        path = ROOT/d/"outputs/people.tsv"
        inputs.append(path)
        name = Path(d).name
        for r in read(path):
            gid = r["genetic_id"]
            if gid in layer.people and name in panel.people[gid]["networks"]:
                rows.append(dict(r,panel=name))
    ids = {(r["genetic_id"],r["panel"]) for r in rows}
    missing = {r["person"] for r in read(OLD/"excluded.tsv")}
    require(ids=={(i,n) for i in layer.people-missing for n in panel.people[i]["networks"]},
            "Historical membership mismatch")
    entries, skeletons = {},set()
    for r in rows:
        gid, who = r["genetic_id"], r["master_id"]
        require(panel.people[gid].get("master_id",who)==who and
                r["assessment"] in {"Pass","MERGE_PASS","PROVISIONAL_PASS"}, "Unexpected record")
        item = {k:r[k] for k in ("master_id","genetic_id","source_row","site","date","damage")}
        item.update(panels=",".join(sorted(panel.people[gid]["networks"])),hold=int(gid in held))
        if who in entries:
            require(all(item[k]==entries[who][k] for k in ("genetic_id","damage","source_row")),
                    "Duplicate master "+who)
            continue
        entries[who]=item
        if r["skeletal_code"] not in ("","..","n/a"):
            code = r["locality"],r["skeletal_code"]
            require(code not in skeletons,"Repeated known skeleton")
            skeletons.add(code)
    require(len(entries)==1154 and len(held)==8 and len(missing)==6,"Historical release changed")
    write(OUT/"members.tsv",[entries[k] for k in sorted(entries)],check)
    write(OUT/"extension_inputs.tsv",[source(str(p.relative_to(ROOT)),p,"adna-cross-site-kinship")
                                     for p in inputs],check)
    print(len(entries),"unique available archived assays,",len(missing),"absent,",len(held),"on hold")


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--registry",type=Path,required=True)
    ap.add_argument("--toolkit",type=Path,required=True)
    ap.add_argument("--check",action="store_true")
    args=ap.parse_args()
    build(args.registry,args.toolkit,args.check)
