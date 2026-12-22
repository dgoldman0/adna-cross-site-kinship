"""Bind the pilot to the historical members and the registry's explicit parent labels."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
OLD = ROOT / "29_regional_followup/outputs"
OUT = BASE / "outputs"
RELEASE = "90042b3ae9d3e817741ef9403e4c7defb685eb3bba69ca3a077390c905d51943"
TOOLKIT = "9d142de045a9fb4df8bef35cddfc1eeae3bd425b"
sys.path.insert(0, str(ROOT))
from registry_dates import checked_release


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows, check=False):
    rows = list(rows)
    if check:
        require(read(path) == [{k:str(v) for k,v in r.items()} for r in rows], "Changed " + path.name)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w",newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def source(name, path, ref):
    return dict(input_id=name, public_source_accession=ref, size_bytes=path.stat().st_size,
                sha256=sha256(path.read_bytes()).hexdigest())


def registry(reg, toolkit, check):
    sys.path.insert(0, str(toolkit.resolve()))
    from genetic_network.lineages import read as records
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer
    checked = checked_release(reg, RELEASE)
    inputs = read(OLD/"inputs.tsv")[:4]
    files = ["merged.jsonl", "context/merged/pedigrees.jsonl"]
    panel = Panel.read(checked(files[0]))
    layer = Layer(panel, records(checked(files[1])))
    require(len(panel.people)==1160, "Unexpected registry release size")
    anchors = []
    for (x,y), r in sorted(layer.evidence.items()):
        if r["evidence"] != "parent_child":
            continue
        name = r["source"].split("/")[0]
        p = r["parent"]
        child = (x if p==y else y) if p!="unknown" else "unknown"
        anchors.append(dict(panel=name, first=x, second=y, parent=p, child=child,
                            included=int(p!="unknown"), source=r["source"]))
    require(len(anchors)==21 and sum(a["included"] for a in anchors)==20, "Unexpected anchors")
    roster, skipped = read(OLD/"people.tsv"), read(OLD/"excluded.tsv")
    groups = {a["panel"] for a in anchors}
    people = [r for r in roster if r["panel"] in groups]
    by = {(r["panel"], r["genetic_id"]):r for r in people}
    require(len(by)==len(people), "Duplicate membership")
    for name in sorted(groups):
        ids = {r["genetic_id"] for r in people if r["panel"]==name}
        require(ids | {r["person"] for r in skipped if r["panel"]==name} ==
                {i for i,r in panel.people.items() if name in r["networks"]}, "Roster drift " + name)
        for i in ids:
            row = by[name,i]
            require(panel.people[i].get("master_id", row["master_id"]) == row["master_id"]
                    and row["assessment"] in ("Pass","PROVISIONAL_PASS","MERGE_PASS")
                    and i in layer.people, "Assay mismatch " + i)
    for a in anchors:
        for k in ("first","second","parent","child"):
            if a[k]!="unknown":
                a[k] = by[a["panel"],a[k]]["master_id"]
    labels = {}
    for (x,y), r in sorted(layer.evidence.items()):
        for name in sorted(groups):
            if (name,x) in by and (name,y) in by:
                a,b = sorted(by[name,i]["master_id"] for i in (x,y))
                labels[name,a,b] = r["evidence"]
    for r in read(OLD/"old/holds.tsv"):
        labels[r["panel"],r["a"],r["b"]] = "hold"
    for a in anchors:
        require(labels[a["panel"],*sorted((a["first"],a["second"]))]=="parent_child",
                "Parent label on hold")
    for f in files:
        inputs.append(source(f, checked(f), "genetic-networks release " + RELEASE))
    inputs.append(source("checksums.tsv",reg/"releases"/RELEASE/"checksums.tsv",
                         "genetic-networks release " + RELEASE))
    for f in ("people.tsv","excluded.tsv","old/holds.tsv","old/pairs.tsv","old/stability.tsv","triangles.tsv"):
        inputs.append(source(str((OLD/f).relative_to(ROOT)), OLD/f, "Study 29"))
    for f in ("02_pacific/prepare.py","03_adaptive_kinship/followup/archive.py","registry_dates.py",
              "14_south_caucasus/armenia/outputs/relationships.tsv","14_south_caucasus/armenia/outputs/excluded.tsv"):
        inputs.append(source(f, ROOT/f, "adna-cross-site-kinship"))
    pins = [r for r in read(OLD/"sources.tsv") if r["input_id"].startswith(
        ("adaptive_kinship/","genetic_network/"))]
    require(len(pins)>10, "Incomplete toolkit pin")
    for r in pins:
        f = r["input_id"]
        require(source(f, toolkit/f, "genetic-network-discovery@"+TOOLKIT)["sha256"] == r["sha256"]
                and r["public_source_accession"].endswith(TOOLKIT), "Toolkit drift " + f)
    write(OUT/"inputs.tsv",inputs+pins,check)
    write(OUT/"anchors.tsv",anchors,check)
    write(OUT/"labels.tsv",[dict(panel=p,a=a,b=b,evidence=v) for (p,a,b),v in sorted(labels.items())],check)
    print(len(groups),"source panels,",len(people),"memberships,",len(anchors),"parent-child records")


if __name__=="__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--registry",type=Path,required=True)
    ap.add_argument("--toolkit",type=Path,required=True)
    ap.add_argument("--check",action="store_true")
    args = ap.parse_args()
    registry(args.registry, args.toolkit, args.check)
