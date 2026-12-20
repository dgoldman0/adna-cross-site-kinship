"""Make an isolated historical panel and ask the discovery tool for missing comparisons."""
import argparse
from decimal import Decimal
from pathlib import Path
import sys

from cohort import HERE, ROOT, TRIO, PARENTS, digest, read, require, write
from results import comparisons, pairs


def sources(src, builder=None):
    for r in read(src/"provenance.tsv"):
        key = r["path"]
        if r["role"] == "discovery":
            if builder is None:
                continue
            path = builder/key
        elif r["role"] == "measurement" or key.startswith("14_south_caucasus/lake_sevan/outputs/"):
            path = src/Path(key).name
        else:
            path = ROOT/key
        require(digest(path) == r["sha256"], "Changed source or measurement "+key)


def network(src, out, builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.model import Panel, encode
    from genetic_network.pedigrees.search import Layer, FIELDS
    from hypotheses import designs

    people = {r["master_id"]: r for r in read(src/"people.tsv")}
    require([{k:str(v) for k,v in r.items()} for r in designs(people)] == read(src/"models.tsv"),
            "Changed family definitions")
    controls = {(r["a"], r["b"]): r for r in read(src/"relationships.tsv")}
    usable = {(r["a"], r["b"]) for r in read(out/"identity.tsv") if r["status"] == "usable"}
    require(len(usable) == 1326, "Check identity holds before building panel")
    shift = {int(r["chrom"]): Decimal(r["offset_cm"]) for r in read(src/"map.tsv")}
    ids = {k:r["genetic_id"] for k,r in people.items()}
    starts = set(TRIO) | set(PARENTS) | set(PARENTS.values())
    records = [dict(kind="panel", schema=1, name="Lake Sevan recorded families", build="GRCh37", min_cm=4)]
    for key, p in people.items():
        review = p["assessment"] if p["location_review"] == "ordinary" else "two burial codes, site review"
        records.append(dict(kind="person", id=ids[key], master_id=key, assay=ids[key],
                            date=p["date"], mean_ce=p["mean_ce"], site=p["locality"],
                            review=review, root=key in starts, reserved=False))
    for r in read(src/"segments.tsv"):
        a, b = r["a"], r["b"]
        if (a,b) not in controls or r["mode"] != "all":
            continue
        chrom = int(r["chrom"])
        lo, hi = (Decimal(r[k])+shift[chrom] for k in ("start_cm","end_cm"))
        if hi-lo >= 8:
            records.append(dict(kind="link", a=ids[a], b=ids[b],
                span=[chrom,int(r["first_bp"]),int(r["last_bp"]),str(lo),str(hi)],
                ref=f"segments.tsv/{a}/{b}/all/{r['segment']}"))
    panel = Panel(records)
    evidence = [dict(kind="birth", release=panel.digest, person=ids[k],
                early=int(p["early"])-100, late=int(p["late"]), sex=p["sex"],
                source="AADR v66.p1 "+p["basis"]+" burial range, age 0 to 100")
                for k,p in people.items()]
    overlap = {(r["a"],r["b"]): int(r["overlap"]) for r in read(src/"screen.tsv")}
    for (a,b), r in controls.items():
        parent = ids.get(r["parent"], "unknown")
        evidence.append(dict(kind="arm", release=panel.digest, a=ids[a], b=ids[b],
             parent=parent, evidence="recorded" if parent == "unknown" else "parent_child",
             markers=overlap[a,b], detection=None, copy="unknown",
             source=f"AADR v66.p1 {r['recorded']} and Southern Arc Data S1 rows {r['row_a']}, {r['row_b']}"))
    layer = Layer(panel, evidence)
    nominations = list(layer.rank(via="*"))
    a,b,c = (ids[k] for k in TRIO)
    require(any((r["a"],r["b"],r["c"]) == (a,b,c) for r in nominations), "Tomb 4 comparison missing")
    for name, rows in [("panel",records), ("evidence",evidence)]:
        with (out/(name+".jsonl")).open("x", encoding="utf-8") as f:
            f.writelines(encode(r)+"\n" for r in rows)
    write(out, "suggestions", nominations, FIELDS)
    print(len(panel.people), "people,", len(panel.links), "recorded-pair intervals,",
          len(nominations), "suggestion(s)")


def build(src, out, builder):
    sources(src, builder)
    out.mkdir(exist_ok=True, parents=True)
    pairs(src, out)
    write(out, "comparisons", comparisons(src))
    network(src, out, builder)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder", type=Path, required=True)
    cli.add_argument("--src", type=Path, default=HERE/"outputs")
    cli.add_argument("--out", type=Path, required=True)
    build(**vars(cli.parse_args()))
