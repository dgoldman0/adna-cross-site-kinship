"""Build the public Study 20 network without changing any other panel."""
import argparse
from pathlib import Path
import sys

from cohort_east import OUT, PIN, read, write, require, digest, pair, gap
from report import decision

TWINS = ("IRN23", "IRN25")


def components(ids, edges):
    group = {k:{k} for k in ids}
    for a,b in edges:
        combined = group[a] | group[b]
        for k in combined:
            group[k] = combined
    return group


def exportable(src):
    known = {pair(r) for r in read(src/"relationships.tsv") if r["group"] == "core"}
    main = {pair(r):r for r in read(src/"main.tsv")}
    for r in read(src/"main_windows.tsv"):
        k = pair(r)
        if not decision(main[k])["stable_lead"]:
            continue
        if any(float(r[m+"_observed"]) >= float(r[m+"_expected"]) for m in ("all","tv")):
            continue
        if float(r["window"].split(":")[1]) >= 0:
            yield k, k in known, r


def endpoints(questions, people, known, main, prior):
    """Compare suggested endpoints with evidence already collected for them."""
    reverse = {v["genetic_id"]:k for k,v in people.items()}
    for q in questions:
        a,b,c = (reverse[q[k]] for k in ("a","b","c"))
        key = tuple(sorted((a,c)))
        r = main[key]
        yield dict(view=q["view"], rank=q["rank"], a=a, via=b, c=c, site=people[b]["site"],
                   gap_ab=gap(people[a],people[b]), gap_bc=gap(people[b],people[c]),
                   gap_ac=gap(people[a],people[c]), common_chrom=q["chrom"],
                   start_cm=q["start_cm"], end_cm=q["end_cm"], recorded_ac=int(key in known),
                   published_ibd_ac=int(key in prior), status_ac=r["status"], z_ac=r["z"],
                   z_tv_ac=r["z_tv"], ratio_ac=r["ratio"], **decision(r))


def build(src, out, builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network import model
    from genetic_network.engine import routes
    from genetic_network.pedigrees.search import Layer, FIELDS
    require(Path(model.__file__).resolve().is_relative_to(builder.resolve()), "Unexpected discovery version")
    people = {p["master_id"]:p for p in read(src/"people.tsv") if p["group"] == "core"}
    ids = {k:p["genetic_id"] for k,p in people.items()}
    reverse = {v:k for k,v in ids.items()}
    known = {pair(r):r for r in read(src/"relationships.tsv") if r["group"] == "core"}
    main = {pair(r):r for r in read(src/"main.tsv")}
    rows = [dict(kind="panel", schema=1, name="Middle East, recorded families", min_cm="4", build="GRCh37",
                 toolkit=PIN, inputs=digest(src/"inputs.tsv"), measurements=digest(src/"main.tsv"),
                 protocol="study20-22-autosomes-recorded-12cm-v1")]
    for k,p in people.items():
        # Archive quality and outstanding review flags have separate meanings.
        review = [] if p["assessment"] == "Pass" else [p["assessment"]]
        if p["warnings"] not in ("",".."):
            review.append("archive warning")
        if k in TWINS:
            review.append("reported twin, mutual comparison held")
        if k == "BOE001":
            review.append("BOE002 excluded for identity review")
        rows.append(dict(kind="person", id=ids[k], master_id=k, date=p["date"], mean_ce=p["mean_ce"],
                         site=p["locality"], assay=p["assay"], archive_assessment=p["assessment"],
                         review=", ".join(review) or "none", root=True, reserved=False))
    links, extra = [], []
    for (a,b), recorded, w in exportable(src):
        c,x,y = w["window"].split(":")
        link = dict(kind="link", a=ids[a], b=ids[b], ref="main_windows.tsv/"+a+"/"+b,
                    span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y])
        (links if recorded else extra).append(link)
    rows.extend(links)
    panel = model.Panel(rows)
    evidence = [dict(kind="birth", release=panel.digest, person=ids[k], early=int(p["early"])-100,
                late=int(p["late"]), sex=p["sex"], source="AADR v66.p1 burial range with age 0 to 100")
                for k,p in people.items()]
    for a,b in [*known, TWINS]:
        record = known.get((a,b))
        parent = "unknown"
        if record:
            label = "recorded"
            source = "AADR v66.p1 " + record["archive"]
            if record["table13"] != "-":
                source = "doi:10.1038/s41559-024-02322-x Supplementary Data 13 row "+record["table13"]
            if record["parent"] != "-":
                parent, label = ids[record["parent"]], "parent_child"
        else:
            source = "doi:10.1038/s41598-025-99743-w reported twins, mutual comparison held"
            label = "hold"
        evidence.append(dict(kind="arm", release=panel.digest, a=ids[a], b=ids[b], evidence=label,
                             parent=parent, copy="unknown", markers=int(main[a,b]["overlap"]),
                             detection=None, source=source))
    for name, records in (("panel",rows), ("evidence",evidence)):
        with (out/(name+".jsonl")).open("x",encoding="utf-8") as f:
            f.writelines(model.encode(r)+"\n" for r in records)
    edges = [(reverse[link["a"]],reverse[link["b"]]) for link in links]
    group = components(ids, edges)
    nominations, measures = [], []
    for name, comparison, supplement in (("measured", panel, []), ("recorded", panel, evidence),
                                          ("exploratory", model.Panel(rows+extra), [])):
        layer = Layer(comparison, supplement)
        candidates = list(layer.rank(via="*"))
        nominations.extend(dict(view=name, **r) for r in candidates)
        pairs = {tuple(sorted((k,other))) for k in layer.adj for other in layer.adj[k]}
        sets = {tuple(sorted(v)) for v in components(comparison.people, pairs).values()}
        measures.append(dict(view=name, profiles=len(comparison.people), pairs=len(pairs),
                             linked_people=sum(len(s) for s in sets if len(s)>1),
                             multi_person_groups=sum(len(s)>1 for s in sets),
                             largest_group=max(map(len,sets)), suggestions=len(candidates)))
    write(out,"suggestions",nominations,["view",*FIELDS])
    prior = {pair(r) for r in read(src/"published_ibd.tsv")}
    write(out,"endpoints",endpoints(nominations, people, known, main, prior))
    write(out,"network",measures)
    reach = []
    for k,identifier in ids.items():
        found = {reverse[r.last] for r in routes(panel, {}, root=identifier)}-{k}
        reach.append(dict(master_id=k, site=people[k]["site"], component=min(group[k]),
                          size=len(group[k]), reached=len(found), destinations=",".join(sorted(found)) or "-"))
    write(out,"reach",reach)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",type=Path,required=True)
    build(OUT, OUT, cli.parse_args().builder)
