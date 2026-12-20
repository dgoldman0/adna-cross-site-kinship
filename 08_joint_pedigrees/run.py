"""Regenerate the registered compact study on a compute host."""
import argparse
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from study import (CONTROLS, cohort, inputs, layer, require, rosters, search, setup, write)


def summary(fits):
    groups = defaultdict(list)
    for row in fits:
        groups[row["control"],row["markers"],row["view"]].append(row)
    for (control,markers,view),group in groups.items():
        best = [r for r in group if int(r["best"])]
        first = group[0]
        byname = {r["model"]:r for r in group}
        yield dict(control=control,markers=markers,view=view,
                   **{k:first[k] for k in ("sites","ab","bc","ac")},
                   models=len(group),top=",".join(sorted(r["model"] for r in best)) or "missing",
                   best_log_ratio=best[0]["log_ratio"] if best else "NA",
                   descent_loss=byname["descent_1_1"]["loss"],separate_loss=byname["separate_1_1"]["loss"],
                   siblings_loss=byname["parent_siblings"]["loss"])


def assessments(fits, models):
    from joint.review import review
    for control in CONTROLS:
        for information in ("unlabelled","parent_child","directed"):
            allowed = [m for m in models if m["control"]==control and m["information"]==information]
            for item in review([r for r in fits if r["control"]==control],allowed):
                yield dict(control=control,information=information,**item)


def run(args):
    start = monotonic()
    panel = setup(args.builder)
    from genetic_network.model import encode
    from genetic_network.pedigrees.families import families
    from joint.inference import scores
    from joint.model import engine
    from calibrate import simulate_controls, summarize
    from observations import Archive
    from diagnose import diagnostic
    people = cohort(panel)
    trios = rosters(people)
    records = layer(panel,people)
    tables = search(panel,records)
    tables["inputs"] = list(inputs(args.builder))
    tables["trios"] = [dict(control=k,a=a,b=b,c=c,groups=len({people[x]["family"] for x in (a,b,c)}))
                       for k,(a,b,c) in trios.items()]
    require(not args.out.exists(),"Use a new output directory")
    args.out.mkdir(parents=True)
    for name,rows in tables.items():
        write(args.out/(name+".tsv"),rows)
    (args.out/"evidence.jsonl").write_text("".join(encode(r)+"\n" for r in records),encoding="utf8")
    print("Controls",tables["ranks"],flush=True)
    archive = Archive(args.matrix,args.snp,people,trios)
    print(f"Prepared in {monotonic()-start:.1f}s",flush=True)
    with TemporaryDirectory() as tmp:
        fn = engine(tmp)
        fits = []
        for control,ids in trios.items():
            obs = archive.observe(ids)
            if control=="Guam":
                guam = obs
            models = families()
            for item in scores(fn,obs,models):
                fits.append(dict(control=control,**item))
            print(f"{control}: {len(obs.cm)} sites, {monotonic()-start:.1f}s elapsed",flush=True)
        write(args.out/"scores.tsv",fits)
        write(args.out/"fits.tsv",summary(fits))
        write(args.out/"assessment.tsv",assessments(fits,tables["feasibility"]))
        write(args.out/"diagnostic.tsv",diagnostic(fn,guam))
        trials = list(simulate_controls(fn,guam,args.workers))
        write(args.out/"trials.tsv",trials)
        write(args.out/"recovery.tsv",summarize(trials))
    print(f"Finished in {monotonic()-start:.1f}s",flush=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("builder","matrix","snp","out"):
        cli.add_argument("--"+name,type=Path,required=True)
    cli.add_argument("--workers",type=int,choices=range(1,17),default=4)
    run(cli.parse_args())
