"""Assess degrees and the unpooled alternatives on each paired family view."""
from argparse import ArgumentParser
from pathlib import Path
from statistics import mean

from score import COLUMNS,model,previous,require,sources,read,write

MODES = ("all","current","first")
CONTROL = "-".join(sources.CONTROL)


def evaluate(directory):
    roster = {r["trio"]:r for r in read(directory/"roster.tsv")}
    chrom = previous.groups(read(directory/"chromosomes.tsv"),"trio","mode","n")
    results = []
    for r in read(directory/"scores.tsv"):
        trio,n,left = r["trio"],int(r["n"]),int(r["left"])
        meta = roster[trio]
        start = int(meta["starts"].split(",")[0])-left
        truth = meta["target"]
        names = {h.name:h.route(start) for h in model.paths(n)}
        series = {t["model"]:[float(t[c]) for c in COLUMNS] for t in chrom[trio,r["mode"],str(n)]}
        require(series.keys()==names.keys(),"Incomplete likelihoods")
        total = {h:sum(v) for h,v in series.items()}

        def project(scores):
            return {k:max(scores[h] for h in names if names[h]==k) for k in model.ROUTES}
        routes = project(total)
        require(max(abs(routes[k]-float(r[k])) for k in routes)<1e-6,"Chromosome scores")
        grade = previous.grade(routes,truth,True)
        omissions = [previous.grade(project({h:v-series[h][j] for h,v in total.items()}),truth,True)
                     for j in range(len(COLUMNS))]
        degree = {k:v for k,v in routes.items() if k in ("full","parents")}
        degree["second"] = max(routes["half"],routes["grand"])
        lead = degree[truth]-max(v for k,v in degree.items() if k!=truth)
        kept = model.pilot.winners(total,model.pilot.MARGIN)
        control = meta["path"]==CONTROL and n==4
        results.append(dict(trio=trio,maximum=meta["maximum"],component=meta["component"],
            truth=truth,group="background" if truth=="parents" else "positive",
            n=n,left=left,mode=r["mode"],informative=int(r["informative"]),**grade,
            lead=round(lead,6),top_route=",".join(model.pilot.winners(routes)),
            best_model=",".join(model.pilot.winners(total)),models=",".join(kept),
            control_kept=int("LLR_1" in kept) if control else "NA",
            top_stable=sum(s["top"]==grade["top"] for s in omissions),
            correct_omissions=sum(s["correct"] for s in omissions),
            sole_omissions=sum(s["resolved"] for s in omissions),
            changed_on=",".join(c[3:] for c,s in zip(COLUMNS,omissions,strict=True)
                                if s["top"]!=grade["top"]) or "none"))
    for (trio,n),section in previous.groups(results,"trio","n").items():
        by = {x["mode"]:x for x in section}
        require(set(by)==set(MODES),"Missing selection")
        before = by["current"]
        for row in section:
            row.update(agrees_all=int(row["top"]==by["all"]["top"]),
                       gained=int(row["correct"]>before["correct"]),
                       lost=int(row["correct"]<before["correct"]),
                       gained_sole=int(row["resolved"]>before["resolved"]),
                       lost_sole=int(row["resolved"]<before["resolved"]),
                       changed_top=int(row["top"]!=before["top"]),
                       changed_routes=int(row["routes"]!=before["routes"]),
                       fewer_routes=int(len(row["routes"].split(","))<len(before["routes"].split(","))),
                       more_routes=int(len(row["routes"].split(","))>len(before["routes"].split(","))))
    return results


def summaries(records):
    for key,group in sorted(previous.groups(records,"maximum","group","n","mode").items()):
        maximum,kind,n,mode = key
        subsets = [("all",group)]
        for name in ("component","truth"):
            for (item,),subset in sorted(previous.groups(group,name).items()):
                subsets.append((item,subset))
        for label,subset in subsets:
            counts = {k:sum(r[k] for r in subset) for k in
                ("correct","tied","resolved","false_single","excluded","gained","lost",
                 "gained_sole","lost_sole","changed_top","agrees_all","changed_routes",
                 "fewer_routes","more_routes")}
            yield dict(maximum=maximum,group=kind,n=n,mode=mode,subset=label,targets=len(subset),
                **counts,stable=sum(r["top_stable"]==17 for r in subset),
                correct_stable=sum(r["correct_omissions"]==17 and r["correct"] for r in subset),
                sole_route=sum("," not in r["routes"] for r in subset),
                mean_informative=round(mean(r["informative"] for r in subset),2))


def derive(directory,out):
    out.mkdir(parents=True,exist_ok=True)
    results = evaluate(directory)
    write(out/"assessment.tsv",results)
    write(out/"summary.tsv",summaries(results))


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    args = parser.parse_args()
    derive(args.directory,args.directory)
