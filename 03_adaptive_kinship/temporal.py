"""Attach calendar diagnostics to completed pair or three-person results."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        table = csv.DictReader(f,delimiter="\t")
        if not table.fieldnames or len(set(table.fieldnames)) != len(table.fieldnames):
            raise ValueError("Missing or duplicate columns")
        return table.fieldnames, list(table)


def digest(path):
    with path.open("rb") as f:
        h = sha256()
        for part in iter(lambda:f.read(1<<20), b""):
            h.update(part)
        return h.hexdigest()


def roster_people(path):
    people, masters = {}, set()
    for r in read(path)[1]:
        if r.get("role","PRIMARY") == "SELF_CTRL":
            continue
        who, master = r["genetic_id"], r["master_id"]
        if not who or who in people or not master or master in masters:
            raise ValueError("Repeated or unknown primary individual")
        masters.add(master)
        people[who] = dict(date=r.get("full_date",""),mean_ce=r.get("date_ce",r.get("mean_ce")))
    return people


def annotate(rows, times, steps=3, reserved=()):
    from genetic_network.chronology import pair_dates, NA
    from genetic_network.model import require, number
    seen, output, ready = set(), [], []
    for r in rows:
        a,b = r["id1"], r["id2"]
        k = tuple(sorted((a,b)))
        require(a != b and k not in seen and a in times and b in times, "Unknown or repeated comparison")
        seen.add(k)
        status = r.get("evidence",r.get("call"))
        require(status in {"genome","segment","stable","unstable","asymmetric","check_identity"},
                "Use screen.tsv or stability pairs.tsv from one study")
        held = (a in reserved or b in reserved or status == "check_identity")
        eligible = (not held and status != "asymmetric" and r.get("trigger","1") == "1"
                    and r.get("status","scored") == "scored" and r.get("score_fail","none") == "none")
        dates = pair_dates(None,None,steps) if held else pair_dates(times[a],times[b],steps)
        state = ("hold" if held else "unknown" if dates["kin"] == NA else
                 "outside" if dates["kin"] == 0 else "possible")
        extra = dict(calendar_status=state, genetic_rank=NA, dated_rank=NA,
                     **{"time_"+key:value for key,value in dates.items()})
        require(r.keys().isdisjoint(extra),"Input already contains temporal output columns")
        record = {**r,**extra}
        output.append(record)
        if eligible:
            ready.append(record)
    def base(row):
        return -number(row["z"])
    def dated(row):
        x = row["time_kin"]
        return ({"possible":0,"unknown":1,"outside":2}[row["calendar_status"]],
                base(row),0 if x == NA else -x)
    for column, order in (("genetic_rank",base),("dated_rank",dated)):
        last = None
        for i,row in enumerate(sorted(ready,key=order),1):
            if order(row) != last:
                last, rank = order(row),i
            row[column] = rank
    return output


def assess_joint(args):
    """Rebuild the original constraints before applying a reviewed calendar."""
    from genetic_network.chronology import read_dates
    from genetic_network.model import Panel, decode, require
    from genetic_network.pedigrees.chains import dated_trio
    from genetic_network.pedigrees.search import report
    from genetic_network.workflow import export
    from joint.review import review
    require(args.panel and not args.study, "A joint assessment requires the original panel")
    panel = Panel.read(args.panel)
    summary, = read(args.joint/"summary.tsv")[1]
    ids = decode(summary["query"])
    require(isinstance(ids,list) and len(ids)==3 and summary["release"]==panel.digest,
            "Unexpected trio or panel")
    records = [decode(line) for line in args.evidence.read_text(encoding="utf8").splitlines()] if args.evidence else []
    tables = report(panel,trio=ids,records=records,hide=[ids[::2]])
    require(all(summary[k]==str(v) for k,v in tables["summary"][0][0].items()),
            "Use the original evidence, release and masked endpoints")
    legacy = tables["models"][0]
    require(read(args.joint/"models.tsv")[1]==[{k:str(v) for k,v in r.items()} for r in legacy],
            "Family configurations changed")
    scores = read(args.joint/"scores.tsv")[1]
    keys = {(r["markers"],r["view"],r["model"]) for r in scores}
    require(len(keys)==len(scores)==6*len(legacy) and
            keys=={(m,v,r["model"]) for r in legacy for m in ("all","tv")
                   for v in ("direct","arms","joint")},"Incomplete score table")
    require(read(args.joint/"assessment.tsv")[1]==list(review(scores,legacy)),
            "Scores no longer reproduce the original assessment")
    dated_trio(panel,records,read_dates(args.dates),ids,tables)
    models = [dict(m,feasible=d["feasible"]) for m,d in
              zip(legacy,tables["chronology"][0],strict=True)]
    checks = list(review(scores,models))
    tables["summary"][0][0].update(scores_sha256=digest(args.joint/"scores.tsv"),
                                   observations_sha256=summary["observations_sha256"],
                                   original_status=summary["joint_status"],dated_status=checks[-1]["status"])
    tables["dated_assessment"] = (checks,None)
    export({k:tables[k] for k in ("summary","calendar","chronology","dated_assessment")},args.out)
    print("Reassessed the calendar using the original three-person genetic scores.")


def run(args):
    sys.path.insert(0,str(args.builder.resolve()))
    from genetic_network.chronology import calendar, inventory, kin, read_dates, pair_dates
    from genetic_network.model import Panel, require
    from genetic_network.workflow import export
    if args.joint:
        require(args.steps is None, "Generation counts are fixed by the trio models")
        return assess_joint(args)
    require(not args.evidence, "Use --evidence only with --joint")
    if args.steps is None:
        args.steps = 3
    kin(args.steps)
    if args.panel:
        panel = Panel.read(args.panel)
        people, release, reserved = panel.people, panel.digest, panel.reserved
    else:
        people, release, reserved = roster_people(args.roster), digest(args.roster), set()
    times,audit = calendar(people,dates=read_dates(args.dates),release=release)
    fields, rows = read(args.pairs)
    require({"id1","id2","z"} <= set(fields) and {"call","evidence"}.intersection(fields),
            "Use screen.tsv or stability pairs.tsv")
    if args.study:
        rows = [r for r in rows if r["study"] == args.study]
        require(rows,"Study not in pair file")
    require(len({r.get("study") for r in rows})<=1,"Select one study with --study")
    data = annotate(rows,times,args.steps,reserved)
    summary = dict(release=release, pairs_sha256=digest(args.pairs), steps=args.steps,
                   dates_sha256=digest(args.dates) if args.dates else "none", study=args.study or "single",
                   rows=len(rows), ranked=sum(r["genetic_rank"]!="NA" for r in data),
                   outside=sum(r["calendar_status"]=="outside" for r in data))
    extra = ["calendar_status","genetic_rank","dated_rank"]
    extra.extend("time_"+x for x in pair_dates(None,None,args.steps))
    export({"summary":([summary],None),"pairs":(data,[*fields,*extra]),
            "calendar":([r for r in inventory(times,audit) if r["person"] not in reserved],None)},args.out)
    print(f"Reviewed {len(rows)} comparisons. Preserved all source calls.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",type=Path,required=True,help="Genetic Network Discovery checkout")
    source = cli.add_mutually_exclusive_group(required=True)
    source.add_argument("--panel",type=Path)
    source.add_argument("--roster",type=Path)
    result = cli.add_mutually_exclusive_group(required=True)
    result.add_argument("--pairs",type=Path)
    result.add_argument("--joint",type=Path,help="unchanged three-person output directory")
    cli.add_argument("--evidence",type=Path,help="original evidence for --joint")
    cli.add_argument("--study")
    cli.add_argument("--dates",type=Path)
    cli.add_argument("--steps",type=int,help="maximum generations for pair assessment (default 3)")
    cli.add_argument("--out",type=Path,required=True)
    try:
        run(cli.parse_args())
    except (OSError,KeyError,ValueError,TypeError) as exc:
        cli.error(str(exc))
