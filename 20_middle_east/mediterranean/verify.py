"""Replay the dated roster, scores, marker repetitions and both regional summaries offline."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from design import DEST, OUT, FITS, LEVANT, prepare, fit, roster, read, pair, require, digest, ROOT
from summarize import summarize
from verify import check_screen, match
from report import decision


def verify():
    require(__debug__, "Enable the interval checks")
    with TemporaryDirectory() as d:
        folder=Path(d)
        prepare(folder)
        match(folder, DEST)
    for source in read(OUT/"dependencies.tsv"):
        if source["source"]=="adna-cross-site-kinship":
            require(digest(ROOT/source["path"])==source["sha256"],source["path"])
    replay=read(DEST/"replay.tsv")
    files={"identity.tsv","centers.tsv"} | {f+s+".tsv" for f in FITS for s in ("","_fit","_windows","_draws")}
    require(len(replay)==10 and {r["table"] for r in replay}==files, "Measurement list")
    for r in replay:
        require(digest(DEST/r["table"])==r["sha256"],r["table"])
    people=roster()
    census=read(DEST/"identity.tsv")
    require([pair(r) for r in census]==list(combinations(people,2)), "Identity checks")
    held={pair(r) for r in census if r["status"]=="hold"}
    require(held=={pair(r) for r in census if int(r["autosomes"])!=22 or float(r["maximum"])<=.65}
            =={("I15498","I15550"),("IRN23","IRN25")}, "Identity holds")
    plan=read(DEST/"plan.tsv")
    require(held.isdisjoint(pair(r) for r in plan), "Unexpected identity conflict")
    require(Counter(r["prior"] for r in plan)=={"-":2535,"historical":6,"neighbors":797}, "Prior screens")
    for name in FITS:
        chosen,targets=fit(people,plan,name)
        check_screen(name,chosen,targets,held,DEST,omit18=True)
    with TemporaryDirectory() as d:
        folder=Path(d)
        summarize(DEST,folder)
        match(folder,DEST)
    summaries={(r["fit"],r["group"]):r for r in read(DEST/"summary.tsv")}
    for name, sizes in (("regional",(2286,185,797,35,24)),("eastern",(752,185,797,32,22))):
        for role,n in zip(("overlap","near","repeat"),sizes[:3],strict=True):
            r=summaries[name,role]
            require(int(r["scored"])==n and r["lead"]==r["recurrent"]==r["threshold"]=="0",role)
        require(tuple(int(summaries[name,"control"][k]) for k in ("lead","stable_lead"))==sizes[3:],name)
    checks=read(DEST/"controls.tsv")
    first=[r for r in checks if r["first"]=="1"]
    require(len(first)==11 and all(r[f+"_lead"]=="1" for r in first for f in FITS),"First-degree controls")
    stable=[r for r in checks if r["regional_stable_lead"]==r["eastern_stable_lead"]=="1"]
    require(len(stable)==22 and all(int(r["common_chromosomes"])>0 for r in stable), "Shared control intervals")
    for f in FITS:
        wins={pair(r):r for r in read(DEST/(f+"_windows.tsv"))}
        for r in read(DEST/(f+".tsv")):
            if decision(r)["stable_lead"]:
                w=wins[pair(r)]
                require(all(float(w[m+"_observed"])<float(w[m+"_expected"]) for m in ("all","tv")),
                        "Residual mismatch")
    print("Verified 561 profiles, 157,080 identity comparisons, both dated screens, all segment votes, "
          "ten replay hashes, 55 controls and the cross-study results.")


if __name__=="__main__":
    verify()
