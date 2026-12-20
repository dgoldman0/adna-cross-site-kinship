"""Repeat one Study 8 comparison and equalize the observed SNPs in the two families."""
import argparse
from itertools import combinations
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from control import HERE, A, B, C, TRIO, SNP, inventory, metadata, require
from measure import arm_pairs, check_identity, intervals, match, search
from observations import Archive
from study import NET, CONTROLS, setup, read, write
from run import summary


class Vienna(Archive):
    def __init__(self,args,labels,people,needed):
        # inventory() has checked the public matrix, order key, annotation and map.
        self.decode(args.recovery/"coded/V0/panel.npz",args.archive/SNP,people,
                    {"required":sorted(needed)},labels,56)


def evaluate(args):
    start = monotonic()
    sources = list(inventory(args))
    setup(args.builder)
    from genetic_network.pedigrees.families import families
    from joint.inference import scores
    from joint.model import engine
    from joint.review import review
    from calibrate import simulate_controls,summarize
    from diagnose import diagnostic
    require(not args.out.exists(),"Choose an unused directory")
    args.out.mkdir(parents=True)
    def put(name,data):
        write(args.out/(name+".tsv"),data)
    labels,people,known,source,selection = metadata(args)
    put("inputs",sources)
    put("source",source)
    put("selection",selection)
    put("people",people.values())
    put("recorded", (dict(a=x,b=y) for x,y in sorted(known)))
    arms = arm_pairs(known)
    print("Eligible controls",len(selection),"recorded arms",len(arms),flush=True)
    archive = Vienna(args,labels,people,set().union(*arms))
    full,pos = archive.observe(TRIO,positions=True)
    refs = {archive.refs[people[x]["family"]] for x in TRIO}
    checks = list(check_identity(archive,refs,set(arms)|{(A,C)},pos))
    held = {(r["a"],r["b"]) for r in checks if r["status"]!="usable"}
    put("identity",checks)
    require(not held.intersection(combinations(TRIO,2)),"Focal identity hold")
    print("Austrian map",len(pos),"holds",len(held),flush=True)
    with TemporaryDirectory() as tmp:
        scans = []
        measured = list(intervals(archive,sorted(set(arms)-held),tmp,scans))
        put("arm_scans",scans)
        put("intervals",measured)
        tables = search(people,known,measured,held)
        for k,v in tables.items():
            put(k,v)
        print("Search",tables["ranks"],flush=True)
        fn = engine(tmp)
        pacific = {r["person"]:r for r in read(NET/"people.tsv")}
        prior = Archive(args.pacific,args.archive/SNP,pacific,{"Guam":CONTROLS["Guam"]})
        require(all(np.array_equal(getattr(archive,k),getattr(prior,k)) for k in ("chrom","bp","cm","tv")),
                "Marker map mismatch")
        guam,jdx = prior.observe(CONTROLS["Guam"],positions=True)
        matched,match_guam,shared = match((full,pos),(guam,jdx))
        print("Matched sites",len(matched.cm),int(matched.tv.sum()),flush=True)
        fits,assessments,masks = [],[],[]
        for name,obs,loc in (("Moedling",full,pos),("Guam",guam,jdx),("Moedling_common",matched,shared),
                             ("Guam_common",match_guam,shared)):
            data = list(scores(fn,obs,families()))
            fits.extend(dict(control=name,**r) for r in data)
            if name.startswith("Moedling"):
                for level in ("unlabelled","parent_child","directed"):
                    possible = [r for r in tables["feasibility"] if r["information"]==level]
                    assessments.extend(dict(control=name,information=level,**r) for r in review(data,possible))
            for c in range(1,23):
                keep = obs.chrom==c
                calls = obs.calls[keep]<2
                design = np.column_stack((archive.bp[loc[keep]],obs.tv[keep],calls)).astype("<i8")
                masks.append(dict(control=name,chrom=c,sites=int(keep.sum()),tv=int(obs.tv[keep].sum()),
                                  triple=int(calls.all(axis=1).sum()),ab=int(calls[:,[0,1]].all(axis=1).sum()),
                                  bc=int(calls[:,[1,2]].all(axis=1).sum()),ac=int(calls[:,[0,2]].all(axis=1).sum()),
                                  design_sha256=sha256(design.tobytes()).hexdigest()))
        put("masks",masks)
        put("scores",fits)
        put("fits",summary(fits))
        put("assessment",assessments)
        put("diagnostic",diagnostic(fn,full))
        previous = [r for r in read(HERE.parent/"outputs/scores.tsv") if r["control"]=="Guam"]
        require(previous==[r for r in read(args.out/"scores.tsv") if r["control"]=="Guam"],"Guam replay")
        print(f"Family fits and Guam replay in {monotonic()-start:.1f} seconds",flush=True)
        trials = list(simulate_controls(fn,full,args.workers))
        put("trials",trials)
        put("recovery",summarize(trials))
    print(f"Finished in {monotonic()-start:.1f} seconds",flush=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("recovery","archive","pacific","builder","out"):
        cli.add_argument("--"+name,type=Path,required=True)
    cli.add_argument("--workers",type=int,choices=range(1,17),default=4)
    evaluate(cli.parse_args())
