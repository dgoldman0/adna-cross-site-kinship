"""Audit the saved non-Pacific comparison and optionally replay both builder searches."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys

from control import HERE, REC, TRIO, A, C, PACK, require, study_input
from study import BASE, digest, read, setup
from run import summary


def equal(rows, expected, name):
    require(rows==[{k:str(v) for k,v in r.items()} for r in expected],name)


def verify(folder, builder):
    sys.path.insert(0,str(BASE/"03_adaptive_kinship"))
    from calibrate import summarize
    from joint.review import review
    from measure import arm_pairs,search
    def get(name):
        return read(folder/(name+".tsv"))
    origin = {r["input_id"]:r["sha256"] for r in
              read(REC/"outputs/inputs.tsv")+read(HERE.parent/"outputs/inputs.tsv")}
    origin.update({"restricted/"+r["file"]:r["sha256"] for r in read(REC/"outputs/label_lock.tsv")})
    origin["coded/V0/panel.npz"] = PACK
    for r in get("inputs"):
        name = r["input_id"]
        if name in origin:
            require(r["sha256"]==origin[name],name)
        if name.startswith("genetic_network/") and builder:
            require(r["sha256"]==digest(builder/name),name)
        if name not in origin or name.startswith("02_pacific/"):
            path = study_input(name)
            require(r["sha256"]==digest(path) and int(r["size_bytes"])==path.stat().st_size,name)
    cases = get("selection")
    require(len(cases)==2 and cases[0]["ordered_people"]==" ".join(TRIO)
            and int(cases[0]["fewest_markers"])>int(cases[1]["fewest_markers"]),"Selection")
    source = get("source")
    require([(r["table_row"],r["kin"],r["archive_degree"],r["breadr"]) for r in source]==[
        ("24638","pc","1","First_Degree"),("24658","sec","2","Second_Degree"),
        ("26823","pc","1","First_Degree")],"Source calls")
    require(all(float(r["margin"])>3 for r in source),"KIN threshold")
    people = {r["person"]:r for r in get("people")}
    require(len(people)==375 and len({r["assay"] for r in people.values()})==375,"Roster")
    refs = [r["family"] for r in people.values() if r["representative"]=="1"]
    require(len(set(refs))==len(refs)==56 and len({people[x]["family"] for x in TRIO})==1,"Reference")
    known = {(r["a"],r["b"]) for r in get("recorded")}
    arms = set(arm_pairs(known))
    require(len(known)==1656 and len(arms)==35 and (A,C) not in known,"Withheld endpoint")
    checks = get("identity")
    require({(r["a"],r["b"]) for r in checks}==arms|{(A,C)},"Missing identity profile")
    for r in checks:
        require(int(r["min_chr_sites"])>0 and r["status"]=="usable" and
                max(float(r[f"chr{i}"]) for i in range(1,23))>.65,"Identity check")
    measured = get("intervals")
    spans = defaultdict(list)
    for r in measured:
        require((r["a"],r["b"]) in arms and int(r["start_bp"])<int(r["end_bp"]),"Unexpected arm")
        spans[r["a"],r["b"],r["mode"]].append(float(r["end_cm"])-float(r["start_cm"]))
    require(len(get("arm_scans"))==70 and len(measured)==500,"Arm measurements")
    for r in get("arm_scans"):
        lengths = spans[r["a"],r["b"],r["mode"]]
        require(not lengths or float(r["peak_gain"])>10,"Segment below opening penalty")
        require(int(r["segments"])==len(lengths) and float(r["total_cm"])==sum(lengths)
                and float(r["longest_cm"])==max(lengths,default=0)<=float(r["continuous_cm"]),"Segments")
    if builder:
        setup(builder)
        for name,rows in search(people,known,measured,set()).items():
            equal(get(name),rows,name)
    require([(r["rank"],r["ties"]) for r in get("ranks")]==
            [("1","1"),("1","1"),("1","25"),("12","2")],"Ranks")
    masks = defaultdict(list)
    for r in get("masks"):
        masks[r["control"]].append({k:v for k,v in r.items() if k!="control"})
    require(len(masks["Moedling_common"])==22 and masks["Moedling_common"]==masks["Guam_common"],
            "Different sites or role-specific missingness")
    scores = get("scores")
    require([r for r in scores if r["control"]=="Guam"]==
            [r for r in read(HERE.parent/"outputs/scores.tsv") if r["control"]=="Guam"],"Guam replay")
    fits = get("fits")
    equal(fits,summary(scores),"Best fits")
    require(len(fits)==24 and len(scores)==24*70,"Model counts")
    for f in fits:
        fields = ("control","markers","view")
        sub = [r for r in scores if all(r[k]==f[k] for k in fields)]
        require(len({r["model"] for r in sub})==70,"Model set")
        high = max(float(r["log_ratio"]) for r in sub)
        for r in sub:
            loss = high-float(r["log_ratio"])
            require(abs(loss-float(r["loss"]))<1e-6 and int(r["best"])==int(loss<=.00001),"Score")
        if f["view"]=="arms":
            require(f["ac"]=="0" and f["descent_loss"]==f["separate_loss"]=="0.0","Mask")
        if f["view"]=="joint":
            require(int(f["sites"])==sum(int(m["tv" if f["markers"]=="tv" else "sites"])
                                        for m in masks[f["control"]]),"Map")
            if f["control"].startswith("Moedling"):
                require(f["top"]=="descent_1_1,reverse_1_1","Austrian result")
    assessed = []
    for name in ("Moedling","Moedling_common"):
        for level in ("unlabelled","parent_child","directed"):
            possible = [r for r in get("feasibility") if r["information"]==level]
            assessed.extend(dict(control=name,information=level,**r) for r in
                            review([s for s in scores if s["control"]==name],possible))
    equal(get("assessment"),assessed,"Role constraints")
    diag = get("diagnostic")
    for mode in ("all","tv"):
        data = [r for r in diag if r["mode"]==mode]
        f, = [r for r in fits if r["control"]=="Moedling" and r["markers"]==mode and r["view"]=="joint"]
        require(len(data)==22 and min(float(r["without"]) for r in data)>0 and
                abs(sum(float(r["delta"]) for r in data)-float(f["siblings_loss"]))<.0001,"Omissions")
    require(sum(r["mode"]=="matched" and float(r["delta"])>0 for r in diag)==64,"Subsets")
    trials = get("trials")
    require(len(trials)==len({tuple(r[k] for k in ("steps","truth","pct","draw","view"))
                               for r in trials})==7488,"Gene drops")
    for r in trials:
        if r["view"]=="arms":
            require(r["ac"]=="0" and abs(float(r["descent"])-float(r["separate"]))<.00001,"Disjoint arms")
    equal(get("recovery"),summarize(trials),"Simulation outcomes")
    print("Verified the Mödling family, 35 recorded arms, 24 fits of 70 pedigrees, "
          "matched calls across 22 chromosomes, the original Guam scores and 832 simulations.")
    if builder:
        print("Rebuilt both network rankings on all markers and transversions.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder",type=Path)
    cli.add_argument("--outputs",type=Path,default=HERE/"outputs")
    args = cli.parse_args()
    verify(args.outputs,args.builder)
