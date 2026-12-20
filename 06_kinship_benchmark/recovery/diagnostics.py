"""Post-release diagnostics on the same sealed predictions. No reranking or rescoring."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from assess import check_locks, check, digest, read, write
from assemble import HERE
from sourcebook import rows


def compatible(degree, value):
    # Allow rounding to the nearest .01. Use the more permissive midpoint
    # between third degree and zero at the lower end of third degree.
    lower,upper = {"1":(.375,.75),"2":(.1875,.375),"3":(.0625,.1875)}[degree]
    return lower-.005 <= value <= upper+.005


def audit(work,out):
    check_locks(work)
    vault = work/"restricted"
    key = {r["code"]:r for r in read(vault/"key.tsv")}
    sw = {r["published"]:i for i,r in key.items() if r["pop"]=="S"}
    controls = {(r["a"],r["b"]):r for r in read(vault/"controls.tsv")}
    tab, = [r for r in read(HERE/"outputs/inputs.tsv") if r["input_id"].endswith(".xlsx")]
    check(digest(work/"sources"/tab["input_id"]) == tab["sha256"],"Changed S9")
    distribution = defaultdict(list)
    for n,r in rows(work/"sources","S",9,1):
        if r["A"] not in sw or r["B"] not in sw or r["H"]=="Inf":
            continue
        pair = tuple(sorted((sw[r["A"]],sw[r["B"]])))
        record = controls[pair]
        degree, v = r["H"][0], float(r["F"])
        check(record["paper"]==degree,"S9 degree mapping")
        distribution[record["status"],degree].append((v,min(float(r["I"]),float(r["J"]))))
    write(out/"swedish_labels.tsv",[dict(status=state,degree=d,pairs=len(values),
        below_point_one=sum(depth < .1 for v,depth in values),
        outside_midpoints=sum(not compatible(d,v) for v,depth in values),
        median_lower_coverage=median(depth for v,depth in values),
        median_relatedness=median(v for v,depth in values))
        for (state,d),values in sorted(distribution.items())])
    losses, strata, identity = [], [], []
    for pop in ("S","V"):
        selected = defaultdict(list)
        groups = defaultdict(Counter)
        for r in read(work/"coded"/(pop+"0")/"predictions.tsv"):
            x,y = r["a"],r["b"]
            c = controls.get((x,y),{})
            if r["disposition"]=="check_identity" or r["read_degree"]=="-2":
                identity.append(dict(pop=pop,markers=r["markers"],tv=r["tv"],adaptive=r["disposition"],
                    eligibility=r["status"],read_degree=r["read_degree"],label=c.get("status","unlisted")))
            degree = c.get("archive","NA")
            if degree != "NA":
                markers = int(r["markers"])
                site = "within" if key[x]["site"]==key[y]["site"] else "between"
                overlap = ("under_3000" if markers<3000 else "3000_19999" if markers<20000 else
                           "20000_99999" if markers<100000 else "100000_plus")
                for group,value in (("site",site),("overlap",overlap),("overall","all")):
                    entry = groups[group,value,degree]
                    entry["pairs"]+=1
                    entry["scored"]+=int(r["status"]=="scored")
                    entry["correct_degree"]+=int(r["read_degree"]==degree)
                    for f in ("adaptive_flag","read_native","ordinary_stable","read_stable","wide_stable","direct"):
                        entry[f]+=int(r[f])
            for method in ("adaptive","plink"):
                if r[method+"_top"]=="1":
                    selected[method,"kept" if r["direct"]=="1" else "lost"].append((r,degree))
                    selected[method,"all"].append((r,degree))
        for (group,value,degree),s in sorted(groups.items()):
            strata.append(dict(pop=pop,group=group,value=value,archive_degree=degree,**s))
        for (method,state),members in sorted(selected.items()):
            markers = [int(r["markers"]) for r,d in members]
            losses.append(dict(pop=pop,method=method,outcome=state,pairs=len(members),
                archive_first=sum(d=="1" for r,d in members),archive_second=sum(d=="2" for r,d in members),
                adaptive_flags=sum(int(r["adaptive_flag"]) for r,d in members),
                read_first=sum(r["read_degree"]=="1" for r,d in members),
                read_positive=sum(int(r["read_native"]) for r,d in members),
                joint=sum(int(r["joint"]) for r,d in members),min_overlap=min(markers),
                median_overlap=median(markers),max_overlap=max(markers)))
    write(out/"shortlist_diagnostics.tsv",losses)
    write(out/"archive_groups.tsv",strata)
    write(out/"identity_warnings.tsv",identity,
          ["pop","markers","tv","adaptive","eligibility","read_degree","label"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    audit(args.work,args.out)
