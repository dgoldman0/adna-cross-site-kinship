"""Cross-check the selected and background locations, assignments and physical gaps."""
from collections import Counter, defaultdict
from itertools import product
from math import sqrt
from freeze import OUT, read, require

SETS = ("panel","outside_site")
TAGS = ("ts","tv")


def close(a,b):
    require(abs(float(a)-float(b))<1e-7, "Different score")


def check_search():
    rows = read(OUT/"members.tsv")
    require(len(rows)==len({r["master_id"] for r in rows})==len({r["genetic_id"] for r in rows})==1154,
            "Changed cohort")
    pool = {r["master_id"] for r in rows if r["damage"]==r["hold"]=="0"}-{"I14619","I14617","I14601"}
    audit = read(OUT/"identities.tsv")
    require(len(pool)==len(audit)==1142 and pool=={r["target"] for r in audit},"Identity checks")
    for r in audit:
        for k in ("parent","child","focus"):
            require(r[k+"_observed"]=="22" and float(r[k+"_max"])>.65 and r["hold"]=="0","Identity concern")
    cells = read(OUT/"locations.tsv")
    back = [r for r in cells if r["region"]=="background"]
    require(len(cells)==287 and len(back)==284,"Locations")
    require(Counter(round(float(r["end_cm"])-float(r["start_cm"]),2) for r in back)==
            {12:244,48.81:40},"Background grid")
    require(sum(int(r["both"]) for r in back)==10,"Background results")
    for r in cells:
        require(0<=int(r["both"])<=min(int(r["family"]),int(r["direct"]))
                and max(int(r["family"]),int(r["direct"]))<=int(r["tested"])<=len(pool),"Counts")
        require((r["top"] in pool)==(int(r["both"])>0),"Winner")
    scores = read(OUT/"fourth.tsv")
    for name,n in (("core",1051),("span",1053),("peak",1076)):
        cell, = [r for r in cells if r["region"]==name]
        group = [r for r in scores if r["region"]==name]
        require(len(group)==n==int(cell["tested"])==len({r["target"] for r in group}),"Scored assays")
        for k in ("family","direct","both"):
            require(sum(int(r[k]) for r in group)==int(cell[k]),"Decision count")
        order = []
        for r in group:
            require(r["target"] in pool,"Outside eligibility")
            fam = direct = True
            margins = []
            for tag,minimum in (("ts",120),("tv",35)):
                markers = int(r[tag+"_n"])
                require(markers>=minimum*(4 if name=="span" else 1),"Sparse quartet")
                t,u,m,b,d = [float(r[tag+"_"+k]) for k in
                             ("transmitted","parent_other","child_other","two_paths","focus")]
                fam &= t>max(u,m,b,0)
                direct &= d>0
                margins.append(min(t,d)/sqrt(markers))
            require((int(r["family"]),int(r["direct"]),int(r["both"]))==(fam,direct,fam and direct),
                    "Quartet screen")
            close(r["margin"],min(margins))
            order.append(-float(r["margin"]))
        require(order==sorted(order) and [int(r["rank"]) for r in group]==list(range(1,n+1)),"Ranks")
    require([(r["region"],r["target"]) for r in scores if r["both"]=="1"]==[("peak","I14065")],
            "Different fourth person")
    thirds = read(OUT/"quarters.tsv")
    require(len(thirds)==30,"Quarter comparisons")
    for reg,tag in product(("core","span","peak"),TAGS):
        parts = [r for r in thirds if r["region"]==reg and r["markers"]==tag]
        require([r["quarter"] for r in parts]==list("01234"),"Missing quarter")
        for k in ("n","transmitted","parent_other","child_other","two_paths","pair_parent","pair_child"):
            close(parts[0][k],sum(float(r[k]) for r in parts[1:]))
        if reg=="peak":
            r, = [r for r in read(OUT/"peaks.tsv") if r["method"]=="family" and
                  r["parent"]=="I14619" and r["target"]=="I14601"]
            require(r["chrom"]=="11" and r["start_cm"]=="60", "Unexpected winning window")
            close(r[tag+"_transmitted"],parts[0]["transmitted"])


def check_joint():
    groups = defaultdict(list)
    for r in read(OUT/"assignments.tsv"):
        require(int(r["shared"])==("T" in r["uncle"] and "T" in r["third"]),"Common copy code")
        groups[r["region"],r["reference"],r["markers"]].append(r)
    coverage = {(r["region"],r["reference"],r["markers"]):r for r in read(OUT/"map.tsv")}
    require(len(groups)==40 and groups.keys()==coverage.keys(),"Joint fits")
    fits = defaultdict(list)
    for r in read(OUT/"joint.tsv"):
        k = (r["region"],r["reference"],r["markers"])
        fits[k].append(r)
        close(float(r["best_shared"])-float(r["best_other"]),r["difference"])
        if r["omit"]=="0":
            group = groups[k]
            require(len(group)==45==len({(m["uncle"],m["third"]) for m in group}),"State count")
            require(all(m["n"]==r["n"]==coverage[k]["n"] for m in group),"Joint markers")
            for shared,field in (("1","shared"),("0","other")):
                eligible = [m for m in group if m["shared"]==shared]
                best = max(float(m["log_ratio"]) for m in eligible)
                close(r["best_"+field],best)
                match, = [m for m in eligible if m["uncle"]+"/"+m["third"]==r[field]]
                close(match["log_ratio"],best)
    require(fits.keys()==groups.keys(),"Missing joint fits")
    for k,rows in fits.items():
        require([r["omit"] for r in rows]==list("01234"),"Missing quarter omissions")
        require(sum(int(r["n"]) for r in rows[1:])==3*int(rows[0]["n"]),"Missing markers")
    sides = defaultdict(list)
    for r in read(OUT/"flanks.tsv"):
        k = (r["region"],r["reference"],r["markers"])
        close(float(r["best_shared"])-float(r["best_other"]),r["difference"])
        require(r["sparse"]=="0" and int(r["n"])>=(120 if k[2]=="ts" else 35),"Sparse side")
        sides[k].append(r)
    require(sides.keys()==set(product(("peak","chr8_union"),SETS,TAGS)),"Gap coverage")
    for k,(left,right) in sides.items():
        m = coverage[k]
        require(int(left["n"])+int(right["n"])==int(m["n"]) and
                left["last_bp"]==m["gap_left_bp"] and right["first_bp"]==m["gap_right_bp"]
                and int(left["last_bp"])<int(left["split_bp"])<int(right["first_bp"])
                and int(right["first_bp"])-int(left["last_bp"])==int(m["gap_bp"])>3_000_000,
                "Physical gap")
        require(float(left["difference"])>0 and (k[2]!="tv" or float(right["difference"])<0),
                "Different support on either side")
    summary = []
    for region in dict.fromkeys(k[0] for k in fits):
        rows = [r for k,group in fits.items() if k[0]==region for r in group]
        require(len(rows)==20,"Wrong number of sensitivity checks")
        keep = [r for r in rows if r["omit"]=="0"]
        entry = dict(region=region,chrom=rows[0]["chrom"],lo_cm=rows[0]["lo_cm"],hi_cm=rows[0]["hi_cm"],
                     whole_positive=sum(float(r["difference"])>0 for r in keep),
                     all_positive=sum(float(r["difference"])>0 for r in rows),
                     minimum=min(float(r["difference"]) for r in rows))
        for tag in TAGS:
            r = fits[region,"panel",tag][0]
            entry[tag+"_n"] = r["n"]
            entry[tag+"_difference"] = r["difference"]
        summary.append(entry)
    return summary
