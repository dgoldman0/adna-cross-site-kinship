"""Rebuild all review, recovery, detection and decision summaries without genotypes."""
import argparse
import ast
from itertools import product
from statistics import mean

from index import ROOT, OUT, write, source, require
from selection import inputs, audit, POLICIES, RULES, table

MASK = ROOT/"04_eastern_mediterranean/network/baseline/medieval_jewish_kinship/stage4b_density_audit_and_fig7.py"


def exclusion_map():
    # Read the published study's constant without executing its figure script.
    tree = ast.parse(MASK.read_text())
    data, = [ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign)
             and getattr(n.targets[0],"id",None)=="CENTROMERES_GRCH37"]
    require(set(data)==set(range(1,23)),"Centromere mask")
    return data


def region(mask, c, first, last):
    left,right = mask[c]
    if first<=right and last>=left:
        return "centromere"
    if first<=right+2_000_000 and last>=left-2_000_000:
        return "margin"
    if c==6 and first<=35_000_000 and last>=25_000_000:
        return "chr6"
    if c==8 and first<=13_000_000 and last>=7_000_000:
        return "chr8"
    return "-"


def percent(n,d):
    return round(100*n/d, 5) if d else "NA"


def classify(rows, label="", age=24):
    flags, values = [], []
    for s in (0,1):
        r = rows[s,age]
        y, o = int(r[label+"young"]), int(r[label+"old"])
        n = int(r["per_class"])
        flags.append(5*(y+o)>=8*n and 10*min(y,o)>=7*n)
        values.append(percent(y+o,2*n))
    return *values, int(all(flags))


def outcomes(p, rows, mask):
    selected = {r["key"]:r for r in rows}
    def gather(name, many=False):
        data = table(p+"_"+name)
        result = {k:{} for k in selected}
        for r in data:
            k = r["key"]
            require(k in selected, name+" key")
            if many:
                result[k][int(r["stress"]),int(r["older"])] = r
            else:
                result[k] = r
        require(len(data)==len(selected)*(4 if many else 1), "Replicate count")
        return result
    scores, validation = gather("recovery",True),gather("validation",True)
    detection, spans = gather("detection"),gather("spans")
    output = {}
    for k,r in sorted(selected.items()):
        d,b = detection[k],spans[k]
        n = int(d["trials"])
        require(n==500 and 0<=int(d["retained"])<=int(d["usable"])<=int(d["swaps"]),"Disruption")
        for kind in ("insert","background"):
            require(0<=int(d[kind+"_direct"])<=int(b[kind+"_connected"])<=int(b[kind+"_any"])
                    <=int(d[kind+"_checked"])<=n,"Detection")
        require(0<=int(b["joint"])<=int(b["n_sites"]) and
                0<int(b["gap_bp"])<=int(b["last_bp"])-int(b["first_bp"]), "Physical span")
        for tag in product((0,1),(12,24)):
            a,v = scores[k][tag],validation[k][tag]
            require(int(a["per_class"])==500 and int(v["per_class"])==2000 and 0<=float(v["auc"])<=1,"Trial")
            for j in ("young","old"):
                require(0<=int(a["found_"+j])<=min(int(d["insert_direct"]),int(a[j]))
                        and int(a[j])<=n and 0<=int(a["exact_"+j])<=n,"Recovery")
                require(0<=int(v["zero_"+j])<=2000 and 0<=int(v["median_"+j])<=2000,"Validation")
        ordinary,stress,passed = classify(scores[k])
        ey,eo,endpoint = classify(scores[k],"exact_")
        ordinary_v,stress_v,cal = classify(validation[k],"median_")
        z1,z2,zpass = classify(validation[k],"zero_")
        x = scores[k][1,24]
        item = dict(policy=p,key=k,chrom=r["chrom"],lo_cm=r["start"],hi_cm=int(r["start"])+8,
                    people=r["people"],k=int(r["k"]),sites=r["sites"],panels=r["panels"],
                    gap_years=r["gap_years"],run_cm=r["run_cm"],stored=r["stored"],direct=r["direct"],
                    triple_tv=int(r["triple_tv"]),rare=r["rare"],
                    map_flag=region(mask,int(r["chrom"]),int(b["first_bp"]),int(b["last_bp"])),
                    ordinary=ordinary,stress=stress,young=percent(int(x["young"]),n),
                    old=percent(int(x["old"]),n),useful=passed,stress_12=classify(scores[k],age=12)[1],
                    exact=eo,exact_pass=endpoint,validation_zero=z2,calibrated=stress_v,
                    calibrated_ordinary=ordinary_v,calibrated_pass=cal,auc=validation[k][1,24]["auc"],
                    joint_ordinary=classify(scores[k],"found_")[0])
        for u in (d,b):
            item.update({name:int(value) for name,value in u.items() if name!="key"})
        output[k] = item
    return output


def summarize(p, rows, items):
    methods = {}
    for single in (0,1):
        for rule in RULES:
            block = [items[r["key"]] for r in rows if r["rule"]==rule and int(r["single"])==single]
            require(len(block)==12,"Review budget")
            r = dict(policy=p,single=single,rule=rule,reviewed=len(block),
                     three_plus=sum(b["k"]>=3 for b in block),strict=sum(b["triple_tv"]==1 for b in block),
                     flagged=sum(b["map_flag"]!="-" for b in block))
            for key in ("useful","exact_pass","calibrated_pass","trials","insert_checked","insert_any",
                        "insert_connected","insert_direct","background_checked","background_direct",
                        "usable","retained"):
                r[key] = sum(b[key] for b in block)
            for key in ("ordinary","stress","young","old","stress_12","exact","joint_ordinary",
                        "validation_zero","calibrated_ordinary","calibrated"):
                r[key] = round(mean(b[key] for b in block),5)
            methods[single,rule]=r
    tests=[]
    for comparator in RULES[1:5]:
        a,b = methods[0,"information"],methods[0,comparator]
        gain = round(a["stress"]-b["stress"],4)
        more = a["useful"]-b["useful"]
        restricted = round(methods[1,"information"]["stress"]-methods[1,comparator]["stress"],4)
        tests.append(dict(policy=p,baseline=comparator,additional=more,stress_gain_pp=gain,
                          single_gain_pp=restricted,meets=int(more>=2 and gain>=5 and restricted>0)))
    return list(methods.values()),tests


def run(rebuild):
    members = inputs()
    mask = exclusion_map()
    report = {"mask_input":[source(str(MASK.relative_to(ROOT)),MASK,"adna-cross-site-kinship")],
              "inventory":[],"coverage":[],"review":[],"performance":[],"decision":[]}
    for p in POLICIES:
        rows,summary,controls = audit(p,members)
        items = outcomes(p, rows, mask)
        performance,decision = summarize(p,rows,items)
        report["inventory"].append(summary)
        report["coverage"].extend(controls)
        report["review"].extend(items.values())
        report["performance"].extend(performance)
        report["decision"].extend(decision)
        print(p,len(items),"unique reviews,",sum(x["useful"] for x in items.values()),
              "pass both conditions,",sum(x["calibrated_pass"] for x in items.values()),
              "pass on the separate calibrated test")
    for name,data in report.items():
        write(OUT/(name+".tsv"),data,check=not rebuild)
    print("Default ranking criteria met",all(r["meets"] for r in report["decision"]))


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--summarize",action="store_true",help="Regenerate the derived reports")
    run(ap.parse_args().summarize)
