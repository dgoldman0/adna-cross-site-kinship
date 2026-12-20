"""Join two previously locked packages and export counts, never genotypes or pair keys."""
import argparse
from collections import defaultdict
import csv
from itertools import combinations
from pathlib import Path
import re
import shutil
from assemble import SITES
from predict import ROUTES, check, digest, read, write, utc
from summaries import distance

METHODS = ("adaptive_top","plink_top","read_top","adaptive_top_stable","plink_top_stable",
           "read_top_stable","adaptive_flag","read_native","ordinary","ordinary_stable","read_stable",
           "wide","wide_stable","direct","automatic","review")
CONTRASTS = (
    ("adaptive_top","plink_top"), ("adaptive_top_stable","plink_top_stable"),
    ("adaptive_flag","read_native"), ("ordinary_stable","read_stable"),
    ("ordinary","ordinary_stable"), ("read_native","read_stable"), ("wide_stable","ordinary_stable"),
    ("direct","wide_stable"), ("wide_stable","automatic"), ("read_native","wide_stable"))
CATEGORIES = ("unlisted","identity","disagreement","fractional","weak_or_secondary")
check(set(METHODS) == set(ROUTES), "Method register")


def check_locks(work):
    coded, vault = work/"coded", work/"restricted"
    for parent, filename in ((coded,"prediction_lock.tsv"), (vault,"label_lock.tsv")):
        lines = read(parent/filename)
        check(lines and len({r["file"] for r in lines}) == len(lines), "Invalid seal")
        for row in lines:
            check(digest(parent/row["file"]) == row["sha256"], "Broken seal")
    check([r["panel"] for r in read(coded/"checks.tsv")] ==
          [r["panel"] for r in read(coded/"fits.tsv") if r["status"]=="fit"], "Panel coverage")


def dates(r):
    hit = re.match(r"(\d+)[-–](\d+) (?:cal)?(BCE|CE)\b", r["date"])
    if hit is None:
        return None
    a,b,t = hit.groups()
    sign = -1 if t == "BCE" else 1
    method = r["date_method"]
    basis = "direct" if method.startswith("Direct:") else (
        "context" if method.startswith("Context:") else "family" if "Tether" in method else "unknown")
    return (*sorted((sign*int(a),sign*int(b))),basis)


def interval(a,b):
    if not a or not b:
        return "unknown"
    gap = max(0,max(a[0],b[0])-min(a[1],b[1]))
    basis = ("family" if "family" in (a[2],b[2]) else "unknown" if "unknown" in (a[2],b[2])
             else "context" if "context" in (a[2],b[2]) else "direct")
    return basis + ("_overlap" if not gap else "_gap_1_100" if gap <= 100 else "_gap_over_100")


def fits(path, population, people, checks):
    fits = {}
    detail = {}
    status = defaultdict(set)
    for name, meta in checks.items():
        if name[0] != population:
            continue
        rows = {k:set() for k in METHODS+("eligible","available","read_available","identity")}
        source = path/name/"predictions.tsv"
        check(digest(source) == meta["predictions_sha256"], "Score file differs")
        n = int(name[1:])
        expected = sorted(k for k,r in people.items() if n == 0 or r["site"] == SITES[population][n-1])
        with source.open() as h:
            for pair, r in zip(combinations(expected,2),csv.DictReader(h,delimiter="\t"),strict=True):
                check(pair == (r["a"], r["b"]), "Order or site disagreement")
                rows["available"].add(pair)
                if r["read_degree"] != "-3":
                    rows["read_available"].add(pair)
                if r["status"] == "scored":
                    rows["eligible"].add(pair)
                if r["disposition"] == "check_identity":
                    rows["identity"].add(pair)
                for method in METHODS:
                    if r[method] == "1":
                        rows[method].add(pair)
                if n == 0:
                    status["eligibility",r["status"]].add(pair)
                    status["overlap","under_3000" if int(r["markers"]) < 3000 else
                           "3000_19999" if int(r["markers"]) < 20000 else
                           "20000_99999" if int(r["markers"]) < 100000 else "100000_plus"].add(pair)
                    status["read_degree",r["read_degree"]].add(pair)
                    if r["disposition"] == "check_identity" or r["read_degree"] == "-2":
                        status["identity_review", "yes"].add(pair)
                    if r["joint"] == "1":
                        status["density","passes" if int(r["matched"]) >= 11 else "fails"].add(pair)
                if r["adaptive_rank"] != "NA" or r["mismatch_rank"] != "NA":
                    detail[name,pair] = r
        check(len(rows["available"]) == int(meta["possible"]) and len(rows["eligible"]) == int(meta["scored"])
              and len(rows["read_available"]) == int(meta["read_pairs"]), "Fit totals")
        check(all(len(rows[m+"_top"]) == int(meta["slots"]) for m in ("adaptive","plink","read")),
              "Unequal capacity")
        check(rows["read_top"] == rows["plink_top"], "Mismatched lists")
        check(rows["automatic"] <= rows["wide_stable"] <= rows["direct"] <= rows["eligible"], "Follow-up")
        fits[name] = rows
    pooled = fits[population+"0"]
    parts = [s for k,s in fits.items() if k[1:]!="0"]
    local = {k:set().union(*(s[k] for s in parts)) for k in pooled}
    check(sum(len(s["available"]) for s in parts) == len(local["available"]), "Repeated site")
    fits[population+"L"] = local
    fits[population+"U"] = {k:local[k] | pooled[k] for k in pooled}
    fits[population+"P"] = {k:s & local["available"] for k,s in pooled.items()}
    return fits, status, detail


def compare(row, data, group, ref, out):
    common = data["eligible"]
    for left,right in CONTRASTS:
        x,y = data[left], data[right]
        out.append(dict(**row,group=group,left=left,right=right,controls=len(ref),eligible=len(ref & common),
                        both=len(ref & x & y),left_only=len((ref & x)-y),right_only=len((ref & y)-x),
                        neither=len(ref-(x|y)),common_both=len(ref & x & y & common),
                        common_left=len((ref & x & common)-y),common_right=len((ref & y & common)-x)))


def evaluate(pop, work, key, labels, checks, tables):
    people = {k:r for k,r in key.items() if r["pop"] == pop}
    date = {k:dates(r) for k,r in people.items()}
    runs, status, detail = fits(work/"coded",pop,people,checks)
    pooled = runs[pop+"0"]
    sites = {r["site"]:pop+str(SITES[pop].index(r["site"])+1) for r in people.values()}
    control, refs = set(), defaultdict(set)
    category, sep = defaultdict(set), defaultdict(set)
    for pair in pooled["available"]:
        a,b = pair
        x,y = people[a],people[b]
        location = "within" if x["site"] == y["site"] else (
            "apart" if distance(x["lat"],x["lon"],y["lat"],y["lon"]) >= 10 else "near")
        sep[location].add(pair)
        status["location",location].add(pair)
        status["dates",interval(date[a],date[b])].add(pair)
        status["sites","-".join(sorted((sites[x["site"]],sites[y["site"]])))].add(pair)
        label = labels.get(pair,{})
        kind = label.get("status","unlisted")
        category[kind].add(pair)
        if label.get("degree","NA") != "NA":
            control.add(pair)
            refs["degree_"+label["degree"]].add(pair)
            refs[kind].add(pair)
        for kind in ("archive","paper","breadr"):
            if label.get(kind,"NA") != "NA":
                refs[kind].add(pair)
    check(control == category["shared"] | category["paper_only"] | category["archive_only"],
          "Control statuses")
    refs["both_sources"] = category["shared"]
    refs["all"] = control
    refs["cross_site"] = control - sep["within"]
    refs["apart"] = control & sep["apart"]
    refs["first_second"] = refs["degree_1"] | refs["degree_2"]
    for group in ("degree_1","degree_2","degree_3","archive","paper","paper_only","archive_only"):
        refs.setdefault(group,set())
    for name,data in runs.items():
        eligible = data["eligible"]
        universe = data["available"]
        truth = control & universe
        for method in METHODS:
            found = data[method]
            tables["recovery"].append(dict(panel=name,method=method,pairs=len(universe),
                eligible=len(eligible),controls=len(truth),scorable=len(truth & eligible),
                alerts=len(found),hits=len(found & truth),scorable_hits=len(found & truth & eligible),
                **{cat:len(found & category[cat]) for cat in CATEGORIES}))
        compare(dict(panel=name),data,"all",truth,tables["contrasts"])
        if name[1:] in ("0","U"):
            for k, subset in sorted(refs.items()):
                tables["controls"].append(dict(panel=name,group=k,controls=len(subset),
                    scorable=len(subset & eligible),**{m:len(data[m] & subset) for m in METHODS}))
                if k != "all":
                    compare(dict(panel=name),data,k,subset,tables["contrasts"])
        if name[1:] == "0":
            for (kind,value),subset in sorted(status.items()):
                tables["breakdown"].append(dict(pop=pop,group=kind,value=value,pairs=len(subset),
                    eligible=len(subset & eligible),controls=len(subset & truth),
                    scorable=len(subset & truth & eligible),
                    **{m:len(data[m] & subset & truth) for m in METHODS}))
                if kind == "location":
                    for m in METHODS:
                        tables["locations"].append(dict(pop=pop,location=value,method=m,
                            selected=len(data[m] & subset),documented=len(data[m] & subset & truth),
                            unlisted=len(data[m] & subset & category["unlisted"])))
            for site in sorted(set(sites.values())):
                subset = {p for p in truth if site not in (sites[people[p[0]]["site"]],sites[people[p[1]]["site"]])}
                tables["omissions"].append(dict(pop=pop,omitted=site,controls=len(subset),
                    scorable=len(subset & eligible),**{m:len(data[m] & subset) for m in METHODS}))
    for cat in sorted(set(CATEGORIES) | {"shared","paper_only","archive_only"}):
        tables["sources"].append(dict(pop=pop,status=cat,pairs=len(category[cat]),
            scorable=len(category[cat] & pooled["eligible"])))
    for (name,pair), r in sorted(detail.items()):
        label = labels.get(pair,{})
        tables["shortlists"].append(dict(panel=name,adaptive_rank=r["adaptive_rank"],
            mismatch_rank=r["mismatch_rank"],status=label.get("status","unlisted"),
            degree=label.get("degree","NA"),read_degree=r["read_degree"],stable=r["direct"],
            votes=r["votes"],matched=r["matched"],markers=r["markers"],tv=r["tv"]))
    for name, data in (("pooled",pooled),("local",runs[pop+"L"])):
        for method in METHODS:
            opposite = runs[pop+"L"] if name == "pooled" else pooled
            new = control & (data[method] - opposite[method])
            tables["refit"].append(dict(pop=pop,fit=name,method=method,unique_hits=len(new),
                outside_other_panel=len(new-opposite["available"]),
                other_withheld=len((new & opposite["available"])-opposite["eligible"]),
                other_eligible=len(new & opposite["eligible"])))
    check(all(pair in pooled["available"] for pair in labels if pair[0][0] == pop), "Unaccounted label")


def assess(work, out):
    check_locks(work)
    vault, coded = work/"restricted", work/"coded"
    checks = {r["panel"]:r for r in read(coded/"checks.tsv")}
    key = {r["code"]:r for r in read(vault/"key.tsv")}
    raw = read(vault/"controls.tsv")
    labels = {(r["a"],r["b"]):r for r in raw}
    check(len(raw) == len(labels), "Repeated control")
    tables = defaultdict(list)
    for pop in ("S","V"):
        evaluate(pop,work,key,labels,checks,tables)
    out.mkdir(parents=True,exist_ok=True)
    for name, data in tables.items():
        write(out/(name+".tsv"),data)
    for path in (vault/"inventory.tsv",vault/"mapping.tsv",coded/"fits.tsv",coded/"checks.tsv",
                 coded/"prediction_lock.tsv",vault/"label_lock.tsv"):
        shutil.copyfile(path,out/path.name)
    write(out/"release.tsv", [dict(unsealed_utc=utc(),labels_sha256=digest(vault/"label_lock.tsv"),
        predictions_sha256=digest(coded/"prediction_lock.tsv"))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    assess(args.work,args.out)
