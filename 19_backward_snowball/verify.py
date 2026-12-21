"""Offline checks of the registered rankings, disjoint evidence, pairs and decision."""
from collections import defaultdict
from dataclasses import replace
from itertools import combinations
from math import fsum

from proposals import Candidate, blind_routes, controls, geometry, intersect, select, selection_rows
from registry import HERE, ENGINE, PRODUCTS, check, digest, identities, old, read, source_files
from report import tabulate

OUT = HERE/"outputs"
CHROM = range(1,23)
MODELS = ("down", "up", "parents", "half", "full", "siblings_as_parents", "older_U", "older_V")


def rows(name):
    return read(OUT/(name+".tsv"))


def compare(name, expected):
    table = rows(name)
    for i,(r,s) in enumerate(zip(table, expected, strict=True), 1):
        check(r == {k:str(v) for k,v in s.items()}, f"{name} row {i}")


def inputs():
    sums = {name:sha for sha,name in (s.split() for s in (HERE/"checksums.sha256").read_text().splitlines())}
    check({str(p.relative_to(HERE)) for p in OUT.glob("*.tsv")} == set(sums), "Table inventory")
    for name, expected in sums.items():
        check(digest(HERE/name) == expected, name)
    records = {r["input_id"]:r for r in rows("inputs")}
    check(len(records) == len(rows("inputs")) == 90, "Input inventory")
    for path,name,source in source_files():
        check(digest(path) == records[name]["sha256"] and
              source == records[name]["public_source_accession"], name)
    prior = {r["input_id"]:r for r in old("inputs")}
    for name,r in records.items():
        check(len(bytes.fromhex(r["sha256"])) == 32 and r["public_source_accession"], name)
        if name in prior:
            check(r["sha256"] == prior[name]["sha256"], name)
        if name.startswith("genetic_kinship/"):
            check(r["public_source_accession"].endswith(ENGINE), name)
    check(records["transmissions/products.tsv"]["sha256"] == PRODUCTS, "Transmission source")
    check(len(old("participants")) == 1916 and sum(int(r["spans"]) > 0 for r in old("arms")) == 180,
          "Merged screen")


def histories(people):
    """Rebuild the two-chromosome omissions from the 22 single-omission totals."""
    neighbors = defaultdict(set)
    for r in old("arms"):
        if r["evidence"] == "parent_child":
            neighbors[r["a"]].add(r["b"])
            neighbors[r["b"]].add(r["a"])
    trios = {(a,b,c) for b in neighbors for a,c in combinations(sorted(neighbors[b]), 2)}
    fits = {(r["a"], r["b"], r["c"], r["mode"], int(r["omitted"])):r for r in rows("pedigrees")}
    check(len(trios) == 4 and len(fits) == len(rows("pedigrees")) == 176, "Trio fits")
    joint = {}
    def retained(scores, margin=2):
        return ",".join(sorted(k for k,x in scores.items() if max(scores.values())-x <= margin))
    for trio in trios:
        for mode in ("all","tv"):
            results = {c:fits[(*trio,mode,c)] for c in CHROM}
            scores = {c:{k:float(r[k]) for k in MODELS} for c,r in results.items()}
            total = {k:fsum(scores[c][k] for c in CHROM)/21 for k in MODELS}
            for c,r in results.items():
                check(int(r["references"]) == (55 if people[trio[1]]["family"] else 19), "Reference panel")
                check(r["leaders"] == retained(scores[c], 1e-5) and
                      r["retained"] == retained(scores[c]), "Pedigree ranking")
                sensitive = [str(j) for j in CHROM if j != c and retained(
                    {k:scores[c][k]+scores[j][k]-total[k] for k in MODELS}) != r["retained"]]
                check(r["sensitive"] == (",".join(sensitive) or "none"), "Additional omission")
        for c in CHROM:
            one, two = (fits[(*trio,mode,c)] for mode in ("all","tv"))
            first, second = (set(r["retained"].split(",")) for r in (one,two))
            if not first & second:
                status = "marker_disagreement"
            elif len(first | second) > 1:
                status = "ambiguous"
            elif one["sensitive"] != "none" or two["sensitive"] != "none":
                status = "chromosome_sensitive"
            else:
                status = "stable_preference"
            choice = one["retained"] if status == "stable_preference" else "none"
            check(all(r["preference"] == choice and r["status"] == status for r in (one,two)),
                  "Uncertainty classification")
            # Only this sibling orientation survived. Both recorded directions agree.
            if choice != "none":
                check(choice == "full" and trio[1] == "I24297.AG" and c == 3, "Reviewed directions")
            for pair in combinations(trio, 2):
                joint[frozenset(pair),c] = 0 if choice == "none" else .5
    return joint


def parents():
    others, seen = {}, set()
    for r in rows("transmissions"):
        seen.add((r["family"],int(r["chrom"])))
        check(sum(int(r[k]) for k in ("conflict","ambiguous","equal","distinct")) == int(r["sites"]),
              "Mendelian inventory")
        others[r["parent"]] = (r["child"],r["role"])
        others[r["child"]] = (r["parent"],"both")
    check(len(others) == 4 and len(seen) == len(rows("transmissions")) == 44, "Parental samples")
    return others


def parental(r, others):
    o,t = r["origin"],r["target"]
    value = float(r["score"])
    if o not in others or others[o][0] == t:
        expected = "unavailable" if o not in others else "target_masked"
        check(r["side"] == expected and not value and r["details"] == "-", "Masked parental evidence")
    elif r["side"] == "insufficient":
        check(not value, "Insufficient parental evidence")
    else:
        passed = {}
        role = others[o][1]
        for measurement in r["details"].split(";"):
            side, n, tv, z, ztv, distinct = measurement.split("/")
            check(role in ("both",side) and int(n)>=20 and int(tv)>=5 and int(distinct)>=3, "Copy selection")
            if float(z)>=2 and float(ztv)>0:
                passed[side] = float(z)
        check((",".join(passed) or "below") == r["side"] and
              abs(value-max(passed.values(),default=0)) < 1e-7, "Copy priority")
    return r["side"],value,r["details"]


def nominations(people, modern):
    joint, others = histories(people), parents()
    windows = {r["window"]:r for r in old("windows")}
    features = {(r["seed"],r["origin"],r["target"]):r for r in rows("features")}
    original = {}
    check(len(features) == len(rows("features")), "Duplicate feature")
    for r in blind_routes():
        s,o,t = r["seed"],r["origin"],r["target"]
        path,window = r["path"].split(">"), windows[r["window"]]
        check((path[0],path[-1]) == (o,t) and len(set(path)) == len(path)
              and intersect(geometry(r),geometry(window)) == geometry(r), "Witness")
        coeff = joint.get((frozenset((o,t)),int(window["chrom"])))
        f = features.pop((s,o,t),None)
        check((f is not None) == (coeff is not None or o in others), "Missing evidence")
        if f:
            check(f["trio"] == ("NA" if coeff is None else str(coeff)), "Kinship coefficient")
        side = parental(f, others) if f else ("unavailable",0.,"-")
        for p in (r["a"],r["b"]):
            original[p,s,o,t] = Candidate(p,o,t,s,s,r["path"],geometry(r),int(r["older"]),
                                            int(r["retained"]),coeff,*side)
    check(not features and len(original)==33048, "Source inventory")
    all_rows = list(original.values())
    for r in rows("partners"):
        p,s,o,t = (r[k] for k in ("person","source","origin","target"))
        alt = r["partner"]
        orig = original[p,s,o,t]
        w = windows[r["window"]]
        overlap = intersect(orig.bounds,geometry(w))
        check(overlap and all(r[k] == modern[alt][k] for k in ("a","b","window"))
              and p in (r["a"],r["b"]) and not all((k,s,o,t) in original for k in (r["a"],r["b"])),
              "Alternative partner")
        left,right = (float(r[k]) for k in ("original_z","partner_z"))
        n, agree = int(r["n"]), int(r["agree"])
        check(n >= 20 and 19*n <= agree*20 <= 20*n and min(left,right)>=2, "Partner evidence")
        side,score,details = parental(r, others)
        all_rows.append(replace(orig, witness=alt, overlap_score=left))
        all_rows.append(replace(orig, seed=alt, witness=s, bounds=overlap, overlap_score=right,
                                side=side, score=score, details=details))
    chosen, opportunities = select(all_rows[::-1])
    compare("opportunities", opportunities)
    lookup = {key:i for i,key in enumerate(sorted({r.test() for *_,r in chosen}),1)}
    compare("choices", selection_rows(chosen, lookup))
    return lookup


def validate(people, modern, lookup):
    full, local = ({(r["seed"],r["person"]) for r in old(k)} for k in ("entries","local"))
    restricted = {k for k in full if not people[k[1]]["family"] or k in local}
    nearest = controls(modern)
    background = {r["seed"]:r["controls"].split(",") if r["controls"] != "-" else []
                  for r in rows("matched")}
    check(set(background) == {s for o,t,s,b in lookup} and
          all(nearest(k)==v for k,v in background.items()), "Modern controls among stored pairs")
    for r in rows("checks"):
        s,o,t = r["seed"],r["origin"],r["target"]
        check(all(r[k] == modern[s][k] for k in ("a","b","grid","window")), "Original pair")
        check(lookup.pop((o,t,s,geometry(r))) == int(r["test"]) and
              (int(people[t]["late"]) < int(people[o]["early"])) == int(r["earlier"]), "Date or task")
        check((r["direct"] == "pass") == ((s,t) in full) and
              (r["local"] == "pass") == ((s,t) in local) and
              (r["local"] != "NA") == bool(people[t]["family"]), "Withheld entry")
        status = "insufficient"
        if int(r["n"]) >= 100 and int(r["tv"]) >= 20:
            status = "below"
            if (float(r["z"]) >= 3 and float(r["ztv"]) >= 2 and
                    min(float(r[k]) for k in ("left_z","right_z")) > 0 and
                    min(float(r[k]) for k in ("gain","tv_gain")) > 0):
                status = "pass"
        check(status == r["historical"], "Outside-array test")
        check(len(background[s]) == int(r["background_n"]), "Control count")
        for k, labels in (("full",full),("restricted",restricted)):
            check(sum((b,t) in labels for b in background[s]) == int(r["background_"+k]), "Background")
    check(not lookup,"Unchecked review")
    for r,labels in zip(rows("readback"),(full,restricted),strict=True):
        eligible = [x for x in blind_routes() if (x["seed"],x["origin"]) in labels]
        check(len(labels) == int(r["entries"]), "Source count")
        for name,direct,earlier in (("",0,0),("earlier_",0,1),("dual_",1,0),("dual_earlier_",1,1)):
            subset = [x for x in eligible if int(x["older"])>=earlier and
                      (not direct or (x["seed"],x["target"]) in labels)]
            check(len(subset)==int(r[name+"routes"]) and
                  len({x[k] for x in subset for k in "ab"}) == int(r[name+"starts"]), "Two-burial controls")


def main():
    inputs()
    people = identities()
    modern = {r["seed"]:r for r in rows("modern")}
    tests = nominations(people, modern)
    n = len(tests)
    validate(people, modern, tests)
    for name, table in tabulate(OUT).items():
        compare(name, table)
    for view,expected in (("full",[1100,1104,1096,1096,1094]),("restricted",[25,25,25,25,31])):
        primary = [r for r in rows("summary") if r["view"]==view and r["budget"]=="one"]
        check([int(r["both"]) for r in primary] == expected, "Primary recoveries")
        if view == "restricted":
            check(not any(int(r["earlier"]) for r in primary), "Earlier recoveries")
    print(f"Study 19 verified. Four trios, {len(rows('choices')):,} decisions, {n:,} interval checks.")


if __name__ == "__main__":
    main()
