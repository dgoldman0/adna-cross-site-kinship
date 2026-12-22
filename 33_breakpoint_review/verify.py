"""Check inputs, integer results, rankings and decisions without archive genotypes."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from statistics import mean
from figure import figure
from ledger import (ENGINE, FAMILY, HERE, INTERNAL, OLD, OUT, REV, ROOT, check, digest, inputs,
                    plan, read, save, source)
from ranking import RULES, lists, metrics

PHASES = ("evaluate", "precision")
CLASSES = ("constant", "switch", "reverse", "gap", "common", "opposite")
CASES = ("none", "continuous", "both", "switch", "gap1", "gap4", "common1", "common4",
         "opposite4", "masked")
METHODS = ("nested", "joint_end", "tv")
LOCK = {"ranking": "2249cbeae7d1e6d8d509a447712f43c19835ee9e7120cf2489cbcce15952e524",
        "train": "762c0a3fc049132e8c4ff8599a8e969ee2bd122a8ed91d7c1a26235b307180c9"}


def rows(name):
    return read(OUT/(name + ".tsv"))


def strings(records):
    return [{k: str(v) for k, v in r.items()} for r in records]


def pct(x):
    return round(100*x, 5)


def indexed(name, fields, choices):
    fields = fields.split()
    records = rows(name)
    data = {tuple(r[k] for k in fields): r for r in records}
    check(len(data) == len(records) and data.keys() == set(product(*choices)), name+" grid")
    return data


def setup(toolkit):
    src = rows("inputs")
    check(src[:7] == read(OLD/"inputs.tsv")[:7] == read(FAMILY/"inputs.tsv")[:7], "Archive inputs")
    check([r["input_id"] for r in src[7:]] == INTERNAL+ENGINE, "Input inventory")
    spacing = rows("spacing_input")
    check([r["input_id"] for r in spacing] == ["31_inverted_search/clock.py"], "Age model input")
    for r in src[7:] + spacing:
        if r["input_id"] in ENGINE:
            check(r["public_source_accession"] == "genetic-network-discovery@"+REV, "Pinned tool")
            continue
        p = ROOT/r["input_id"]
        check(r == strings([source(p, r["input_id"], "adna-cross-site-kinship")])[0],
              "Changed source " + r["input_id"])
    if toolkit:
        check(strings(inputs(toolkit)) == src, "Toolkit or input drift")
    for k, v in LOCK.items():
        check(digest(OUT/(k+".tsv")) == v, "Changed frozen " + k)
    keys, anchors = plan()
    check(keys == rows("candidates") and anchors == rows("controls"), "Frozen inputs")
    check(rows("ranking") == strings(lists(keys, rows("train"))), "Training list mismatch")
    check(rows("audit") == strings([dict(assignments=45, distinct=41, shared=26,
          union=56, unphased_equivalent=1, overlap_distinct=1, api_rows=186)]), "Model audit")
    check({r["array"]:r["shape"] for r in rows("arrays")} ==
          dict(calls="1145,1227946", **{x:"1227946" for x in ("chrom", "bp", "cm", "tv")}),
          "Array inventory")
    return {r["key"]:r for r in keys}, anchors


def sums(sample, fields):
    return {key:sum(int(r[key]) for r in sample) for key in fields}


def diagnosis(keys):
    masks = indexed("coverage", "key stress", (keys, "01"))
    for (k, s), r in masks.items():
        n = int(r["ts"])+int(r["tv"])
        check(int(r["outside"]) >= 14 and n >= int(r["left"])+int(r["right"]), "Coverage")
        base = masks[k, "0"]
        check(n == (int(base["ts"])+int(base["tv"])+int(s))//(1+int(s)), "Alternate markers")
    table = indexed("partners", "key stress case", (keys, "01", CASES))
    results = []
    for s, c in product("01", CASES):
        sample = [table[k, s, c] for k in keys]
        target = ("constant" if c in CASES[:3] else c.rstrip("14"))
        fields = ["trials", "coverage_ok", "stable", "replicated", "unresolved"]
        fields.extend(v+"_"+m for v in ("best", "call") for m in CLASSES)
        for r in sample:
            check(r["truth"] == target and int(r["trials"]) == 40, "Truth")
            check(all(int(r[k]) >= 0 for k in fields), "Negative count")
            for k in CLASSES:
                check(int(r["call_"+k]) <= int(r["best_"+k]), "Filtered count")
            n = 40-int(r["unresolved"])
            check(sum(int(r["call_"+k]) for k in CLASSES) == n and
                  sum(int(r["best_"+k]) for k in CLASSES) == 40, "Confusion counts")
            check(n <= min(int(r["stable"]), int(r["replicated"]), 40*int(r["coverage_ok"])),
                  "Confirmation check")
            if c == "masked":
                check(n == 0 and float(r["gap_cm"]) >= 8, "Masked control")
            if target in CLASSES[1:]:
                for v in ("best", "call"):
                    check(0 <= int(r[v+"_within025"]) <= int(r[v+"_within050"]) <=
                          int(r[v+"_"+target]), "Location counts")
        if target in CLASSES[1:]:
            fields.extend(v+"_within"+lim for v in ("best", "call") for lim in ("025", "050"))
        agg = sums(sample, fields)
        den = agg["trials"]
        hits = sum(int(r["call_"+m]) for r in sample for m in CLASSES[1:])
        loc = agg.get("call_within050")
        direct = agg["call_switch"] + agg["call_reverse"]
        good = ((loc is None or 5*loc >= 4*den) and (c == "switch" or 10*direct <= den))
        correct = agg.get("call_"+target)
        extra = {f:agg.get(f, "NA") for f in ("best_within025","best_within050",
                                               "call_within025","call_within050")}
        results.append(dict(stress=s, case=c, **(agg | extra), any_change=hits,
            specific_pct=pct(correct/den) if correct is not None else "NA",
            located_pct=pct(loc/den) if loc is not None else "NA", meets=int(good)))
    return results


def audits(keys):
    groups = [k for k, v in keys.items() if v["k"] == "4"]
    order = indexed("roles", "key stress markers truth", (groups, "01", ("ts","tv"), ("shared","other")))
    origin = indexed("origin", "key stress truth", (keys, "01", ("same","opposite")))
    role_results, phase_results = [], []
    for s, marker in product("01", ("ts","tv")):
        for case in ("shared","other","all"):
            sample = [r for (k,m,z,t), r in order.items() if (m,z) == (s,marker) and (case == "all" or t == case)]
            for r in sample:
                check(0 <= int(r["reversed"]) <= int(r["sign_changed"]) <= int(r["trials"]) == 40,
                      "Reversals")
                check(int(r["union_tied"])+int(r["union_correct"]) <= 40, "Union counts")
            role_results.append(dict(stress=s, markers=marker, truth=case, **sums(sample,
                "trials margin_changed sign_changed reversed a_correct b_correct union_correct union_tied".split())))
    for s,t in product("01", ("same","opposite")):
        sample = [origin[k,s,t] for k in keys]
        fields = ("tagged_correct","tagged_wrong","tagged_unresolved")
        for r in sample:
            check(sum(int(r[f]) for f in fields) == int(r["untagged_unresolved"]) ==
                  int(r["trials"]) == 40, "Origin")
        phase_results.append(dict(stress=s, truth=t,
            **sums(sample, ("trials",*fields,"untagged_unresolved"))))
    return role_results, phase_results


def families(anchors):
    items = rows("windows")
    valid = {(r["parent"],r["child"]) for r in anchors if r["status"] == "eligible"}
    per = defaultdict(list)
    for x in items:
        q = x["parent"],x["child"]
        check(q in valid and int(x["start_cm"])%24 == 0 and 1 <= int(x["chrom"]) <= 22,
              "Family window")
        check(x["call"] in ("unresolved", x["best"]) and
              (x["call"] == "unresolved" or x["coverage_ok"] == "1"), "Control call")
        per[q].append(x)
    check(per.keys() == valid and len(items) == 1508, "Pair count")
    controls = []
    for p,c in sorted(valid) + [("all", "all")]:
        block = items if p == "all" else per[p,c]
        if p != "all":
            check(len(set((r["chrom"],r["start_cm"]) for r in block)) == len(block) == 116 and
                  len(set(r["chrom"] for r in block)) == 22, "Distinct windows")
        record = dict(parent=p, child=c, windows=len(block),
                      coverage_fail=sum(x["coverage_ok"] == "0" for x in block))
        for name in ("best","call"):
            z = Counter(x[name] for x in block)
            record.update({name+"_"+m:z[m] for m in ("continuous","none","unresolved")})
            record[name+"_change"] = z["gain"]+z["loss"]+z["gap"]
            check(sum(record[name+"_"+m] for m in ("continuous","none","unresolved","change")) ==
                  len(block), "Control counts")
        for label, sign in (("continuous", 1), ("none", -1)):
            record["both_"+label] = sum(x["call"] == label and
                min(float(x["sharing_"+m])*sign for m in ("ts","tv")) > 0 for x in block)
        controls.append(record)
    return controls


def age_rates(r, samples):
    check(int(r["per_age"]) == samples, "Trials per class")
    rates = {}
    for t in ("young","old"):
        a, b = int(r[t]), int(r[t+"_tied"])
        check(a >= 0 and b >= 0 and a+b <= samples, "Age counts")
        rates[t] = (a + b*.5)/samples
    return dict(**rates, dating=mean(rates.values()))


def scores(keys):
    training = indexed("train", "key stress method", (keys,"01",METHODS))
    out = {}
    for phase, trials in (("train",100),("evaluate",100),("precision",1000)):
        data = indexed(phase, "key stress method", (keys,"01",METHODS))
        for (k, s, m), r in data.items():
            baseline = data[k,s,"nested"]
            check(r["threshold"] == training[k,s,m]["threshold"] and 0 <= float(r["threshold"]) <= 24,
                  "Changed median")
            for field in ("active", "inactive", "subset"):
                check(r[field] == baseline[field] and 0 <= int(r[field+"_exact"]) <= int(r[field]),
                      "Carrier denominator")
            check(int(r["active"]) + int(r["inactive"]) == 2*trials*96 and
                  int(r["subset"]) <= int(r["active"]) and
                  int(r["subset_exact"]) <= int(r["active_exact"]) and
                  int(r["ambiguous"])+int(r["active_exact"])+int(r["inactive_exact"]) <= 2*trials*96 and
                  (m != "joint_end" or r["subset_exact"] == "0"), "Bin counts")
            x = metrics(r)
            for field, v in age_rates(r, trials).items():
                check(x[field] == v, "Age score")
            if phase != "train":
                out[phase,m,k,s] = x
    bins = indexed("spacing_bins", "key stress density", (keys,"01",("all","spaced")))
    spaced = indexed("spacing", "key stress density method", (keys,"01",("all","spaced"),
                                                               ("nested","pairwise")))
    for (k,s,d,m), r in spaced.items():
        n = int(r["sites"])
        check(n == int(spaced[k,s,d,"nested"]["sites"]) and
              n <= int(spaced[k,s,"all",m]["sites"]), "Matched site counts")
        if s == "1":
            check(0 <= 2*n-int(spaced[k,"0",d,m]["sites"]) <= 2, "Stress thinning")
        out["spacing_"+d,m,k,s] = dict(**age_rates(r,300), sites=n)
        if m == "nested":
            q = bins[k,s,d]
            check(int(q["active"])+int(q["inactive"]) == 600*96 and
                  int(q["subset"]) <= int(q["active"]) and
                  int(q["subset_exact"]) <= int(q["active_exact"]), "Matched membership")
            for part in ("active", "inactive", "subset"):
                check(q[part] == bins[k,s,"all"][part] and
                      0 <= int(q[part+"_exact"]) <= int(q[part]), "Paired bins")
            out["spacing_"+d,m,k,s].update(metrics(r | q))
    return out


def qualifies(values):
    return all(m["dating"] >= .80 and min(m["young"], m["old"]) >= .70 for m in values)


def summaries(keys):
    data = scores(keys)
    reports, review, decisions = [], [], []
    passed = {}
    ranks = {(r["key"], r["rule"]):int(r["rank"]) for r in rows("ranking")}
    for p,m in sorted(set((p,m) for p,m,k,s in data)):
        passed[p,m] = {k for k in keys if qualifies([data[p,m,k,s] for s in "01"])}
        for budget in ["all"] + (list(RULES) if m == "nested" or p.startswith("spacing") else []):
            block = [k for k in keys if budget == "all" or ranks[k,budget] <= 12]
            check(len(block) == (72 if budget == "all" else 12), "Review budget")
            row = dict(test=p, method=m, selection=budget, items=len(block),
                       passed=len(passed[p,m].intersection(block)),
                       earlier_stress=round(mean(float(keys[k]["earlier_stress"]) for k in block), 5))
            for condition, s in (("ordinary","0"), ("stress","1")):
                for var in ("reconstruction","active","inactive","subset","dating","young","old","sites"):
                    x = [data[p,m,k,s].get(var) for k in block]
                    row[condition+"_"+var] = ("NA" if None in x else
                                             round(mean(x), 2) if var == "sites" else pct(mean(x)))
            reports.append(row)
    for p,rule in product(PHASES,("reconstruction","dating")):
        for other in RULES[2:]:
            def selected(r):
                return [k for k in keys if ranks[k,r] <= 12]
            a,b = selected(rule), selected(other)
            gain = [mean(data[p,"nested",k,s][rule] for k in a)-
                    mean(data[p,"nested",k,s][rule] for k in b) for s in "01"]
            extra = len(passed[p,"nested"].intersection(a))-len(passed[p,"nested"].intersection(b))
            ok = gain[0] > 0 and gain[1] >= .05 and (rule == "reconstruction" or extra >= 2)
            decisions.append(dict(test=p, rule=rule, comparator=other, overlap=len(set(a)&set(b)),
                                  ordinary_pp=pct(gain[0]), stress_pp=pct(gain[1]),
                                  extra_dates=extra, meets=int(ok)))
    for k,r in keys.items():
        x = dict(key=k, policy=r["policy"], flag=r["flag"], k=r["k"],
                 **{z+"_rank":ranks[k,z] for z in RULES})
        for phase in PHASES:
            for s, display in (("0","ordinary"),("1","stress")):
                d = data[phase,"nested",k,s]
                for field in ("reconstruction","subset","dating","young","old"):
                    x["_".join((phase,display,field))] = pct(d[field])
        for p,m in passed:
            x[p+"_"+m+"_pass"] = int(k in passed[p,m])
        review.append(x)
    sizes = []
    for p, number in product((*PHASES, "spacing_all", "spacing_spaced"), ("3","4","any")):
        eligible = [k for k in keys if number in ("any",keys[k]["k"])]
        for rule in ("reconstruction","information"):
            top = sorted(eligible, key=lambda k:ranks[k,rule])[:12]
            result = dict(test=p, size=number, rule=rule, eligible=len(eligible),
                          triples=sum(keys[k]["k"]=="3" for k in top),
                          quartets=sum(keys[k]["k"]=="4" for k in top))
            for s, label in (("0","ordinary"),("1","stress")):
                for f in ("reconstruction","subset","active","inactive"):
                    result[label+"_"+f] = pct(mean(data[p,"nested",k,s][f] for k in top))
            sizes.append(result)
    return reports,review,decisions,sizes


def reports(toolkit):
    keys, anchors = setup(toolkit)
    results = dict(classification=diagnosis(keys), families=families(anchors))
    results["order"], results["phase"] = audits(keys)
    results["performance"],results["review"],results["decisions"],results["size"] = summaries(keys)
    return results


def main():
    from pathlib import Path
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--toolkit", type=Path)
    p.add_argument("--summarize", type=Path, help="Write derived tables to a fresh directory")
    a = p.parse_args()
    tables = reports(a.toolkit)
    if a.summarize:
        a.summarize.mkdir(parents=True, exist_ok=False)
    for name, records in tables.items():
        if a.summarize:
            save(a.summarize, name, records)
        else:
            check(rows(name) == strings(records), "Changed result "+name)
    if not a.summarize:
        check((HERE / "figures/switches.svg").read_bytes() == (figure()+"\n").encode(),
              "Switch figure differs from the counts")
    print("72 keys, 13 eligible parent–child pairs, 1,508 windows, 2,880 trials per shape and condition.")
    print("Routine location criteria met:", all(r["meets"] for r in tables["classification"]))
    for p in PHASES:
        for rule in RULES[:2]:
            qualified = all(r["meets"] for r in tables["decisions"] if (r["test"],r["rule"]) == (p,rule))
            print(p, rule, "ranking criterion met:", qualified)
    print("Verified both rankings against three baselines, age thresholds, marker controls and summaries.")


if __name__ == "__main__":
    main()
