"""Counts by question and threshold, preserving the sampling unit."""
from collections import defaultdict
from study import ADAPT, CASES, key, read


def prior_screens(dest):
    """Look up previous triggers only after the graph and local ranks are complete."""
    pooled, late = [{key(r): r["call"] for r in read(ADAPT/s/"screen.tsv")}
                    for s in ("pacific", "periods/late")]
    pairs = {key(r): r for r in read(dest/"pairs.tsv") if r["mode"] == "all"}
    scans = [r for r in read(dest/"suggestions.tsv") if r["scenario"] == "recorded"]
    ranks = {key(r): r for r in scans if r["minimum"] == "4"}
    strict = {key(r): r["all_split_cm"] for r in scans if r["minimum"] == "12"}
    for q in [*ranks, *CASES]:
        row = ranks.get(q, {})
        yield dict(id1=q[0], id2=q[1], source="case" if q in CASES else "recorded_search",
                   rank=row.get("rank", "NA"), total8=pairs[q]["total8"],
                   longest_three_way_cm=row.get("all_cm", "NA"),
                   recurring_cm=row.get("all_split_cm", "NA"), strict_cm=strict.get(q, "NA"),
                   pooled=pooled.get(q, "no_trigger"), late=late.get(q, "no_trigger"))


def summary(dest):
    groups = defaultdict(list)
    for name in ("controls", "suggestions", "trios"):
        for r in read(dest/(name+".tsv")):
            group = (name, r.get("scenario", r.get("anchor", "hidden")),
                     r.get("location", "both"), r.get("family", "any"))
            groups[group].append(r)
    for (table, scenario, location, family), rows in groups.items():
        for threshold in (4, 12):
            subset = [r for r in rows if int(r.get("minimum", threshold)) == threshold]
            fields = {m: sum(float(r[m+"_cm"]) >= threshold for r in subset)
                      for m in ("all", "ts", "tv", "all_tv", "split", "all_split")}
            yield dict(table=table, scenario=scenario, location=location, family=family,
                       minimum_cm=threshold, tested=len(subset), **fields)
