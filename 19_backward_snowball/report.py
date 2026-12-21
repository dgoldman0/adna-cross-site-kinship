"""Aggregate frozen reviews into distinct recoveries, failures and paired differences."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from proposals import ARMS, BUDGETS, VIEWS
from registry import HERE, check, identities, old, read, save

# A roles-only ranking is a separate comparator, outside the cumulative sequence.
COMPARISONS = (("baseline", "roles"), ("baseline", "joint"), ("joint", "parental"),
               ("parental", "expanded"), ("baseline", "parental"), ("baseline", "expanded"))


def portion(t):
    return (int(t["portion_n"]) >= 20 and int(t["portion_tv"]) >= 5
            and float(t["portion_z"]) > 0 and float(t["portion_ztv"]) > 0)


def status(t, view):
    if view == "restricted" and t["direct"] == "pass" and t["local"] != "NA":
        return t["local"]
    return t["direct"]


def mean(values):
    values = list(values)
    return f"{float(sum(values)/len(values)):.10f}" if values else "NA"


def evaluate(group, items, people, labels):
    view, budget, arm = group
    sets = defaultdict(set)
    counters = Counter()
    queues, destinations = defaultdict(set), defaultdict(set)
    supporting = defaultdict(list)
    fractions, weighted = {}, []
    for r,t in items:
        key = r["origin"], r["person"]
        target, seed = t["target"], t["seed"]
        task = seed, target
        unit = (r["start"], target) if budget == "one" else task
        earlier = int(t["earlier"])
        queues[key].add(task)
        destinations[key].add(target)
        sets["tasks"].add(task)
        if r["source"] != seed:
            counters["alternate"] += 1
            sets["alternate_tasks"].add(task)
        if earlier:
            counters["earlier_reviews"] += 1
            sets["earlier_searched"].add(unit)
        if t["historical"] == "pass":
            sets["historical_tasks"].add(task)
        else:
            counters["historical_"+t["historical"]] += 1
        if int(t["background_n"]):
            f = Fraction(int(t["background_"+view]), int(t["background_n"]))
            check(fractions.setdefault(task,f) == f, "Background depends on origin")
            weighted.append(f)
        direct = status(t, view)
        if direct != "pass":
            counters["direct_"+direct] += 1
            continue
        counters["direct_reviews"] += 1
        sets["direct"].add(unit)
        if earlier:
            sets["earlier_direct"].add(unit)
        if t["historical"] != "pass":
            counters["after_direct_"+t["historical"]] += 1
            continue
        counters["both_reviews"] += 1
        sets["both"].add(unit)
        supporting[unit].append((r,t))
        sets["positive_tasks"].add(task)
        sets["pairs"].add(tuple(sorted((t["a"],t["b"]))))
        sets["targets"].add(target)
        sets["components"].add(people[target]["component"])
        if budget == "one":
            sets["starts"].add(r["start"])
            sets["partners"].add(t["a"] if t["b"] == r["start"] else t["b"])
        if (seed,t["origin"]) in labels:
            sets["also_origin"].add(unit)
        if r["source"] != seed:
            sets["alternate_positive"].add(unit)
        if portion(t):
            sets["confirmed"].add(unit)
        if earlier:
            sets["earlier"].add(unit)
            sets["earlier_targets"].add(target)
    fields = ("tasks direct both confirmed positive_tasks pairs targets components starts partners "
              "also_origin alternate_tasks alternate_positive earlier_searched earlier_direct "
              "earlier earlier_targets").split()
    counts = ("alternate earlier_reviews direct_below direct_insufficient direct_reviews "
              "after_direct_below after_direct_insufficient both_reviews historical_below "
              "historical_insufficient").split()
    row = dict(view=view, budget=budget, arm=arm, queues=len(queues), reviews=len(items),
               **{k:len(sets[k]) for k in fields}, **{k:counters[k] for k in counts},
               controlled_tasks=len(fractions), empty_controls=len(sets["tasks"])-len(fractions),
               background_direct=mean(fractions.values()),
               background_both=mean(f if k in sets["historical_tasks"] else 0
                                    for k,f in fractions.items()),
               background_by_review=mean(weighted))
    if budget == "five":
        row["starts"] = row["partners"] = "NA"
    check(row["reviews"] == sum(row[k] for k in counts[2:5]), "Direct accounting")
    check(row["direct_reviews"] == sum(row[k] for k in counts[5:8]), "Historical accounting")
    return row, (sets, queues, destinations, supporting)


def contrast(view, budget, before, after, groups, people):
    a, q1, d1, s1 = groups[before]
    b, q2, d2, s2 = groups[after]
    check(q1.keys() == q2.keys() and all(len(q1[k]) == len(q2[k]) for k in q1), "Unequal queues")
    added, lost = b["both"]-a["both"], a["both"]-b["both"]
    changes = []
    for direction, diff, support in (("gain", added, s2), ("loss", lost, s1)):
        for who, target in sorted(diff):
            hits = support[who,target]
            changes.append(dict(view=view, budget=budget, before=before, after=after, change=direction,
                                participant_or_seed=who, target=target, component=people[target]["component"],
                                earlier=int(any(int(t["earlier"]) for r,t in hits)),
                                confirmed=int(any(portion(t) for r,t in hits)),
                                tests=",".join(sorted({t["test"] for r,t in hits}, key=int))))
    row = dict(view=view, budget=budget, before=before, after=after,
               changed_queues=sum(q1[k] != q2[k] for k in q1),
               replaced_reviews=sum(len(q2[k]-q1[k]) for k in q1),
               changed_destinations=sum(d1[k] != d2[k] for k in d1),
               gained=len(added), lost=len(lost), net=len(added)-len(lost),
               gained_components=len({people[t]["component"] for _,t in added}),
               gained_targets=len(b["targets"]-a["targets"]), lost_targets=len(a["targets"]-b["targets"]),
               earlier_gain=len(b["earlier"]-a["earlier"]), earlier_loss=len(a["earlier"]-b["earlier"]),
               gained_starts=len(b["starts"]-a["starts"]) if budget == "one" else "NA",
               lost_starts=len(a["starts"]-b["starts"]) if budget == "one" else "NA")
    return row, changes


def additional(view, labels, results):
    """Exploratory inventory. Use all original feasible routes, without a review cap."""
    dual = {(r[k],r["target"]) for r in old("continuations") for k in "ab"
            if int(r["feasible"]) and (r["seed"],r["origin"]) in labels
            and (r["seed"],r["target"]) in labels}
    dual_starts = {p for p,t in dual}
    baseline = results["baseline"][0]["both"]
    extended, _, _, witnesses = results["expanded"]
    check(baseline <= dual, "Original proposal outside the two-burial inventory")
    for p,t in sorted(extended["both"] - dual):
        hits = witnesses[p,t]
        yield dict(view=view, original_dual_units=len(dual), start=p, target=t,
                   absent_start=int(p not in dual_starts),
                   tests=",".join(sorted({r["test"] for _,r in hits}, key=int)))


def tabulate(folder):
    people = identities()
    full, local = ({(r["seed"],r["person"]) for r in old(k)} for k in ("entries","local"))
    restricted = {k for k in full if not people[k[1]]["family"] or k in local}
    tests = {t["test"]:t for t in read(folder/"checks.tsv")}
    grouped, available = defaultdict(list), defaultdict(list)
    for r in read(folder/"choices.tsv"):
        grouped[r["view"], r["budget"], r["arm"]].append((r, tests[r["test"]]))
    for r in read(folder/"opportunities.tsv"):
        available[r["view"], r["budget"]].append(r)
    totals, comparisons, changes, reach, extra = [], [], [], [], []
    for view in VIEWS:
        for budget in BUDGETS:
            queues = available[view,budget]
            reach.append(dict(view=view, budget=budget, queues=len(queues),
                              reviews=sum(int(r["slots"]) for r in queues),
                              choice=sum(int(r["original"]) > int(r["slots"]) for r in queues),
                              more_tasks=sum(int(r["expanded"]) > int(r["original"]) for r in queues),
                              **{k:sum(int(r[k]) for r in queues) for k in
                                 ("in_trio","joint","parent_available","parental","partners")}))
            results = {}
            for arm in ARMS:
                k = view, budget, arm
                row, results[arm] = evaluate(k, grouped[k], people, full if view=="full" else restricted)
                totals.append(row)
            if budget == "one":
                extra.extend(additional(view, full if view == "full" else restricted, results))
            for before, after in COMPARISONS:
                row, delta = contrast(view, budget, before, after, results, people)
                comparisons.append(row)
                changes.extend(delta)
    return dict(summary=totals, contrasts=comparisons, differences=changes, reach=reach, additional=extra)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, default=HERE/"outputs", nargs="?")
    folder = parser.parse_args().folder
    for name, rows in tabulate(folder).items():
        save(folder, name, rows)
