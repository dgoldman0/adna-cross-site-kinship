"""Replay the registered comparison from compact public records."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path
from statistics import mean

from evidence import MODES, breaks, europe, manifest, pacific, pair, require
from search import assess, components, moedling, rectangle, substitutes, winners, withhold


def number(value):
    return f"{float(value):.8f}".rstrip("0").rstrip(".") if isinstance(value, (float, Fraction)) else value


def write(path, rows):
    with path.open("x", newline="", encoding="utf8") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: number(v) for k, v in row.items()})


def summarize(results):
    strata = defaultdict(list)
    for r in results:
        for name in ["both_islands", r["island"]] + (["missed"] if r["missed"] else []):
            strata[r["kind"], name, r["mode"], r["rule"]].append(r)
    for (kind, subset, mode, rule), rows in strata.items():
        by_component = defaultdict(list)
        for r in rows:
            by_component[r["component"]].append(r["credit"])
        yield dict(kind=kind, subset=subset, mode=mode, rule=rule, queries=len(rows),
                   components=len(by_component), expected=sum(r["credit"] for r in rows),
                   uniform=sum(r["chance"] for r in rows),
                   macro_rate=mean(mean(values) for values in by_component.values()),
                   **{name:sum(r[name] for r in rows) for name in
                      ("unique", "gain", "loss", "beats", "ties", "stable_gain")})


def background(results):
    strata = defaultdict(list)
    for r in results:
        if r["kind"] in ("one", "two"):
            strata[r["kind"], r["island"], r["mode"], r["rule"]].append(r)
    for (kind, island, mode, rule), rows in strata.items():
        tested = [r for r in rows if r["peers"]]
        yield dict(kind=kind, island=island, mode=mode, rule=rule, queries=len(rows),
                   tested=len(tested), missing=len(rows) - len(tested),
                   at_least_19=sum(r["peers"] >= 19 for r in tested),
                   max_peers=max((r["peers"] for r in tested), default=0),
                   mean_fraction=mean(Fraction(r["ge"], r["peers"]) for r in tested) if tested else "NA",
                   any_ge=sum(r["ge"] > 0 for r in tested),
                   top_five=sum(20 * (1 + r["ge"]) <= r["peers"] + 1 for r in tested))


def tables():
    out = defaultdict(list)
    out["inputs"] = list(manifest())
    people, edges, measured, scans, screens = pacific()
    full = components(people, edges)
    old = components(people, measured)
    sets = defaultdict(set)
    for x, p in people.items():
        sets[p["island"]].add(x)
    cases = [("one", (x,), None) for x in sorted(people)]
    cases += [("two", q, None) for q in sorted(edges)]
    cases += [("split_one" if len(q) == 1 else "split_many", q, (target, record))
              for q, target, record in breaks()]

    @cache
    def score(q, f, mode):
        return rectangle(q, f, scans[mode])

    for kind, q, prior in cases:
        island = people[q[0]]["island"]
        graph, original = (measured, old) if prior else (edges, full)
        t = withhold(sets[island], graph, q)
        if prior:
            require(t.targets == {prior[0]}, "Earlier break not reconstructed")
        case = kind + "-" + "+".join(q)
        base = dict(case=case, kind=kind, island=island, component=original[q[0]][0])
        across = {pair(x, y) for f in t.targets for x, y in product(q, f)}
        pooled, late = (len(across & selected.keys()) for selected in screens)
        if prior:
            require([pooled, late] == [int(prior[1][k]) for k in ("pooled_triggers", "late_triggers")],
                    "Trigger disagreement with earlier break")
        out["queries"].append(dict(**base, query=",".join(q), size=len(q),
            component_size=len(original[q[0]]), candidates=len(t.families),
            targets=",".join(f[0] for f in sorted(t.targets)) or "NA",
            target_pairs=len(across), recorded=len(across & graph), pooled=pooled, late=late, status=t.status))
        if t.status != "eligible":
            continue
        for f in t.families:
            out["families"].append(dict(case=case, family=f[0], size=len(f),
                                        target=int(f in t.targets), members=",".join(f)))
        peers = [] if prior else list(substitutes(t, people, edges, full))
        trials = defaultdict(list)
        for mode in MODES:
            data = {f: score(q, f, mode) for f in t.families}
            for f, (best, stats, first, second) in data.items():
                out["scores"].append(dict(case=case, mode=mode, family=f[0], a=best[0], b=best[1],
                    recorded=int(best in graph), pooled=screens[0].get(best, "no_trigger"),
                    late=screens[1].get(best, "no_trigger"),
                    query1=first[0], member1=first[1], query2=second[0], member2=second[1],
                    without_people="NA") | stats)
            rules = list(next(iter(data.values()))[1])
            rivals = []
            for ordered, remaining in peers:
                comparisons = [score(tuple(sorted(ordered)), f, mode)[1] for f in remaining]
                high = {rule: max(row[rule] for row in comparisons) for rule in rules}
                rivals.append(high)
                out["substitutes"].append(dict(case=case, mode=mode, substitute=",".join(ordered),
                    families=",".join(f[0] for f in remaining), without_people="NA") | high)
            baseline = winners({f: item[1]["maximum"] for f, item in data.items()})
            for rule in rules:
                ranking = {f: item[1][rule] for f, item in data.items()}
                result = assess(ranking, t.targets, baseline)
                trials[rule].append(dict(**base, mode=mode, rule=rule,
                    missed=int(pooled == late == 0), chance=Fraction(len(t.targets), len(t.families)),
                    **result, peers=len(peers) if not prior else "NA",
                    ge=sum(h[rule] >= result["best_target"] for h in rivals) if not prior else "NA"))
        for rows in trials.values():
            same = all(r["unique"] for r in rows) and len({r["leaders"] for r in rows}) == 1
            stable = same and all(r["gain"] for r in rows)
            for r in rows:
                out["results"].append(dict(**r, same_target=int(same), stable_gain=int(stable)))
    out["summary"] = list(summarize(out["results"]))
    out["background"] = list(background(out["results"]))
    out["europe"] = list(europe())
    out["moedling"] = list(moedling())
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="fresh output directory")
    args = parser.parse_args()
    records = tables()
    args.out.mkdir(parents=True, exist_ok=False)
    for name, rows in records.items():
        write(args.out / (name + ".tsv"), rows)
        print(name, len(rows))
