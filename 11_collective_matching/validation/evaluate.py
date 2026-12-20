"""Apply the frozen ranking rules at equal review capacity to each new panel."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from statistics import mean, median

from cohort import PANELS, MODES, read, write, sources, require, pair, sha
from search import assess, components, rectangle, winners, withhold

# Original compute-host outputs at revision 34a1b46. Raw calls stay on the host.
DIGESTS = {
    "measurements": "d0580b5e052d9320e57da05e80bd6b5095881fc2b5199dbcba6100c5cd1d847b",
    "people": "67c1540e212f948b0b1bbd4833145a8b2e8918c63d03471dcfbe9a57fb0ddc83",
    "inputs": "6494fc402022701930facaf569c7c60d5e9ba499a707cc58fc1164649d9ec5e8",
    "inventory": "7d025ee31db322d3b1388a0ebf324fa6a9818084ce362638a7a0ef6ff1057495",
    "controls": "fd44f45e15df608d5071e7034f49b14483c328b7146f3cdef9621dd298cd290d",
}


def measurements(folder):
    data = {}
    for name, expected in DIGESTS.items():
        path = folder / (name + ".tsv")
        require(sha(path) == expected, "Release digest mismatch: " + name)
        data[name] = read(path)
    require(data["inputs"] == list(sources()), "Frozen dependencies changed")
    return data


def ratios(rows, groups, field):
    rates = {}
    for r in rows:
        values = [tuple(map(int, p.split("/"))) for p in r[field].split(",")]
        require(len(values) == 22 and all(0 <= d <= n for d, n in values), "Chromosome counts")
        if field == "thinned_by_chr":
            require(sum(n for _, n in values) == int(r["n_all"]), "Thinned marker count")
        rates[r["a"], r["b"]] = [d/n if n else None for d, n in values]
    peers = [v for (x, y), v in rates.items() if groups[x] != groups[y]]
    base = [median(x for x in col if x is not None) for col in zip(*peers, strict=True)]
    require(min(base) > 0, "Undefined chromosome baseline")
    return {q: [x/m for x, m in zip(v, base, strict=True) if x is not None] for q, v in rates.items()}


def identities(panel, rows, groups):
    raw = ratios(rows, groups, "raw_by_chr")
    thin = ratios(rows, groups, "thinned_by_chr")
    for q in sorted(raw):
        row = dict(panel=panel, a=q[0], b=q[1])
        hold = len(raw[q]) != 22
        for label, values in (("raw", raw[q]), ("thinned", thin[q])):
            row[label + "_chromosomes"] = len(values)
            row[label + "_min"] = min(values, default="NA")
            row[label + "_max"] = max(values, default="NA")
            hold |= len(values) == 22 and max(values) <= .65
        yield dict(**row, status="hold" if hold else "usable")


def local(q, family, people):
    return any(people[x]["locality"] == people[y]["locality"] and
               abs(float(people[x]["mean_bp"]) - float(people[y]["mean_bp"])) <= 200
               for x, y in product(q, family))


def rank(data, targets):
    leaders = winners({f: stats["maximum"] for f, stats in data.items()})
    outcome = {}
    for rule in ("maximum", "best_two"):
        row = assess({f: stats[rule] for f, stats in data.items()}, targets, leaders)
        for name in ("leaders", "credit", "unique", "best_target", "best_rival"):
            outcome[rule + "_" + name] = row[name]
    return dict(**outcome, gain=row["gain"], loss=row["loss"],
                delta=outcome["best_two_credit"] - outcome["maximum_credit"])


def query_records(panel, inputs, out):
    people = {r["person"]: r for r in inputs["people"] if r["panel"] == panel and r["role"] == "family"}
    edges = {(r["a"], r["b"]) for r in inputs["controls"] if r["panel"] == panel}
    rows = [r for r in inputs["measurements"] if r["panel"] == panel]
    require({(r["a"], r["b"]) for r in rows} == set(combinations(sorted(people), 2)), "Pair census")
    group = components(people, edges)
    checks = list(identities(panel, rows, group))
    out["identity"].extend(checks)
    held = {p for r in checks if r["status"] == "hold" for p in (r["a"], r["b"])}
    scans = {mode: {(r["a"], r["b"]): Fraction(r[mode]) for r in rows if r[mode] != "NA"}
             for mode in MODES}
    for q in sorted(edges) + [(x,) for x in sorted(people)]:
        trial = withhold(people, edges, q)
        base = dict(panel=panel, component=group[q[0]][0], kind="pair" if len(q) == 2 else "person",
                    query=",".join(q), sparse=int(min(int(people[x]["markers"]) for x in q) < 300000))
        for scope in ("panel", "local"):
            options = [f for f in trial.families if scope == "panel" or local(q, f, people)]
            targets = trial.targets.intersection(options)
            status = trial.status
            if status == "eligible":
                if not targets:
                    status = "no_local_target"
                elif len(options) == len(targets):
                    status = "no_local_rival"
                elif held.intersection(q) or any(held.intersection(f) for f in options):
                    status = "identity"
                elif any(pair(x, y) not in scan for scan in scans.values()
                         for f in options for x, y in product(q, f)):
                    status = "missing"
            out["queries"].append(dict(**base, scope=scope, status=status, choices=len(options),
                targets=",".join(sorted(f[0] for f in targets)) or "NA"))
            if status != "eligible":
                continue
            results = []
            for mode, scan in scans.items():
                data = {}
                for f in options:
                    best, stats, first, second = rectangle(q, f, scan)
                    data[f] = stats
                    if scope == "panel":
                        out["scores"].append(dict(**base, mode=mode, family=f[0], members=",".join(f),
                            target=int(f in targets), local=int(local(q, f, people)), a=best[0], b=best[1],
                            first=",".join(first), second=",".join(second),
                            maximum=stats["maximum"], best_two=stats["best_two"]))
                results.append(dict(**base, scope=scope, mode=mode, **rank(data, targets)))
            agreement = {}
            for method in ("maximum", "best_two"):
                agreement[method + "_consistent"] = int(all(r[method + "_unique"] for r in results)
                    and len({r[method + "_leaders"] for r in results}) == 1)
            out["rankings"].extend(r | agreement for r in results)


def summary(rows, **keys):
    groups = defaultdict(list)
    for r in rows:
        groups[r["panel"], r["component"]].append(r)
    def weighted(field):
        return mean(mean(r[field] for r in g) for g in groups.values())
    return dict(**keys, queries=len(rows), groups=len(groups),
                **{k:sum(r[k] for r in rows) for k in ("maximum_unique", "best_two_unique",
                    "gain", "loss", "maximum_credit", "best_two_credit",
                    "maximum_consistent", "best_two_consistent")},
                positive_groups=sum(sum(r["delta"] for r in g) > 0 for g in groups.values()),
                negative_groups=sum(sum(r["delta"] for r in g) < 0 for g in groups.values()),
                maximum_rate=weighted("maximum_credit"), best_two_rate=weighted("best_two_credit"),
                change_pp=100 * weighted("delta"))


def evaluate(folder, dest):
    inputs = measurements(folder)
    out = defaultdict(list)
    for panel in PANELS:
        query_records(panel, inputs, out)
    cells = defaultdict(list)
    by_group = defaultdict(list)
    for r in out["rankings"]:
        for scope in [r["scope"]] + (["sparse"] if r["sparse"] and r["scope"] == "panel" else []):
            cells[r["kind"], scope, r["mode"]].append(r)
        if r["scope"] == "panel":
            by_group[r["kind"], r["panel"], r["component"], r["mode"]].append(r)
    for (kind, scope, mode), rows in cells.items():
        for panel in ("all", *PANELS):
            sub = [r for r in rows if panel == "all" or r["panel"] == panel]
            if sub:
                out["summary"].append(summary(sub, kind=kind, scope=scope, mode=mode, panel=panel))
            if panel != "all" and scope == "panel":
                out["omit"].append(summary([r for r in rows if r["panel"] != panel],
                                            kind=kind, mode=mode, omitted=panel))
    for (kind, panel, group, mode), rows in by_group.items():
        out["groups"].append(summary(rows, kind=kind, panel=panel, component=group, mode=mode))
    dest.mkdir(parents=True, exist_ok=False)
    for name, records in {**inputs, **out}.items():
        write(dest, name, ({k: round(float(v), 9) if isinstance(v, (float, Fraction)) else v
                            for k, v in r.items()} for r in records))
        print(name, len(records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    evaluate(args.measurements, args.out)
