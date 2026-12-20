"""Compare the pooled ancestry weights with dates and sampling sites after fitting."""
from collections import Counter, defaultdict
from math import fsum

from toolkit import OUT
from benchmark import roster_path
from panels import read, write
from periods import REPORT, PERIODS


def average(group, weights):
    return [fsum(weights[i][j] for i in group)/len(group) for j in range(len(weights[0]))]


def overlap(a, b):
    return fsum(map(min, a, b))


def compare(label, rows, data):
    paths = sorted({r["path"] for r in data})
    matrix = defaultdict(Counter)
    for r in data:
        matrix[r["genetic_id"]][r["path"]] += float(r["weight"])
    weights = [[matrix[r["genetic_id"]][p] for p in paths] for r in rows]
    if any(abs(fsum(w)-1) > 1e-7 for w in weights):
        raise ValueError("Incomplete membership weights")
    dominant = [paths[v.index(max(v))] for v in weights]
    summary, branches = [], []
    for field in ("panel", "omit_I24239", "country", "locality"):
        group = defaultdict(list)
        for i, r in enumerate(rows):
            if field == "omit_I24239" and r["genetic_id"] == "I24239.AG":
                continue
            group[r.get(field, "all")].append(i)
        for region, ids in sorted(group.items()):
            people = [[i for i in ids if rows[i]["period"] == period] for period in PERIODS]
            if not all(people):
                continue
            a, b = people
            means = [average(s, weights) for s in people]
            which = [Counter(dominant[i] for i in s) for s in people]
            common = which[0].keys() & which[1].keys()
            # Compare an isolated date to every alternative singleton at its own site.
            single, rank, ties = "NA", "NA", "NA"
            if field == "locality" and min(len(a), len(b)) == 1:
                target = min(people, key=len)[0]
                single = rows[target]["genetic_id"]
                dist = {i: 1-overlap(weights[i], average([j for j in ids if j != i], weights)) for i in ids}
                rank = 1 + sum(x > dist[target]+1e-8 for x in dist.values())
                ties = sum(abs(x-dist[target]) <= 1e-8 for x in dist.values())
            summary.append(dict(tree=label, scope=field, region=region, early=len(a), late=len(b),
                                overlap=round(overlap(*means), 6), shared_top=len(common),
                                early_in_shared=sum(which[0][p] for p in common),
                                late_in_shared=sum(which[1][p] for p in common),
                                singleton=single, distance_rank=rank, tied=ties))
            if field == "panel":
                for j, path in enumerate(paths):
                    branches.append(dict(tree=label, path=path, early_top=which[0][path],
                                         late_top=which[1][path], early_mass=round(means[0][j]*len(a), 6),
                                         late_mass=round(means[1][j]*len(b), 6)))
    return summary, branches


def main():
    rows = [r for r in read(roster_path("pacific")) if r["role"] == "PRIMARY"]
    path = OUT / "pacific"
    full = read(path/"memberships.tsv")
    tables, branches = [], []
    groups = {"consensus": read(path/"consensus_memberships.tsv")}
    for i in range(3):
        groups[f"rotation{i}"] = [r for r in full if int(r["held"]) == i]
    for label, data in groups.items():
        a, b = compare(label, rows, data)
        tables.extend(a)
        branches.extend(b)
    write(REPORT/"temporal_overlap.tsv", tables)
    write(REPORT/"branch_periods.tsv", branches)


if __name__ == "__main__":
    main()
