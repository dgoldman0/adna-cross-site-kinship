"""Summaries of sample coverage, repeated routes, screening controls and review priorities."""

import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from records_io import RESULT, read, save


def rows(path, name):
    with gzip.open(path / (name + ".tsv.gz"), "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def tier(grid):
    if "G" in grid:
        return "additional"
    return "restored" if "P" in grid else "original"


def exchanges(root, out):
    tables = []
    for name, label_type in (
        ("exchange", "regional"),
        ("fine_exchange", "neighbors"),
        ("union_exchange", "union"),
    ):
        data = read(root / (name + ".tsv"))
        for field in ["passed"] if name == "exchange" else ["scores", "passed"]:
            values = defaultdict(lambda: [[0, 0] for _ in range(40)])
            for r in data:
                g = r["grid"]
                for label in ["all", g, tier(g)] + (
                    [r["region_pair"]] if name != "exchange" else []
                ):
                    pair = values[label][int(r["draw"])]
                    pair[0] += int(r["enough"])
                    pair[1] += int(r[field])
            for label, k in sorted(values.items()):
                rate = [b / a if a else 0 for a, b in k]
                ref = mean(rate[1:])
                tail = sum(x >= rate[0] for x in rate[1:])
                tables.append(
                    dict(
                        control=label_type,
                        filter="scores" if name == "exchange" else field,
                        subset=label,
                        assessable=k[0][0],
                        passing=k[0][1],
                        observed=round(rate[0], 9),
                        average=round(ref, 9),
                        minimum=round(min(rate[1:]), 9),
                        maximum=round(max(rate[1:]), 9),
                        ratio=round(rate[0] / ref, 4) if ref else "NA",
                        draws=39,
                        ge=tail,
                        upper_tail=(1 + tail) / 40 if min(x[0] for x in k) else "NA",
                    )
                )
    save(out / "controls.tsv", tables)


def main(root, out):
    exchanges(root, out)
    people = {r["id"]: r for r in read(root / "roster.tsv")}
    modern = {r["person"]: r for r in read(root / "modern.tsv")}
    windows = {r["window"]: r for r in read(root / "windows.tsv")}
    starts = {}
    counters = defaultdict(Counter)
    regions = defaultdict(Counter)
    by_person = defaultdict(Counter)
    direct_people = defaultdict(set)
    first = defaultdict(set)
    added = defaultdict(set)
    new_people = defaultdict(set)
    direct_scores = {}
    step = defaultdict(set)
    by_seed = defaultdict(set)
    path_pairs = defaultdict(set)
    strict_pairs = defaultdict(set)
    repeated = defaultdict(Counter)
    rank = []

    def categories(tag):
        return ("all", tier(tag), tag)

    for r in rows(root, "starts"):
        seed, g = r["seed"], r["grid"]
        a, b, w = r["a"], r["b"], r["window"]
        starts[seed] = (g, a, b, w)
        for label in categories(g):
            c = counters[label]
            c["starts"] += 1
            for k in ["eligible", "weak", "both", "entries", "regional"]:
                c[k] += int(r[k])
        for x in (a, b):
            by_person[x]["starts"] += 1
            by_person[x]["direct"] += int(r["entries"])
    for r in rows(root, "direct"):
        seed, h = r["seed"], r["person"]
        g, a, b, w = starts[seed]
        first[a].add(h)
        first[b].add(h)
        direct_scores[seed, h] = min(float(r["left"]), float(r["right"]))
        for label in categories(g):
            direct_people[label].add(h)
    for r in read(root / "opportunities.tsv"):
        for label in categories(r["grid"]):
            c = counters[label]
            for k in [
                "same_date",
                "later",
                "earlier",
                "new_tested",
                "new_enough",
                "new_scores",
                "new_halves",
                "new_passed",
                "already_tested",
                "already_passed",
                "new_small",
                "new_order",
                "new_control",
            ]:
                c[k] += int(r[k])
    for r in rows(root, "paths"):
        if int(r["already"]):
            continue
        s, i, j = r["seed"], r["intermediate"], r["target"]
        g, a, b, w = starts[s]
        u, v = people[i], people[j]
        gap = float(v["bp"]) - float(u["bp"])
        other = u["component"] != v["component"]
        ancient = float(v["bp"]) > 2450
        guarded = u["guard"] == "1" or v["guard"] == "1"
        review = u["review"] == "1" or v["review"] == "1"
        unrelated = u["unrelated"] == v["unrelated"] == "1"
        regional = r["regional"] == r["direct_regional"] == "1"
        fine = r["fine"] == "1"
        priority = fine and regional
        for label in categories(g):
            c = counters[label]
            for k, val in [
                ("both_regional", regional),
                ("new_gap250", gap >= 250),
                ("new_unrelated", unrelated),
                ("new_clear", other and not guarded and not review),
                ("same_component", not other),
                ("new_fine", fine),
                ("priority", priority),
                ("new_older", ancient),
            ]:
                c[k] += int(val)
            new_people[label].add(j)
            path_pairs[label].add((i, j))
            by_seed[label].add((s, j))
            if priority:
                strict_pairs[label].add((i, j))
                step[label].add(j)
        ir, vr = u["region"], v["region"]
        state = regions[ir, vr]
        state["new"] += 1
        state["priority"] += int(priority)
        for x in (a, b):
            added[x].add(j)
            by_person[x]["new"] += 1
            if priority:
                by_person[x]["priority"] += 1
                by_person[x]["novel"] += int(j not in first[x])
        if priority:
            score = min(direct_scores[s, i], float(r["z"]), float(r["z_tv"]))
            rank.append((score, float(r["z"]), r))
            repeated[i, j, w]["paths"] += 1
    stats = []
    for label, c in sorted(counters.items()):
        stats.append(
            dict(
                group=label,
                **c,
                direct_people=len(direct_people[label]),
                unique_seed_targets=len(by_seed[label]),
                ordered_pairs=len(path_pairs[label]),
                new_targets=len(new_people[label]),
                outside_direct=len(new_people[label] - direct_people[label]),
                priority_pairs=len(strict_pairs[label]),
                priority_targets=len(step[label]),
                prior_to_500=sum(float(people[h]["bp"]) > 2450 for h in step[label]),
            )
        )
    save(out / "summary.tsv", stats)
    save(
        out / "regions.tsv",
        [dict(intermediate=i, target=j, **r) for (i, j), r in sorted(regions.items())],
    )
    groups = defaultdict(Counter)
    reach = []
    for x, z in modern.items():
        c = by_person[x]
        line = dict(
            starts=c["starts"],
            direct_paths=c["direct"],
            direct_people=len(first[x]),
            new_paths=c["new"],
            earlier_people=len(added[x]),
            additions=len(added[x] - first[x]),
            priority=c["priority"],
            priority_outside_direct=c["novel"],
        )
        reach.append(dict(person=x, **line))
        for lab in ["all", "panel_" + x[0], z["group"]]:
            groups[lab].update(people=1, **{k: int(v > 0) for k, v in line.items()})
    save(out / "reach.tsv", reach)
    save(out / "groups.tsv", [dict(group=k, **v) for k, v in sorted(groups.items())])
    rank.sort(key=lambda t: (-t[0], -t[1], t[2]["seed"], t[2]["intermediate"], t[2]["target"]))
    leads = []
    used = defaultdict(set)
    for score, z, r in rank:
        s, i, j = r["seed"], r["intermediate"], r["target"]
        g, a, b, w = starts[s]
        window = windows[w]
        c = window["chrom"]
        u, v = people[i], people[j]
        for label in ["overall", tier(g)]:
            # Diversify a display only. The complete ranked evidence remains in the ledgers.
            if c in used[label] or len(used[label]) >= 10:
                continue
            used[label].add(c)
            leads.append(
                dict(
                    subset=label,
                    rank=len(used[label]),
                    seed=s,
                    window=w,
                    chrom=c,
                    start_bp=window["start_bp"],
                    end_bp=window["end_bp"],
                    grid=g,
                    intermediate=i,
                    region=u["region"],
                    mean_bp=u["bp"],
                    target=j,
                    target_region=v["region"],
                    target_mean_bp=v["bp"],
                    same_pair_window=repeated[i, j, w]["paths"],
                    direct_min=direct_scores[s, i],
                    z=z,
                    z_tv=r["z_tv"],
                    joint=r["n"],
                    transversions=r["tv"],
                    weakest=score,
                )
            )
    save(out / "review.tsv", leads)
    print(next(r for r in stats if r["group"] == "all"))
    print(groups["all"])


if __name__ == "__main__":
    if len(sys.argv) > 1:
        main(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        main(RESULT, RESULT)
