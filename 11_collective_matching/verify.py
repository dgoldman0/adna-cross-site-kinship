"""Offline checks of the frozen release, including an independent exhaustive scorer."""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

from evidence import HERE, MODES, digest, pacific, read, require
from run import tables, write

INPUTS = "000c46d55886b8d8a8a523d9799388c39dbc77686a0df420284d0cfa58d3cdd3"


def replay(folder):
    require(digest(folder / "inputs.tsv") == INPUTS, "Input manifest changed")
    with TemporaryDirectory() as temp:
        copies = {}
        for name, rows in tables().items():
            path = Path(temp) / (name + ".tsv")
            write(path, rows)
            copies[path.name] = digest(path)
        require(copies == {p.name: digest(p) for p in folder.glob("*.tsv")}, "Replay differs")


def joined(roster, edges):
    """Merge sets along edges in reverse order, independently of the search traversal."""
    groups = {x: {x} for x in roster}
    for x, y in sorted(edges, reverse=True):
        if x in groups and y in groups and groups[x] is not groups[y]:
            group = groups[x] | groups[y]
            for z in group:
                groups[z] = group
    return groups


def close(a, b):
    require(abs(float(a) - float(b)) < 1e-7, (a, b))


def audit(folder):
    people, edges, measured, scans, screens = pacific()
    whole = joined(people, edges)

    @cache
    def independent(q, f, mode):
        cells = {(a, b): float(scans[mode][tuple(sorted((a, b)))]) for a, b in product(q, f)}
        lengths = sorted(cells.values())
        best = min(tuple(sorted(k)) for k, v in cells.items() if v == lengths[-1])
        # Enumerate pairs of cells directly, including complete ties.
        both = max((v + w) / 2 for ((a, b), v), ((c, d), w) in combinations(cells.items(), 2)
                   if b != d and (len(q) == 1 or a != c))
        values = dict(maximum=lengths[-1], mean=sum(lengths) / len(lengths),
                      residual=sum(lengths[:-1]) / (len(lengths) - 1), best_two=both)
        if len(q) > 1:
            rest = [v for k, v in cells.items() if set(best).isdisjoint(k)]
            values["without_people"] = sum(rest) / len(rest)
        return best, values, cells

    queries = read(folder / "queries.tsv")
    census = Counter((r["kind"], r["status"]) for r in queries)
    require(census == {("one", "eligible"): 62, ("one", "unlisted"): 44, ("one", "isolated"): 14,
                       ("two", "eligible"): 95, ("two", "unlisted"): 6, ("two", "isolated"): 9,
                       ("split_one", "eligible"): 11, ("split_many", "eligible"): 3}, census)
    require({r["query"] for r in queries if r["kind"] == "one"} == people.keys(), "Single census")
    require({tuple(r["query"].split(",")) for r in queries if r["kind"] == "two"} == edges, "Pair census")
    families, peers = defaultdict(dict), defaultdict(list)
    for r in read(folder / "families.tsv"):
        families[r["case"]][r["family"]] = tuple(r["members"].split(","))
    for r in read(folder / "substitutes.tsv"):
        peers[r["case"], r["mode"]].append(r)
    scores = {(r["case"], r["mode"], r["family"]): r for r in read(folder / "scores.tsv")}
    results = {(r["case"], r["mode"], r["rule"]): r for r in read(folder / "results.tsv")}
    recovered, missed, gains = set(), set(), set()
    for row in queries:
        case = row["case"]
        q = tuple(row["query"].split(","))
        previous = row["kind"].startswith("split_")
        graph = measured if previous else edges
        island = {x for x in people if people[x]["island"] == row["island"]}
        require(set(q) <= island, case)
        parts = joined(island.difference(q), graph)
        offered = {min(f): tuple(sorted(f)) for f in parts.values() if len(f) > 1}
        hidden = {x for x in parts if any(tuple(sorted((x, a))) in graph for a in q)}
        targets = {min(parts[x]) for x in hidden if len(parts[x]) > 1}
        require(len(offered) == int(row["candidates"]) and
                (",".join(sorted(targets)) or "NA") == row["targets"], case)
        if row["status"] != "eligible":
            require(not targets and not families[case] and
                    bool(hidden) == (row["status"] == "isolated"), case)
            continue
        require(offered == families[case] and targets and offered.keys() - targets, case)
        across = {tuple(sorted((x, y))) for k in targets for x, y in product(q, offered[k])}
        absent = all(across.isdisjoint(screen) for screen in screens)
        for mode in MODES:
            values = defaultdict(dict)
            for k, members in offered.items():
                best, stats, cells = independent(q, members, mode)
                rec = scores[case, mode, k]
                require(best == (rec["a"], rec["b"]) and int(rec["recorded"]) == (best in graph), case)
                for rule, value in stats.items():
                    close(value, rec[rule])
                    values[rule][k] = value
                first, second = [(rec["query" + i], rec["member" + i]) for i in ("1", "2")]
                require(first[1] != second[1] and (len(q) == 1 or first[0] != second[0]), case)
                close((cells[first] + cells[second]) / 2, stats["best_two"])
            background = defaultdict(list)
            used = set()
            for s in peers[case, mode]:
                sub = tuple(s["substitute"].split(","))
                ref = people[sub[0]]["family"]
                require(ref not in used and ref != people[q[0]]["family"] and
                        (len(whole[sub[0]]) == 1 if len(q) == 1 else tuple(sorted(sub)) in edges), case)
                used.add(ref)
                for x, y in zip(q, sub, strict=True):
                    a, b = people[x], people[y]
                    require(y in island and .8 <= int(a["markers"]) / int(b["markers"]) <= 1.25 and
                            abs(float(a["date_ce"]) - float(b["date_ce"])) <= 200, case)
                keep = {k for k, f in offered.items() if all(people[x]["family"] != ref for x in f)}
                require(keep == set(s["families"].split(",")) and targets < keep, case)
                other = [independent(sub, offered[k], mode)[1] for k in keep]
                for rule in values:
                    high = max(d[rule] for d in other)
                    close(high, s[rule])
                    background[rule].append(high)
            for rule, ranking in values.items():
                rec = results[case, mode, rule]
                top = {k for k in ranking if ranking[k] == max(ranking.values())}
                good = max(ranking[k] for k in targets)
                require(set(rec["leaders"].split(",")) == top and int(rec["missed"]) == absent, case)
                close(rec["credit"], len(top & targets) / len(top))
                close(rec["best_target"], good)
                close(rec["best_rival"], max(ranking[k] for k in ranking.keys() - targets))
                if not previous:
                    require(int(rec["peers"]) == len(used) and
                            int(rec["ge"]) == sum(v >= good for v in background[rule]), case)
                if previous:
                    continue
                if rule == "maximum" and mode == "all" and len(top) == 1:
                    best = independent(q, offered[next(iter(top))], mode)[0]
                    require(best in graph and top <= targets, case)
                    recovered.add(best)
                    if absent:
                        missed.add(best)
                if rule == "best_two" and mode == "tv" and int(rec["gain"]):
                    require(rec["same_target"] == "1" and not absent, case)
                    gains.add(case)
    require((len(recovered), len(missed)) == (53, 10), "Distinct documented pairs")
    require(gains == {"two-I24240.AG+I24530.AG", "two-I24507.AG+I24607.AG"}, gains)
    require(all(s.get(("I25188.AG", "I25191.AG")) == "genome" for s in screens),
            "Genome-only control")
    tie = results["one-I25188.AG", "all", "maximum"]
    require(tie["credit"] == "0.125" and tie["best_target"] == tie["best_rival"] == "0",
            "Zero-length tie")


def totals(folder):
    rows = read(folder / "summary.tsv")
    for kind, n, maximum, residual, tv, improved in [("one", 62, 61, 52, 59, 59),
                                                     ("two", 95, 95, 92, 91, 93)]:
        sample = {(r["mode"], r["rule"]): r for r in rows if r["subset"] == "both_islands"
                  and r["kind"] == kind}
        for key, expected in [(("all", "maximum"), maximum), (("all", "residual"), residual),
                              (("tv", "maximum"), tv), (("tv", "best_two"), improved)]:
            require(int(sample[key]["queries"]) == n and int(sample[key]["unique"]) == expected, key)
    require(not any(int(r["gain"]) for r in rows if r["mode"] == "all"), "Unexpected gain")
    require([(r["kind"], int(r["queries"]), int(r["unique"])) for r in rows if r["mode"] == "all"
             and r["rule"] == "maximum" and r["subset"] == "missed"] ==
            [("one", 7, 7), ("two", 9, 9), ("split_one", 3, 3), ("split_many", 2, 2)], "Misses")
    background = [r for r in read(folder / "background.tsv")
                  if r["mode"] == "all" and r["rule"] == "residual"]
    require([(r["island"], int(r["tested"]), int(r["any_ge"])) for r in background] ==
            [("Guam", 46, 11), ("Saipan", 15, 6), ("Guam", 84, 2), ("Saipan", 11, 0)],
            "Local background counts")
    require([(r["panel"], int(r["unavailable"])) for r in read(folder / "europe.tsv")] ==
            [("S0", 343), ("V0", 6879)], "Benchmark denominators")
    require([(int(r["eligible"]), int(r["components"]), int(r["complete"]))
             for r in read(folder / "moedling.tsv")] == [(307, 2, 0), (1651, 2, 0)], "Mödling")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "outputs")
    folder = parser.parse_args().out
    replay(folder)
    audit(folder)
    totals(folder)
    print("Reproduced all 10 tables. Verified 244 queries, 4,023 family scores, "
          "3,903 substitute searches, ties, 53 distinct leading relationships and European coverage.")
