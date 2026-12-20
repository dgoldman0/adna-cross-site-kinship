"""Offline audit of labels, identity profiles, exhaustive rankings and group weights."""
from collections import Counter, defaultdict
from itertools import combinations, product
from statistics import mean, median
from tempfile import TemporaryDirectory
from pathlib import Path

from cohort import HERE, MODES, PANELS, read, require, sha
from evaluate import evaluate

OUT = HERE / "outputs"


def close(x, y):
    require(abs(float(x) - float(y)) < 1e-7, (x, y))


def merge(roster, edges):
    parts = {x: {x} for x in roster}
    for x, y in sorted(edges, reverse=True):
        if x in parts and y in parts:
            together = parts[x] | parts[y]
            for z in together:
                parts[z] = together
    return {tuple(sorted(p)) for p in parts.values() if len(p) >= 2}


def markers(people, rows, identity):
    require(set(rows) == set(combinations(sorted(people), 2)), "Pair enumeration")
    for r in rows.values():
        for m in MODES:
            length = float(r[m])
            require(int(r["n_" + m]) > 0 and (length == 0 or length >= 8)
                    and (2 * length).is_integer(), "Score availability or map resolution")
    for label in ("raw", "thinned"):
        columns = defaultdict(dict)
        for key, r in rows.items():
            counts = [tuple(map(int, v.split("/"))) for v in r[label + "_by_chr"].split(",")]
            require(len(counts) == 22 and min(n for d, n in counts) > 0, "Chromosome missing")
            for i, (d, n) in enumerate(counts):
                columns[i][key] = d / n
        ref = [k for k in rows if people[k[0]]["component"] != people[k[1]]["component"]]
        bases = {i:median(values[k] for k in ref) for i, values in columns.items()}
        for k in rows:
            normalized = [columns[i][k] / bases[i] for i in range(22)]
            close(min(normalized), identity[k][label + "_min"])
            close(max(normalized), identity[k][label + "_max"])
            require(max(normalized) > .65 and identity[k]["status"] == "usable", k)


def exhaustive(q, family, mode, raw, score):
    cells = {(a, b): float(raw[tuple(sorted((a, b)))][mode]) for a, b in product(q, family)}
    maximum = max(cells.values())
    # Try every pair of cells. The production search shortlists two cells per row.
    combined = max((cells[x] + cells[y]) / 2 for x, y in combinations(cells, 2)
                   if x[1] != y[1] and (len(q) == 1 or x[0] != y[0]))
    close(maximum, score["maximum"])
    close(combined, score["best_two"])
    x, y = [tuple(score[field].split(",")) for field in ("first", "second")]
    require(x[1] != y[1] and (len(q) == 1 or x[0] != y[0]), "Reused endpoint")
    close((cells[x] + cells[y]) / 2, combined)
    close(raw[score["a"], score["b"]][mode], maximum)
    return maximum, combined


def panel_check(panel, tables, rankings, scores):
    people = {r["person"]: r for r in tables["people"] if r["role"] == "family"}
    edges = {(r["a"], r["b"]): r["degree"] for r in tables["controls"]}
    parsed = {}
    for p in people.values():
        for tag in p["family_relations"].split(","):
            if tag.strip() in ("", ".."):
                continue
            degree, a, b = tag.strip().split(":")
            if a in people and b in people:
                parsed[tuple(sorted((a, b)))] = degree.split()[0]
    require(parsed == edges, "Archive relationship audit")
    for family in merge(people, edges):
        require(all(people[x]["component"] == family[0] for x in family), "Original group")
    raw = {(r["a"], r["b"]): r for r in tables["measurements"]}
    markers(people, raw, {(r["a"], r["b"]): r for r in tables["identity"]})
    queries = {(r["query"], r["scope"]): r for r in tables["queries"]}
    for q in [*edges, *((x,) for x in people)]:
        key = ",".join(q)
        parts = merge(set(people) - set(q), edges)
        targets = {f for f in parts if any(tuple(sorted(k)) in edges for k in product(q, f))}
        nearby = {f for f in parts if any(people[x]["locality"] == people[y]["locality"]
                 and abs(float(people[x]["mean_bp"]) - float(people[y]["mean_bp"])) <= 200
                 for x, y in product(q, f))}
        for scope, allowed in (("panel", parts), ("local", nearby)):
            query = queries[key, scope]
            correct = targets & allowed
            eligible = bool(correct and allowed - correct)
            require(eligible == (query["status"] == "eligible") and len(allowed) == int(query["choices"]),
                    (key, scope))
            if not eligible:
                continue
            for mode in MODES:
                row = rankings[panel, key, scope, mode]
                require(int(row["sparse"]) == (min(int(people[x]["markers"]) for x in q) < 300000),
                        "Coverage classification")
                values = {}
                for f in allowed:
                    rec = scores[panel, key, mode, f[0]]
                    require(rec["members"] == ",".join(f) and int(rec["target"]) == (f in targets)
                            and int(rec["local"]) == (f in nearby), "Family membership")
                    values[f] = exhaustive(q, f, mode, raw, rec)
                credits = []
                for j, method in enumerate(("maximum", "best_two")):
                    high = max(v[j] for v in values.values())
                    top = {f for f in allowed if values[f][j] == high}
                    require(row[method + "_leaders"] == ",".join(sorted(f[0] for f in top)), key)
                    require(int(row[method + "_unique"]) == (len(top) == len(top & correct) == 1), key)
                    credits.append(len(top & correct) / len(top))
                    close(row[method + "_credit"], credits[-1])
                close(row["delta"], credits[1] - credits[0])


def compare(rows):
    summary = read(OUT / "summary.tsv") + read(OUT / "omit.tsv") + read(OUT / "groups.tsv")
    for s in summary:
        scope = s.get("scope", "panel")
        chosen = [r for r in rows if r["kind"] == s["kind"] and r["mode"] == s["mode"] and
                  r["scope"] == ("panel" if scope == "sparse" else scope)
                  and (scope != "sparse" or r["sparse"] == "1")
                  and s.get("panel", "all") in ("all", r["panel"]) and s.get("omitted") != r["panel"]
                  and s.get("component", r["component"]) == r["component"]]
        count = Counter((r["panel"], r["component"]) for r in chosen)
        require((len(chosen), len(count)) == (int(s["queries"]), int(s["groups"])), "Denominator")
        for field in ("maximum_unique", "best_two_unique", "gain", "loss"):
            require(sum(int(r[field]) for r in chosen) == int(s[field]), field)
        # Inverse group size weights reproduce the average of the separate group means.
        change = sum(float(r["delta"]) / count[r["panel"], r["component"]] for r in chosen)
        close(100 * change / len(count), s["change_pp"])
    primary = [r for r in rows if r["kind"] == "pair" and r["scope"] == "panel"]
    for mode, expected in [("all", (145, 145, 3)), ("ts", (144, 144, 3)), ("tv", (71, 72, 70))]:
        group = [r for r in primary if r["mode"] == mode]
        zeros = sum(float(r["maximum_best_target"]) == float(r["maximum_best_rival"]) == 0 for r in group)
        totals = tuple(sum(int(r[m + "_unique"]) for r in group) for m in ("maximum", "best_two"))
        require(len(group) == 148 and totals + (zeros,) == expected, mode)
    require([(r["query"], r["mode"]) for r in primary if float(r["delta"])] ==
            [("WBK17,WBK40", "tv")], "Changed primary contrast")


def verify():
    with TemporaryDirectory() as temp:
        copy = Path(temp) / "tables"
        evaluate(OUT, copy)
        require({p.name: sha(p) for p in copy.glob("*.tsv")} ==
                {p.name: sha(p) for p in OUT.glob("*.tsv")}, "Replay differs")
    tables = {name:read(OUT / (name + ".tsv")) for name in
              ("people", "controls", "measurements", "identity", "queries")}
    rankings = {(r["panel"], r["query"], r["scope"], r["mode"]): r for r in read(OUT / "rankings.tsv")}
    scores = {(r["panel"], r["query"], r["mode"], r["family"]): r for r in read(OUT / "scores.tsv")}
    for panel in PANELS:
        panel_check(panel, {k:[r for r in rows if r["panel"] == panel] for k, rows in tables.items()},
                    rankings, scores)
    compare(list(rankings.values()))
    print("Verified six panels, 3,636 identity profiles, 9,024 candidate scores, "
          "1,605 rankings, family weights and all omission checks.")


if __name__ == "__main__":
    verify()
