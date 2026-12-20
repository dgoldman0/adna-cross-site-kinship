#!/usr/bin/env python3
"""Verify the Study 7 schedule and reproduce the descriptive comparison. No scoring."""

import argparse
import csv
import hashlib
import io
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
BEFORE, AFTER = "adaptive_flag", "ordinary_stable"
OTHER = ("identity", "disagreement", "fractional", "weak_or_secondary")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sources():
    tables = {}
    for item in read(OUT / "inputs.tsv"):
        check(item["source_revision"] == "a7cc623dbeb95ea4db7387fd0e778e711a806222", item)
        path = HERE.parent / item["input_id"]
        data = path.read_bytes()
        check(len(data) == int(item["size_bytes"]) and
              hashlib.sha256(data).hexdigest() == item["sha256"], path)
        check(path.stem not in tables, path)
        tables[path.stem] = read(path)
    check(set(tables) == {"recovery", "controls", "archive_groups", "locations"}, tables.keys())
    return tables


def pedigree_counts():
    # Expected additive relatedness in the non-inbred pedigree, before masking.
    parents = {"E": "AB", "F": "AB", "G": "EC", "H": "FD"}
    people = "ABCDEFGH"
    related = {(i, i): 1.0 for i in people}
    for a, b in combinations(people, 2):
        value = sum(related[a, p] for p in parents.get(b, "")) / 2
        related[a, b] = related[b, a] = value
    counts = Counter(related[a, b] for a, b in combinations(people, 2))
    degrees = [8 * counts[x] for x in (0.5, 0.25, 0.125)]
    n = 8 * len(people) + 48
    check(degrees == [72, 48, 8] and n * (n - 1) // 2 - sum(degrees) == 6088, counts)


def schedule():
    counts = Counter()
    seen = set()
    for row in read(HERE / "panels.tsv"):
        key = row["partition"], row["scenario"], row["pedigree"], row["depth"]
        partition, scenario, pedigree, depth = key
        check(key not in seen, key)
        seen.add(key)
        sizes = tuple(int(row[k]) for k in
                      ("eur_families", "afr_families", "eur_singletons", "afr_singletons"))
        if pedigree == "unrelated":
            check(scenario == "balanced" and partition in ("cutoff", "evaluation"), key)
            check(sizes == (0, 0, 56, 56), key)
        else:
            check(pedigree == "family", key)
            check(sizes == {"balanced": (4, 4, 24, 24), "single": (8, 0, 48, 0),
                            "minority": (7, 1, 42, 6)}[scenario], key)
        check(int(row["low_depth_people"]) == {"uniform": 0, "mixed": 28}[depth], key)
        first, last = int(row["replicate_first"]), int(row["replicate_last"])
        if partition == "pilot":
            check((first, last, scenario, pedigree) == (0, 0, "balanced", "family"), key)
        elif scenario == "balanced" and depth == "mixed":
            check(first == 1 and last == {"training": 100, "cutoff": 199, "evaluation": 200}[partition], key)
        else:
            check((partition, pedigree, first, last) == ("evaluation", "family", 1, 20), key)
        counts[partition] += last - first + 1
    check(counts == {"pilot": 2, "training": 100, "cutoff": 398, "evaluation": 500}, counts)


def one(rows, **keys):
    matches = [r for r in rows if all(r[k] == v for k, v in keys.items())]
    check(len(matches) == 1, keys)
    return matches[0]


def comparison(tables, panel):
    rows = [one(tables["recovery"], panel=panel, method=m) for m in (BEFORE, AFTER)]
    for key in ("pairs", "eligible", "controls", "scorable"):
        check(rows[0][key] == rows[1][key], (panel, key))

    def difference(field):
        delta = int(rows[0][field]) - int(rows[1][field])
        check(delta >= 0, (panel, field))
        return delta

    for row in rows:
        check(int(row["alerts"]) == sum(int(row[k]) for k in ("hits", "unlisted", *OTHER)),
              (panel, row["method"]))
    record = dict(panel=panel, flags=rows[0]["alerts"], stable=rows[1]["alerts"],
                  removed=difference("alerts"), combined_removed=difference("hits"),
                  other_labels_removed=sum(map(difference, OTHER)),
                  unlisted_removed=difference("unlisted"))

    def counts(group):
        control = one(tables["controls"], panel=panel, group=group)
        return [int(control[m]) for m in (BEFORE, AFTER)]

    check(counts("all") == [int(r["hits"]) for r in rows], panel)
    for group in ("archive", "both_sources"):
        before, after = counts(group)
        check(0 <= before - after <= record["removed"], (panel, group))
        record[group + "_removed"] = before - after

    locations = [one(tables["locations"], pop=panel[0], location="apart", method=m)
                 for m in (BEFORE, AFTER)]
    before, after = counts("apart")
    check([int(r["documented"]) for r in locations] == [before, after], (panel, "apart"))
    for row in locations:
        check(int(row["selected"]) == int(row["documented"]) + int(row["unlisted"]),
              (panel, "apart", row["method"]))
    record["apart_flags"], record["apart_stable"] = [r["selected"] for r in locations]
    record["apart_combined_removed"] = before - after
    record["apart_unlisted_removed"] = int(locations[0]["unlisted"]) - int(locations[1]["unlisted"])
    return record


def first_degree(tables, pop):
    rows = [r for r in tables["archive_groups"] if r["pop"] == pop and r["archive_degree"] == "1"]
    total = one(rows, group="overall")
    bins = [r for r in rows if r["group"] == "overlap"]
    for field in ("pairs", "scored", BEFORE, AFTER):
        check(sum(int(r[field]) for r in bins) == int(total[field]), (pop, field))
    order = ("under_3000", "3000_19999", "20000_99999", "100000_plus")
    for row in sorted(bins, key=lambda r: order.index(r["value"])):
        listed, scored, flags, stable = (int(row[k]) for k in ("pairs", "scored", BEFORE, AFTER))
        check(listed >= scored >= flags >= stable >= 0, (pop, row["value"]))
        yield dict(panel=pop + "0", markers=row["value"], listed=listed, scored=scored,
                   flags=flags, stable=stable, removed=flags - stable)


def compare(name, rows, write):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    expected = stream.getvalue().encode("utf-8")
    path = OUT / (name + ".tsv")
    if write:
        path.write_bytes(expected)
    check(path.read_bytes() == expected, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate both descriptive tables")
    args = parser.parse_args()
    pedigree_counts()
    schedule()
    tables = sources()
    panels = ("V0", "S0")
    compare("attrition", [comparison(tables, p) for p in panels], args.write)
    compare("first_degree", [row for p in panels for row in first_degree(tables, p[0])], args.write)
    print("Verified 2 pilot and 998 planned fits, four source digests, pooled alerts, "
          "distant pairs and first-degree strata.")


if __name__ == "__main__":
    main()
