"""Check stored genetic measurements, reconstruct the graph search and replay the calendars."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from cases import (
    BASE,
    CASE,
    OUT,
    PRIMARY,
    TRIOS,
    TOL,
    describe,
    digest,
    edges,
    parents,
    read,
    require,
    roster,
)
from families import exclusions
from limits import calendars
import assess
import aunt
import links


def table(name):
    rows = read(OUT / (name + ".tsv"))
    require(all(None not in r and None not in r.values() for r in rows), name)
    return rows


def audit():
    raw = {k + ".tsv" for k in assess.RAW + assess.EXTRA}
    logs = table("replays")
    require(len(logs) == len(raw) and {r["file"] for r in logs} == raw, "Replay census")
    for r in logs:
        require(
            r["forward_sha256"] == r["reverse_sha256"] == digest(OUT / r["file"]), "Replay hash"
        )
    people = roster()
    refs = {r["family"] for r in people.values() if r["representative"] == "1"}
    ids = read(BASE / "measurements" / "identity.tsv")
    require(len(ids) == 7875 and "R11655" not in people and len(refs) == 107, "Prior identities")
    tasks = set(product(TRIOS, ["primary"])) | set(product(PRIMARY, ["omit_sites"]))
    maps = {(r["case"], r["reference"]): r for r in table("maps")}
    require(set(maps) == tasks and len(table("maps")) == 8, "Tasks")
    keys = set()
    for (case, ref), r in maps.items():
        trio = TRIOS[case]
        require(
            trio == tuple(r[k] for k in "abc")
            and int(r["refs"]) == len(refs - exclusions(trio, people, ref))
            and float(r["spacing_cm"]) == 0.05,
            "Reference",
        )
        views = (
            ("joint", "hidden", "reverse")
            if case in PRIMARY and ref == "primary"
            else ("joint", "hidden")
        )
        keys.update(product([case], [ref], assess.MODES, views))
    counts = {tuple(r[k] for k in assess.KEY): r for r in table("counts")}
    require(set(counts) == keys and len(counts) == len(table("counts")) == 36, "Marker masks")
    for (case, ref, mode, view), r in counts.items():
        joint = counts[case, ref, mode, "joint"]
        row = maps[case, ref]
        ab, bc, ac, abc, num = (int(joint[k]) for k in ("ab", "bc", "ac", "abc", "sites"))
        require(
            num == ab + bc + ac - 2 * abc == int(row[mode + "_sites"])
            and abc > 0
            and row[mode + "_indices_sha256"] == joint["index_sha256"],
            "Full observations",
        )
        if view != "joint":
            remain = (abc + int(view == "hidden")) // 2
            require(
                int(r["ac"]) == int(r["abc"]) == 0
                and int(r["sites"]) == ab + bc - abc
                and int(r["ab"]) == ab - abc + remain
                and int(r["bc"]) == bc - remain
                and r["index_sha256"] == counts[case, ref, mode, "hidden"]["index_sha256"],
                "Mask leakage",
            )
    trees, scores = assess.data(OUT)
    require(
        set(scores) == keys
        and len(table("scores")) == 32160
        and len(table("parts")) == 3920
        and all(s["F0001"] == 0 and all(map(isfinite, s.values())) for s in scores.values()),
        "Score coverage",
    )
    require(
        len(trees) == len(table("trees")) == 1379
        and sum(t["kind"] == "discovery" for t in trees.values()) == 70
        and len({t["joint"] for t in trees.values()}) == 980
        and len({t["hidden"] for t in trees.values()}) == 824,
        "Family count",
    )
    extra = {t["model"]: t for t in table("aunt_trees")}
    require(
        {name: (ab, es) for name, ab, es in aunt.branches()}
        == {k: (int(t["ab"]), edges(t)) for k, t in extra.items()}
        and sum(t["original"] == ".." for t in extra.values()) == 3,
        "Extended branches",
    )
    for t in (*trees.values(), *extra.values()):
        es = edges(t)
        order = parents(es)
        info = describe(es)
        require((info is None) == (int(t["bits"]) > 8), "State bound")
        if info:
            require(
                info[1] == int(t["bits"]) and str(int(info[2])) == t.get("common", "1"),
                "Tree structure",
            )
        # Independent tabular relationship matrix, including distinct unobserved parents.
        rel = defaultdict(float)
        for i, child in enumerate(order):
            rel[child, child] = 1.0
            for other in list(order)[:i]:
                rel[child, other] = rel[other, child] = sum(rel[p, other] for p in order[child]) / 2
        for pair in ("AB", "BC", "AC"):
            d = int(t[pair.lower()])
            require(rel[tuple(pair)] == (2.0**-d if d else 0.0), "Kinship degree")
    required = {(k, name) for k in keys if k[0] == aunt.CASE for name in extra}
    require(
        len(table("aunt_scores")) == len(required) == 80
        and {(tuple(r[k] for k in assess.KEY), r["model"]) for r in table("aunt_scores")}
        == required,
        "Extension scores",
    )
    return trees


def routes():
    people = roster()
    log = {(r["case"], r["sample"]): r for r in table("search")}
    require(len(log) == len(table("search")) == 11, "Queries")
    for sample, path in [("regional", BASE / "panel.jsonl"), ("case", OUT / "case.jsonl")]:
        rows = links.jsonrows(path)
        ids = {r["id"] for r in rows if r["kind"] == "person" and not r["reserved"]}
        pairs = {frozenset((r["a"], r["b"])) for r in rows if r["kind"] == "link"}
        if sample == "case":
            require(
                ids == {people[p]["genetic_id"] for p in CASE}
                and pairs
                == {frozenset(people[p]["genetic_id"] for p in TRIOS[c][:2]) for c in PRIMARY},
                "Projected graph",
            )
        for case, trio in TRIOS.items():
            if case == "uncle" and sample == "case":
                continue
            a, b, c = [people[p]["genetic_id"] for p in trio]
            r = log[case, sample]

            def present(x, y):
                return frozenset((x, y)) in pairs

            arms = {x: int(present(a, x)) + int(present(x, c)) for x in ids - {a, c}}
            freq = Counter(arms.values())
            rank = 1 + sum(v > arms[b] for v in arms.values())
            require(
                (a, b, c) == tuple(r[k] for k in "abc")
                and [len(ids), len(arms), freq[2], freq[1], rank]
                == [int(r[k]) for k in ("people", "candidates", "two_arms", "one_arm", "via_rank")]
                and freq[2] == int(case == "uncle")
                and present(a, c) == (case == "uncle"),
                "Hidden route",
            )
            missing = [k for k, x, y in (("ab", a, b), ("bc", b, c)) if not present(x, y)]
            require(
                all(r[k] == ("missing" if k in missing else "measured") for k in ("ab", "bc"))
                and r["next"]
                == ("check_" + "_".join(missing).upper() if missing else "compare_models"),
                "Route action",
            )


def genetic_tests():
    for r in table("summary"):
        hidden = r["view"] != "joint"
        if r["case"] == "uncle":
            require(r["top"] == "F0426" and r["near"] == "1" and r["near_ac"] == "2", "Uncle test")
        if hidden and r["case"] in ("other1", "other19", "tomb1_extra"):
            require("0" in r["near_ac"].split(","), "Contrast")
        if r["case"] in PRIMARY:
            if hidden:
                expected = r["case"] == "tomb1" or (
                    r["markers"] == "all"
                    and (r["view"] == "reverse" or r["reference"] == "omit_sites")
                )
                require((float(r["loss_ac0"]) > 2 + TOL) == expected, "Hidden support")
            else:
                expected = (
                    "2" if r["case"] == "tomb19" else ("3" if r["markers"] == "all" else "2,3")
                )
                require(
                    r["near_ac"] == expected and float(r["loss_no_common"]) > 2, "Joint support"
                )
    require(
        len(table("omissions")) == 88
        and all(r["near_ac"] == "2" for r in table("omissions") if r["case"] == "tomb19")
        and Counter(
            (r["markers"], r["top_degrees"][-1]) for r in table("omissions") if r["case"] == "tomb1"
        )
        == {("all", "3"): 22, ("tv", "2"): 16, ("tv", "3"): 6},
        "Omission test",
    )
    require(
        {
            (r["case"], r["chrom"])
            for r in table("overlaps")
            if r["markers"] == "tv" and r["case"] in PRIMARY
        }
        == {("tomb1", "11"), ("tomb1", "14")},
        "Intervals",
    )


def calendar_tests():
    require(
        len(table("date_fits")) == 120
        and len(table("date_pairs")) == 72
        and len(table("anchor_dates")) == 48
        and len(table("aunt_dates")) == 96,
        "Calendar grid",
    )
    pairs = [r for r in table("date_pairs") if r["scenario"] == "broad" and r["event"] == "death"]
    require(
        len(pairs) == 12
        and Counter(r["assignment"] for r in pairs if r["near_both"] == "1")
        == {"exchanged": 1, "alternative": 4}
        and all(r["same_trees"] == "0" for r in pairs),
        "Assignments",
    )
    fixed = [
        r
        for r in table("anchor_dates")
        if r["case"] == "tomb19"
        and r["ac"] == "2"
        and r["scenario"] == "broad"
        and r["event"] == "death"
    ]
    require(
        len(fixed) == 2 and all(r["trees"] == "83" and r["feasible"] == "0" for r in fixed),
        "Original calendar restriction",
    )
    require(
        [
            (r["source"], r["model"])
            for r in table("aunt_dates")
            if r["scenario"] == "broad" and r["feasible"] == "1"
        ]
        == [("archive", "full2_1")],
        "Extended calendar fit",
    )
    require(
        all(
            float(r["loss"]) <= 2 + TOL
            for r in table("aunt_comparison")
            if r["model"] == "full2_1" and r["view"] == "joint"
        ),
        "Extended genetic fit",
    )
    # Derive bounds independently. A and C's parent are full siblings. B and
    # their grandparent are also full siblings. Each birth gap is at most 48.
    limits = {p: (60 - 12) + n * 60 for p, n in (("A", 1), ("B", 3))}
    ages = {
        r["source"]: r
        for r in table("aunt_dates")
        if r["model"] == "full2_1" and r["scenario"] == "broad" and r["event"] == "death"
    }
    for source, y in calendars().items():
        a, b, c = [y[k] for k in TRIOS[aunt.CASE]]
        gaps = {"A": c[0] - a[1], "B": c[0] - b[1]}
        for event, last in (("childhood", 5), ("death", 100)):
            shortfall = max([0] + [gaps[x] - limits[x] - last for x in "AB"])
            (r,) = [
                t
                for t in table("aunt_dates")
                if t["model"] == "full2_1"
                and t["scenario"] == "broad"
                and t["source"] == source
                and t["event"] == event
            ]
            require(
                float(r["C_shift"]) == shortfall and int(r["feasible"]) == int(shortfall == 0),
                "Aunt bound",
            )
        if source == "archive":
            r = ages[source]
            maxima = [limits[x] + 100 - gaps[x] for x in "AB"]
            minimum = max(gaps[x] - limits[x] for x in "AB")
            require(
                maxima == [5, 25]
                and minimum == 95
                and [int(r[k]) for k in ("A_max_age", "B_max_age", "C_min_age")]
                == maxima + [minimum],
                "Age extremes",
            )
    figure = ElementTree.parse(OUT.parent / "tomb19.svg")
    captions = list(figure.getroot().itertext())
    require(
        all(c in captions for c in ("334.5", "303", f"{limits['B'] + 100} years maximum")),
        "Figure limits",
    )
    # Two examples in BCE attain all six individual age endpoints on the actual graph.
    # These are feasibility witnesses, not estimated birth or death years.
    (great,) = [t for t in table("aunt_trees") if t["model"] == "full2_1"]
    deaths = dict(A=1250, B=1350, C=1047)
    for birth, expected in [
        (
            dict(A=1250, B=1350, C=1142, D=1202, U=1262, V=1262, kl1=1322, kX=1362, kY=1362),
            [0, 0, 95],
        ),
        (
            dict(A=1255, B=1375, C=1147, D=1207, U=1267, V=1267, kl1=1327, kX=1387, kY=1387),
            [5, 25, 100],
        ),
    ]:
        require(
            all(
                12 <= birth[p] - birth[c] <= 60 and deaths.get(p, 0) <= birth[c]
                for p, c in edges(great)
            )
            and [birth[k] - deaths[k] for k in "ABC"] == expected
            and all(
                calendars()["archive"][x][0] <= -deaths[k] <= calendars()["archive"][x][1]
                for k, x in zip("ABC", TRIOS[aunt.CASE], strict=True)
            ),
            "Example dates",
        )


def verify(builder):
    trees = audit()
    routes()
    genetic_tests()
    calendar_tests()
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        assess.derive(OUT, out)
        if builder:
            links.search(out, builder)
            from cases import catalogue
            from fit_trios import equivalents

            original = catalogue()
            require(
                len(original) == len(trees)
                and all(all(trees[f.name][k] == str(v) for k, v in r.items()) for f, r in original),
                "Tree replay",
            )
            for hidden, key in [(False, "joint"), (True, "hidden")]:
                groups = equivalents(original, hidden)
                require(
                    all(trees[f.name][key] == g[0].name for g in groups for f in g),
                    "State grouping",
                )
        for path in out.iterdir():
            require(digest(path) == digest(OUT / path.name), path.name)
    print(
        "Verified 7 and 121 people, 11 graph searches, 1,379 primary trees, 32,160 scores, "
        "88 chromosome omissions, 12 date assignments and 80 extended scores."
    )
    if builder:
        print("Reconstructed the toolkit searches, family catalogue and state groups.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder", type=Path)
    verify(**vars(cli.parse_args()))
