"""Replay direct lineage searches and evaluate the templates for every observed two-arm family."""

import argparse
import json
from collections import Counter
from itertools import combinations
from multiprocessing import get_context
from pathlib import Path
from time import monotonic

from shared import Network, check, pair, save, table


def open_data(root):
    global net
    net = Network(root)


def direct(person):
    from genetic_network.lineages import report

    p = net.p

    def run(exact=False, back=False):
        bundle = report(
            p,
            net.mapping,
            sources=net.sources,
            records=net.records,
            start=person,
            projection=None if exact else net.projection,
            labels_only=exact,
            backward=back,
        )
        matches = {
            (w, g["system"]): g["shared"]
            for g in bundle["groups"][0]
            for w in json.loads(g["members"])
        }
        check(
            not bundle["replicates"][0]
            and all(pair(person, r["b"]) not in net.ev.holds for r in bundle["comparisons"][0]),
            person,
        )
        check(
            {
                (r["b"], r["system"]): r["shared"]
                for r in bundle["comparisons"][0]
                if r["finding"] in {"compatible", "label_only"}
            }
            == matches,
            person,
        )
        return matches

    exact = run(True)
    hits = run()
    back = run(back=True)
    check(
        exact.items() <= hits.items()
        and back == {k: v for k, v in hits.items() if p.years[k[0]] <= p.years[person]},
        person,
    )
    return person, {k: (name, k in exact) for k, name in hits.items()}


def count_matches(observations):
    def distinct(s=None, exact=False):
        return {
            w
            for (w, t), (_, same) in observations.items()
            if s in (None, t) and (not exact or same)
        }

    return dict(
        exact=len(distinct(exact=True)),
        Y=len(distinct("Y")),
        mt=len(distinct("mt")),
        both=len(distinct("Y") & distinct("mt")),
        either=len(distinct()),
    )


def collect(root, out, results, previous_people=None):
    p = net.p
    check(results.keys() == p.people.keys(), "Missing starts")
    start_rows = []
    matches = {}
    for a, hits in sorted(results.items()):
        earlier = {k: v for k, v in hits.items() if p.years[k[0]] <= p.years[a]}
        for direction, subset in (("all", hits), ("backward", earlier)):
            start_rows.append(dict(person=a, direction=direction, **count_matches(subset)))
        for (b, s), (name, exact) in hits.items():
            check(results[b][a, s] == (name, exact) and pair(a, b) not in net.ev.holds, "Reciprocity")
            if a < b:
                matches.setdefault((a, b), {})[s] = (name, exact)
    previous = table(root / "summary.tsv")
    before = {k: v for k, v in matches.items() if previous_people is None or set(k) <= previous_people}
    summary = next(r for r in previous if r["scope"] == "all" and r["system"] == "either")
    check(
        len(before) == int(summary["including_branches"])
        and sum(any(exact for _, exact in hit.values()) for hit in before.values())
        == int(summary["exact"]),
        "Study 21 total",
    )
    gained = {
        (a, b, s): name
        for (a, b), hit in before.items()
        for s, (name, exact) in hit.items()
        if not exact
    }
    check(
        gained
        == {
            (r["a"], r["b"], r["system"]): r["shared"]
            for r in table(root / "candidates.tsv")
            if r["comparison"] == "additional"
        },
        "Study 21 additional matches",
    )
    save(out, "starts", start_rows)
    save(
        out,
        "matches",
        (
            dict(
                a=a,
                b=b,
                Y=m.get("Y", ("..", False))[0],
                mt=m.get("mt", ("..", False))[0],
                exact_Y=int(m.get("Y", ("..", False))[1]),
                exact_mt=int(m.get("mt", ("..", False))[1]),
            )
            for (a, b), m in sorted(matches.items())
        ),
    )
    print(
        "Verified three searches each for",
        len(results),
        "people and",
        len(matches),
        "distinct pairs.",
        flush=True,
    )


def trio(ids):
    from genetic_network.lineages.evidence import SYSTEMS
    from genetic_network.lineages.inheritance import assess
    from genetic_network.lineages.search import comparisons
    from genetic_network.pedigrees import families

    layer = net.layer
    a, b, c = ids

    def evaluate(labels_only):
        _, findings, replicates = comparisons(
            net.ev, ids, list(combinations(ids, 2)), SYSTEMS, labels_only, layer
        )
        check(not replicates, ids)
        return assess(ids, SYSTEMS, layer, net.times, findings)

    exact, base = evaluate(True)
    models, trans = evaluate(False)
    check(len(models) == 70 and exact == models, "Reported labels changed template feasibility")
    statuses = Counter(m["status"] for m in models)
    opened = {m["model"] for m in models if m["status"] == "open"}
    kinds = {f.name: f.degrees()[2] for f in families.families()}
    counts = {}
    for name, rows in (("exact", base), ("tree", trans)):
        allowed = [
            r
            for r in rows
            if r["model"] in opened and r["evidence"] in {"label_only", "compatible"}
        ]
        required = [r for r in allowed if r["transmission"] == "required"]
        counts[name + "_required"] = len({r["model"] for r in required})
        counts[name + "_outer_required"] = len(
            {r["model"] for r in required if r["a"] == a and r["b"] == c}
        )
        counts[name + "_outer_possible"] = len(
            {
                r["model"]
                for r in allowed
                if r["a"] == a and r["b"] == c and r["transmission"] == "possible"
            }
        )
    outer = pair(a, c)
    return dict(
        a=a,
        via=b,
        c=c,
        closed=int(c in layer.adj[a]),
        outer_evidence=layer.kind(outer),
        role_conflict=statuses["role_conflict"],
        date_conflict=statuses["date_conflict"],
        incomplete=sum(m["dates"] == "incomplete" and m["status"] == "open" for m in models),
        challenged=statuses["challenged"],
        open=statuses["open"],
        outer_degrees=",".join(map(str, sorted({kinds[k] for k in opened}))) or "..",
        unique_model=next(iter(opened)) if len(opened) == 1 else "..",
        **counts,
    )


def trios():
    for middle, adj in sorted(net.layer.adj.items()):
        for a, c in combinations(sorted(adj), 2):
            if pair(a, c) not in net.ev.holds:
                yield a, middle, c


def check_sample(rows):
    from genetic_network.lineages import report

    for r in rows[::100] + [
        r
        for r in rows
        if r["via"] == "I20695.AG" and {r["a"], r["c"]} == {"I20691.AG", "I20694.AG"}
    ]:
        ids = (r["a"], r["via"], r["c"])
        bundle = report(
            net.p,
            net.mapping,
            sources=net.sources,
            records=net.records,
            trio=ids,
            projection=net.projection,
        )
        check(bundle["summary"][0][0]["open_models"] == r["open"], "Full report comparison")
        possible = {row["model"] for row in bundle["models"][0] if row["status"] == "open"}
        check(
            len(
                {
                    t["model"]
                    for t in bundle["transmissions"][0]
                    if t["model"] in possible
                    and t["transmission"] == "required"
                    and t["evidence"] in {"compatible", "label_only"}
                }
            )
            == r["tree_required"],
            ids,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    check(1 <= args.workers <= 16, "Worker limit")
    args.out.mkdir(parents=True, exist_ok=False)
    t = monotonic()
    open_data(args.root)
    with get_context("spawn").Pool(
        args.workers, initializer=open_data, initargs=(args.root,)
    ) as pool:
        results = dict(pool.map(direct, sorted(net.p.people), chunksize=4))
        collect(args.root, args.out, results)
        print("Direct elapsed", round(monotonic() - t, 1), flush=True)
        rows = pool.map(trio, list(trios()), chunksize=4)
        check_sample(rows)
        save(args.out, "trios", rows)
        print(
            "Tested",
            len(rows),
            "ordered intermediary configurations. Total seconds",
            round(monotonic() - t, 1),
        )
