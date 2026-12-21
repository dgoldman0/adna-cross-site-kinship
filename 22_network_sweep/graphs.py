"""Search the merged graph without a writable register or new measurements."""

import argparse
import json
from collections import defaultdict
from decimal import Decimal
from itertools import pairwise
from pathlib import Path

from shared import Network, check, disjoint, save, sha


def historical(net, out):
    from genetic_network.engine import routes
    from genetic_network.workflow import run

    p = net.p
    combined = run(p)
    check(not combined["queue"][0], "Unexpected proposals")
    reached = {r["path"].split(">")[-1] for r in combined["routes"][0]}
    entries = defaultdict(set)
    by_origin = []
    paths = []
    for w in sorted(p.people):
        seen = set()
        for r in routes(p, {}, root=w):
            check(
                all(set(h) - set(r.people) for h in net.ev.holds)
                and all(p.years[x] >= p.years[y] for x, y in pairwise(r.people)),
                "Route",
            )
            if w == r.last:
                continue
            check(r.last not in seen, "Double-counted destination")
            seen.add(r.last)
            if w in p.roots:
                entries[r.last].add(w)
            paths.append(
                dict(
                    start=w,
                    end=r.last,
                    registered=int(w in p.roots),
                    steps=len(r.references),
                    path=">".join(r.people),
                    disjoint=int(disjoint(p, w, r.last)),
                )
            )
        by_origin.append(
            dict(
                person=w,
                registered=int(w in p.roots),
                destinations=len(seen),
                reached_from_roots=int(w in reached),
            )
        )
    check(reached == p.roots | entries.keys(), "Combined expansion")
    save(out, "historical", by_origin)
    save(out, "routes", paths)
    print(
        len(reached),
        "historical people from",
        len(p.roots),
        "origins. Individual routes",
        len(paths),
    )


def modern(net, out):
    from genetic_network.continuity import blocks_from, calibrate
    from genetic_network.engine import routes
    from genetic_network.placement import placements

    p = net.p
    result = placements(p)
    base = placements(net.sources["jewish"][0])

    def comparable(rows):
        return sorted(tuple(str(v) for k, v in row.items() if k != "references") for row in rows)

    for k in ("participants", "intervals"):
        check(comparable(base[k][0]) == comparable(result[k][0]), k)
    summary = result["summary"][0][0]
    groups = defaultdict(list)
    starters = defaultdict(set)
    for e in p.entries:
        starters[e.a].add(e.origin)
        starters[e.b].add(e.origin)
    fresh = set()
    for route in routes(p, {}, all_entries=True):
        if not route.references:
            continue
        e = route.entry
        check(
            route.span.length >= p.minimum
            and route.span.start_bp < route.span.end_bp
            and all(set(h) - set(route.people) for h in net.ev.holds)
            and not disjoint(p, e.origin, route.last)
            and all(ref.startswith("jewish/") for ref in route.references),
            "Placement source",
        )
        groups[e.origin, route.last].append(route)
        for who in (e.a, e.b):
            if route.last not in starters[who]:
                fresh.add((who, route.last))
    entries = sum(len(rs) for rs in groups.values())
    check(entries == summary["intervals"], "Placement totals")
    save(
        out,
        "modern",
        [
            dict(
                origin=a,
                destination=b,
                intervals=len(rs),
                participants=len({w for r in rs for w in (r.entry.a, r.entry.b)}),
                new_destinations=len(
                    {w for r in rs for w in (r.entry.a, r.entry.b) if b not in starters[w]}
                ),
                longest_cm=max(r.span.length for r in rs),
                max_steps=max(len(r.references) for r in rs),
            )
            for (a, b), rs in sorted(groups.items())
        ],
    )
    cal = calibrate(p, blocks_from(net.root / "blocks.tsv"), draws=9999, seed=1348)
    save(out, "calibration", cal["sensitivity"][0])
    check(
        sha(out / "calibration.tsv") == sha(net.root / "main.tsv"), "Changed placement calibration"
    )
    stats = dict(
        **summary,
        new_participant_destinations=len(fresh),
        participants_new=len({p for p, w in fresh}),
        blocks=cal["summary"][0][0]["blocks"],
        movable_entries=cal["summary"][0][0]["movable_entries"],
    )
    save(out, "placements", [stats])
    print(stats)


def graph(net, out, label, records):
    from genetic_network.pedigrees import chains
    from genetic_network.pedigrees.groups import components
    from genetic_network.pedigrees.search import Layer

    p = net.p
    layer = Layer(p, records)
    groups = sorted(components(layer))
    save(
        out,
        label + "_components",
        (dict(person=w, first=group[0], size=len(group)) for group in groups for w in group),
    )
    data = chains.report(p, records=records, maximum=None)
    paths = data["paths"][0]
    candidates = data["candidates"][0]
    spans = defaultdict(list)
    for row in paths:
        route = json.loads(row["path"])
        check(all(set(h) - set(route) for h in net.ev.holds), "Held path")
        spans[row["a"], row["b"]].append(Decimal(row["continuous_cm"]))
    via = list(layer.rank(via="*"))
    check(
        {(r["a"], r["b"], r["c"]) for r in via}
        == {tuple(json.loads(r["path"])) for r in paths if r["intermediaries"] == 1},
        "Intermediary search",
    )
    save(out, label + "_paths", paths)
    candidates = [
        dict(
            **r, any_cm=max(spans[r["a"], r["b"]]), disjoint_panels=int(disjoint(p, r["a"], r["b"]))
        )
        for r in candidates
    ]
    save(out, label + "_pairs", candidates)
    print(
        label,
        len(groups),
        "components,",
        len(candidates),
        "open pairs,",
        len(paths),
        "shortest paths",
    )
    hidden = []
    for a, b in sorted(layer.links):
        held = Layer(p, records, hide=[(a, b)])
        check(
            b not in held.adj[a] and (a, b) not in held.links and (a, b) not in held.evidence,
            "Leak",
        )
        routes = list(chains.shortest(held, None, (a, b)))
        common = [chains.common(held, seq)[0] for seq in routes]
        hidden.append(
            dict(
                a=a,
                b=b,
                intermediaries=len(routes[0]) - 2 if routes else "..",
                shortest_paths=len(routes),
                longest_cm=max((s.length for s in common if s), default=0),
            )
        )
    save(out, label + "_hidden", hidden)
    return candidates


def links(net, out):
    from genetic_network.chronology import inventory
    from genetic_network.reconsider import ranked, signals, strength

    p = net.p
    save(out, "calendar", inventory(net.times, net.audit))
    measured = graph(net, out, "measured", net.bare)
    graph(net, out, "family", net.records)
    # Use the same full contact ranking as reconsider, without creating external method requests.
    contacts = signals(p.links, p.minimum, excluded=p.reserved)
    suggestions = []
    for i, (a, b) in enumerate((k for k in ranked(contacts) if k not in net.ev.holds), 1):
        overlap, longest, n = strength(contacts[a, b])
        suggestions.append(dict(rank=i, a=a, b=b, overlap=overlap, longest_cm=longest, contacts=n))
    check(
        {(r["a"], r["b"], Decimal(r["longest_cm"])) for r in suggestions}
        == {(r["a"], r["b"], r["any_cm"]) for r in measured if r["intermediaries"] == 1},
        "Reconsideration differs from one-intermediary search",
    )
    save(out, "contacts", suggestions)


def run_all(net, out):
    out.mkdir(parents=True, exist_ok=False)
    historical(net, out)
    modern(net, out)
    links(net, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    a = parser.parse_args()
    run_all(Network(a.root), a.out)
