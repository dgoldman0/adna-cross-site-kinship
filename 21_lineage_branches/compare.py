"""Compare exact and projected matches, counting each historical person once."""

import json
from collections import defaultdict
from itertools import combinations

from study import Path, load, parser, require, table, write


def compare(data, projection, out, exhaustive=False):
    from genetic_network.lineages import read, report
    from genetic_network.lineages.projection import project
    from genetic_network.lineages.search import comparison

    panel, mapping, sources, records, ev = data
    trees = read(projection)
    project(panel, ev, trees)
    people = panel.people
    members = {who: set(p["networks"]) for who, p in people.items()}
    measured = {tuple(sorted((s.a, s.b))) for s in panel.links}
    arms = {tuple(sorted((r["a"], r["b"]))): r for r in records if r["kind"] == "arm"}
    sex = {r["person"]: r["sex"] for r in records if r["kind"] == "birth"}
    med, east = sources["mediterranean"][0].people, sources["middle_east"][0].people
    eligible, positive, all_rows, controls = {}, {}, [], []
    by_node = defaultdict(list)
    audit = {(r["person"], r["system"]): r for r in table(projection.parent / "coverage.tsv")}
    require(audit.keys() == ev.calls.keys(), "Coverage")
    for index, keys in ev.calls.items():
        require(
            keys == [audit[index]["key"]]
            and (keys[0] in ev.projected) == (audit[index]["state"] == "mapped"),
            "Mapping",
        )
    for system in ("Y", "mt"):
        calls = {w: keys[0] for (w, s), keys in ev.calls.items() if s == system}
        ok = {
            w
            for w, k in calls.items()
            if ev.observations[k]["branch"]
            and not ev.observations[k]["flags"]
            and ev.observations[k]["support"] == "reported"
            and (system != "Y" or sex.get(w) != "F")
        }
        require(len(ok) == {"Y": 328, "mt": 572}[system], "Eligibility")
        (paths,) = [t for key, t in ev.projection_trees.items() if key[0] == system]
        eligible[system], positive[system] = set(), {}
        for a, b in combinations(sorted(ok), 2):
            pair = a, b
            if pair in ev.holds:
                continue
            eligible[system].add(pair)
            row = comparison(ev, calls[a], calls[b], False)
            x, y = row["branch_a"], row["branch_b"]
            same = x == y
            # Independent direction check on the source path, with literal fallback.
            if calls[a] in ev.projected and calls[b] in ev.projected:
                expected = same or x in paths.path(y) or y in paths.path(x)
            else:
                expected = same
            keep = row["state"] in {"ancestor", "descendant", "same_branch", "same_label"}
            require(expected == keep and (not same or keep), "Direct comparison")
            if not keep:
                continue
            category = "exact" if same else "additional"
            positive[system][pair] = category, row["shared"]
            if not same:
                by_node[system, row["shared"]].append(pair)
            if not same or ((a in med and b in east) or (b in med and a in east)):
                all_rows.append(
                    dict(
                        system=system,
                        comparison=category,
                        a=a,
                        b=b,
                        branch_a=x,
                        branch_b=y,
                        shared=row["shared"],
                        state=row["state"],
                        panel_a=",".join(sorted(members[a])),
                        panel_b=",".join(sorted(members[b])),
                        mean_ce_a=people[a]["mean_ce"],
                        mean_ce_b=people[b]["mean_ce"],
                        disjoint=int(members[a].isdisjoint(members[b])),
                        med_east=int((a in med and b in east) or (b in med and a in east)),
                        measured=int(pair in measured),
                        family=arms.get(pair, {}).get("evidence", "none"),
                    )
                )
        for pair, r in sorted(arms.items()):
            if r["evidence"] != "parent_child" or r["parent"] == "unknown":
                continue
            parent = r["parent"]
            (child,) = set(pair) - {parent}
            if parent not in sex or child not in sex:
                # This arm lacks birth records. Its explicit direction rules out both systems.
                require(
                    (parent, child) == ("MGS110.AG", "MGS115.AG")
                    and "father-daughter" in r["source"],
                    "Unresolved parent or child sex",
                )
                continue
            if not (
                system == "mt"
                and sex[parent] == "F"
                or system == "Y"
                and sex[parent] == sex[child] == "M"
            ):
                continue
            values = [ev.observations[calls[w]] for w in [parent, child]]
            controls.append(
                dict(
                    system=system,
                    parent=parent,
                    child=child,
                    parent_branch=values[0]["branch"] or "..",
                    child_branch=values[1]["branch"] or "..",
                    flagged=int(any(v["flags"] for v in values)),
                    eligible=int(pair in eligible[system]),
                    comparison=positive[system].get(
                        pair, ("unresolved" if pair not in eligible[system] else "no_match",)
                    )[0],
                    measured=int(pair in measured),
                )
            )

    def within(pair, scope):
        a, b = pair
        if scope == "disjoint":
            return members[a].isdisjoint(members[b])
        if scope == "med_east":
            return (a in med and b in east) or (a in east and b in med)
        return True

    results = []
    for scope in ("all", "disjoint", "med_east"):
        exacts, unions, populations = {}, {}, {}
        for system in ("Y", "mt", "either"):
            if system == "either":
                base = populations["Y"] | populations["mt"]
                exact = exacts["Y"] | exacts["mt"]
                union = unions["Y"] | unions["mt"]
            else:
                base = {k for k in eligible[system] if within(k, scope)}
                union = base & positive[system].keys()
                exact = {k for k in union if positive[system][k][0] == "exact"}
            populations[system], exacts[system], unions[system] = base, exact, union

            def n_people(pairs):
                return len({w for pair in pairs for w in pair})

            results.append(
                dict(
                    scope=scope,
                    system=system,
                    eligible_pairs=len(base),
                    exact=len(exact),
                    including_branches=len(union),
                    additional=len(union - exact),
                    people_exact=n_people(exact),
                    people_including_branches=n_people(union),
                    measured_exact=len(measured & exact),
                    measured_additional=len(measured & (union - exact)),
                )
            )
    write(out / "summary.tsv", results)
    write(out / "controls.tsv", controls)
    write(out / "candidates.tsv", all_rows)
    write(
        out / "branches.tsv",
        [
            dict(
                system=s,
                shared=n,
                additional=len(pairs),
                disjoint=sum(within(k, "disjoint") for k in pairs),
                med_east=sum(within(k, "med_east") for k in pairs),
            )
            for (s, n), pairs in sorted(
                by_node.items(), key=lambda kv: (kv[0][0], -len(kv[1]), kv[0][1])
            )
        ],
    )
    # Test the actual user-facing groups with holds, all directed controls and a cross-panel search.
    starts = {"I7003.AG", "I21114.AG", "3DT26.SG", "IRN23.TW", "IRN25.TW"} | {
        r[k] for r in controls for k in ("parent", "child")
    }
    if exhaustive:
        starts = set(people)
    adj = defaultdict(set)
    for s, pairs in positive.items():
        for (a, b), (cat, n) in pairs.items():
            adj[a].add((b, s, n, cat))
            adj[b].add((a, s, n, cat))
    for who in sorted(starts):
        for exact in (False, True):
            res = report(
                panel,
                mapping,
                sources=sources,
                records=records,
                start=who,
                projection=None if exact else trees,
                labels_only=exact,
            )
            found = {
                (w, r["system"], r["shared"])
                for r in res["groups"][0]
                for w in json.loads(r["members"])
            }
            require(
                found == {(w, s, n) for w, s, n, cat in adj[who] if not exact or cat == "exact"},
                who,
            )
            require(
                not res["replicates"][0]
                and all(
                    tuple(sorted((who, r["b"]))) not in ev.holds for r in res["comparisons"][0]
                ),
                "Hold or replicate",
            )
    print("Verified literal and projected reports for", len(starts), "starts.")


if __name__ == "__main__":
    p = parser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--projection", type=Path, required=True)
    p.add_argument("--all", action="store_true")
    args = p.parse_args()
    compare(load(args.registry, args.tool), args.projection, args.out, args.all)
