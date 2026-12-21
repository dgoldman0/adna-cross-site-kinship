"""Compare reported lineages with the five primary historical networks in Discovery."""
import argparse
from collections import Counter
from pathlib import Path
from publication import BOOKS, NA, medieval_source, prior, read_sources, require, table, write
from prepare import parents, path

WINDOWS = {"dynasties": [(618, 907), (960, 1279)], "envelope": [(618, 1279)],
           "wider": [(500, 1400)], "northern_song": [(960, 1127)]}


def evidence(release, folder, queries, out):
    from genetic_network.model import Panel
    from genetic_network.lineages import read
    from genetic_network.lineages.evidence import Evidence, Tree, digest, validate_observation
    from genetic_network.lineages.projection import project, projection_header

    panel = Panel.read(release / "merged.jsonl")
    mapping = read(release / "context/merged/lineages.jsonl")
    sources = {n: (Panel.read(release / f"{n}.jsonl"), read(release / f"context/{n}/lineages.jsonl"))
               for n in prior.NETWORKS}
    ev = Evidence(panel, mapping, sources)
    ref = read(prior.TREES)
    require(len(ev.calls) == len(ev.observations) == 1158 and not panel.reserved and
            ev.holds == {("IRN23.TW", "IRN25.TW")} and sum(map(len, ev.origins.values())) == 1165
            and digest(ev.observations) == ref[0]["observations_sha256"], "Merged observations")
    project(panel, ev, [projection_header(panel, ev), *ref[1:]])
    # The published calls have no recorded YFull version. Preserve each source
    # observation. Compare a separate reference view without rewriting that version.
    calls, view, trees, routes = {}, {}, {}, []
    for system, parent in parents(folder):
        row, = [r for r in ref if r["kind"] == "tree" and r["system"] == system]
        nodes = dict(row["parents"])
        require(all(parent[n] == p for n, p in nodes.items()), "Reference paths")
        for k, q in queries.items():
            branch = q[system]
            if branch == NA:
                continue
            require(system != "Y" or (k, branch) == ("CC_35", "R1b"), "PF6250 placement")
            obs = dict(kind="observation", person=k, id=k + "/" + system, system=system,
                       assay=q["assay"], source=prior.PAPER + " Table S2", source_sha256=BOOKS[3],
                       method="archive", tree=None, version=None, branch=branch,
                       resolution="published label", support="reported", flags=[])
            validate_observation(obs)
            calls[k, system] = obs
            view[k, system] = dict(obs, tree=row["tree"], version=row["version"])
            for n in path(parent, branch):
                nodes[n] = parent[n]
        tree = Tree(dict(row, parents=nodes))
        trees[tree.key] = tree
        labels = {r["branch"] for r in [*view.values(), *ev.projected.values()]
                  if r["system"] == system}
        for b in sorted(labels):
            require(tree.path(b) == list(path(parent, b)), b)
            routes.append(dict(system=system, branch=b, path=">".join(tree.path(b))))
    require(trees.keys() == ev.projection_trees.keys(), "Reference versions")
    write(out / "paths.tsv", routes)
    return ev, calls, view, trees


def controls(ev, out):
    from genetic_network.lineages.search import comparison
    from genetic_network.lineages.evidence import POSITIVE, compare

    checks = []
    for a, b, system, expected in [
            ("I21108", "I20702", "mt", "same_branch"), ("I24581", "I24531", "mt", "descendant"),
            ("I20694", "I20695", "Y", "descendant"), ("I20695", "I20691", "Y", "ancestor")]:
        (x,), (y,) = ev.calls[a + ".AG", system], ev.calls[b + ".AG", system]
        raw = comparison(ev, x, y, True)
        tree = comparison(ev, x, y, False)
        require(tree["state"] == expected and
                (raw["state"] == "same_label") == (expected == "same_branch"), a)
        checks.append(dict(a=a, b=b, system=system, exact=raw["state"], tree=expected,
                           shared=tree["shared"]))
    original = ev.projected[x]
    require(compare(original, dict(original, flags=["test"]), ev.projection_trees)[0]
            == "unresolved", "Flag control")
    left, right = (dict(original, branch=b) for b in ["J-Y45546", "J-BY81244"])
    state, shared = compare(left, right, ev.projection_trees)
    require(state not in POSITIVE and shared, "Distinct descendants")
    write(out / "controls.tsv", checks)


def calendar(roster, out):
    people = {}
    for k, p in sorted(roster.items()):
        lo, hi = int(p["early"]), int(p["late"])
        record = dict(person=k, master_id=p["master_id"], panels=p["networks"],
                      country=p["country"], site=p["locality"], sex=p["sex"],
                      date=p["date"], basis=p["basis"])
        for band, intervals in WINDOWS.items():
            record[band] = (NA if k in prior.HELD else
                            int(any(hi >= a and lo <= b for a, b in intervals)))
        people[k] = record
    write(out / "people.tsv", people.values())
    return people


def search(people, ev, calls, view, trees, out):
    from genetic_network.lineages.evidence import compare, POSITIVE

    coverage = {(r["person"], r["system"]): r for r in table(prior.COV)}
    require(coverage.keys() == ev.calls.keys(), "Coverage")
    pairs = []
    for (a, system), raw in sorted(calls.items()):
        for b, p in people.items():
            if (b, system) not in coverage:
                require(system == "Y" and p["sex"] != "M", "Missing Y record " + b)
                continue
            require(tuple(sorted((a, b))) not in ev.holds, "Hold")
            (key,) = ev.calls[b, system]
            c = coverage[b, system]
            target = ev.observations[key]
            require(key == c["key"] and c["label"] == (target["branch"] or NA)
                    and (key in ev.projected) == (c["state"] == "mapped"), b)
            literal, _ = compare(raw, target, ev.trees, labels_only=True)
            left, right = ((view[a, system], ev.projected[key])
                           if key in ev.projected else (raw, target))
            state, shared = compare(left, right, trees)
            back = compare(right, left, trees)
            require(back == ({"ancestor": "descendant", "descendant": "ancestor"}.get(state, state),
                             shared), "Direction " + b)
            pairs.append(dict(query=a, system=system, person=b, reported=raw["branch"],
                              target=c["label"], eligibility=c["state"], literal=literal,
                              tree=state, shared=shared or NA, compatible=int(state in POSITIVE)))
    write(out / "comparisons.tsv", pairs)
    hits = [dict(**r, **{k: v for k, v in people[r["person"]].items() if k != "person"})
            for r in pairs if r["compatible"]]
    write(out / "compatible.tsv", hits)
    summary = []
    for a, system in sorted(calls):
        for label, test in [
                ("all", lambda p: True), ("Iran", lambda p: p["country"] == "Iran"),
                ("Hasanlu", lambda p: p["site"].startswith("Hasanlu ")),
                ("Ganj_Dareh_BCE", lambda p: p["site"].startswith("Ganj Dareh ") and "BCE" in p["date"]),
                ("Ganj_Dareh_CE", lambda p: p["site"].startswith("Ganj Dareh ") and "BCE" not in p["date"]),
                ("Iran_dynasties", lambda p: p["country"] == "Iran" and p["dynasties"] == 1),
                *((w, lambda p, w=w: p[w] == 1) for w in WINDOWS)]:
            ids = {b for b, p in people.items() if test(p)}
            group = [r for r in pairs if r["query"] == a and r["system"] == system
                     and r["person"] in ids]
            cnt = Counter(r["eligibility"] for r in group)
            summary.append(dict(query=a, system=system, scope=label, people=len(ids),
                                observations=len(group), missing=cnt["missing"], flagged=cnt["flagged"],
                                literal_only=cnt["unmapped"] + cnt["other_source"], mapped=cnt["mapped"],
                                exact=sum(r["literal"] == "same_label" for r in group),
                                compatible=sum(r["compatible"] for r in group)))
    write(out / "summary.tsv", summary)
    print(len(pairs), "comparisons,", len(hits), "compatible with",
          len({r["person"] for r in hits}), "distinct people")
    return hits


def follow_up(folder, inputs, roster, view, trees, hits, out):
    from genetic_network.lineages.evidence import compare, validate_observation

    source_row, source, digest = medieval_source(folder, inputs, roster)
    obs = dict(kind="observation", person=source_row["person"], id="IRN85/mt", system="mt",
               assay="mt capture and combined", source=source, source_sha256=digest, method="archive",
               tree=None, version=None, branch=source_row["mt"], resolution="published label",
               support="reported", flags=[])
    validate_observation(obs)
    rows = []
    for (a, system), q in sorted(view.items()):
        if system != "mt":
            continue
        target = dict(obs, tree=q["tree"], version=q["version"])
        state, shared = compare(q, target, trees)
        require(shared and compare(target, q, trees) == (state, shared), "Separate maternal paths")
        rows.append(dict(**source_row, query=a, reported=q["branch"], tree=state, shared=shared))
    write(out / "kalmakareh.tsv", rows)

    # These paths belong to the reference people alone.
    tree, = [t for key, t in trees.items() if key[0] == "Y"]
    men = {r["person"]: r for r in hits if r["system"] == "Y" and r["tree"] == "ancestor"}
    paths = {k: tree.path(r["target"]) for k, r in men.items()}
    site = {k for k, r in men.items() if r["site"].startswith("Hasanlu ")}
    nodes = {n for k in site for n in paths[k][:paths[k].index("R1b")+1]}
    rows = []
    for n in sorted(nodes, key=lambda n: (len(tree.path(n)), n)):
        group = {k for k, route in paths.items() if n in route}
        rows.append(dict(branch=n, parent=tree.parents[n], men=len(group), hasanlu=len(group & site),
                         iran=sum(men[k]["country"] == "Iran" for k in group),
                         dynasties=sum(men[k]["dynasties"] == 1 for k in group),
                         people=",".join(sorted(group))))
    write(out / "hasanlu.tsv", rows)


def run(folder, release, tool, out):
    inputs = []
    roster = prior.setup(release, tool, inputs)
    out.mkdir(parents=True, exist_ok=False)
    selected = read_sources(folder, inputs, roster, out)
    ev, calls, view, trees = evidence(release, folder, selected, out)
    controls(ev, out)
    hits = search(calendar(roster, out), ev, calls, view, trees, out)
    follow_up(folder, inputs, roster, view, trees, hits, out)
    write(out / "inputs.tsv", inputs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("folder", "release", "tool", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    run(**vars(parser.parse_args()))
