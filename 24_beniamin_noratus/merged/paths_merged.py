"""Build a temporary historical union, audit routes and compare archive lineages."""

import argparse
from itertools import product
from pathlib import Path
import sys

from cohort_merged import (
    BASE,
    CASE,
    GRAPH,
    PRIMARY,
    REGION,
    TREES,
    TRIOS,
    digest,
    read,
    records,
    registry,
    require,
    write,
    pins,
    ANNO,
)


def key(row):
    return (row["person"],) if row["kind"] == "birth" else tuple(sorted((row["a"], row["b"])))


def union(release):
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer

    primary, local = registry(release)
    original = records(release / "merged.jsonl")
    extra = records(BASE / "panel.jsonl")
    shared = local.keys() & primary.keys()

    def link_id(row):
        return key(row), tuple(row["span"])

    links = [r for r in original if r["kind"] == "link"]
    sevan = {link_id(r) for r in links if r["network"] == "lake_sevan"}
    additional = [r for r in extra if r["kind"] == "link"]
    require(
        sevan == {link_id(r) for r in additional if set(key(r)) <= shared}
        and len(sevan) == 146
        and len({a for a, _ in sevan}) == 7,
        "Shared intervals",
    )
    head = dict(
        kind="panel",
        schema=1,
        name="Study 24 historical comparisons",
        build="GRCh37",
        min_cm=4,
        primary=GRAPH,
        armenia=REGION,
    )
    people = dict(primary)
    for k, r in local.items():
        if k not in people:
            people[k] = dict(r, networks=["armenia"], root_in=["armenia"] if r["root"] else [])
    new = [
        dict(r, ref="armenia/" + r["ref"], network="armenia")
        for r in additional
        if link_id(r) not in sevan
    ]
    panel = Panel([head, *people.values(), *links, *new])
    require(
        len(panel.people) == 832
        and not panel.reserved
        and not panel.modern
        and len(panel.links) == 2781
        and len(Layer(panel).links) == 212,
        "Historical union",
    )
    records_by_key = {}
    for path, sha in [
        (release / "context/merged/pedigrees.jsonl", GRAPH),
        (BASE / "evidence.jsonl", REGION),
    ]:
        for row in records(path):
            require(row["release"] == sha, "Pedigree source")
            k = key(row)
            if k in records_by_key:
                old = records_by_key[k]
                require(
                    all(row[f] == old[f] for f in row if f not in ("release", "source")),
                    "Evidence mismatch " + str(k),
                )
            else:
                records_by_key[k] = dict(row, release=panel.digest)
    evidence = list(records_by_key.values())
    layer = Layer(panel, evidence)
    held = {k for k in layer.evidence if layer.held(k)}
    require(
        held == {("I18467.AG", "R11536.SG"), ("I18470.AG", "R11675.SG"), ("IRN23.TW", "IRN25.TW")}
        and held.isdisjoint(layer.links),
        "Identity and calendar holds",
    )
    return panel, evidence


def explore(adjacency, person):
    found = {person}
    pending = [person]
    while pending:
        for item in sorted(adjacency[pending.pop()] - found):
            found.add(item)
            pending.append(item)
    return found


def graph(panel, evidence, people, out):
    from genetic_network.pedigrees.search import Layer

    ids = {k: r["genetic_id"] for k, r in people.items()}
    outside = {ids[k] for k, p in people.items() if p["group"] != "armenia"}
    queries, nodes = [], []
    for kind in ("measured", "family"):
        use = evidence if kind == "family" else [r for r in evidence if r.get("evidence") == "hold"]
        original = Layer(panel, use)
        for k in sorted(CASE):
            start = ids[k]
            connected = explore(original.adj, start)
            nodes.append(
                dict(
                    graph=kind,
                    person=k,
                    neighbors=",".join(sorted(original.adj[start])) or "..",
                    component=len(connected),
                    outside=len(connected & outside),
                )
            )
        for name in TRIOS:
            a, b, c = [ids[k] for k in TRIOS[name]]
            # These two adjacencies are absent on both graphs. Omit only the
            # queried hold from the query filter so the endpoints can be named.
            query = tuple(sorted((a, c)))
            layer = Layer(panel, [r for r in use if key(r) != query], hide=[query])
            require(
                c not in layer.adj[a] and (c in original.adj[a]) == (name == "uncle"), "Hidden pair"
            )
            ranked = list(layer.rank(between=(a, c)))
            common = layer.adj[a] & layer.adj[c]
            require(
                len(ranked)
                == sum(
                    not any(layer.held(tuple(sorted((x, y)))) for y in (a, c))
                    for x in layer.people - {a, c}
                )
                and common == {r["b"] for r in ranked if r["known"] == 2},
                "Candidate coverage",
            )
            reach = explore(layer.adj, a)
            queries.append(
                dict(
                    graph=kind,
                    trio=name,
                    a=a,
                    via=b,
                    c=c,
                    people=len(panel.people),
                    candidates=len(ranked),
                    two_measured=sum(r["measured"] == 2 for r in ranked),
                    both_sides=len(common),
                    one_side=sum(r["known"] == 1 for r in ranked),
                    intermediaries=",".join(sorted(common)) or "..",
                    outside=len(common & outside),
                    connected=int(c in reach),
                    reach_a=len(reach),
                    reach_c=len(explore(layer.adj, c)),
                    digest=panel.digest,
                )
            )
    write(out, "routes", queries)
    write(out, "reach", nodes)


def beniamin(people):
    # Same policy as the registry's regional_lineages.observations. Manual Y
    # annotations are checked in the archive roster extraction.
    source = next(r for r in pins() if r["input_id"] == ANNO)
    for k in sorted(TRIOS[n][2] for n in PRIMARY):
        p = people[k]
        require(
            p["quality"] == "Pass" and p["warning"] == ".." and p["sex"] == "M",
            "Review additional observations",
        )
        for system in ("mt", "Y"):
            branch = p[system.lower()]
            if branch == "..":
                branch = None
            yield dict(
                kind="observation",
                person=p["genetic_id"],
                system=system,
                assay=p["assay"],
                source=source["public_source_accession"] + " " + ANNO,
                source_sha256=source["sha256"],
                id=p["genetic_id"] + "/" + system,
                method="archive",
                branch=branch,
                resolution="automatic terminal notation"
                if system == "Y"
                else "archive mtDNA label",
                tree="YFull" if system == "Y" else None,
                version="12.03" if system == "Y" else None,
                support="reported" if branch else "uncertain",
                flags=[],
            )


def observations(panel, people, release):
    from genetic_network.model import Panel
    from genetic_network.lineages.evidence import Evidence, digest as observation_digest
    from genetic_network.lineages.projection import project, projection_header

    mapping = records(release / "context/merged/lineages.jsonl")
    sources = {
        n: (Panel.read(release / (n + ".jsonl")), records(release / f"context/{n}/lineages.jsonl"))
        for n in [r["network"] for r in mapping[1:]]
    }
    previous = Panel.read(release / "merged.jsonl")
    ev = Evidence(previous, mapping, sources)
    require(previous.digest == GRAPH and len(ev.observations) == 1158, "Source observations")
    require(
        digest(TREES) == "46444df248d05b4492c80dcf46a9c8b5bf25cac8f83f1986bb33808cb5e7b377",
        "Reference tree",
    )
    ref = records(TREES)
    require(
        observation_digest(ev.observations) == ref[0]["observations_sha256"],
        "Original observations changed",
    )
    project(previous, ev, [projection_header(previous, ev), *ref[1:]])
    regional = Panel.read(BASE / "panel.jsonl")
    extra = list(beniamin(people))
    sources["armenia"] = (regional, [dict(kind="lineages", schema=1, release=REGION), *extra])
    extended = [
        dict(mapping[0], release=panel.digest),
        *(dict(r, target_release=panel.digest) for r in mapping[1:]),
        dict(
            kind="mapping",
            network="armenia",
            source_release=regional.digest,
            target_release=panel.digest,
            people={r["person"]: r["person"] for r in extra},
            source="Armenia panel",
            source_sha256=REGION,
        ),
    ]
    union = Evidence(panel, extended, sources)
    require(
        len(union.observations) == 1162
        and len(ev.projected) == 854
        and all(union.observations[k] == v for k, v in ev.observations.items()),
        "Source calls",
    )
    projection = [projection_header(panel, union)]
    for t in ref[1:]:
        if t["kind"] == "tree":
            projection.append(t)
            continue
        reviewed = dict(t["observations"])
        tree = next(q for q in ref if q["kind"] == "tree" and q["system"] == t["system"])
        for k in sorted(union.observations.keys() - ev.observations.keys()):
            row = union.observations[k]
            if (
                row["system"] == t["system"]
                and row["branch"] in tree["parents"]
                and not row["flags"]
            ):
                reviewed[k] = row["branch"]
        projection.append(dict(t, observations=reviewed))
    project(panel, union, projection)
    require(all(union.projected[k] == r for k, r in ev.projected.items()), "Preserve projection")
    return union


def lineages(panel, evidence, people, release, out):
    from genetic_network.lineages.search import comparisons
    from genetic_network.lineages.evidence import POSITIVE
    from genetic_network.pedigrees.search import Layer

    ev = observations(panel, people, release)
    layer = Layer(panel, evidence)
    ids = {k: r["genetic_id"] for k, r in people.items()}
    targets = [k for k, r in people.items() if r["group"] != "armenia"]
    pairs = [(ids[a], ids[b]) for a, b in product(sorted(CASE), targets)]
    systems = ("Y", "mt")
    require(
        not any(tuple(sorted(p)) in ev.holds or layer.held(tuple(sorted(p))) for p in pairs),
        "Held comparison",
    )
    reports = {}
    for exact in (True, False):
        results, findings, duplicates = comparisons(
            ev, sorted(set(x for pair in pairs for x in pair)), pairs, systems, exact, layer
        )
        require(not duplicates and len(findings) == 2 * len(pairs), "Lineage comparison grid")
        reports[exact] = {k: v for k, v in findings.items()}

    def data(person, system):
        keys = ev.calls.get((person, system), [])
        if not keys:
            return "..", "absent"
        (k,) = keys
        r = ev.observations[k]
        return r["branch"] or "..", (
            "flagged"
            if r["flags"]
            else "uncalled"
            if not r["branch"]
            else "tree"
            if k in ev.projected
            else "label"
        )

    rows = []
    for a, b in pairs:
        record = dict(case=panel.people[a]["master_id"], other=panel.people[b]["master_id"])
        for s in systems:
            label, left = data(a, s)
            other, right = data(b, s)
            exact = reports[True][a, b, s] in ("compatible", "label_only")
            state = reports[False][a, b, s]
            matched = state in ("compatible", "label_only")
            obs = next(iter(ev.calls.get((a, s), [])), None)
            second = next(iter(ev.calls.get((b, s), [])), None)
            record[s + "_case"] = label
            record[s + "_other"] = other
            record[s + "_policy"] = left + "," + right
            record[s + "_status"] = state
            record[s + "_match"] = "exact" if exact else ("nested" if matched else "..")
            if matched:
                from genetic_network.lineages.search import comparison

                row = comparison(ev, obs, second, False)
                require(row["state"] in POSITIVE and row["shared"], "Branch correspondence")
                record[s + "_branch"] = row["shared"]
            else:
                require(not exact, "Exact match lost")
                record[s + "_branch"] = ".."
        rows.append(record)
    write(out, "lineages", rows)


def run(release, builder, src, out):
    from families import file_pins
    from cases import PRIOR

    require(list(file_pins(builder)) == read(PRIOR / "kinship_code.tsv"), "Toolkit hashes")
    sys.path.insert(0, str(builder.resolve()))
    out.mkdir(parents=True, exist_ok=False)
    people = {r["master_id"]: r for r in read(src / "people.tsv")}
    panel, evidence = union(release)
    graph(panel, evidence, people, out)
    lineages(panel, evidence, people, release, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("builder", "release", "src", "out"):
        cli.add_argument("--" + k, type=Path, required=True)
    run(**vars(cli.parse_args()))
