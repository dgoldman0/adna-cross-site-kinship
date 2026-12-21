"""Export the additive historical panel and check direct uniparental comparisons."""

import argparse
from pathlib import Path
import sys

from iron import ADD, BASE, OLD, TREES, comparisons, digest, read, records, require, write
from paths_merged import union
from families import OUT as PRIOR, file_pins

CODE = {
    "regional_lineages.py": "dfd357bc0ef4cd1664b75581f6722ae92df1b52b0082be2163187166869448c0",
    "schema_v1.py": "0680c270b959ffd3d4cb77ac1096dd1285f406315de160e00c09784136123f96",
}


def emit(path, rows):
    from genetic_network.model import encode

    with path.open("x", encoding="utf-8") as f:
        f.writelines(encode(r) + "\n" for r in rows)


def new_calls(people, keys):
    from regional_lineages import observations

    for k in sorted(keys):
        r = people[k]
        yield from observations(
            r["genetic_id"], r | dict(assessment=r["quality"], warnings=r["warning"])
        )


def birth(p, sha):
    return dict(
        kind="birth",
        release=sha,
        person=p["genetic_id"],
        early=int(p["early"]) - 100,
        late=int(p["late"]),
        sex=p["sex"],
        source="AADR v66.p1 burial range, age 0 to 100",
    )


def new_panel(people, release, out):
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.engine import routes

    old = OLD / "panel.jsonl"
    require(digest(old) == digest(release / "mediterranean.jsonl"), "Source panel has changed")
    before = Panel.read(old)
    header, *prior = records(old)
    header.update(
        name="Eastern Mediterranean through the Iron Age extension",
        original=before.digest,
        inputs=digest(out / "additions.tsv"),
        protocol="iron-age-levant-900-v1",
        toolkit="9918977b19a82bdccd97ec60a1e3246dcb81660a",
    )
    additions = []
    for k in sorted(ADD):
        p = people[k]
        additions.append(
            dict(
                kind="person",
                id=p["genetic_id"],
                master_id=k,
                assay=p["assay"],
                date=p["date"],
                mean_ce=p["mean_ce"],
                site=p["locality"],
                review=p["quality"] + (" with warning" if p["warning"] != ".." else ""),
                root=False,
                reserved=False,
            )
        )
    panel = Panel([header, *prior, *additions])
    evidence = [dict(r, release=panel.digest) for r in records(OLD / "evidence.jsonl")]
    evidence.extend(birth(people[k], panel.digest) for k in sorted(ADD))
    old_calls = records(release / "context/mediterranean/lineages.jsonl")
    require(old_calls[0]["release"] == before.digest and len(before.people) == 80, "Source calls")
    calls = [dict(old_calls[0], release=panel.digest), *old_calls[1:], *new_calls(people, ADD)]
    Evidence(panel, calls)
    layer = Layer(panel, evidence)
    require(
        len(layer.links) == 5
        and len(panel.links) == len(before.links) == 21
        and len(panel.people) == 85
        and panel.roots == before.roots
        and not panel.reserved
        and not panel.modern,
        "Preserved endpoints",
    )
    emit(out / "mediterranean.jsonl", [header, *prior, *additions])
    emit(out / "evidence.jsonl", evidence)
    emit(out / "lineages.jsonl", calls)
    require(digest(out / "mediterranean.jsonl") == panel.digest, "Network serialization")
    rows = []
    for label, source in (("earlier", before), ("extended", panel)):
        for root in sorted(source.roots):
            found = {r.last for r in routes(source, {}, root=root)} - {root}
            rows.append(
                dict(
                    panel=label,
                    release=source.digest,
                    people=len(source.people),
                    intervals=len(source.links),
                    root=root,
                    reached=len(found),
                    destinations=",".join(sorted(found)) or "..",
                )
            )
    write(out, "reach", rows)
    return panel, additions


def direct(people, release, panel, added, out):
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer
    from genetic_network.lineages.evidence import Evidence, digest as observation_digest
    from genetic_network.lineages.search import comparisons as search
    from genetic_network.lineages.projection import project, projection_header

    # The union here is an identity and observation register. Retain family holds,
    # but no raw links are needed to compare two direct lineage observations.
    base, pedigrees = union(release)
    head = dict(
        kind="panel",
        name="Targeted Iron Age lineage comparisons",
        schema=1,
        build="GRCh37",
        min_cm=4,
    )
    target = Panel(
        [head, *base.people.values(), *[dict(p, networks=["iron"], root_in=[]) for p in added]]
    )
    require({r["master_id"] for r in target.people.values()} == set(people), "Historical union")
    family = [dict(r, release=target.digest) for r in pedigrees]
    family.extend(birth(people[k], target.digest) for k in sorted(ADD))
    layer = Layer(target, family)
    original = Panel.read(release / "merged.jsonl")
    prior = records(release / "context/merged/lineages.jsonl")
    sources = {
        n: (Panel.read(release / (n + ".jsonl")), records(release / f"context/{n}/lineages.jsonl"))
        for n in (r["network"] for r in prior[1:])
    }
    ev = Evidence(original, prior, sources)
    ref = records(TREES)
    require(
        observation_digest(ev.observations) == ref[0]["observations_sha256"], "Pinned observations"
    )
    project(original, ev, [projection_header(original, ev), *ref[1:]])
    mapping = [
        dict(prior[0], release=target.digest),
        *(dict(r, target_release=target.digest) for r in prior[1:]),
    ]
    extra = {k for k, p in people.items() if p["networks"] == ".."}
    require(len(extra) == 69, "Regional supplement")
    for name, sp, keys in (
        ("armenia", Panel.read(BASE / "panel.jsonl"), extra),
        ("iron", panel, ADD),
    ):
        additions = list(new_calls(people, keys))
        sources[name] = (sp, [dict(kind="lineages", schema=1, release=sp.digest), *additions])
        mapping.append(
            dict(
                kind="mapping",
                network=name,
                source_release=sp.digest,
                target_release=target.digest,
                people={r["person"]: r["person"] for r in additions},
                source=name + " panel",
                source_sha256=sp.digest,
            )
        )
    merged = Evidence(target, mapping, sources)
    projection = [projection_header(target, merged)]
    for r in ref[1:]:
        if r["kind"] == "tree":
            projection.append(r)
            continue
        nodes = next(
            t["parents"] for t in ref if t["kind"] == "tree" and t["system"] == r["system"]
        )
        mapped = dict(r["observations"])
        for k in sorted(merged.observations.keys() - ev.observations.keys()):
            obs = merged.observations[k]
            if obs["system"] == r["system"] and not obs["flags"] and obs["branch"] in nodes:
                mapped[k] = obs["branch"]
        projection.append(dict(r, observations=mapped))
    project(target, merged, projection)
    require(
        all(merged.projected[k] == v for k, v in ev.projected.items()),
        "Review prior tree placement",
    )
    pairs = comparisons(people)
    ids = [tuple(people[k]["genetic_id"] for k in pair) for pair in pairs]
    require(
        not any(
            layer.held(tuple(sorted(pair))) or tuple(sorted(pair)) in merged.holds for pair in ids
        ),
        "Held lineage comparison",
    )
    results = {}
    for labels in (True, False):
        rows, states, dupes = search(merged, list(target.people), ids, ("mt", "Y"), labels, layer)
        require(not dupes and len(states) == 8340, "Lineage census")
        results[labels] = states
    detail = {(r["a"], r["b"], r["system"]): r for r in rows}
    checks = []
    for (a, b), (i, j) in zip(pairs, ids, strict=True):
        result = dict(a=a, b=b)
        for system in ("mt", "Y"):
            k = (i, j, system)
            row = detail.get(k, {})
            exact = results[True][k] in ("compatible", "label_only")
            hit = results[False][k] in ("compatible", "label_only")
            require(not exact or hit, "Lost label")
            for side, identifier in (("a", i), ("b", j)):
                keys = merged.calls.get((identifier, system), [])
                require(len(keys) <= 1, "Repeated observation")
                obs = merged.observations[keys[0]] if keys else {}
                result[system + "_" + side] = obs.get("branch") or ".."
                result[system + "_" + side + "_use"] = (
                    "missing"
                    if not obs.get("branch")
                    else "flagged"
                    if obs["flags"]
                    else "tree"
                    if keys[0] in merged.projected
                    else "label"
                )
            result[system + "_status"] = results[False][k]
            result[system + "_match"] = "exact" if exact else "nested" if hit else ".."
            result[system + "_branch"] = row["shared"] if hit else ".."
        checks.append(result)
    write(out, "branches", checks)


def run(src, registry, builder, out):
    require(list(file_pins(builder)) == read(PRIOR / "kinship_code.tsv"), "Discovery revision")
    require(all(digest(registry / k) == v for k, v in CODE.items()), "Registry conventions")
    sys.path[:0] = [str(builder.resolve()), str(registry.resolve())]
    from iron import RELEASE

    release = registry / "releases" / RELEASE
    people = {p["master_id"]: p for p in read(src / "people.tsv")}
    out.mkdir(exist_ok=False, parents=True)
    write(out, "additions", [people[k] for k in sorted(ADD)])
    panel, added = new_panel(people, release, out)
    direct(people, release, panel, added, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("src", "registry", "builder", "out"):
        parser.add_argument("--" + k, type=Path, required=True)
    run(**vars(parser.parse_args()))
