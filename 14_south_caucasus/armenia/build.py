"""Build the nested 121-person panel, then check reach and two-step nominations."""

import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys

from armenia import OUT, ROOT, SEVAN, TOOL, digest, pair, read, require, write
from results import UNRESOLVED


def jsonrows(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]


def dependencies(src, builder=None):
    for r in read(src / "dependencies.tsv"):
        base = ROOT if r["source"] == "study" else builder
        if base is not None:
            require(digest(base / r["path"]) == r["sha256"], r["path"])
    for r in read(src / "replay.tsv"):
        require(digest(src / "measurements" / r["table"]) == r["sha256"], r["table"])


def encode(rows):
    return "".join(
        json.dumps(r, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))
        + "\n"
        for r in rows
    ).encode("utf-8")


def panel_records(src, people):
    original, *base = jsonrows(SEVAN / "panel.jsonl")
    yield dict(
        original,
        name="Armenia, Lake Sevan and neighboring sites",
        toolkit=TOOL,
        baseline=digest(SEVAN / "panel.jsonl"),
        inputs=digest(src / "inputs.tsv"),
        measurements=digest(src / "replay.tsv"),
        protocol="study14-armenia-recorded-v1",
    )
    yield from (r for r in base if r["kind"] == "person")
    for k, p in people.items():
        if p["group"] != "outside":
            continue
        flags = [p["assessment"]]
        if p["warnings"] not in ("", ".."):
            flags.append("archive warning")
        if k in UNRESOLVED:
            flags.append("two skeletal codes under review")
        yield dict(
            kind="person",
            id=p["genetic_id"],
            master_id=k,
            assay=p["genetic_id"],
            date=p["date"],
            mean_ce=p["mean_ce"],
            site=p["locality"],
            archive_assessment=p["assessment"],
            review=", ".join(flags),
            root=True,
            reserved=False,
        )
    yield from (r for r in base if r["kind"] == "link")
    m = src / "measurements"
    offset = {int(r["chrom"]): Decimal(r["offset_cm"]) for r in read(m / "map.tsv")}
    add = {pair(r) for r in read(src / "review.tsv") if r["fit"] == "main" and r["action"] == "add"}
    for r in read(m / "segments.tsv"):
        a, b = pair(r)
        if (a, b) not in add or r["mode"] != "all":
            continue
        c = int(r["chrom"])
        x, y = (Decimal(r[f]) + offset[c] for f in ("start_cm", "end_cm"))
        if y - x >= 8:
            yield dict(
                kind="link",
                a=people[a]["genetic_id"],
                b=people[b]["genetic_id"],
                span=[c, int(r["first_bp"]), int(r["last_bp"]), str(x), str(y)],
                ref=f"measurements/segments.tsv/{a}/{b}/all/{r['segment']}",
            )


def supplementary(src, people, release):
    old = jsonrows(SEVAN / "evidence.jsonl")
    yield from (dict(r, release=release) for r in old if r["kind"] == "birth")
    for p in people.values():
        if p["group"] == "outside":
            yield dict(
                kind="birth",
                release=release,
                person=p["genetic_id"],
                early=int(p["early"]) - 100,
                late=int(p["late"]),
                sex=p["sex"],
                source="AADR v66.p1 " + p["basis"] + " burial range, age 0 to 100",
            )
    yield from (dict(r, release=release) for r in old if r["kind"] == "arm")
    cases = {pair(r): r for r in read(src / "review.tsv") if r["fit"] == "main"}
    for rec in read(src / "relationships.tsv"):
        if rec["group"] not in ("outside", "between"):
            continue
        a, b = pair(rec)
        case = cases[a, b]
        source = "AADR v66.p1 " + rec["recorded"]
        parent = "unknown"
        if case["action"] == "add":
            source += " and Southern Arc Data S1 family rows " + rec["family_rows"]
            if rec["parent"] != "unknown":
                parent = people[rec["parent"]]["genetic_id"]
            label = "parent_child" if parent != "unknown" else "recorded"
        else:
            label = "hold"
            source += f", pending {case['action'].replace('_', ' ')}. Archive and source gaps in years {case['gap']} and {case['source_gap']}"
        yield dict(
            kind="arm",
            release=release,
            a=people[a]["genetic_id"],
            b=people[b]["genetic_id"],
            parent=parent,
            evidence=label,
            markers=int(case["overlap"]),
            detection=None,
            copy="unknown",
            source=source,
        )


def export(src, out):
    people = {r["master_id"]: r for r in read(src / "people.tsv")}
    data = list(panel_records(src, people))
    release = hashlib.sha256(encode(data)).hexdigest()
    evidence = list(supplementary(src, people, release))
    # Original references name this file. Keep its exact bytes and its separate map.
    for file, contents in [
        ("segments.tsv", (SEVAN / "segments.tsv").read_bytes()),
        ("panel.jsonl", encode(data)),
        ("evidence.jsonl", encode(evidence)),
    ]:
        with (out / file).open("xb") as stream:
            stream.write(contents)
    labels = {r["master_id"]: int(r["root"]) for r in data if r["kind"] == "person"}
    write(
        out,
        "membership",
        [
            dict(
                master_id=k,
                genetic_id=p["genetic_id"],
                site=p["site"],
                sample=p["group"],
                panel=int(k in labels),
                root=labels.get(k, ".."),
            )
            for k, p in people.items()
        ],
    )
    return data, evidence


def search(out, data, evidence, builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network import model
    from genetic_network.engine import routes
    from genetic_network.pedigrees.search import Layer, FIELDS
    from network import components

    require(Path(model.__file__).resolve().is_relative_to(builder.resolve()), "Toolkit path")
    panel = model.Panel(data)
    require(panel.digest == digest(out / "panel.jsonl"), "Release hash")
    ids = {p["id"]: p["master_id"] for p in data if p["kind"] == "person"}
    edges = [(link.a, link.b) for link in panel.links]
    groups = components(ids, edges)
    nominations = []
    metrics = []
    for name, info in [("measured", []), ("recorded", evidence)]:
        layer = Layer(panel, info)
        candidates = list(layer.rank(via="*"))
        nominations.extend(dict(view=name, **r) for r in candidates)
        pairs = {tuple(sorted((x, y))) for x, adj in layer.adj.items() for y in adj}
        require(pairs == {tuple(sorted(x)) for x in edges}, "Evidence created a new route")
        sets = {tuple(sorted(g)) for g in groups.values()}
        metrics.append(
            dict(
                view=name,
                profiles=len(ids),
                roots=len(panel.roots),
                intervals=len(edges),
                pairs=len(pairs),
                linked_people=sum(len(g) for g in sets if len(g) > 1),
                multi_person_groups=sum(len(g) > 1 for g in sets),
                largest_group=max(map(len, sets)),
                suggestions=len(candidates),
            )
        )
    write(out, "network", metrics)
    write(out, "suggestions", nominations, ["view", *FIELDS])
    reach = []
    for who, k in sorted(ids.items()):
        found = {r.last for r in routes(panel, {}, root=who)} - {who}
        require(found <= groups[who], "Route crossed components")
        reach.append(
            dict(
                master_id=k,
                root=int(who in panel.roots),
                component=min(ids[x] for x in groups[who]),
                size=len(groups[who]),
                reached=len(found),
                destinations=",".join(sorted(ids[x] for x in found)) or "..",
            )
        )
    write(out, "reach", reach)
    print(metrics[-1])


def build(src, out, builder):
    dependencies(src, builder)
    out.mkdir(exist_ok=True, parents=True)
    data, ev = export(src, out)
    if builder is not None:
        search(out, data, ev, builder)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder", type=Path, required=True)
    cli.add_argument("--src", type=Path, default=OUT)
    cli.add_argument("--out", type=Path, default=OUT)
    build(**vars(cli.parse_args()))
