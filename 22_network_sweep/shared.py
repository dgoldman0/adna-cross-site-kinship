"""Pinned public inputs and common integrity checks."""

import csv
import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
REGISTRY = "db621d653eb82f1f3ef45e6b874148350d1ee1e1"
RELEASE = "1bbdda962a561caa6690ad2a72347314be19a6400f8366e03a7a435585ffa37d"
PANEL = "b267e13b331e809f698f8f0e8a2f47d439214fa5a73c8687575a21006e535cb3"
TOOL = "9918977b19a82bdccd97ec60a1e3246dcb81660a"
STUDY = "9d4da187c0dc27063af6bd76316fdc3636d525d5"
PROJECTION = "46444df248d05b4492c80dcf46a9c8b5bf25cac8f83f1986bb33808cb5e7b377"
PANELS = ("jewish", "lake_sevan", "mediterranean", "middle_east", "pacific")
HOLD = ("IRN23.TW", "IRN25.TW")


def check(test, reason):
    if not test:
        raise ValueError(reason)


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def save(out, name, rows):
    rows = list(rows)
    with (out / (name + ".tsv")).open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pair(a, b):
    return tuple(sorted((a, b)))


def source_set(p, w):
    return set(p.people[w]["networks"])


def disjoint(p, a, b):
    return source_set(p, a).isdisjoint(source_set(p, b))


class Network:
    def __init__(
        self, root, *, release=RELEASE, panel=PANEL, projection=PROJECTION,
        counts=(763, 178, 207, 2657, 1158, 1165, 854), holds=frozenset({HOLD}),
    ):
        people, roots, links, segments, observations, exports, places = counts
        self.root = root
        self.inputs = table(root / "inputs.tsv")
        for row in self.inputs:
            f = root / row["input"]
            check(f.stat().st_size == int(row["bytes"]) and sha(f) == row["sha256"], row["input"])
        folder = root / "release"
        check(
            sha(folder / "checksums.tsv") == release
            and sha(root / "projection.jsonl") == projection,
            "Release",
        )
        for row in table(folder / "checksums.tsv"):
            check(sha(folder / row["file"]) == row["sha256"], row["file"])
        sys.path.insert(0, str(root.resolve()))
        from genetic_network.chronology import calendar
        from genetic_network.lineages import read
        from genetic_network.lineages.evidence import Evidence
        from genetic_network.lineages.projection import project
        from genetic_network.model import Panel
        from genetic_network.pedigrees.search import Layer

        self.p = p = Panel.read(folder / "merged.jsonl")
        self.mapping = read(folder / "context/merged/lineages.jsonl")
        self.sources = {
            name: (
                Panel.read(folder / (name + ".jsonl")),
                read(folder / f"context/{name}/lineages.jsonl"),
            )
            for name in PANELS
        }
        self.records = read(folder / "context/merged/pedigrees.jsonl")
        self.projection = read(root / "projection.jsonl")
        self.ev = ev = Evidence(p, self.mapping, self.sources)
        project(p, ev, self.projection)
        self.layer = layer = Layer(p, self.records)
        self.bare = [r for r in self.records if r["kind"] == "birth" or r.get("evidence") == "hold"]
        self.times, self.audit = calendar(p.people, layer.births, (), p.digest)
        check(
            p.digest == panel
            and not p.candidates
            and not p.reserved
            and p.minimum == 4
            and len(p.people) == len({r["master_id"] for r in p.people.values()}) == people
            and (len(p.roots), len(p.modern), len(p.entries), len(layer.links), len(p.links))
            == (roots, 1916, 1566, links, segments),
            "Panel snapshot",
        )
        shared = {r["id"]: r for r in table(folder / "identities.tsv")}
        check(
            {w for w in p.people if len(source_set(p, w)) > 1} == set(shared) and len(shared) == 5,
            "IDs",
        )
        for w, r in p.people.items():
            check(source_set(p, w) == {n for n in PANELS if w in self.sources[n][0].people}, w)
            if w in shared:
                check(
                    shared[w]["master_id"] == r["master_id"]
                    and shared[w]["skeletal_code"]
                    and set(shared[w]["networks"].split(",")) == source_set(p, w),
                    w,
                )
        check(
            len(ev.calls) == len(ev.observations) == observations
            and all(len(v) == 1 for v in ev.calls.values())
            and sum(map(len, ev.origins.values())) == exports
            and sum(len(v) == 2 for v in ev.origins.values()) == 7
            and len(ev.projected) == places
            and set(w for w, _ in ev.calls) == p.people.keys(),
            "Calls",
        )
        check(
            ev.holds == holds == {k for k in layer.evidence if layer.held(k)}
            and holds.isdisjoint(layer.links)
            and not any(pair(link.a, link.b) in holds for link in p.links),
            "Hold",
        )
        for w in p.people:
            maps = {
                p.link_sources[link]
                for b in layer.adj[w]
                for link in layer.links.get(pair(w, b), ())
            }
            check(len(maps) <= 1 and maps <= source_set(p, w), "Map overlap")
