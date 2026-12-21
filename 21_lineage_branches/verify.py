"""Offline study checks, with optional replay from the pinned repositories and sources."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from compare import compare
from prepare import path, prepare
from reads import state, summary
from sources import build, overlap
from study import OUT, load, require, sha, table


def check_pairs():
    rows = table(OUT / "coverage.tsv")
    keys = {r["key"]: r for r in rows}
    require(len(rows) == len(keys) == 1158 and len({r["person"] for r in rows}) == 763, "Coverage")
    head, *tree_rows = map(json.loads, (OUT / "projection.jsonl").read_text().splitlines())
    manifest = {r["input_id"]: r["sha256"] for r in table(OUT / "inputs.tsv")}
    require(head["release"] == manifest["merged.jsonl"], "Panel digest")
    eligible = {"mapped", "other_source", "unmapped"}
    require(len({r["person"] for r in rows if r["state"] in eligible}) == 606, "Unflagged people")
    controls = table(OUT / "controls.tsv")
    recovered = {(r["parent"], r["child"]) for r in controls if r["comparison"] == "additional"}
    require(
        recovered
        == {("I20694.AG", "I20695.AG"), ("I20695.AG", "I20691.AG"), ("I24581.AG", "I24531.AG")},
        "Transmission controls",
    )
    require(
        Counter(r["comparison"] for r in controls)
        == {"additional": 3, "exact": 3, "unresolved": 8},
        "Directed controls",
    )
    require(
        all(
            r["flagged"] == "1" and r["comparison"] == "unresolved"
            for r in controls
            if r["parent"] in {"I14850.AG", "I18166.AG", "I18483.AG"}
        ),
        "Flagged mothers",
    )
    candidates = table(OUT / "candidates.tsv")
    require(
        all(r["a"] < r["b"] and (r["a"], r["b"]) != ("IRN23.TW", "IRN25.TW") for r in candidates),
        "Order or identity hold",
    )
    require(
        len(candidates) == len({(r["system"], r["a"], r["b"]) for r in candidates}) == 4793,
        "Candidate duplicates",
    )
    totals = {(r["scope"], r["system"]): r for r in table(OUT / "summary.tsv")}
    for key, expected in {
        ("all", "either"): (3495, 7785, 4290, 12),
        ("disjoint", "either"): (101, 1850, 1749, 0),
        ("med_east", "Y"): (2, 94, 92, 0),
        ("med_east", "mt"): (13, 218, 205, 0),
        ("med_east", "either"): (15, 311, 296, 0),
    }.items():
        require(
            tuple(
                int(totals[key][k])
                for k in ("exact", "including_branches", "additional", "measured_additional")
            )
            == expected,
            key,
        )
    for s, reference, mapped in (("Y", "y.json", 325), ("mt", "mt.xml", 529)):
        (tree,) = [r for r in tree_rows if r["system"] == s and r["kind"] == "tree"]
        (view,) = [r for r in tree_rows if r["system"] == s and r["kind"] == "project"]
        listed = {r["key"]: r["label"] for r in rows if r["system"] == s and r["state"] == "mapped"}
        require(
            view["observations"] == listed
            and len(listed) == mapped
            and not tree["aliases"]
            and tree["source_sha256"] == manifest[reference],
            s + " reference",
        )
        ancestry = {
            keys[k]["person"]: list(path(tree["parents"], label)) for k, label in listed.items()
        }
        # Independently reconstruct nested pairs from the archived paths without Discovery.
        added = {
            (a, b)
            for a, b in combinations(sorted(ancestry), 2)
            if (a, b) != ("IRN23.TW", "IRN25.TW")
            and (ancestry[a][0] in ancestry[b][1:] or ancestry[b][0] in ancestry[a][1:])
        }
        extras = [r for r in candidates if r["system"] == s and r["comparison"] == "additional"]
        require(added == {(r["a"], r["b"]) for r in extras}, s + " nesting")
        require(
            Counter(r["shared"] for r in extras)
            == {
                r["shared"]: int(r["additional"])
                for r in table(OUT / "branches.tsv")
                if r["system"] == s
            },
            s + " node counts",
        )
        if s == "Y":
            # Both are more specific than the Yehud name, on different branches.
            require(
                {("3DT26.SG", "I7003.AG"), ("I20691.AG", "I7003.AG")} <= added
                and ("3DT26.SG", "I20691.AG") not in added,
                "No transitive match",
            )
            require(
                all(
                    tuple(sorted(pair)) in added
                    for pair in combinations(["I20694.AG", "I20695.AG", "I20691.AG"], 2)
                ),
                "Zaflah trio",
            )
    regional = [r for r in candidates if r["med_east"] == "1"]
    require(
        len({(r["a"], r["b"]) for r in regional}) == 311
        and not any(int(r["measured"]) for r in regional),
        "Regional union",
    )
    yehud = table(OUT / "yehud.tsv")
    require(
        len(yehud) == 16
        and sum("Soqotra" in r["site"] for r in yehud) == 12
        and {r["person"] for r in yehud if r["same_label"] == "1"} == {"I20695.AG", "I21114.AG"},
        "Yehud query",
    )


def check_dates():
    rows = table(OUT / "regional.tsv")
    require(len(rows) == len({(r["a"], r["b"]) for r in rows}) == 311, "Regional pairs")
    require(
        [(r["a"], r["b"], r["gap_years"]) for r in rows if ".." not in (r["Y"], r["mt"])]
        == [("I2512.AG", "I4518.AG", "1236")],
        "Joint match",
    )
    added = [r for r in rows if r["exact"] == "0"]
    require(
        len(added) == 296 and sum(int(r["gap_years"]) > 1000 for r in added) == 181,
        "Time separation",
    )
    scored = [r for r in added if r["regional_status"] == "scored"]
    require(
        len(scored) == 19
        and sum(r["gap_years"] == "0" for r in scored) == 14
        and all(r["genome_wide_lead"] == r["segment_lead"] == "0" for r in scored),
        "Previous screen",
    )


def check_reads():
    sites = {r["pos"]: r for r in table(OUT / "y_sites.tsv")}
    bases = defaultdict(Counter)
    for r in table(OUT / "bases.tsv"):
        require(
            min(int(r["mapq"]), int(r["baseq"])) >= 30
            and int(r["from_end"]) >= 3
            and int(r["start"]) <= int(r["pos"]) <= int(r["end"]),
            "Base filters",
        )
        bases[r["person"], r["pos"]][r["base"]] += 1
    people = {r["person"]: r["run"] for r in table(OUT / "alignments.tsv")}
    calls = table(OUT / "y_calls.tsv")
    require(
        len(sites) == 127
        and sum(int(r["tv"]) for r in sites.values()) == 49
        and len(calls) == len({(r["person"], r["pos"]) for r in calls}) == 635
        and len(people) == 5,
        "Target coverage",
    )
    for r in calls:
        site = sites[r["pos"]]
        counts = {b: int(r[b]) for b in "ACGT"}
        require(
            r["run"] == people[r["person"]]
            and all(r[k] == v for k, v in site.items())
            and r["state"] == state(r, site)
            and r["disagree"] == "0"
            and counts == {b: bases[r["person"], r["pos"]][b] for b in "ACGT"},
            "Site counts",
        )
    require(
        Counter(r["state"] for r in calls) == {"derived": 23, "ancestral": 4, "missing": 608},
        "Marker states",
    )
    require(all(r["both_tv"] == 0 for r in overlap()), "Transversion overlap")
    require(
        {r["b"] for r in overlap() if r["a"] == "I7003" and r["discordant"] == "Y59419"}
        == {"I20691", "I20694"}
        and bases["I20694", "10037881"]["G"] == 4,
        "Discordant observations",
    )
    for name, rows in (("marker_summary.tsv", summary(calls)), ("overlap.tsv", overlap())):
        require([{k: str(v) for k, v in row.items()} for row in rows] == table(OUT / name), name)
    require(table(OUT / "inputs.tsv")[-14:] == table(OUT / "read_inputs.tsv"), "Read manifest")


def verify(args):
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        check_pairs()
        check_dates()
        check_reads()
        print("Verified the archived projection, counts, controls, bases and overlaps.")
        if args.registry:
            data = load(args.registry, args.tool)
            where = OUT
            if args.refs:
                prepare(data[0], data[4], args.refs, tmp)
                build(args.registry, data, args.refs, args.supplement, tmp)
                where = tmp
            compare(data, where / "projection.jsonl", tmp, args.all)
        if args.reads:
            from reads import audit

            audit(args.reads, tmp, whole=args.whole)
        for file in tmp.iterdir():
            require(sha(file) == sha(OUT / file.name), file.name)
        if files := list(tmp.iterdir()):
            print("Reproduced", len(files), "files byte for byte.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("registry", "tool", "refs", "supplement", "reads", "whole"):
        p.add_argument("--" + name, type=Path)
    p.add_argument("--all", action="store_true")
    args = p.parse_args()
    if bool(args.registry) != bool(args.tool) or args.all and not args.tool:
        p.error("Supply --registry and --tool together for search replay.")
    if bool(args.refs) != bool(args.supplement) or args.refs and not args.tool:
        p.error("Reference replay needs --refs, --supplement, --registry and --tool.")
    if bool(args.reads) != bool(args.whole):
        p.error("Read replay needs --reads and --whole.")
    verify(args)
