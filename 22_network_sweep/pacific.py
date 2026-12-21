"""Descriptive follow-up on published study tables. No new calls enter the panel."""

import argparse
import json
from collections import defaultdict
from decimal import Decimal
from itertools import pairwise
from pathlib import Path

from shared import HERE, STUDY, Network, check, pair, save, sha, table

SOURCES = (
    "02_pacific/network/outputs/segments.tsv",
    "02_pacific/network/outputs/pairs.tsv",
    "02_pacific/network/outputs/identity.tsv",
    "02_pacific/network/outputs/comparison.tsv",
    "14_south_caucasus/lake_sevan/outputs/measures.tsv",
    "09_network_bridges/outputs/results.tsv",
    "09_network_bridges/outputs/people.tsv",
    "20_middle_east/outputs/neighbors.tsv",
    "20_middle_east/outputs/people.tsv",
    "20_middle_east/mediterranean/outputs/comparisons.tsv",
    "20_middle_east/mediterranean/outputs/people.tsv",
)


def audit_inputs(root, out):
    import subprocess

    records = []
    for name in SOURCES:
        path = root / name
        if (root / ".git").exists():
            data = subprocess.check_output(["git", "-C", root, "show", STUDY + ":" + name])
            check(path.read_bytes() == data, name)
        records.append(
            dict(
                input=name, revision=STUDY, source=name, bytes=path.stat().st_size, sha256=sha(path)
            )
        )
    save(out, "archive_inputs", records)


def overlap(groups, minimum):
    """Largest interval meeting the genetic and physical tests in every input set."""
    spans = groups[0]
    for group in groups[1:]:
        spans = [v for x in spans for y in group if (v := x.intersect(y, minimum))]
        if not spans:
            break
    return max((s.length for s in spans), default=0)


def check_paths(net, out, folder):
    from genetic_network.model import Span

    pac = folder / "02_pacific/network/outputs"
    archive = net.root / "release/context"
    people = net.sources["pacific"][0].people.keys()
    shifts = {int(r["chrom"]): Decimal(r["shift_cm"]) for r in table(archive / "pacific/map.tsv")}
    spans = defaultdict(list)
    for row in table(pac / "segments.tsv"):
        c = int(row["chrom"])
        span = Span.parse(
            [
                c,
                int(row["first_bp"]),
                int(row["last_bp"]),
                str(Decimal(row["start_cm"]) + shifts[c]),
                str(Decimal(row["end_cm"]) + shifts[c]),
            ]
        )
        spans[pair(row["id1"], row["id2"]), row["mode"]].append(span)
    usable = {
        pair(r["id1"], r["id2"]) for r in table(pac / "identity.tsv") if r["status"] == "usable"
    }
    for r in table(pac / "pairs.tsv"):
        k = pair(r["id1"], r["id2"])
        check(len(spans[k, r["mode"]]) == int(r["segments"]), k)
    for k, links in net.layer.links.items():
        if set(k) <= people:
            check(sorted(s.span for s in links) == sorted(spans[k, "all"]), k)
    modes = ("all", "ts", "tv")
    matched = {(r["a"], r["b"]): r for r in table(out / "matches.tsv")}
    output = []
    for graph in ("measured", "family"):
        paths = defaultdict(list)
        for row in table(out / (graph + "_paths.tsv")):
            k = (row["a"], row["b"])
            if set(k) <= people and Decimal(row["continuous_cm"]) >= 4:
                paths[k].append(row)
        for k, rows in sorted(paths.items()):
            check(k in usable, k)
            direct = [spans[k, m] for m in modes]
            records = []
            for r in rows:
                path = json.loads(r["path"])
                arms = [pair(a, b) for a, b in pairwise(path)]
                groups = [[spans[arm, m] for arm in arms] for m in modes]
                arm = overlap(groups[0], 4)
                check(arm == Decimal(r["continuous_cm"]), path)
                all_edges = overlap(groups[0] + direct[:1], 4)
                direct_split = overlap(groups[0] + direct, 4)
                complete = overlap([part for g in groups for part in g] + direct, 4)
                records.append((complete, direct_split, all_edges, arm, r["path"]))
            hit = matched.get(k, {})
            complete, split, all_edges, arm, path = max(records)
            output.append(
                dict(
                    graph=graph,
                    a=k[0],
                    b=k[1],
                    intermediaries=len(json.loads(path)) - 2,
                    lineage="none"
                    if not hit
                    else "exact"
                    if "1" in (hit["exact_Y"], hit["exact_mt"])
                    else "added",
                    Y=hit.get("Y", ".."),
                    mt=hit.get("mt", ".."),
                    arm_cm=arm,
                    with_direct_cm=all_edges,
                    direct_all_scans_cm=split,
                    all_edges_all_scans_cm=complete,
                    path=path,
                )
            )
    prior = {
        pair(r["id1"], r["id2"]): Decimal(r["recurring_cm"])
        for r in table(pac / "comparison.tsv")
        if r["source"] == "recorded_search"
    }
    all_contacts = {
        (r["a"], r["b"]) for r in table(out / "contacts.tsv") if {r["a"], r["b"]} <= people
    }
    check(all_contacts == prior.keys(), "Earlier Pacific suggestions")
    saved = {
        (r["a"], r["b"]): r["all_edges_all_scans_cm"]
        for r in output
        if r["graph"] == "measured" and r["intermediaries"] == 1
    }
    check(
        len(saved) == 106 and all(saved.get(k, 0) == v for k, v in prior.items()),
        "One intermediary replay",
    )
    save(out, "pacific", output)
    # Other panels have two measured paths with a common interval. Their source studies used
    # different validation procedures, so keep the two reviews separate.
    others = {
        (r["a"], r["b"])
        for r in table(out / "measured_pairs.tsv")
        if Decimal(r["any_cm"]) >= 4 and not {r["a"], r["b"]} <= people
    }
    check(others == {("I18483.AG", "I19326.AG"), ("I20692.AG", "I20708.AG")}, "Non-Pacific checks")
    sevan = table(folder / "14_south_caucasus/lake_sevan/outputs/measures.tsv")
    check(
        {r["mode"]: int(r["segments"]) for r in sevan if (r["a"], r["b"]) == ("I18483", "I19326")}
        == dict.fromkeys(modes, 0),
        "Lake Sevan endpoint tests",
    )
    (source,) = [
        r
        for r in table(archive / "middle_east/comparisons.tsv")
        if (r["a"], r["b"]) == ("I20692", "I20708")
    ]
    check(
        source["record"] == "listed" and source["main_lead"] == source["refit_lead"] == "0",
        "Zaflah check",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    audit_inputs(HERE.parent, a.out)
    check_paths(Network(a.root), a.out, HERE.parent)
