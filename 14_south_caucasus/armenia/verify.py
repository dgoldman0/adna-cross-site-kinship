"""Verify the public study offline, optionally reproducing the roster and toolkit search."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

import armenia as study
from armenia import (
    HERE,
    LEARN,
    OUT,
    ROOT,
    SEVAN,
    OLD,
    FITS,
    TESTS,
    FOCUS,
    read,
    digest,
    require,
    fit,
    pair,
)
from report import decision
from build import build, dependencies, jsonrows
from results import TABLES, TOMB4, summarize
from calendars import FIGURE, draw
import y_reads

M = OUT / "measurements"


def table(name, src=OUT):
    rows = read(src / (name + ".tsv"))
    require(all(None not in r and None not in r.values() for r in rows), name)
    return rows


def compare(folder):
    for f in folder.iterdir():
        require(f.read_bytes() == (OUT / f.name).read_bytes(), "Mismatch " + f.name)


def samples():
    people = {r["master_id"]: r for r in table("people")}
    records = table("relationships")
    dates = {r["master_id"]: r for r in table("dates")}
    require(
        len(people)
        == len(table("people"))
        == len({p["genetic_id"] for p in people.values()})
        == 126,
        "Assay uniqueness",
    )
    require(
        len({(p["site"], p["skeletal_code"].casefold()) for p in people.values()}) == 126
        and all(
            -1500 <= float(p["mean_ce"]) <= -800
            and p["country"] == "Armenia"
            and (p["basis"] == "direct") == p["method"].startswith("Direct")
            and int(p["markers"]) >= 10000
            and (p["group"] == "lower") == (int(p["markers"]) < 50000)
            for p in people.values()
        ),
        "Eligibility",
    )
    require(
        Counter(r["source"] for r in dates.values())
        == {"Southern Arc": 110, "archive_only": 7, "Ghalichi 2024": 5, "Antonio 2024": 4}
        and {k for k, v in dates.items() if v["disjoint"] == "1"} == {"I18470", "I20436"}
        and len(table("excluded")) == 7,
        "Source coverage",
    )
    old = {r["master_id"]: r for r in table("people", SEVAN)}
    require(
        set(old) == {k for k, p in people.items() if p["group"] == "sevan"}
        and all(
            all(
                p[f] == people[k][f]
                for f in p.keys() & people[k].keys() - {"family", "representative"}
            )
            for k, p in old.items()
        ),
        "Original sample changed",
    )
    require(
        Counter(r["group"] for r in records) == {"sevan": 7, "outside": 5, "between": 2, "lower": 6}
        and {pair(r) for r in records if r["support"] == "archive_only"} == TESTS
        and {pair(r): r["recorded"] for r in records} == study.archive_edges(people),
        "Family records",
    )
    require(
        len(table("lernakert")) == 20
        and all(r["classification"] == "Unrelated" for r in table("lernakert")),
        "Lernakert comparison",
    )
    plans = table("plan")
    expected = [{k: str(v) for k, v in r.items()} for r in study.plan(people, records, dates)]
    require(
        plans == expected
        and len(plans) == 7875
        and {pair(r) for r in plans if r["focus"] == "1"} == set(combinations(sorted(FOCUS), 2)),
        "Pair definitions",
    )
    across = [r for r in plans if r["group"] == "between"]
    overlaps = [r for r in across if int(r["gap"]) == 0]
    require(
        (len(across), len(overlaps), sum(int(r["direct_both"]) for r in overlaps))
        == (3588, 2148, 199),
        "Overlapping dates",
    )
    require(
        {(pair(r), float(r["gap"]), float(r["source_gap"])) for r in across if pair(r) in TESTS}
        == {(("I18467", "R11536"), 203, 204.5), (("I18470", "R11675"), 0, 173.5)},
        "Noratus calendar",
    )
    refs = {p["family"] for p in people.values() if p["representative"] == "1"}
    require(
        len(refs) == 107
        and refs == {p["family"] for p in people.values() if p["group"] != "lower"},
        "Reference selection",
    )
    return people, plans


def screens(people, plans):
    log = table("replay")
    require(
        len(log) == 21
        and {(r["series"], r["table"]) for r in log}
        == {(g, t + ".tsv") for g, names in TABLES.items() for t in names}
        and {r["table"] for r in log} == {p.name for p in M.iterdir()}
        and all((M / r["table"]).stat().st_size == int(r["bytes"]) for r in log),
        "Measurement inventory",
    )
    centers = table("centers", M)
    identity = table("identity", M)
    require(
        [int(r["chrom"]) for r in centers] == list(range(1, 23))
        and [pair(r) for r in identity] == [pair(r) for r in plans]
        and all(
            r["status"] == "usable"
            and int(r["autosomes"]) == 22
            and 0 <= float(r["minimum"]) <= float(r["maximum"])
            and float(r["maximum"]) > 0.65
            for r in identity
        ),
        "Identity",
    )
    # Reuse the regional verifier's independent vote sweep, masks and matched draw sizes.
    spec = spec_from_file_location("regional_checks", ROOT / "20_middle_east/verify.py")
    tests = module_from_spec(spec)
    spec.loader.exec_module(tests)
    for name in FITS:
        selected, targets = fit(people, plans, name)
        tests.check_screen(name, selected, targets, set(), M, omit18=False)
        require(all(r["leaves"] == "1" for r in table(name + "_fit", M)), "Model changed")
        data = table(name, M)
        observed = (
            sum(r["status"] == "scored" for r in data),
            sum(decision(r)["lead"] for r in data),
            sum(decision(r)["stable_lead"] for r in data),
            sum(decision(r)["recurrent"] for r in data),
        )
        require(
            observed
            == {"main": (7258, 15, 15, 19), "outside": (2344, 5, 5, 8), "lower": (558, 4, 0, 0)}[
                name
            ],
            name,
        )
    main = {pair(r): r for r in table("main", M)}
    leads = {ab for ab, r in main.items() if decision(r)["lead"]}
    require(
        leads == {pair(r) for r in plans if r["recorded"] != ".." and r["group"] != "lower"} | {OLD}
        and all(main[pair(r)]["status"] == "scored" for r in plans if r["group"] == "between"),
        "Unreviewed lead or missed pair",
    )
    require(
        all(main[k]["priority_votes"] == main[k]["density_votes"] == "20" for k in TESTS)
        and all(
            float(r[key + "_observed"]) < float(r[key + "_expected"])
            for r in table("main_windows", M)
            if pair(r) in TESTS
            for key in ("all", "tv")
        ),
        "Beniamin evidence",
    )
    require(
        [(r["priority"], r["density"]) for r in table("tomb1")] == [("17", "20"), ("20", "20")],
        "Noratus repeat windows",
    )
    return leads


def intervals(people, plans, leads):
    require(digest(M / "map.tsv") == digest(SEVAN / "map.tsv"), "Map")
    expected = leads | {pair(r) for r in plans if r["focus"] == "1"} | {TOMB4}
    require(len(expected) == 66, "Focus and controls")
    spans = defaultdict(list)
    for r in table("segments", M):
        k = pair(r), r["mode"]
        n = Decimal(r["end_cm"]) - Decimal(r["start_cm"])
        require(
            n > 0
            and int(r["first_bp"]) < int(r["last_bp"])
            and int(r["markers"]) > 0
            and int(r["segment"]) == len(spans[k]) + 1
            and 1 <= int(r["chrom"]) <= 22,
            "Interval",
        )
        spans[k].append(n)
    counts = table("measures", M)
    keys = set(product(expected, ("all", "ts", "tv")))
    require(
        len(keys) == len(counts)
        and {(pair(r), r["mode"]) for r in counts} == keys
        and spans.keys() <= keys,
        "Segment comparisons",
    )
    for r in counts:
        vals = spans[pair(r), r["mode"]]
        require(
            int(r["refs"]) == 107 - len({people[k]["family"] for k in pair(r)})
            and int(r["segments"]) == len(vals)
            and int(r["n12"]) == sum(x >= 12 for x in vals)
            and Decimal(r["longest"]) == max(vals, default=0)
            and all(
                Decimal(r["total" + str(m)]) == sum(x for x in vals if x >= m) for m in (8, 12)
            ),
            "Length summary " + str(pair(r)),
        )


def lineage():
    runs = {r["sample_alias"]: r["run_accession"] for r in table("alignments")}
    profiles = {r["person"]: r for r in table("y_profiles", M)}
    require(
        set(profiles) == set(y_reads.MALES)
        and all(r["run"] == runs[k] for k, r in profiles.items())
        and sum(int(r["y_count"]) for r in profiles.values()) == 211690,
        "Y records",
    )
    for k, p in profiles.items():
        parts = [r for r in table("y_inputs", M) if r["file"].startswith(runs[k] + ".")]
        require(
            all(
                0 <= int(r["first"]) <= int(r["last"]) < int(r["total"])
                and len(r["sha256"]) == 64
                and runs[k] in r["url"]
                for r in parts
            ),
            "Range",
        )
        chunks = [r for r in parts if not r["file"].endswith((".bai", ".header"))]
        require(
            len(parts) == len(chunks) + 2
            and chunks
            and all(int(u["last"]) + 1 == int(v["first"]) for u, v in zip(chunks, chunks[1:])),
            "Missing Y range",
        )
    rows = table("y_fragments", M)
    for r in rows:
        require(
            r["group"] in profiles[r["person"]]["read_groups"].split(",")
            and (r["status"] == "accepted")
            == (
                int(r["margin"]) >= 3
                and int(r["quality"]) >= 30
                and 30 <= int(r["mapping"]) <= 254
                and r["base"] in "ACGT"
                and r["status"] != "flags"
            ),
            "Y observation",
        )
    expected = [{k: str(v) for k, v in r.items()} for r in y_reads.summarize(rows)]
    require(expected == table("y_calls", M), "Y read counts")
    data = table("y_matrix")
    require(
        len(data) == 20
        and {(r["person"], r["marker"]) for r in data if r["replicated"] == "1"}
        == set(product(study.NER, ("FTD267", "FTD269", "FTD270"))),
        "Y comparison set",
    )
    require(
        [
            (r["marker"], r["state"], r["interior"])
            for r in data
            if r["person"] == "R11675" and r["state"] != "missing"
        ]
        == [("FTD268", "derived", "1")],
        "Beniamin marker evidence",
    )


def panel(people):
    baseline = jsonrows(SEVAN / "panel.jsonl")
    original = jsonrows(SEVAN / "evidence.jsonl")
    src = OUT / "panel.jsonl"
    release = digest(src)
    data = jsonrows(src)
    info = jsonrows(OUT / "evidence.jsonl")
    require(
        Counter(r["kind"] for r in data) == {"panel": 1, "person": 121, "link": 270}
        and Counter(r["kind"] for r in info) == {"birth": 121, "arm": 14}
        and {r["release"] for r in info} == {release},
        "Panel and evidence",
    )
    ids = {r["id"]: r["master_id"] for r in data if r["kind"] == "person"}
    require(
        ids == {p["genetic_id"]: k for k, p in people.items() if p["group"] != "lower"},
        "Panel profiles",
    )
    for r in baseline[1:]:
        require(data.count(r) == 1, "Original interval or profile changed")
    for r in original:
        require(info.count(dict(r, release=release)) == 1, "Old evidence changed")
    require(
        digest(OUT / "segments.tsv") == digest(SEVAN / "segments.tsv"), "Sevan interval sources"
    )

    def edge(row):
        return ids[row["a"]], ids[row["b"]]

    holds = {edge(r) for r in info if r.get("evidence") == "hold"}
    arms = {edge(r) for r in info if r["kind"] == "arm"} - holds
    links = [r for r in data if r["kind"] == "link"]
    expected = {pair(r) for r in table("relationships") if r["group"] in ("outside", "sevan")}
    require(
        holds == TESTS
        and arms == expected == {edge(r) for r in links}
        and len({r["ref"] for r in links}) == 270
        and sum(r.get("root", False) for r in data) == 74,
        "Active pairs, holds and starting roles",
    )
    offset = {r["chrom"]: Decimal(r["offset_cm"]) for r in table("map", M)}
    rows = {}
    for r in table("segments", M):
        a, b = pair(r)
        if (a, b) in expected and people[a]["group"] == "outside" and r["mode"] == "all":
            lo, hi = (Decimal(r[c]) + offset[r["chrom"]] for c in ("start_cm", "end_cm"))
            if hi - lo >= 8:
                rows[a, b, r["segment"]] = [
                    int(r["chrom"]),
                    int(r["first_bp"]),
                    int(r["last_bp"]),
                    lo,
                    hi,
                ]
    for r in links:
        if r in baseline:
            continue
        q = (*edge(r), r["ref"].split("/")[-1])
        c, x, y, lo, hi = r["span"]
        require(rows.pop(q) == [c, x, y, Decimal(lo), Decimal(hi)], "Unmeasured link")
    require(not rows, "Missing links")
    suggestions = table("suggestions")
    (old,) = table("suggestions", SEVAN)
    require(
        len(suggestions) == 2
        and {r["view"] for r in suggestions} == {"measured", "recorded"}
        and all(r == dict(view=r["view"], **old) for r in suggestions),
        "Unexpected nomination",
    )
    require(
        len(table("reach")) == 121
        and len(table("network")) == 2
        and all(
            (r["linked_people"], r["pairs"], r["multi_person_groups"], r["largest_group"])
            == ("20", "12", "9", "3")
            for r in table("network")
        ),
        "Topology",
    )


def verify(
    builder=None,
    archive=None,
    folder=HERE / "work",
    arc=SEVAN.parent / "work/arc.zip",
    ler=ROOT / "20_middle_east/work" / LEARN,
):
    require(__debug__, "Use normal assertions")
    dependencies(OUT, builder)
    people, plans = samples()
    leads = screens(people, plans)
    intervals(people, plans, leads)
    lineage()
    panel(people)
    require(draw() == FIGURE.read_text(encoding="utf-8"), "Calendar figure changed")
    ElementTree.parse(FIGURE)
    with TemporaryDirectory() as directory:
        path = Path(directory)
        if archive:
            require(builder is not None, "Include --builder with --archive")
            study.run(archive, folder, arc, ler, builder, path)
        summarize(OUT, path)
        build(OUT, path, builder)
        compare(path)
    print(
        "Verified 7,875 identity checks, 3 fits, 66 interval comparisons, 20 Y calls and 12 active pairs."
    )
    if builder:
        print("Toolkit reproduced both searches and the reach table.")
    if archive:
        print("Public metadata and source tables reproduced all ten preparation tables.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("builder", "archive", "folder", "arc", "ler"):
        cli.add_argument("--" + name, type=Path, default=argparse.SUPPRESS)
    verify(**vars(cli.parse_args()))
