"""Check every comparison offline. Optionally reconstruct metadata and toolkit searches."""

import argparse
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort_merged import (
    BASE,
    BASELINE,
    CASE,
    FITS,
    HERE,
    ISLANDS,
    OUT,
    PRIMARY,
    RELEASE,
    ROOT,
    SWEEP,
    TARREGA,
    TRIOS,
    digest,
    panel,
    pins,
    plan,
    prepare,
    read,
    require,
    write,
)
from collect import GRAPH, MEASURED, PREPARED, derive, key
from paths_merged import run

M = OUT / "measurements"


def table(name, directory=OUT):
    rows = read(directory / (name + ".tsv"))
    require(all(None not in r and None not in r.values() for r in rows), name)
    return rows


def identical(folder, names):
    for name in names:
        f = folder / (name + ".tsv")
        require(f.read_bytes() == (OUT / f.name).read_bytes(), "Changed " + name)


def sources(archive, release, builder):
    inputs = table("inputs")
    require(inputs[:4] == pins() and len(inputs) == 25, "Inputs")
    for row in inputs[4:]:
        path = row["input_id"]
        if row["public_source_accession"] == "adna-cross-site-kinship " + BASELINE:
            require(digest(ROOT / path) == row["sha256"], path)
        else:
            require(row["public_source_accession"] == "genetic-networks " + RELEASE, "Registry")
    for dep in read(BASE / "dependencies.tsv"):
        if dep["source"] == "study":
            require(digest(ROOT / dep["path"]) == dep["sha256"], dep["path"])
    replays = table("replays")
    require(
        [r["file"] for r in replays] == MEASURED and {f.name for f in M.iterdir()} == set(MEASURED),
        "Replay coverage",
    )
    for r in replays:
        f = M / r["file"]
        require(
            r["sha256"] == r["reverse_sha256"] == digest(f)
            and int(r["size_bytes"]) == f.stat().st_size,
            f.name,
        )
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        if archive:
            prepare(archive, release, work)
            identical(work, PREPARED)
        if release:
            run(release, builder, OUT, work / "graph")
            identical(work / "graph", GRAPH)
        derive(OUT, work)
        identical(work, ("review", "sensitivity", "summary", "matches", "controls"))


def census():
    people = {r["master_id"]: r for r in table("people")}
    require(
        len(people)
        == len(table("people"))
        == len({r["genetic_id"] for r in people.values()})
        == 832
        and "R11655" not in people,
        "Person census",
    )
    groups = Counter(r["group"] for r in people.values())
    require(
        groups == dict(armenia=121, mediterranean=80, middle_east=137, pacific=120, jewish=374)
        and {i for i, p in people.items() if p["case"] == "1"} == CASE
        and {i for i, p in people.items() if p["source_row"] == ".."} == TARREGA,
        "Roster",
    )
    require(
        sum(r["networks"] == "lake_sevan" for r in people.values()) == 52
        and sum(r["networks"] == ".." for r in people.values()) == 69
        and sum("," in r["networks"] for r in people.values()) == 5,
        "Shared membership",
    )
    with TemporaryDirectory() as tmp:
        write(Path(tmp), "plan", plan(people))
        identical(Path(tmp), ("plan",))
    pairs = set(product(CASE, [k for k, p in people.items() if p["group"] != "armenia"]))
    for t in ("plan", "review", "lineages"):
        rows = table(t)
        require(len(rows) == len(pairs) == 4977 and set(map(key, rows)) == pairs, t)
    return people


def routes(people):
    graphs = ("measured", "family")
    rows = table("routes")
    require(
        len(rows) == 12
        and {(r["graph"], r["trio"]) for r in rows} == set(product(graphs, TRIOS))
        and len({r["digest"] for r in rows}) == 1,
        "Route coverage",
    )
    for r in rows:
        name = r["trio"]
        a, b, c = [people[i]["genetic_id"] for i in TRIOS[name]]
        control = name == "uncle"
        require(
            (a, b, c) == (r["a"], r["via"], r["c"])
            and r["people"] == "832"
            and int(r["candidates"]) == (828 if name.startswith("other") else 830)
            and r["outside"] == "0"
            and r["intermediaries"] == (b if control else "..")
            and all(int(r[f]) == int(control) for f in ("two_measured", "both_sides", "connected")),
            name,
        )
    nodes = table("reach")
    require(
        len(nodes) == 14
        and {(r["graph"], r["person"]) for r in nodes} == set(product(graphs, CASE)),
        "Reach coverage",
    )
    neighbors = {}
    for t in PRIMARY:
        a, b, _ = TRIOS[t]
        neighbors[a] = people[b]["genetic_id"]
        neighbors[b] = people[a]["genetic_id"]
    for r in nodes:
        p = r["person"]
        require(
            r["neighbors"] == neighbors.get(p, "..")
            and r["outside"] == "0"
            and int(r["component"]) == 1 + (p in neighbors),
            "Connected component " + p,
        )


def branches(people):
    old = {(r["a"], r["b"]): r for r in read(SWEEP)}
    found = {}
    for r in table("lineages"):
        a, b = key(r)
        ids = tuple(sorted(people[k]["genetic_id"] for k in (a, b)))
        for s in ("mt", "Y"):
            match = r[s + "_match"]
            branch = r[s + "_branch"]
            require(
                (match != "..")
                == (r[s + "_status"] in ("compatible", "label_only"))
                == (branch != ".."),
                s,
            )
            if a.startswith("I"):
                require(old.get(ids, {}).get(s, "..") == branch, "Prior comparison")
            else:
                require(
                    r["mt_policy"].startswith("uncalled,")
                    and r["Y_policy"].startswith("tree," if a == "R11536" else "label,"),
                    "Beniamin observations",
                )
            if match != "..":
                require(
                    a == "I18481"
                    and s == "mt"
                    and match == "nested"
                    and r["mt_case"] == "I1c1a"
                    and r["mt_other"] == branch,
                    "Nested branch",
                )
                found[b] = branch
    require(
        found == {"ASH2-3": "I1", "DA134": "I1", "ASH033": "N", "I1674": "I1c", "I3882": "N1a1b"},
        "Maternal observations",
    )
    require(
        [(r["other"], float(r["overlap_years"]), float(r["gap_years"])) for r in table("matches")]
        == [
            ("ASH2-3", 17, 0),
            ("DA134", 0, 250),
            ("ASH033", 0, 476),
            ("I1674", 0, 2648),
            ("I3882", 0, 6817),
        ],
        "Dates",
    )


def pacific(people):
    local = {(r["id1"], r["id2"]): r for r in table("identity", ISLANDS)}
    family = {(r["id1"], r["id2"]): r for r in table("relationships", ISLANDS)}
    cases = table("identity_review", HERE)
    require(
        len(cases) == 11
        and digest(HERE / "identity_review.tsv")
        == "f58b3fc814ccad6b8b1171e9cf8f3e2578ceb020519d5b5d0aff32e6698ea359",
        "Pacific review",
    )
    pooled = {(r["a"], r["b"]): r for r in table("pacific_identity", M)}
    pairs = set()
    for r in cases:
        pair = (r["a"], r["b"])
        ids = tuple(people[k]["genetic_id"] for k in pair)
        ref, rel = local[ids], family[ids]
        require(
            ref["maximum"] == r["local_max"]
            and ref["group"] == r["island"]
            and ref["status"] == "usable"
            and pooled[pair]["maximum"] == r["pooled_max"]
            and r["specimen_a"] != r["specimen_b"]
            and all(people[r[k]]["skeletal_code"] == r["specimen_" + k] for k in ("a", "b"))
            and rel["s33_row"] == r["s33_row"]
            and rel["s33"] == r["published"]
            and rel["aadr"] == r["archive"]
            and rel["aadr"].startswith("1.0d"),
            str(pair),
        )
        pairs.add(pair)
    return pairs


def screens(people):
    spec = spec_from_file_location("regional_checks", ROOT / "20_middle_east/verify.py")
    tests = module_from_spec(spec)
    spec.loader.exec_module(tests)
    holds = {"pacific": pacific(people), "middle_east": {("IRN23", "IRN25")}}
    total = 0
    for fit in FITS:
        sample, targets = panel(people, fit)
        held = holds.get(fit, set())
        (audit,) = table(fit + "_audit", M)
        n = len(sample)
        count = n * (n - 1) // 2
        total += count
        require(
            tuple(int(audit[f]) for f in ("people", "pairs", "targets", "held"))
            == (n, count, len(targets), len(held))
            and [int(r["chrom"]) for r in table(fit + "_centers", M)] == list(range(1, 23)),
            "Identity audit " + fit,
        )
        checks = table(fit + "_identity", M)
        require(
            {(r["a"], r["b"]) for r in checks} == set(targets) | held
            and len(checks) == len(targets) + len(held),
            "Identity coverage",
        )
        for r in checks:
            require(
                int(r["autosomes"]) == 22
                and 0 <= float(r["minimum"]) <= float(r["maximum"])
                and (
                    (float(r["maximum"]) <= 0.65)
                    == (r["status"] == "hold")
                    == ((r["a"], r["b"]) in held)
                ),
                "Identity hold",
            )
        tests.check_screen(fit, sample, targets, held, M, omit18=True)
        for row in table(fit + "_windows", M):
            if row["b"] in ("R11536", "R11675"):
                require(
                    all(
                        float(row[s + "_observed"]) < float(row[s + "_expected"])
                        for s in ("all", "tv")
                    ),
                    "Chromosome omission",
                )
    require(total == 203944, "Identity checks")


def results():
    checks = table("controls")
    require(len(checks) == 68, "Controls")
    for fit in FITS:
        rows = [r for r in checks if r["fit"] == fit]
        passed = Counter(r["role"] for r in rows if r["stable_lead"] == "1")
        require(
            passed
            == (
                dict(held=2, first=6, second_third=5)
                if fit == "pacific"
                else dict(held=2, first=6, second_third=6, extra=1)
            )
            and all(r["lead"] == r["stable_lead"] for r in rows)
            and all(
                r["priority_votes"] == r["density_votes"] == "20"
                for r in rows
                if r["role"] == "held"
            ),
            "Recovery " + fit,
        )
    for person, votes in (("I19323", ["18", "19", "NA", "20"]), ("I19321", ["8", "7", "NA", "11"])):
        rows = [r for r in checks if r["a"] == person and r["role"] == "weaker"]
        require(
            [r["priority_votes"] for r in rows] == votes
            and all(r["trigger"] == "0" for r in rows)
            and all(
                r["priority_window"].startswith("11:")
                for r in rows
                if person == "I19323" and r["recurrent"] == "1"
            ),
            "Weaker comparison " + person,
        )
    main = table("review")
    alt = table("sensitivity")
    require(
        len(alt) == 35
        and {key(r) for r in alt} == {key(r) for r in main if "," in r["memberships"]}
        and all(r["fit"] == "jewish" for r in alt),
        "Panel repeats",
    )
    require(
        Counter(r["status"] for r in main) == dict(scored=4928, unavailable=42, damage=7)
        and {r["other"] for r in main if r["status"] == "unavailable"} == TARREGA
        and {r["other"] for r in main if r["status"] == "damage"} == {"DA27"},
        "Assay coverage",
    )
    require(
        all(
            all(
                r[f] == ("0" if r["status"] == "scored" else "NA")
                for f in ("trigger", "lead", "stable_lead", "joint", "recurrent", "wider")
            )
            for r in main + alt
        ),
        "Review outside evidence",
    )
    scored = [r for r in main if r["status"] == "scored"]
    require(
        sum(r["original"] != "asymmetric" for r in scored) == 428
        and max(float(r["z"]) for r in scored) < 2.34
        and min(float(r["ratio"]) for r in scored) > 0.977
        and sum(float(r["z"]) >= 1.5 and float(r["z_tv"]) >= 0.5 for r in scored) == 11,
        "Outside score ranges",
    )
    for prefix, counts in (("source", (100, 494, 233)), ("archive", (107, 524, 267))):
        field = prefix + "_gap"
        near = [r for r in main if float(r[field]) <= 280]
        require(
            (len({r["other"] for r in near}), len(near), sum(float(r[field]) == 0 for r in near))
            == counts
            and all(r["status"] == "scored" for r in near)
            and sum(r["original"] != "asymmetric" for r in near) == 5,
            "Date coverage",
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("release", "builder", "archive"):
        cli.add_argument("--" + name, type=Path)
    args = cli.parse_args()
    if bool(args.release) != bool(args.builder) or (args.archive and not args.release):
        cli.error("Use --builder and --release together. Both are required with --archive.")
    sources(**vars(args))
    people = census()
    routes(people)
    branches(people)
    screens(people)
    results()
    print(
        "Verified 832 people, 12 route searches, 4,977 outside comparisons, 35 alternate fits, "
        "68 control and case results, 5 maternal matches and 28 replayed files."
    )
    if args.release:
        print("Reconstructed the combined network, pedigree searches and lineage calls.")
    if args.archive:
        print("Reconstructed the roster and dates from the public metadata and sample index.")
