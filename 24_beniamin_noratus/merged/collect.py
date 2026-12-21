"""Join each planned comparison to its measurements and retain the duplicate fits separately."""

import argparse
from pathlib import Path
from shutil import copyfile

from cohort_merged import BASE, CASE, FITS, controls, digest, panel, read, require, write
from report import decision

PREPARED = ("inputs", "people", "plan")
GRAPH = ("routes", "reach", "lineages")
SUFFIXES = ("", "_audit", "_centers", "_fit", "_identity", "_draws", "_windows")
MEASURED = [name + suf + ".tsv" for name in FITS for suf in SUFFIXES]


def key(r):
    return r["case"], r["other"]


def gather(src):
    folder = src / "measurements"
    people = {r["master_id"]: r for r in read(src / "people.tsv")}
    roles = controls()
    measured = {}
    for fit in FITS:
        rows = read(folder / (fit + ".tsv"))
        _, targets = panel(people, fit)
        require([(r["a"], r["b"]) for r in rows] == targets, fit + " targets")
        for r in rows:
            flags = decision(r)
            if r["status"] != "scored":
                flags = dict.fromkeys(flags, "NA")
            measured[fit, r["a"], r["b"]] = r | flags
    return people, roles, measured


def counts(rows, by, label):
    scored = [r for r in rows if r["status"] == "scored"]
    return dict(
        by=by,
        label=label,
        pairs=len(rows),
        people=len({r["other"] for r in rows}),
        scored=len(scored),
        unavailable=sum(r["status"] == "unavailable" for r in rows),
        damage=sum(r["status"] == "damage" for r in rows),
        balanced=sum(r["original"] in ("genome", "segment") for r in scored),
        **{
            k: sum(int(r[k]) for r in scored)
            for k in ("trigger", "lead", "stable_lead", "joint", "recurrent", "wider")
        },
        **{s: sum(r[s + "_match"] != ".." for r in rows) for s in ("mt", "Y")},
    )


def summary(rows):
    yield counts(rows, "all", "all")
    for field, groups in (
        ("case", sorted(CASE)),
        ("fit", FITS),
        ("source_band", ("overlap", "1-100", "101-280", "over280")),
        ("archive_band", ("overlap", "1-100", "101-280", "over280")),
    ):
        for group in groups:
            yield counts([r for r in rows if r[field] == group], field, group)


def matches(rows, people, calls):
    dates = {r["master_id"]: r for r in read(BASE / "dates.tsv")}
    for r in sorted(rows, key=lambda r: float(r["source_gap"])):
        a, b = key(r)
        p, d = people[b], dates[a]
        for system in ("Y", "mt"):
            if r[system + "_match"] == "..":
                continue
            line = calls[a, b]
            span = min(float(d["source_late"]), float(p["late"])) - max(
                float(d["source_early"]), float(p["early"])
            )
            yield dict(
                case=a,
                other=b,
                system=system,
                match=r[system + "_match"],
                case_branch=line[system + "_case"],
                other_branch=line[system + "_other"],
                shared=line[system + "_branch"],
                locality=p["locality"],
                country=p["country"],
                case_date=d["source_date"],
                other_date=p["date"],
                overlap_years=max(0.0, span),
                gap_years=r["source_gap"],
                **{
                    f: r[f]
                    for f in (
                        "fit",
                        "status",
                        "overlap",
                        "tv",
                        "ratio",
                        "ratio_tv",
                        "z",
                        "z_tv",
                        "original",
                        "lead",
                        "recurrent",
                    )
                },
            )


def derive(src, out):
    people, roles, measured = gather(src)
    checks = []
    for fit in FITS:
        for (a, b), role in sorted(roles.items()):
            checks.append(dict(fit=fit, role=role, **measured.pop((fit, a, b))))
    write(out, "controls", checks)
    calls = {key(r): r for r in read(src / "lineages.tsv")}
    planned = read(src / "plan.tsv")
    require(
        len(calls) == len(planned) == 4977 and calls.keys() == set(map(key, planned)),
        "Lineage coverage",
    )
    blank = dict.fromkeys(next(iter(measured.values())), "NA")
    blank["status"] = "unavailable"
    main, alternate = [], []
    for spec in planned:
        pair = key(spec)
        a, b = sorted(pair)
        for fit in spec["memberships"].split(","):
            r = measured.pop((fit, a, b)) if spec["available"] == "1" else blank
            dest = main if fit == spec["fit"] else alternate
            dest.append(
                spec
                | {"fit": fit}
                | {f: v for f, v in r.items() if f not in ("a", "b")}
                | {s + "_match": calls[pair][s + "_match"] for s in ("mt", "Y")}
            )
    require(not measured and len(main) == 4977 and len(alternate) == 35, "Unique comparisons")
    write(out, "review", main)
    write(out, "sensitivity", alternate)
    write(out, "matches", matches(main, people, calls))
    write(out, "summary", summary(main))


def collect(prepared, graph, main, reverse, out):
    out.mkdir(exist_ok=False, parents=True)
    for directory, tables in [(prepared, PREPARED), (graph, GRAPH)]:
        for table in tables:
            f = directory / (table + ".tsv")
            copyfile(f, out / f.name)
    folder = out / "measurements"
    folder.mkdir()
    manifest = []
    for arm in (main, reverse):
        require({p.name for p in arm.glob("*.tsv")} == set(MEASURED), "Measurement files")
    require(not main.samefile(reverse), "Separate replays")
    for file in MEASURED:
        a, b = main / file, reverse / file
        require(not a.samefile(b) and a.read_bytes() == b.read_bytes(), "Replay " + file)
        manifest.append(
            dict(file=file, size_bytes=a.stat().st_size, sha256=digest(a), reverse_sha256=digest(b))
        )
        copyfile(a, folder / file)
    write(out, "replays", manifest)
    derive(out, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("prepared", "graph", "main", "reverse", "out"):
        cli.add_argument("--" + k, type=Path, required=True)
    collect(**vars(cli.parse_args()))
