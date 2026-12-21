"""Collect paired runs and distinguish planned comparisons, repeat fits and controls."""

import argparse
from pathlib import Path
from shutil import copyfile
from iron import (
    ADD,
    BASELINE,
    BREF,
    NAMES,
    OLD,
    PREV,
    PRIOR_INPUTS,
    RELEASE,
    ROOT,
    UNION,
    digest,
    panel,
    pins,
    positive,
    read,
    require,
    write,
)
from capture import PIECES, TOTAL, URL
from maternal import ENA, REFERENCE, SAMPLES
from extend import CODE
from roster import sheet
from report import decision

MT_FILES = ("alignments", "infant_reads", "mt_sites", "mt_reference", "mt_shared", "mt_summary")
SUFFIXES = ("", "_identity", "_audit", "_centers", "_windows", "_fit", "_draws")
RAW = [name + s + ".tsv" for name in NAMES for s in SUFFIXES]
NETWORK = ("mediterranean.jsonl", "evidence.jsonl", "lineages.jsonl", "branches.tsv", "reach.tsv")
REPORTS = ("ash.tsv", "nor.tsv", "check.tsv")
ITEMS = ("review", "sensitivity", "controls", "summary", "matches", "weaker")
REG_REV = "db621d653eb82f1f3ef45e6b874148350d1ee1e1"


def pair(r):
    return r["a"], r["b"]


def manifest(folder, registry, table):
    yield from pins()

    def source(path, identifier, accession):
        return dict(
            input_id=identifier,
            public_source_accession=accession,
            size_bytes=path.stat().st_size,
            sha256=digest(path),
        )

    for p in (
        *PRIOR_INPUTS,
        OLD / "inputs.tsv",
        PREV / "cohort_merged.py",
        PREV / "paths_merged.py",
        ROOT / "24_beniamin_noratus/outputs/kinship_code.tsv",
        ROOT / "20_middle_east/verify.py",
    ):
        yield source(p, str(p.relative_to(ROOT)), "adna-cross-site-kinship " + BASELINE)
    for row in read(UNION / "inputs.tsv"):
        if row["public_source_accession"] == "genetic-networks " + RELEASE:
            yield row
    for k, h in CODE.items():
        require(digest(registry / k) == h, k)
        yield source(registry / k, k, "genetic-networks " + REG_REV)
    yield next(r for r in read(BREF) if r["input_id"] == "mt.xml")
    info = next(r for r in read(OLD / "inputs.tsv") if r["input_id"].endswith(".xlsx"))
    require(digest(table) == info["sha256"], "Agranat-Tamir Table S1")
    yield info
    yield next(
        r
        for r in read(ROOT / "14_south_caucasus/lake_sevan/outputs/inputs.tsv")
        if r["input_id"].startswith("DataS1(")
    )
    yield source(folder / "rcrs.fa", "rcrs.fa", REFERENCE)
    (check,) = read(folder / "check.tsv")
    require(
        check["sample_accession"] == "SAMEA110396200"
        and check["library_name"] == "I18481.1240K"
        and check["submitted_ftp"].split(";") == [URL[8:], URL[8:] + ".bai"]
        and check["submitted_bytes"] == f"{TOTAL};6095512"
        and check["run_accession"] == "ERR10042921"
        and check["submitted_md5"].endswith(";03cc007f2e30354b3d86ae2e7462a7ed"),
        "Cross-capture accession",
    )
    yield source(folder / "check.tsv", "check.tsv", ENA.format("ERR10042921"))
    for project, run, _, name, _, _, _, f in SAMPLES.values():
        yield source(folder / f, f, ENA.format(project if f == "ash.tsv" else run))
        yield source(folder / name, name, "ENA " + project + " " + run)
    for name, (url, start, end, h) in PIECES.items():
        require(digest(folder / name) == h, name)
        yield source(folder / name, name, url + " bytes " + str(start) + "-" + str(end))


def publication(people, table, folder):
    samples = {r["sample_alias"]: r for r in read(folder / "ash.tsv")}
    for k in sorted(x for x in ADD if x.startswith("ASH")):
        r = people[k]
        s = samples[k]
        require(
            r["source"].endswith("sciadv.aax0061") and s["library_name"] == k + ".A0101",
            "Ashkelon ID",
        )
        yield dict(
            person=k,
            source="10.1126/sciadv.aax0061 Table 1",
            row=s["library_name"],
            publication_date="1257-1042 calBCE" if k == "ASH008" else "Iron IIA, no direct date",
            archive_date=r["date"],
            sex=r["sex"],
            mt=r["mt"],
            published_Y={"ASH008": "BT", "ASH087": "L", "ASH135": ".."}[k],
            archive_Y=r["y"],
            family="No first or second degree among ten (Fig. S1)",
            run=s["run_accession"],
        )
    for i, r in sheet(table.read_bytes()):
        k = r.get("E")
        if k in ADD:
            p = people[k]
            require(
                (r["L"], r["Q"], r["X"]) == (p["libraries"], p["mt"], p["sex"])
                and "no relatives detected" in r["Z"]
                and p["source"].endswith("2020.04.024"),
                "Library " + k,
            )
            yield dict(
                person=k,
                source="10.1016/j.cell.2020.04.024 Table S1",
                row=i,
                publication_date=r["G"],
                archive_date=p["date"],
                sex=r["X"],
                mt=r["Q"],
                published_Y=r["Y"],
                archive_Y=p["y"],
                family=r["Z"],
                run="..",
            )


def stats(group, name, rows):
    scored = [r for r in rows if r["status"] == "scored"]
    return dict(
        group=group,
        name=name,
        pairs=len(rows),
        scored=len(scored),
        **{
            k: sum(r["status"] == k for r in rows) for k in ("unavailable", "low_overlap", "damage")
        },
        balanced=sum(r["original"] in ("genome", "segment") for r in scored),
        **{
            k: sum(int(r[k]) for r in scored)
            for k in ("trigger", "lead", "stable_lead", "joint", "recurrent", "wider")
        },
        **{
            s + "_" + m: sum(r.get(s + "_match") == m for r in rows)
            for s in ("mt", "Y")
            for m in ("exact", "nested")
        },
    )


def derive(src, out):
    people = {r["master_id"]: r for r in read(src / "people.tsv")}
    calls = {pair(r): r for r in read(src / "branches.tsv")}
    checks, all_fits = [], {}
    for name in NAMES:
        raw = read(src / "measurements" / (name + ".tsv"))
        require(list(map(pair, raw)) == panel(people, name)[1], name)
        controls = positive(name)
        for r in raw:
            flags = decision(r)
            if r["status"] != "scored":
                flags = dict.fromkeys(flags, "NA")
            row = r | flags
            if pair(r) in controls:
                checks.append(dict(fit=name, role=controls[pair(r)], **row))
            else:
                all_fits[name, pair(r)] = row
    blank = dict.fromkeys(next(iter(all_fits.values())), "NA")
    blank["status"] = "unavailable"
    main, extra = [], []
    for r in read(src / "plan.tsv"):
        key = pair(r)
        branch = {k: v for k, v in calls[key].items() if k.endswith(("_branch", "_match"))}
        for name in NAMES:
            item = all_fits.pop((name, key), None)
            if name == r["fit"]:
                require((item is None) == (r["available"] == "0"), "Planned pair " + str(key))
                dest = main
            elif item:
                dest = extra
            else:
                continue
            row = (
                r
                | {"fit": name}
                | {f: v for f, v in (item or blank).items() if f not in ("a", "b")}
                | branch
            )
            dest.append(row)
    require(not all_fits and len(main) == len(calls) == 4170, "Comparison census")
    write(out, "controls", checks)
    write(out, "review", main)
    write(out, "sensitivity", extra)
    write(out, "matches", [r for r in main if r["mt_match"] != ".." or r["Y_match"] != ".."])
    weak = []
    successes = {}
    for item in main + extra:
        if item["wider"] == 1:
            successes.setdefault(pair(item), []).append(item["fit"])
    for row in main:
        hits = successes.get(pair(row), [])
        if hits:
            weak.append(
                dict(
                    new=row["new"],
                    other=row["other"],
                    site=row["site"],
                    gap=row["source_gap"],
                    primary=row["fit"],
                    primary_pass=row["wider"],
                    passing_fits=",".join(hits),
                )
            )
    write(out, "weaker", weak)
    summary = [
        stats("all", "unique", main),
        stats("subset", "Study 24", [r for r in main if r["case"] == "1"]),
        stats("subset", "alternate fits", extra),
    ]
    for group in ("fit", "band"):
        for label in sorted({r[group] for r in main}):
            summary.append(stats(group, label, [r for r in main if r[group] == label]))
    for k in sorted(ADD):
        summary.append(stats("person", k, [r for r in main if k in pair(r)]))
    for name in NAMES:
        for role in sorted(set(positive(name).values())):
            summary.append(
                stats(
                    "controls",
                    name + "/" + role,
                    [r for r in checks if r["fit"] == name and r["role"] == role],
                )
            )
    write(out, "summary", summary)


def collect(prep, network, folder, registry, table, main, reverse, mt, mt_replay, out):
    out.mkdir(exist_ok=False, parents=True)
    (out / "measurements").mkdir()
    (out / "source").mkdir()
    for file in REPORTS:
        copyfile(folder / file, out / "source" / file)
    for name in ("people.tsv", "plan.tsv", "additions.tsv"):
        copyfile(prep / name, out / name)
    require(
        digest(network / "additions.tsv") == digest(prep / "additions.tsv"), "Network additions"
    )
    for name in NETWORK:
        copyfile(network / name, out / name)
    people = {r["master_id"]: r for r in read(out / "people.tsv")}
    write(out, "inputs", manifest(folder, registry, table))
    write(out, "publication", publication(people, table, folder))
    replay = []
    for a, b, group, names in [
        (main, reverse, "measurements", RAW),
        (mt, mt_replay, "", [n + ".tsv" for n in MT_FILES]),
    ]:
        require(all({f.name for f in path.glob("*.tsv")} == set(names) for path in (a, b)), "Files")
        for n in names:
            require(not (a / n).samefile(b / n) and digest(a / n) == digest(b / n), "Replay " + n)
            dest = out / group / n
            copyfile(a / n, dest)
            replay.append(
                dict(
                    file=str(dest.relative_to(out)),
                    sha256=digest(a / n),
                    reverse_sha256=digest(b / n),
                )
            )
    write(out, "replay", replay)
    derive(out, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in (
        "prep",
        "network",
        "folder",
        "registry",
        "table",
        "main",
        "reverse",
        "mt",
        "mt_replay",
        "out",
    ):
        cli.add_argument("--" + k, type=Path, required=True)
    collect(**vars(cli.parse_args()))
