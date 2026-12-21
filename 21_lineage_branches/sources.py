"""Bind the read and search tables to their public sources and family metadata."""

import xml.etree.ElementTree as ET
from collections import defaultdict
from itertools import combinations
from zipfile import ZipFile

from study import (
    HERE,
    NETWORKS,
    OUT,
    REFS,
    REGISTRY,
    RELEASE,
    Path,
    load,
    parser,
    require,
    sha,
    table,
    url,
    write,
)

MED = "04_eastern_mediterranean/levant/bronze_age/outputs/people.tsv"
EAST = "20_middle_east/outputs/people.tsv"
EXTENSION = "20_middle_east/mediterranean/outputs/"


def manifest(registry, refs, supplement):
    def entry(name, accession, path):
        return dict(
            input_id=name,
            public_source_accession=accession,
            size_bytes=path.stat().st_size,
            sha256=sha(path),
        )

    for name, meta in REFS.items():
        require(sha(refs / name) == meta[-1], name)
        yield entry(name, url(name), refs / name)
    for row in table(HERE.parent / "20_middle_east/outputs/inputs.tsv"):
        name = row["input_id"]
        if name.startswith("NIHMS1961394-supplement-"):
            path = supplement / ("soqotra" + Path(name).suffix)
            require(sha(path) == row["sha256"], name)
            yield row
        if name == "v66.p1_1240K.aadr.PUB.anno":
            yield row
    for name in (MED, EAST, EXTENSION + "people.tsv", EXTENSION + "comparisons.tsv"):
        yield entry(
            name,
            "adna-cross-site-kinship d13cfc2da9b5e7e433498ad69d77a24e2a7264ff",
            HERE.parent / name,
        )
    folder = registry / "releases" / RELEASE
    for name in (
        "checksums.tsv",
        "membership.tsv",
        "merged.jsonl",
        "context/merged/lineages.jsonl",
        "context/merged/pedigrees.jsonl",
        *(n + ".jsonl" for n in NETWORKS),
        *(f"context/{n}/lineages.jsonl" for n in NETWORKS),
    ):
        yield entry(name, "genetic-networks " + REGISTRY, folder / name)
    yield from table(OUT / "read_inputs.tsv")


def published(file):
    with ZipFile(file) as book:
        strings = ["".join(k.itertext()) for k in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet2.xml"))
        for row in sheet.iterfind(".//{*}row"):
            idx = row.get("r")
            if idx not in {"7", "10", "11", "32"}:
                continue
            fields = {
                c.get("r")[: -len(idx)]: strings[int(c.findtext("{*}v"))]
                for c in row.findall("{*}c")
                if c.get("t") == "s"
            }
            if idx != "32":
                require(
                    "son-father: I20691-I20695" in fields["S"]
                    and "son-father: I20695-I20694" in fields["S"],
                    "Pedigree",
                )
            yield fields["A"], (idx, fields["C"], fields["T"], fields["U"])


def crosscheck(supplement):
    study = dict(published(supplement / "soqotra.xlsx"))
    calls = {r["person"]: r["label"] for r in table(OUT / "coverage.tsv") if r["system"] == "Y"}
    for info in table(OUT / "alignments.tsv"):
        person = info["person"]
        source = MED if person == "I7003" else EAST
        (row,) = [r for r in table(HERE.parent / source) if r["master_id"] == person]
        require(
            row["y"] == calls[row["genetic_id"]]
            and row["sex"] == "M"
            and row["accession"] == "ENA:" + info["project"]
            and person in info["url"],
            person,
        )
        if source == EAST:
            idx, skeleton, label, alt = study.pop(person)
            require(skeleton == row["skeletal_code"], person)
        else:
            idx = label = alt = ".."
        yield dict(
            person=person,
            site=row["site"],
            archive_row=row["source_row"],
            skeleton=row["skeletal_code"],
            library=row["libraries"],
            run=info["run"],
            archive=row["y"],
            soqotra_row=idx,
            published=label,
            alternative=alt,
        )
    require(not study, "Unexpected supplement row")


def overlap():
    data = defaultdict(dict)
    for r in table(OUT / "y_calls.tsv"):
        if r["state"] in {"derived", "ancestral"}:
            data[r["person"]][int(r["pos"])] = r
    for a, b in combinations(data, 2):
        positions = sorted(data[a].keys() & data[b].keys())

        def names(state):
            return (
                ",".join(
                    data[a][x]["marker"].replace(",", "/")
                    for x in positions
                    if {data[a][x]["state"], data[b][x]["state"]} == state
                )
                or ".."
            )

        yield dict(
            a=a,
            b=b,
            both=len(positions),
            both_tv=sum(int(data[a][x]["tv"]) for x in positions),
            both_derived=names({"derived"}),
            both_ancestral=names({"ancestral"}),
            discordant=names({"ancestral", "derived"}),
        )


def yehud(panel, mapping, sources, records):
    from genetic_network.lineages import read, report

    rows = report(
        panel,
        mapping,
        sources=sources,
        records=records,
        start="I7003.AG",
        system="Y",
        projection=read(OUT / "projection.jsonl"),
    )
    for r in rows["comparisons"][0]:
        if r["finding"] not in ("compatible", "label_only"):
            continue
        b = r["b"]
        person = panel.people[b]
        yield dict(
            person=b,
            site=person["site"],
            date=person["date"],
            label=r["branch_b"],
            shared=r["shared"],
            same_label=r["same_label"],
            panels=",".join(sorted(person["networks"])),
        )


def regional(panel):
    """Descriptive follow-up only. Link candidates to existing dates and scores."""
    people = {r["master_id"]: r for r in table(HERE.parent / EXTENSION / "people.tsv")}
    prior = {
        tuple(sorted((r["a"], r["b"]))): r
        for r in table(HERE.parent / EXTENSION / "comparisons.tsv")
    }
    groups = defaultdict(dict)
    for row in table(OUT / "candidates.tsv"):
        if row["med_east"] == "1":
            groups[row["a"], row["b"]][row["system"]] = row
    for (a, b), calls in sorted(groups.items()):
        ids = tuple(panel.people[x]["master_id"] for x in (a, b))
        x, y = (people[k] for k in ids)
        result = prior.get(tuple(sorted(ids)), {})
        gap = max(0, int(x["early"]) - int(y["late"]), int(y["early"]) - int(x["late"]))
        require(not result or gap == int(result["gap"]), "Date difference")
        yield dict(
            a=a,
            b=b,
            site_a=x["site"],
            site_b=y["site"],
            date_a=x["date"],
            date_b=y["date"],
            gap_years=gap,
            Y=calls.get("Y", {}).get("shared", ".."),
            mt=calls.get("mt", {}).get("shared", ".."),
            exact=int(any(r["comparison"] == "exact" for r in calls.values())),
            previous=result.get("group", "outside"),
            regional_status=result.get("regional_status", ".."),
            genome_wide_lead=result.get("regional_lead", ".."),
            segment_lead=result.get("regional_stable_lead", ".."),
        )


def build(registry, data, refs, supplement, out):
    write(out / "inputs.tsv", manifest(registry, refs, supplement))
    write(out / "published.tsv", crosscheck(supplement))
    write(out / "overlap.tsv", overlap())
    write(out / "yehud.tsv", yehud(*data[:4]))
    write(out / "regional.tsv", regional(data[0]))


if __name__ == "__main__":
    p = parser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--refs", type=Path, required=True)
    p.add_argument("--supplement", type=Path, required=True)
    args = p.parse_args()
    build(args.registry, load(args.registry, args.tool), args.refs, args.supplement, args.out)
