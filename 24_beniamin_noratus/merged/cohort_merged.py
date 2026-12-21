"""Resolve the public registry and the regional addition to a unique historical roster."""

import argparse
from collections import Counter
import csv
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
sys.path.insert(0, str(HERE.parent / "subnetwork"))
from cases import BASE, CASE, PRIMARY, TRIOS, PRIOR, digest, read, require, write  # noqa: E402, F401
from armenia import ANNO, IND, ROOT, TOOL, check, damage, dates, pins  # noqa: E402, F401
from cohort_east import GENO, SNP  # noqa: E402, F401

RELEASE = "ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175"
GRAPH = "011fa7aac661179587bb12c59932c3cb00dd75b3a671a6bb324a131e82448cc3"
REGION = "ec6e681f9d6f4e0156d17238262997766826cc40b83cdcfc67644f4ad55ff0cf"
BASELINE = "bcaffc908fda4d8d0063a069752a21e1d5c751f6"
OLDER = ROOT / "09_network_bridges/outputs/people.tsv"
ISLANDS = ROOT / "02_pacific/network/outputs"
SWEEP = ROOT / "22_network_sweep/outputs/matches.tsv"
TREES = ROOT / "21_lineage_branches/outputs/projection.jsonl"
ADDITION = "additional/adna-cross-site-kinship/14_south_caucasus/armenia.jsonl"
TARREGA = {"ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ13"}
FITS = {"mediterranean": 80, "middle_east": 137, "pacific": 120, "jewish": 373}


def records(path):
    return [json.loads(s) for s in path.read_text(encoding="utf-8").splitlines()]


def registry(release):
    require(
        digest(release / "checksums.tsv") == RELEASE and digest(release / "merged.jsonl") == GRAPH,
        "Union digest",
    )
    for row in read(release / "checksums.tsv"):
        require(digest(release / row["file"]) == row["sha256"], row["file"])
    require(digest(release / ADDITION) == REGION == digest(BASE / "panel.jsonl"), "Regional panel")

    def people(path):
        rows = [r for r in records(path) if r["kind"] == "person"]
        require(
            not any(r["reserved"] for r in rows) and len({r["id"] for r in rows}) == len(rows),
            "IDs",
        )
        return {r["id"]: r for r in rows}

    primary = people(release / "merged.jsonl")
    local = people(BASE / "panel.jsonl")
    shared = primary.keys() & local.keys()
    require(
        len(primary) == 763
        and len(local) == 121
        and shared == people(release / "lake_sevan.jsonl").keys()
        and len(shared) == 52,
        "Study overlap",
    )
    for k in shared:
        require(
            all(
                primary[k][f] == local[k][f]
                for f in ("master_id", "assay", "site", "date", "mean_ce", "root")
            ),
            "Lake Sevan " + k,
        )
    reviewed = read(release / "identities.tsv")
    require(
        len(reviewed) == 5
        and {r["id"] for r in reviewed} == {k for k, r in primary.items() if len(r["networks"]) > 1}
        and all(
            r["master_id"] == primary[r["id"]]["master_id"]
            and set(r["networks"].split(",")) == set(primary[r["id"]]["networks"])
            for r in reviewed
        ),
        "Shared identities",
    )
    return primary, local


def prepare(archive, release, out):
    primary, local = registry(release)
    graph = primary | local
    for r in pins():
        if r["input_id"] in (ANNO, IND):
            check(archive / r["input_id"], r)
    with (archive / IND).open() as f:
        ids = [s.split()[0] for s in f]
        index = {k: i for i, k in enumerate(ids)}
    require(len(index) == len(ids) and graph.keys() - index.keys() == TARREGA, "Index coverage")
    with (archive / ANNO).open(newline="", encoding="utf-8") as f:
        raw = [[v.strip() for v in r] for r in csv.reader(f, delimiter="\t") if r[0] in graph]
    metadata = {r[0]: r for r in raw}
    require(
        len(raw) == len(metadata) == 826 and graph.keys() - metadata.keys() == TARREGA,
        "Archive coverage",
    )
    old = {p["genetic_id"]: p for p in read(OLDER)}
    armenia = {r["genetic_id"]: r for r in read(BASE / "people.tsv") if r["group"] != "lower"}
    require(armenia.keys() == local.keys(), "Regional sample")
    people = {}
    for k, t in graph.items():
        name = t["master_id"]
        panels = primary[k]["networks"] if k in primary else []
        require(name not in people and name != "R11655", "Duplicate or excluded person")
        group = "armenia" if k in local else next(x for x in FITS if x in panels)
        if k in TARREGA:
            r = old[k]
            require(
                r["master_id"] == name
                and t["date"] == r["full_date"]
                and float(t["mean_ce"]) == 1348,
                "Tàrrega",
            )
            fields = dict(
                source_row="..",
                locality=r["site"],
                country=r["country"],
                skeletal_code=r["skeletal_code"],
                libraries="..",
                sex=r["sex"],
                mt=r["mt_haplo"] or "..",
                y=r["y_haplo"] or "..",
                labels=r["aadr_family_rel"],
                assay=r["assay"],
                quality=r["review"],
                warning=r["warning"],
                damage="..",
                markers="..",
                publication=r["pub"],
                source=r["source"],
                basis="historical",
                early=1348,
                late=1348,
            )
        else:
            r = metadata[k]
            if name in ("R11536", "R11675"):
                require(r[36] == "..", "Review manual Y annotation")
            require(
                name == r[2]
                and t["date"] == r[12]
                and float(t["mean_ce"]) == 1950 - float(r[10])
                and r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS"))
                and r[9] != "Modern"
                and t.get("site", r[15]) == r[15],
                "Metadata " + k,
            )
            if k in armenia:
                p = armenia[k]
                require(
                    [
                        p[f]
                        for f in (
                            "master_id",
                            "skeletal_code",
                            "sex",
                            "mt",
                            "y",
                            "family_labels",
                            "libraries",
                        )
                    ]
                    == [r[j] for j in (2, 3, 30, 38, 34, 31, 45)],
                    "Regional identity " + k,
                )
            lo, hi = dates(r[12])
            fields = dict(
                source_row=index[k],
                locality=r[15],
                country=r[16],
                skeletal_code=r[3],
                libraries=r[45],
                sex=r[30],
                mt=r[38],
                y=r[34],
                labels=r[31],
                assay=r[21],
                quality=r[47],
                warning=r[48],
                damage=int(damage(r)),
                markers=r[26],
                publication=r[5],
                source=r[7],
                basis=r[9],
                early=lo,
                late=hi,
            )
        people[name] = dict(
            master_id=name,
            genetic_id=k,
            group=group,
            networks=",".join(panels) or "..",
            case=int(name in CASE),
            date=t["date"],
            **fields,
            family=armenia[k]["family"] if k in local else name,
            representative=armenia[k]["representative"] if k in local else "1",
        )
    people = dict(sorted(people.items()))
    skeletons = [
        (r["locality"], r["skeletal_code"].casefold())
        for r in people.values()
        if r["skeletal_code"] not in ("", "..")
    ]
    libs = [
        s.strip()
        for r in people.values()
        for s in r["libraries"].split(",")
        if s.strip() not in ("", "..")
    ]
    require(
        len(set(skeletons)) == len(skeletons) and len(set(libs)) == len(libs),
        "Repeat library or skeleton",
    )
    require(len(people) == 832 and sum(p["case"] for p in people.values()) == 7, "Union census")
    write(out, "people", people.values())
    inputs = list(pins())
    for root, files, version in [
        (
            ROOT,
            [
                p.relative_to(ROOT)
                for p in (
                    OLDER,
                    ISLANDS / "people.tsv",
                    ISLANDS / "identity.tsv",
                    ISLANDS / "relationships.tsv",
                    SWEEP,
                    TREES,
                    BASE / "panel.jsonl",
                    BASE / "evidence.jsonl",
                    BASE / "dates.tsv",
                    BASE / "people.tsv",
                    BASE / "relationships.tsv",
                    BASE / "dependencies.tsv",
                    HERE.parent / "subnetwork/outputs/case.jsonl",
                    PRIOR / "kinship_code.tsv",
                    BASE / "review.tsv",
                )
            ],
            "adna-cross-site-kinship " + BASELINE,
        ),
        (
            release,
            [
                "checksums.tsv",
                "merged.jsonl",
                "identities.tsv",
                "context/merged/pedigrees.jsonl",
                "context/merged/lineages.jsonl",
                ADDITION,
            ],
            "genetic-networks " + RELEASE,
        ),
    ]:
        for rel in files:
            f = root / rel
            inputs.append(
                dict(
                    input_id=str(rel),
                    public_source_accession=version,
                    size_bytes=f.stat().st_size,
                    sha256=digest(f),
                )
            )
    write(out, "inputs", inputs)
    write(out, "plan", plan(people))


def plan(people):
    source = {
        r["master_id"]: (float(r["source_early"]), float(r["source_late"]))
        for r in read(BASE / "dates.tsv")
    }
    for a, b in product(sorted(CASE), [k for k, r in people.items() if r["group"] != "armenia"]):
        left, right = people[a], people[b]

        def gap(dates):
            return max(0.0, float(right["early"]) - dates[1], dates[0] - float(right["late"]))

        published = gap(source[a])
        archive = gap((float(left["early"]), float(left["late"])))

        def band(x):
            return (
                "overlap"
                if x == 0
                else "1-100"
                if x <= 100
                else "101-280"
                if x <= 280
                else "over280"
            )

        yield dict(
            case=a,
            other=b,
            fit=right["group"],
            memberships=right["networks"],
            available=int(b not in TARREGA),
            source_gap=published,
            archive_gap=archive,
            source_band=band(published),
            archive_band=band(archive),
        )


def controls():
    rows = {
        (r["a"], r["b"]): (
            "held"
            if r["group"] == "between"
            else "first"
            if r["recorded"].startswith("1.")
            else "second_third"
        )
        for r in read(BASE / "relationships.tsv")
        if r["group"] != "lower"
    }
    for name in PRIMARY:
        a, b, c = TRIOS[name]
        rows[tuple(sorted((b, c)))] = "weaker"
    rows[tuple(sorted(TRIOS["tomb1_extra"][:2]))] = "extra"
    require(
        Counter(rows.values())
        == {"first": 6, "second_third": 6, "held": 2, "weaker": 2, "extra": 1},
        "Controls",
    )
    return rows


def panel(people, name):
    selected = {
        k: r
        for k, r in people.items()
        if r["group"] == "armenia" or (name in r["networks"].split(",") and k not in TARREGA)
    }
    outside = set(selected) - {k for k, r in selected.items() if r["group"] == "armenia"}
    targets = sorted([tuple(sorted((a, b))) for a, b in product(CASE, outside)] + list(controls()))
    require(
        len(selected) == 121 + FITS[name]
        and len(set(targets)) == len(targets) == 7 * FITS[name] + 17,
        "Fit cardinality",
    )
    return selected, targets


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for f in ("archive", "release", "out"):
        parser.add_argument("--" + f, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    prepare(**vars(args))
