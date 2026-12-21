"""Prepare the five Iron Age profiles alongside the fixed Study 24 comparison groups."""

import argparse
import csv
from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT = HERE / "outputs"
OLD = HERE.parent / "bronze_age/outputs"
PREV = ROOT / "24_beniamin_noratus/merged"
UNION = PREV / "outputs"
sys.path.insert(0, str(PREV))
from cohort_merged import (  # noqa: E402, F401
    BASE,
    FITS,
    TARREGA,
    CASE,
    TRIOS,
    ANNO,
    IND,
    SNP,
    GENO,
    pins,
    read,
    write,
    check,
    digest,
    damage,
    dates,
    controls,
    require,
    records,
    TREES,
    RELEASE,
    registry,
)

ADD = {"ASH008", "ASH087", "ASH135", "I4517", "I2201"}
NAMES = {"local": 73, **{k: 126 + n for k, n in FITS.items()}}
BREF = ROOT / "21_lineage_branches/outputs/inputs.tsv"
PRIOR_INPUTS = (
    UNION / "people.tsv",
    UNION / "inputs.tsv",
    PREV / "identity_review.tsv",
    BASE / "dates.tsv",
    BASE / "relationships.tsv",
    BASE / "dependencies.tsv",
    OLD / "people.tsv",
    OLD / "controls.tsv",
    OLD / "panel.jsonl",
    OLD / "evidence.jsonl",
    TREES,
    BREF,
)
BASELINE = "dac05b3"


def bronze():
    return {r["master_id"]: r for r in read(OLD / "people.tsv") if r["region"] == "Bronze"}


def assemble(archive, out):
    for p in pins():
        if p["input_id"] in (ANNO, IND):
            check(archive / p["input_id"], p)
    with (archive / IND).open() as f:
        ind = {line.split()[0]: i for i, line in enumerate(f)}
    prior = {r["master_id"]: r for r in read(UNION / "people.tsv")}
    existing = {r["genetic_id"]: k for k, r in prior.items()}
    require(len(existing) == 832, "Study 24 identities")
    additions = {}
    manual = {}
    with (archive / ANNO).open(encoding="utf-8", newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            r = [s.strip() for s in row]
            if r[0] in existing:
                k = existing[r[0]]
                p = prior[k]
                require(
                    (r[2], r[3], r[30], r[34], r[38], r[45], r[47], r[48])
                    == tuple(
                        p[s]
                        for s in (
                            "master_id",
                            "skeletal_code",
                            "sex",
                            "y",
                            "mt",
                            "libraries",
                            "quality",
                            "warning",
                        )
                    ),
                    "Prior identity " + k,
                )
                manual[k] = r[36]
            if r[16] not in ("Israel", "Lebanon", "Jordan", "Syria") or r[9] == "Modern":
                continue
            mean = 1950 - float(r[10])
            if not -1200 < mean <= -900:
                continue
            k = r[2]
            # Every assay in this exact interval passes. Stop for review if a new input changes that.
            require(
                k in ADD
                and k not in prior
                and k not in additions
                and r[0] in ind
                and r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS"))
                and int(r[26]) >= 50000
                and not damage(r)
                and r[31] == "..",
                "Review cohort " + k,
            )
            lo, hi = dates(r[12])
            manual[k] = r[36]
            additions[k] = dict(
                master_id=k,
                genetic_id=r[0],
                group="iron",
                networks="mediterranean",
                case=0,
                date=r[12],
                source_row=ind[r[0]],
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
                damage=0,
                markers=r[26],
                publication=r[5],
                source=r[7],
                basis=r[9],
                early=lo,
                late=hi,
                family=k,
                representative=1,
            )
            require(r[0] == k + ".AG" and lo <= mean <= hi, "Archive interval")
            additions[k]["mean_ce"] = mean
    require(set(additions) == ADD and len(manual) == 831, "Archive coverage")
    full = prior | additions
    for k, r in full.items():
        r["y_manual"] = manual.get(k, "..")
        r.setdefault("mean_ce", "..")
    roster = dict(sorted(full.items()))
    check_people(roster)
    write(out, "people", roster.values())
    write(out, "additions", [roster[k] for k in sorted(ADD)], list(next(iter(roster.values()))))
    write(out, "plan", plan(roster))


def check_people(people):
    ids = [p["genetic_id"] for p in people.values()]
    sites = [
        (p["locality"], p["skeletal_code"].casefold())
        for p in people.values()
        if p["skeletal_code"] not in ("..", "")
    ]
    libs = [
        s.strip()
        for p in people.values()
        for s in p["libraries"].split(",")
        if s.strip() not in ("..", "")
    ]
    require(
        len(set(ids)) == len(people) == 837
        and len(set(sites)) == len(sites)
        and len(set(libs)) == len(libs),
        "New identity collision",
    )
    require({k for k, r in people.items() if r["group"] == "iron"} == ADD, "Additions")
    require({k for k, r in people.items() if r["case"] in (1, "1")} == CASE, "Armenian case group")


def comparisons(others):
    return sorted(
        [tuple(sorted((i, j))) for i, j in product(ADD, set(others) - ADD)]
        + list(combinations(sorted(ADD), 2))
    )


def positive(fit):
    if fit == "local":
        return {(r["a"], r["b"]): r["degree"] for r in read(OLD / "controls.tsv")}
    return {
        pair: role for pair, role in controls().items() if role in ("first", "second_third", "held")
    }


def panel(people, fit):
    if fit == "local":
        early = bronze()
        sample = {
            k: (r | {f: early[k][f] for f in ("family", "representative")}) if k in early else r
            for k, r in people.items()
            if k in early or k in ADD
        }
    else:
        sample = {
            k: r
            for k, r in people.items()
            if k not in TARREGA
            and (r["group"] in ("armenia", "iron") or fit in r["networks"].split(","))
        }
    pairs = sorted(comparisons(sample) + list(positive(fit)))
    require(
        len(sample) == NAMES[fit]
        and len(set(pairs))
        == len(pairs)
        == 5 * (len(sample) - 5) + 10 + (8 if fit == "local" else 14),
        "Fit " + fit,
    )
    return sample, pairs


def plan(people):
    earlier = bronze()
    case_dates = {r["master_id"]: r for r in read(BASE / "dates.tsv") if r["master_id"] in CASE}
    for a, b in comparisons(people):
        x, y = (a, b) if a in ADD else (b, a)
        left, right = people[x], people[y]
        fit = (
            "local"
            if y in earlier or y in ADD
            else "mediterranean"
            if right["group"] == "armenia"
            else right["group"]
        )

        def gap(p, q):
            return max(0.0, float(left["early"]) - float(q), float(p) - float(left["late"]))

        d = gap(right["early"], right["late"])
        source = (
            d if y not in CASE else gap(case_dates[y]["source_early"], case_dates[y]["source_late"])
        )
        yield dict(
            a=a,
            b=b,
            new=x,
            other=y,
            site=right["locality"].split(" (")[0],
            case=right["case"],
            fit=fit,
            available=int(y not in TARREGA),
            archive_gap=d,
            source_gap=source,
            band="overlap"
            if source == 0
            else "1-100"
            if source <= 100
            else "101-280"
            if source <= 280
            else "over280",
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    assemble(args.archive, args.out)
