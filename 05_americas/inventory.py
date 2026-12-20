"""Prepare Study 5 from two public AADR metadata files. No genotype input."""
import argparse
import csv
import hashlib
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path

SOURCE = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
ANNO = "v66.p1_1240K.aadr.PUB.anno"
IND = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
PINS = {
    ANNO: (13443726, "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a"),
    IND: (1017856, "90f4afa19115bcbacc65ad5c4cf149a80cf8b9cd7d622cf0591da64ff0e3fe8b"),
}
# Political entities represented in this release. These strata describe locations only.
REGIONS = {
    "North incl Greenland": ("Canada", "Greenland", "USA"),
    "Mexico and Central America": ("Mexico", "Belize", "Honduras", "Panama"),
    "Caribbean islands": ("Bahamas", "Barbados", "Cuba", "Curacao", "Dominican Republic",
                          "Guadeloupe", "Haiti", "Puerto Rico", "Saint Lucia", "Sint Maarten"),
    "South America": ("Argentina", "Bolivia", "Brazil", "Chile", "Colombia", "Paraguay",
                      "Peru", "Uruguay", "Venezuela"),
}
REGION = {name: region for region, names in REGIONS.items() for name in names}
PANELS = ("caribbean_400_999", "caribbean_1000_1491", "santiago_1492_1700", "mexico_colonial")
MEXICO = {
    "https://doi.org/10.15184/aqy.2022.79": "Campeche (Yucatan, Campeche)",
    "https://doi.org/10.1016/j.cub.2020.04.002":
        "San José de los Naturales Royal Hospital mass burial (Mexico City)",
}
DATE = re.compile(r"^(\d+)\s*(?:cal)?(BCE|CE)?\s*[-–]\s*(\d+)\s*(?:cal)?(BCE|CE)\b")
FAMILY_DATE = re.compile(r"tether|relative|family|kinship|sibling|father|mother|brother|sister", re.I)


def write(path, records):
    rows = list(records)
    with path.open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def manifest():
    return [dict(input_id=name, public_source_accession=SOURCE, size_bytes=size, sha256=digest)
            for name, (size, digest) in PINS.items()]


def date_range(description, mean):
    """Read the first reported range only. A BCE year is negative in these columns."""
    match = DATE.match(description)
    if not match:
        return "NA", "NA", "unparsed"
    a, era, b, end_era = match.groups()
    start = -int(a) if (era or end_era) == "BCE" else int(a)
    end = -int(b) if end_era == "BCE" else int(b)
    if start > end:
        return "NA", "NA", "reversed"
    if not start <= mean <= end:
        return start, end, "mean_outside"
    return start, end, "ok"


def date_basis(method):
    if FAMILY_DATE.search(method):
        return "relative"
    return "direct" if method.startswith("Direct") else "context"


def calendar_band(year):
    if year < 1:
        return "before_1"
    if year < 1000:
        return "1_999"
    if year < 1492:
        return "1000_1491"
    if year <= 1700:
        return "1492_1700"
    return "after_1700"


def panel(p):
    # These are disjoint planning rosters. Never infer local contact from a mean date.
    if p["country"] == "Mexico" and MEXICO.get(p["doi"]) == p["locality"]:
        return "mexico_colonial"
    if (p["country"] == "Argentina" and "Santiago del Estero Province" in p["locality"]
            and p["mean_band"] == "1492_1700"):
        return "santiago_1492_1700"
    if p["region"] == "Caribbean islands" and p["date_check"] == "ok":
        if 400 <= p["start_year"] <= p["end_year"] < 1000:
            return "caribbean_400_999"
        if 1000 <= p["start_year"] <= p["end_year"] < 1492:
            return "caribbean_1000_1491"
    return "none"


def location_check(lat, lon):
    try:
        x, y = float(lat), float(lon)
    except ValueError:
        return "missing"
    return "in_bounds" if -60 <= x <= 85 and -180 <= y <= -10 else "review"


def exclusion(r, indices):
    if r[16] == "USA" and any(name in r[15] for name in ("Saipan", "Guam", "Hawaii")):
        return "outside_americas"
    if r[0] not in indices or r[2] in ("", "..", "n/a"):
        return "no_identifier"
    if not r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
        return "assessment"
    if not r[26].isdigit() or int(r[26]) < 15000:
        return "coverage"
    return ""


def person(r, index):
    year = 1950 - float(r[10])
    lo, hi, status = date_range(r[12], year)
    p = dict(master_id=r[2], genetic_id=r[0], source_row=index, region=REGION[r[16]],
             country=r[16], locality=r[15], location_check=location_check(r[17], r[18]),
             mean_bp=r[10], mean_year=f"{year:g}", mean_band=calendar_band(year),
             start_year=lo, end_year=hi, date_check=status, date_basis=date_basis(r[9]),
             full_date=r[12], date_method=r[9], snps_1240k=int(r[26]), assessment=r[47],
             damage=int("_d." in r[0] or "_pmd" in r[0]), data_type=r[21],
             first_publication=r[5], doi=r[7], skeletal_code=r[3])
    p["panel"] = panel(p)
    return p


def separation(x, y):
    """Distance between nearest bounds in calendar years, zero for overlapping ranges."""
    if x["date_check"] != "ok" or y["date_check"] != "ok":
        return "NA"
    a = min(x["end_year"], y["end_year"])
    b = max(x["start_year"], y["start_year"])
    return max(0, b - a - int(a < 0 < b))


def annotations(assays, people):
    # A family entry can survive on an alternative assay only. Count each unordered
    # pair once, preserving conflicting labels and the assays that supplied them.
    labels, witnesses = defaultdict(set), defaultdict(set)
    for row in assays:
        if row["master_id"] not in people:
            continue
        for token in row["family"].replace(";", ",").split(","):
            if token.strip() in ("", ".."):
                continue
            label, a, b = (t.strip() for t in token.rsplit(":", 2))
            if row["master_id"] not in (a, b) or a == b:
                raise ValueError(f"Review family entry {token}")
            key = tuple(sorted((a, b)))
            labels[key].add(label)
            witnesses[key].add(row["genetic_id"])
    for a, b in sorted(labels):
        both = a in people and b in people
        different = int(site(people[a]) != site(people[b])) if both else "NA"
        gap = separation(people[a], people[b]) if both else "NA"
        bases = [people[k]["date_basis"] if k in people else "NA" for k in (a, b)]
        yield dict(master_a=a, master_b=b, labels="|".join(sorted(labels[a, b])),
                   both_in_roster=int(both), different_locality=different,
                   date_basis_a=bases[0], date_basis_b=bases[1], gap_years=gap,
                   from_assays="|".join(sorted(witnesses[a, b])))


def site(p):
    return p["country"], p["locality"]


def counts(rows, links):
    members = {p["master_id"] for p in rows}
    known = [r for r in links if r["master_a"] in members and r["master_b"] in members]
    return dict(people=len(rows), localities=len({site(p) for p in rows}),
                direct=sum(p["date_basis"] == "direct" for p in rows),
                relative=sum(p["date_basis"] == "relative" for p in rows),
                mean_1492_1700=sum(p["mean_band"] == "1492_1700" for p in rows),
                within_1492_1700=sum(p["date_check"] == "ok" and
                                     1492 <= p["start_year"] <= p["end_year"] <= 1700 for p in rows),
                annotated_pairs=len(known),
                annotated_across_localities=sum(r["different_locality"] for r in known))


def coverage(people, links):
    groups = defaultdict(list)
    for p in people:
        groups[p["region"], p["country"], p["mean_band"]].append(p)
    for (reg, country, band), rows in sorted(groups.items()):
        yield dict(region=reg, country=country, mean_band=band, **counts(rows, links))


def reference_limits(members, links):
    """Optimistic ceilings before matching, with and without archive family exclusions."""
    groups = {m: {m} for m in members}
    for link in links:
        a, b = link["master_a"], link["master_b"]
        if a in groups and b in groups:
            merged = groups[a] | groups[b]
            for m in merged:
                groups[m] = merged
    n = len(groups)
    k = len({min(group) for group in groups.values()})
    # A focal pair can use just one component when a nonsingleton exists.
    excluded = 1 if k < n else 2
    return dict(max_reference_pairs=(n - 2) // 2, archive_components=k,
                max_if_archive_families=(k - excluded) // 2)


def summarize(people, links):
    for name in PANELS:
        group = [p for p in people if p["panel"] == name]
        if not group or any(p["date_check"] != "ok" for p in group):
            raise ValueError(f"Review dates in {name}")
        across = overlap = direct_overlap = 0
        for x, y in combinations(group, 2):
            if site(x) != site(y):
                across += 1
                if separation(x, y) == 0:
                    overlap += 1
                    direct_overlap += x["date_basis"] == y["date_basis"] == "direct"
        yield dict(panel=name, **counts(group, links), pairs=len(group)*(len(group)-1)//2,
                   across_localities=across, across_with_overlap=overlap,
                   across_with_direct_overlap=direct_overlap,
                   **reference_limits([p["master_id"] for p in group], links))


def inventory(source, out):
    for name, (size, digest) in PINS.items():
        path = source / name
        if path.stat().st_size != size or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Wrong release or damaged file {name}")
    with (source / IND).open(encoding="utf-8") as stream:
        ids = [line.split()[0] for line in stream]
    indices = {gid: i for i, gid in enumerate(ids)}
    if len(indices) != len(ids):
        raise ValueError("Repeated 2M identifier")

    assays, selected = [], {}
    with (source / ANNO).open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        next(reader)
        for row in reader:
            if row[16].strip() not in REGION:
                continue
            r = [s.strip() for s in row]
            if float(r[10]) <= 0:
                continue
            reason = exclusion(r, indices)
            assays.append(dict(master_id=r[2], genetic_id=r[0], country=r[16],
                               snps_1240k=r[26], assessment=r[47], family=r[31], status=reason))
            if reason:
                continue
            old = selected.get(r[2])
            if old is None or (-int(r[26]), r[0]) < (-int(old[26]), old[0]):
                selected[r[2]] = r
    for a in assays:
        if not a["status"]:
            a["status"] = "primary" if selected[a["master_id"]][0] == a["genetic_id"] else "alternate"
    people = {key: person(row, indices[row[0]]) for key, row in sorted(selected.items())}
    links = list(annotations(assays, people))
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Choose a new or empty output directory")
    write(out / "inputs.tsv", manifest())
    write(out / "assays.tsv", sorted(assays, key=lambda a: (a["master_id"], a["genetic_id"])))
    write(out / "people.tsv", people.values())
    write(out / "relations.tsv", links)
    write(out / "coverage.tsv", coverage(people.values(), links))
    write(out / "panels.tsv", summarize(people.values(), links))
    for name in PANELS:
        write(out / f"{name}.tsv", (
            dict(genetic_id=p["genetic_id"], master_id=p["master_id"], role="PRIMARY",
                 source_row=p["source_row"], damage=p["damage"])
            for p in people.values() if p["panel"] == name))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, required=True, help="Directory with the two public metadata files")
    cli.add_argument("--out", type=Path, required=True, help="New or empty directory")
    args = cli.parse_args()
    inventory(args.source, args.out)
