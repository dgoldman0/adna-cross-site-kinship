"""Verify the Study 5 metadata offline, optionally rebuilding it from public sources."""
import argparse
import csv
import hashlib
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import inventory

OUT = Path(__file__).resolve().parent / "outputs"
# People, localities, direct dates, relative-based dates, recorded pairs, recorded
# pairs across labels, all pairs across labels, overlapping and direct overlaps.
EXPECTED = {
    "caribbean_400_999": (35, 14, 30, 4, 7, 2, 521, 235, 141),
    "caribbean_1000_1491": (102, 27, 87, 8, 12, 0, 4559, 2032, 1176),
    "santiago_1492_1700": (42, 16, 9, 3, 4, 3, 774, 774, 35),
    "mexico_colonial": (13, 2, 5, 0, 0, 0, 30, 21, 5),
}
# Pin descriptive and identity fields which cannot be derived from other tables offline.
PINS = {
    "people": "e44c8594166ede7d99599141f1256265266f50bed0e4e193a4f084b6230d1655",
    "assays": "c32f1eec1001d248edfa115d83bb4037c4173f18a26ac8df8b780a87d3fc636c",
}


def check(ok, error):
    if not ok:
        raise ValueError(error)


def read(name):
    with (OUT / (name + ".tsv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def as_text(rows):
    return [{k: str(v) for k, v in row.items()} for row in rows]


def check_inputs():
    check(read("inputs") == as_text(inventory.manifest()), "Release manifest changed")
    for name, digest in PINS.items():
        check(hashlib.sha256((OUT / (name+".tsv")).read_bytes()).hexdigest() == digest, name)
    assays = read("assays")
    check(len({r["genetic_id"] for r in assays}) == len(assays) == 1295, "Assay count")
    check(Counter(a["status"] for a in assays) ==
          dict(primary=1014, alternate=60, assessment=126, coverage=47, outside_americas=48),
          "Selection counts")
    eligible = defaultdict(list)
    for a in assays:
        if a["status"] in ("primary", "alternate"):
            check(int(a["snps_1240k"]) >= 15000 and a["assessment"].upper() in
                  {"PASS", "MERGE_PASS", "PROVISIONAL_PASS"}, a)
            eligible[a["master_id"]].append((-int(a["snps_1240k"]), a["genetic_id"]))
    rows = read("people")
    people = {r["master_id"]: r for r in rows}
    check(len(rows) == len(people) == len({r["source_row"] for r in rows}) == 1014, "People")
    check({m: p["genetic_id"] for m, p in people.items()} ==
          {m: min(group)[1] for m, group in eligible.items()}, "Assay ranking")
    check(len({inventory.site(p) for p in rows}) == 338, "Locality count")
    check(Counter(p["location_check"] for p in rows) ==
          dict(in_bounds=1005, missing=6, review=3), "Coordinate flags")
    check(not any("Saipan" in p["locality"] or "Guam" in p["locality"] for p in rows),
          "Pacific locality")
    for p in rows:
        mean = 1950 - float(p["mean_bp"])
        check(mean == float(p["mean_year"]) and mean < 1950, p["master_id"])
        lo, hi, state = inventory.date_range(p["full_date"], mean)
        check((str(lo), str(hi), state) == (p["start_year"], p["end_year"], p["date_check"]),
              p["master_id"])
        p.update(start_year=lo, end_year=hi)
        check(inventory.panel(p) == p["panel"], p["master_id"])
    return assays, people


def check_dates(people):
    check(inventory.date_range("740-680 calBCE", -700) == (-740, -680, "ok"), "BCE")
    check(inventory.date_range("30 BCE - 35 CE", 2) == (-30, 35, "ok"), "Mixed eras")
    check(inventory.date_range("undated", 2)[2] == "unparsed", "Missing date")
    check([inventory.calendar_band(k) for k in (1491, 1492, 1700, 1701)] ==
          ["1000_1491", "1492_1700", "1492_1700", "after_1700"], "Boundary inclusion")
    check({m for m, p in people.items() if p["date_check"] != "ok"} == {"19651", "I5456"},
          "Date review")
    check(people["SJN003"]["mean_band"] == "1000_1491" and
          people["SJN003"]["panel"] == "mexico_colonial", "Mexico City context")
    check(Counter(p["mean_band"] for p in people.values()) ==
          {"before_1": 222, "1_999": 273, "1000_1491": 382, "1492_1700": 95,
           "after_1700": 42}, "Mean bands")
    check(Counter((p["start_year"] < 1492, p["end_year"] > 1700) for p in people.values()
                  if p["mean_band"] == "1492_1700") ==
          {(True, False): 56, (False, False): 23, (True, True): 15, (False, True): 1},
          "Uncertain ranges")


def check_links(assays, people):
    links = list(inventory.annotations(assays, people))
    check(as_text(links) == read("relations"), "Family entries")
    both = {(r["master_a"], r["master_b"]): r for r in links if r["both_in_roster"]}
    check(len(both) == 103 and len(links) == 116, "Link totals")
    check(sum(r["different_locality"] for r in both.values()) == 8, "Across localities")
    check(both["CO001", "CO154"]["gap_years"] == 513, "Peruvian chronology")
    check(both["I12358", "I12360"]["labels"] == "1.5d|2.5d", "Conflicting labels")
    check(any(r["master_a"] == "YCH017" and r["master_b"] == "YCH042" and
              "YCH017_alt1.AG" in r["from_assays"] and not r["both_in_roster"] for r in links),
          "Alternate assay annotation")
    check(read("coverage") == as_text(inventory.coverage(people.values(), links)), "Coverage")
    check(read("panels") == as_text(inventory.summarize(people.values(), links)), "Panels")
    return both


def check_panels(people, links):
    limits = {"caribbean_400_999": (16, 29, 14), "caribbean_1000_1491": (50, 91, 45),
              "santiago_1492_1700": (20, 38, 18), "mexico_colonial": (5, 13, 5)}
    for row in read("panels"):
        check(tuple(int(row[k]) for k in ("max_reference_pairs", "archive_components",
                                          "max_if_archive_families")) == limits[row["panel"]],
              "Available comparison pairs")
    seen = set()
    for name, expected in EXPECTED.items():
        group = [p for p in people.values() if p["panel"] == name]
        fields = ("genetic_id", "master_id", "source_row", "damage")
        check(read(name) == [dict(role="PRIMARY", **{k: p[k] for k in fields}) for p in group], name)
        ids = {p["master_id"] for p in group}
        check(seen.isdisjoint(ids), "Overlapping rosters")
        seen.update(ids)
        known = [r for (a, b), r in links.items() if a in ids and b in ids]
        across = [(a, b) for a, b in combinations(group, 2) if inventory.site(a) != inventory.site(b)]
        overlap = [(a, b) for a, b in across if
                   a["start_year"] <= b["end_year"] and b["start_year"] <= a["end_year"]]
        actual = (len(ids), len({inventory.site(p) for p in group}),
                  sum(p["date_basis"] == "direct" for p in group),
                  sum(p["date_basis"] == "relative" for p in group),
                  len(known), sum(r["different_locality"] for r in known), len(across), len(overlap),
                  sum(a["date_basis"] == b["date_basis"] == "direct" for a, b in overlap))
        check(actual == expected, (name, actual))
        if name == "santiago_1492_1700":
            check(all({r["date_basis_a"], r["date_basis_b"]} == {"direct", "relative"}
                      for r in known if r["different_locality"]), "Dependent dates")
    check(len(seen) == 192, "Roster total")


def main(source):
    assays, people = check_inputs()
    check_dates(people)
    links = check_links(assays, people)
    check_panels(people, links)
    print("Verified 1,014 people, 338 locality labels, 103 recorded pairs and four separate rosters.")
    if source:
        with TemporaryDirectory() as tmp:
            inventory.inventory(source, Path(tmp))
            files = {p.name for p in Path(tmp).iterdir()}
            check(files == {p.name for p in OUT.glob("*.tsv")} and len(files) == 10, "Tables")
            for name in files:
                check((Path(tmp) / name).read_bytes() == (OUT / name).read_bytes(), name)
        print("All ten tables match a fresh public metadata extract byte for byte.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, help="Optional directory with the two original AADR files")
    main(cli.parse_args().source)
