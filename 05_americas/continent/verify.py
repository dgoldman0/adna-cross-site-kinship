"""Verify the expanded public sweep offline, optionally checking compute-host inputs."""
import argparse
import math
import sys
from collections import Counter
from pathlib import Path

from cohorts import CLEAN, HERE, INVENTORY, OUT, PREVIOUS, REGIONS, REPEATS, SIZES, SWEEP, WORK
from cohorts import check_roster, read
from comparison import origin, pairs, recovery, results, retain, sites
from explorer import render
from publications import SOURCES
from summaries import common, context, details, key

sys.path.insert(0, str(HERE.parent))
from sweep.verify import check, coverage, digest, indexed, intervals_and_ranks
from sweep.verify import PINS as PREVIOUS_PINS

PINS = {
    "people": "f23ac5bc77eb9136cf5e9e73375b522e598155137fdbd1249f6e8303837bbfce",
    "identity": "1422b929539cffeb353a37733363b6054b3245e620e2943a231bf55f3b5c9e78",
    "controls": "3de172638e86d74d99b3904195743904eb3217e81c0948287ea46fc7029b2a3f",
    "inputs": "c70982d1d136f165a5664ba792416838f48ebf541d53947a00d4846af6286fa1",
    "published": "fa7c038dde8e8b0649ec4af82f268344ea5c22f79f518246a03374c3e9ea0989",
    "public_sources": "4baee529a2d48928068e2c4b9797122149abd24d5b0415cd4ed7a2efd3d5064b",
    "status": "ee67f790689ecee9f5a4384b69e9cc0121bbeaa71e13dcda7ebade0f58b0a384",
    "evidence": "e86e521cb425f2bd8dd47a00209ca0a7f5c7a1eb1ae8aab140093159e45187f2",
    "profiles": "bc214901f2da7ada4bfea154fd33d2d558d435a45afbba90e854f90f730c9774",
    "starts": "20013f11c96a4edcd7f2593e7c9a2008c8592b365be88649bfedb768a2985a9e",
}


def verify_inputs(folder):
    for name, sha in PINS.items():
        check(digest(OUT / (name + ".tsv")) == sha, name)
    check(read("inputs", OUT) == read("inputs", PREVIOUS), "Source release")
    for name in ("people", "controls", "status", "evidence", "starts"):
        check(digest(PREVIOUS / (name + ".tsv")) == PREVIOUS_PINS[name], "Earlier " + name)
    check(digest(PREVIOUS / "recurrence.tsv") ==
          "17811e365a1e128a11420e48504f71385d96ecb20ebf34b4427be97b296b456f",
          "Earlier recurrence table")
    for row in read("inputs", OUT) + read("public_sources", OUT):
        name = row["input_id"]
        if name.endswith(".tsv"):
            path = INVENTORY / name
        elif folder:
            if name in SOURCES:
                path = WORK / name
            else:
                path = (SWEEP / "work" if name.endswith(".zip") else folder) / name
        else:
            continue
        check(path.stat().st_size == int(row["size_bytes"]) and digest(path) == row["sha256"], name)
    check(read("alignment", OUT) == read("alignment", PREVIOUS), "Allele matching")
    orientation, = read("orientation", OUT)
    check(int(orientation["shared_sites_min5"]) == 1236505 and
          float(orientation["allele_frequency_r"]) == .98008, "Allele orientation")
    check_roster()
    people = {p["master_id"]: p for p in read("people", OUT)}
    check(Counter(r["origin"] for r in people.values()) == dict(added=420, previous=803), "Origins")
    check(Counter(r["source"] for r in people.values()) == dict(AADR=1011, Poseidon=212), "Sources")
    check(len({(r["country"], r["locality"]) for r in people.values()}) == 359, "Sites")
    check(len({(r["country"], r["locality"], r["skeletal_code"]) for r in people.values()}) == 1223,
          "Duplicate skeletal code")
    check(sum(r["location_check"] != "in_bounds" for r in people.values()) == 9, "Coordinate flags")
    check({m for m, r in people.items() if r["date_check"] != "ok"} == {"19651", "I5456"}, "Dates")
    for m, p in people.items():
        check(p["role"] == "PRIMARY" and int(p["snps"]) >= 15000 and
              p["panels"].split(",")[:2] == ["all", p["region"]] and p["region"] in REGIONS.values(), m)
        if p["date_check"] == "ok":
            check(int(p["lo"]) <= float(p["year"]) <= int(p["hi"]), m)
        else:
            check(p["lo"] == p["hi"] == "NA", m)
    controls = {k: r["labels"] for k, r in indexed("controls", "a", "b", out=OUT).items()}
    check(Counter(origin(people[a], people[b]) for a, b in controls) ==
          dict(previous=127, added=69), "Control union")
    published = indexed("published", "source", "a", "b", out=OUT)
    counts = Counter()
    for (source, a, b), r in published.items():
        check(a < b and (a in people and b in people) == bool(int(r["both_in_roster"])) and
              ((a, b) in controls) == bool(int(r["control"])), (a, b))
        counts[source, r["both_in_roster"], r["control"]] += 1
    check(counts == {("S5", "1", "1"): 40, ("S5", "1", "0"): 10, ("S5", "0", "0"): 7,
                     ("Data13", "1", "0"): 53, ("Ferraz", "1", "0"): 3, ("Ferraz", "1", "1"): 3,
                     ("Ferraz", "0", "0"): 5}, "Source linkage")
    check(published["Ferraz", "I9054", "I9055"]["report"] == "first", "Ferraz comparison")
    initial = {r["master_id"]: r for r in read("people", INVENTORY)}
    audit = indexed("identity", "a", "b", out=OUT)
    check(set(audit) == set(REPEATS.items()) | {("I9054", "I9055")}, "Identity checks")
    for (a, b), row in audit.items():
        check(row["exclude"] == initial[a]["genetic_id"] and row["keep"] == people[b]["genetic_id"] and
              len(row["ratios"].split(",")) == 22 and int(row["overlap"]) >= 3000 and int(row["tv"]) >= 600,
              "Identity audit " + a)
        if a in REPEATS:
            check(a not in people and row["action"] == "merge_ids" and
                  max(float(row["ratio"]), float(row["ratio_tv"])) < .62 and
                  int(row["markers_a"]) < int(row["markers_b"]) == int(people[b]["snps"]), a)
        else:
            check(row["replacement"] == people[a]["genetic_id"] == "I9054_alt.AG" and
                  row["action"] == "separate_assays" and people[a]["skeletal_code"].startswith("MPI 21") and
                  people[b]["skeletal_code"].startswith("MPI 22") and "MAMS-28365" in people[a]["full_date"] and
                  (people[a]["lo"], people[a]["hi"]) == ("-365", "-177"), a)
    return people, controls


def calendar_tests(people):
    check(details(people["19651"], people["I15601"])["gap_years"] == "NA", "Unresolved date")
    check(details(people["CDE003"], people["I15601"])["km"] == "NA", "Unresolved distance")
    check(context(people["CAO031"], people["CIP010"])[:3] == ("apart", "gap_1_100", 3), "Cuba")
    check(context(people["I15601"], people["I17906"])[:3] == ("apart", "direct_overlap", 0),
          "Dominican Republic")
    check(common("1:10.00:10.11", "1:10.10:11.00") == "1:10.10:22.10", "Last start included")
    check(common("1:10.00:10.11", "1:10.11:11.00") == "none", "End excluded")
    check(common("1:10.00:10.11", "2:10.00:10.11") == "none", "Different chromosomes")


def as_text(rows):
    return [{k: str(v) for k, v in r.items()} for r in rows]


def check_abaco(people, measured):
    """Reconstruct the post-scan locality check from window starts and reference pairs."""
    starts = indexed("starts", "panel", "a", "b", out=OUT)
    refs = indexed("references", "panel", "a", "b", out=OUT)
    shared = []
    for fit, total, n, votes in (("all", 32, 49, 5), ("islands", 14, 61, 2)):
        for a, b in (("I13320", "I14875"), ("I14875", "I14922")):
            r = starts[fit, a, b]
            shared.extend((r["priority"], r["density"]))
            check(measured[fit, a, b]["automatic"] == "1", (fit, a, b))
        focus = measured[fit, "I13320", "I14875"]
        check(focus["trigger"] == "0" and focus["wider"] == "1", "Abaco entry")
        check(int(measured[fit, "I13320", "I14922"]["votes"]) == votes, "Third comparison")
        hits = [r for (panel, _, _), r in starts.items() if panel == fit and
                common("7:122.73:122.74", r["priority"], r["density"]) != "none"]
        check(len(hits) == total, "Chromosome 7 window count")
        donors = [s.split(",")[:2] for s in refs[fit, "I13320", "I14875"]["comparisons"].split("|")]
        check(len(donors) == n and sum(people[x]["country"] == people[y]["country"] == "Bahamas"
                                       for x, y in donors) == 2 and
              all(people[m]["region"] == "islands" and "Abaco" not in people[m]["locality"]
                  for pair in donors for m in pair), "Abaco comparisons")
    check(common(*shared) == "7:122.73:134.73", "Two Abaco comparisons")


def verify_outputs(people, controls, folder):
    if folder:
        from identity import prepare, verify_corrected
        verify_corrected(folder / prepare.SNP)
    measured = indexed("evidence", "panel", "a", "b", out=OUT)
    families = {k: r["inferred"] for k, r in indexed("families", "panel", "master_id", out=OUT).items()}
    coverage(people, controls, measured, families, folder, out=OUT, sizes=SIZES,
             work=CLEAN, retain=retain())
    intervals_and_ranks(measured, families, out=OUT)
    check_abaco(people, measured)
    records = pairs()
    check(len(records) == len({key(r["a"], r["b"]) for r in records}), "Repeated pair in comparison")
    check(as_text(records) == read("pairs", OUT), "Between-fit comparison")
    check(as_text(recovery(records)) == read("recovery", OUT), "Source recovery")
    check((OUT / "explorer.html").read_text(encoding="utf-8") == render(), "Stale pair explorer")
    check(sum(r["previous_result"] == "stable" for r in records) == 231, "Earlier signals")
    for row in records:
        for fit in ("previous", "period", "regional"):
            if row[fit+"_shared"] not in ("NA", "none"):
                check(row["pooled_result"] == row[fit+"_result"] == "stable", row["a"])
            if row[fit+"_with_density"] not in ("NA", "none"):
                check(row[fit+"_shared"] not in ("NA", "none") and int(row[fit+"_density"]) >= 11
                      and int(row["pooled_density"]) >= 11, row["a"])
    summary = results()
    check(as_text(summary) == read("summary", OUT), "Denominators")
    strata = {(r["panel"], r["group"], r["value"]): r for r in summary}
    local = sites(records)
    check(as_text(local) == read("sites", OUT), "Within-locality counts")
    total = strata["all", "location", "same"]
    for col, metric in (("possible", "possible"), ("scored", "scored"), ("registered", "annotated"),
                        ("recovered", "control_stable"), ("unlisted_stable", "unlisted_stable"),
                        ("unlisted_automatic", "unlisted_automatic")):
        check(sum(r[col] for r in local) == total[metric], "Site total " + col)
    check(strata["all", "origin", "previous"]["possible"] == math.comb(803, 2) and
          strata["all", "origin", "added"]["possible"] == math.comb(420, 2) and
          strata["all", "origin", "mixed"]["possible"] == 803*420, "Expansion denominators")
    for panel, size in SIZES.items():
        row = strata[panel, "panel", "all"]
        check(row["possible"] == math.comb(size, 2) and row["stable"] ==
              row["wider_stable"] + row["direct_only"] == row["control_stable"] + row["unlisted_stable"],
              panel)
        print(panel, row["scored"], "scored of", row["possible"], "eligible for review", row["review"],
              "recorded recovered", row["control_stable"], "of", row["annotated"])
    print("Verified primary assays, coverage, controls, source comparisons, recurrence and ranks.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, help="Check public inputs, panel and measurement files")
    args = cli.parse_args()
    people, controls = verify_inputs(args.source)
    calendar_tests(people)
    verify_outputs(people, controls, args.source)
