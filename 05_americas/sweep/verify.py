"""Check the six-area sweep using the deposited tables, with optional source checks."""
import argparse
import hashlib
import math
from collections import Counter
from pathlib import Path

from summaries import OUT, ROOT, PANELS, SCORED, STATUS, compare, details, key, ranges, read, report

PINS = {
    "inputs": "c70982d1d136f165a5664ba792416838f48ebf541d53947a00d4846af6286fa1",
    "people": "275be52758dca77ea027c6f257ac0059607d24e2ac8c9f9112b13d741af9b1b7",
    "controls": "cd4371b89b28e7e5528dd913d0c673918b85d2b4d600e5c279668e408a933791",
    "status": "ffde5e90e818ed068b2cd09709e6ae9d0595ff1c505e37f01b20795c139c3cd3",
    "evidence": "326f381c4fdf83395a3aa192f1337456351af06261a56840e8b3e22b63a4793a",
    "profiles": "6bb367252cd1c77efbd57a6d22596039378a63edb274fe1751c4eb20b315ce55",
    "starts": "97c136295e9c6c1cf34a41dba483f93d46e82dc5ed2c9631940c83fa6e35fc62",
    "chincha": "c4bf65b2db538acd73c5b3f14d9e817d207e18b9a5abcf06a9dab09dd99f4180",
}
SIZES = dict(zip(PANELS, (803, 87, 74, 45, 34, 121, 42, 13), strict=True))


def check(condition, why):
    if not condition:
        raise ValueError(why)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def indexed(table, *fields, out=OUT):
    rows = read(table, out)
    mapping = {tuple(r[k] for k in fields): r for r in rows}
    check(len(rows) == len(mapping), f"Repeated key in {table}")
    return mapping


def inputs(folder):
    for name, sha in PINS.items():
        check(digest(OUT / (name + ".tsv")) == sha, name)
    for row in read("inputs"):
        name = row["input_id"]
        if name.endswith(".tsv"):
            path = ROOT.parent / "outputs" / name
        elif folder:
            path = (ROOT / "work" if name.endswith(".zip") else folder) / name
        else:
            continue
        check(path.stat().st_size == int(row["size_bytes"]) and digest(path) == row["sha256"], name)
    alignment, = read("alignment")
    orientation, = read("orientation")
    check(int(alignment["same_order"]) == int(alignment["aadr_markers"]) == 1243531 and
          int(alignment["reverse_order"]) == int(alignment["heterozygotes_masked"]) == 0 and
          int(orientation["shared_sites_min5"]) == 1236502 and
          float(orientation["allele_frequency_r"]) == 0.97865, "Marker alignment")
    people = {r["master_id"]: r for r in read("people")}
    check(len(people) == len(set(r["genetic_id"] for r in people.values())) == 803 and
          "I11216" not in people, "Roster")
    check(Counter(p["area"] for p in people.values()) ==
          dict(Argentina=250, Mexico=106, Peru=72, Bolivia=21, California=121, Colombia=233),
          "Area counts")
    check(all(int(p["snps"]) >= 15000 and int(p["lo"]) <= float(p["year"]) <= int(p["hi"])
              and p["role"] == "PRIMARY" for p in people.values()), "Primary assay or date")
    codes = [(p["area"], p["locality"], p["skeletal_code"]) for p in people.values()
             if p["skeletal_code"] not in ("", "..", "n/a")]
    check(len(set(codes)) == len(codes), "Repeated skeletal code")
    controls = indexed("controls", "a", "b")
    check(len(controls) == 127 and all(a < b and a in people and b in people for a, b in controls),
          "Control list")
    return people, {k: r["labels"] for k, r in controls.items()}


def coverage(people, controls, evidence, families, folder, *, out=OUT, sizes=SIZES,
             work=ROOT / "work", retain=()):
    matrix = indexed("status", "panel", "a", out=out)
    setup = indexed("setup", "panel", out=out)
    check(list(setup) == [(p,) for p in sizes], "Missing panel")
    checks = indexed("validation", "panel", "held", "markers", out=out)
    check(set(checks) == {(p, str(i), m) for p in sizes for i in range(3) for m in ("all", "tv")},
          "Rotation coverage")
    panel_files = read("panels", out)
    check(len(panel_files) == 3 * len(sizes), "Panel input files")
    if folder:
        for r in panel_files:
            name = r["input_id"]
            path = (folder if name.endswith(".snp") else work) / name
            check(digest(path) == r["sha256"], name)
    expected_families = set()
    used = set()
    for panel, size in sizes.items():
        ids = [m for m, p in people.items() if panel in p["panels"].split(",")]
        row = setup[panel,]
        scored = int(row["scored"])
        check(len(ids) == int(row["people"]) == size and
              int(row["floor"]) == max(8, min(50, math.ceil(size / 4))), panel)
        if scored:
            expected_families.update((panel, m) for m in ids)
            check(len({families[panel, m] for m in ids}) == int(row["inferred_families"]), panel)
            if folder:
                check(digest(work / panel / "measures.tsv") == row["sha256"], panel)
        count = 0
        for i, a in enumerate(ids[:-1]):
            codes = matrix.pop((panel, a))["later"]
            for b, code in zip(ids[i+1:], codes, strict=True):
                k = panel, a, b
                record = controls.get(key(a, b), "none")
                damage = "1" in (people[a]["damage"], people[b]["damage"])
                check((code in "ld" if damage else code != "d") and
                      (code in SCORED or code in STATUS.values()), k)
                count += code in SCORED
                if record == "none" and code != "t" and k not in evidence and key(a, b) not in retain:
                    continue
                r = evidence[k]
                used.add(k)
                check(record == r["control"] and (code == "t") == bool(int(r["trigger"])) and
                      (code in "wt") == bool(int(r["wider"])), k)
                check(all(r[f] == str(v) for f, v in details(people[a], people[b]).items()), k)
                low = int(r["overlap"]) < 3000 or int(r["tv"]) < 600
                check(low == (code == "l"), k)
                if code in SCORED:
                    check(r["reason"] == "scored", k)
                    z, tv, ratio = (float(r[f]) for f in ("z", "z_tv", "ratio"))
                    check((code == "t") == (z >= 4.43 and tv >= 2 and ratio <= .95) and
                          (code in "wt") == (z >= 1.5 and tv >= .5), k)
                else:
                    check(STATUS[r["reason"]] == code and r["votes"] == "NA" and
                          r["joint"] == "0" and (record != "none" or key(a, b) in retain), k)
        check(count == scored == int(row["measured"]) and int(row["sampled"]) == min(count, 50000),
              f"Pair coverage {panel}")
    check(not matrix and used == set(evidence) and expected_families == set(families), "Extra rows")


def intervals_and_ranks(evidence, families, *, out=OUT):
    profiles = indexed("profiles", "panel", "a", "b", out=out)
    references = indexed("references", "panel", "a", "b", out=out)
    starts = indexed("starts", "panel", "a", "b", out=out)
    for k, row in evidence.items():
        panel, a, b = k
        joint, identity = row["joint"] == "1", row["original"] == "check_identity"
        if joint or identity:
            ratios = profiles.pop(k)["ratios"].split(",")
            check(len(ratios) == 22, k)
            if all(r != "NA" and abs(float(r)-.50) < .12 for r in ratios):
                check(identity, k)
        if not joint:
            check(row["votes"] in ("NA", "0") and row["exceptional"] == row["automatic"] == "0", k)
            continue
        check(not identity and row["original"] == "segment", k)
        spans = list(ranges(row["intervals"]))
        widths = [y-x for _, x, y in spans]
        check(min(widths) >= 1200 and round(float(row["total_cm"])*100) == sum(widths)
              and round(float(row["longest_cm"])*100) == max(widths), k)
        majority = starts.pop(k)
        for prefix, arm in (("", "priority"), ("density_", "density")):
            votes, window = int(row[prefix+"votes"]), row[prefix+"window"]
            runs = list(ranges(majority[arm]))
            check((votes >= 11) == bool(runs), k)
            for c, x, y in runs:
                check(x < y and any(d == c and l <= x and y+1199 <= h for d, l, h in spans), k)
            check(0 <= votes <= 20 and (votes == 0) == (window == "none"), k)
            if votes:
                (c, x, y), = ranges(window)
                check(y-x == 1200 and any(d == c and l <= x and y <= h for d, l, h in spans), k)
                if votes >= 11:
                    check(any(c == d and l <= x < h for d, l, h in runs), k)
        votes, ticks = int(row["votes"]), int(row["retained_ticks"])
        check(1200*votes <= ticks <= 20*sum(widths), k)
        matched = references.pop(k)["comparisons"]
        pairs = [] if matched == "none" else matched.split("|")
        used = {families[panel, a], families[panel, b]}
        ge = 0
        for item in pairs:
            x, y, retained = item.split(",")
            for m in (x, y):
                component = families[panel, m]
                check(component not in used, f"Reused family {k}")
                used.add(component)
            ge += int(retained) >= ticks
            if int(retained):
                check(evidence[panel, x, y]["retained_ticks"] == retained, k)
        n = len(pairs)
        rank = str(round((1 + ge)/(1 + n), 8)) if n >= 6 else "NA"
        exceptional = votes >= 11 and n >= 19 and 20*(1 + ge) <= 1 + n
        check(n == int(row["peers"]) <= 64 and int(row["ge"]) == ge and row["rank"] == rank and
              int(row["exceptional"]) == exceptional and
              int(row["automatic"]) == (exceptional and row["wider"] == "1"), k)
    check(not profiles and not references and not starts, "Extra profiles, windows or references")


def diagnostic(people):
    rows = indexed("chincha", "id_a", "id_b")
    check(len(rows) == 55, "Chincha assay pairs")
    pairs = {}
    for (a, b), row in rows.items():
        count = int(row["markers"])
        check(a < b and round(int(row["mismatches"])/count, 7) == float(row["fraction"]), (a, b))
        for side in "ab":
            is_primary = row["id_"+side] == people[row["master_"+side]]["genetic_id"]
            check(is_primary == int(row["primary_"+side]), (a, b))
        master = key(row["master_a"], row["master_b"])
        check(count == pairs.setdefault(master, count), "Assay-dependent marker set")
    check(pairs["UC12_25", "UC8_8173"] == 426480 and len(pairs) == 20, "Chincha masks")


def main(folder):
    people, controls = inputs(folder)
    diagnostic(people)
    evidence = indexed("evidence", "panel", "a", "b")
    families = {k: r["inferred"] for k, r in indexed("families", "panel", "master_id").items()}
    coverage(people, controls, evidence, families, folder)
    intervals_and_ranks(evidence, families)
    summary = report(OUT)
    check([{k: str(v) for k, v in r.items()} for r in summary] == read("summary"), "Summary")
    refits = compare(OUT)
    check([{k: str(v) for k, v in r.items()} for r in refits] == read("recurrence"), "Refits")
    recurring = [r for r in refits if r["shared_window"] not in ("none", "NA")]
    check(len(recurring) == 83 and sum(r["control"] == "none" for r in recurring) == 26,
          "Refit concordance")
    check({(r["a"], r["b"]) for r in recurring if r["control"] == "none" and
           int(r["all_automatic"]) and int(r["local_automatic"])} ==
          {("I23739", "I23746"), ("I23745", "I23746"), ("I23745", "I24397")}, "Double selection")
    for row in summary:
        if row["group"] == "panel":
            print(row["panel"], row["possible"], "possible,", row["scored"], "scored,",
                  row["stable"], "stable,", row["automatic"], "automatic")
    print("Verified rosters, complete pair accounting, control outcomes, windows and family ranks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="AADR directory, also check the work files")
    main(parser.parse_args().source)
