#!/usr/bin/env python3
"""Offline standard-library checks of the Study 87 tables, without a genotype bundle."""
from bisect import bisect_right
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations
from math import isclose, sqrt
from pathlib import Path
from statistics import fmean, pstdev
import sys

ROOT = Path(__file__).resolve().parent
BANDS = ("0-499", "500-1999", "2000-4999", "5000+")
METHODS = ("pattern", "constituent", "separate")
# t quantile at 1 - 0.05 / 9 for 21 degrees of freedom (22 chromosomes).
CRITICAL = 2.7844058998


def check(ok, why):
    if not ok:
        raise ValueError(why)


def equal(actual, expected):
    check(isclose(float(actual), float(expected), abs_tol=2e-10), (actual, expected))


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def read(root, name):
    with (root / (name + ".tsv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def items(text):
    return [] if text == "." else text.split(",")


def coverage(roster, blocked, matches, table):
    bounds = [(int(r["first"]), int(r["last"])) for r in roster]
    check(all(a <= b for a, b in bounds), "Birth interval inverted")
    for row in matches:
        key, method = row["key"], row["method"]
        carriers = {int(x) for x in items(row["carrier_ids"])}
        equal(len(carriers), row["carriers"])
        equal(len(carriers), row["dated"])
        equal(len(carriers)+int(row["controls"])+int(row["ambiguous"]), len(roster))
        units = [tuple(map(int, x.split(":"))) for x in items(row["units"])]
        equal(len(units), row["matched"])
        used = {p for u in units for p in u}
        check(len(used) == len(units)*2 and all(0 <= p < len(roster) for p in used), "Repeated person")
        for a, b in units:
            check(a in carriers and b not in carriers and (a, b) not in blocked, "Bad match")
            x, y = fmean(bounds[a]), fmean(bounds[b])
            check(abs(x - y) <= max(1000, .2 * abs(x)), "Control date outside tolerance")
        nominated, clear = Counter(), Counter()
        for (a, b), (c, d) in combinations(units, 2):
            lo = max(0, bounds[a][0]-bounds[c][1], bounds[c][0]-bounds[a][1])
            band = BANDS[bisect_right((500, 2000, 5000), lo)]
            nominated[band] += 1
            if not any(p in blocked for p in [(a,c), (b,c), (a,d), (b,d)]):
                clear[band] += 1
        for band in BANDS:
            r = table[key, method, band]
            equal(nominated[band], r["nominated"])
            equal(clear[band], r["unblocked"])
            usable = int(r["usable"])
            check(clear[band] >= int(r["near_ok"]) >= usable >= int(r["stable"]) >= 0, "Coverage")
            check(5*usable <= int(r["near_calls"]) and 10*usable <= int(r["distant_calls"]), "Sparse")
            if usable:
                equal(float(r["near"])-float(r["distant"]), r["effect"])
            else:
                check(r["effect"] == "NA", "Missing data counted as zero")
            test = method == "pattern" and band != BANDS[0] and int(r["units"]) >= 18 and usable >= 20
            check((r["p"] != "NA") == test, "Individual test eligibility")


def pooled(root, table):
    pos = [float(r["effect"]) for r in read(root, "positive") if r["effect"] != "NA"]
    check(len(pos) >= 30 and fmean(pos) > 0, "Long segment control")
    summaries = read(root, "summary")
    check(len(summaries) == 20, "Incomplete summary")
    for r in summaries:
        band, m = r["band"], r["method"]
        gap = r["question"] == "gain"
        vals = []
        for (key, method, b), v in table.items():
            if method != m or b != band or not int(v["usable"]):
                continue
            p = table[key, "pattern", band] if gap else v
            if int(p["usable"]):
                vals.append((int(v["chrom"]), float(p["effect"]) - (float(v["effect"]) if gap else 0),
                             int(p["usable"]), int(v["usable"]) if gap else 0,
                             float(p["near"]) - (float(v["near"]) if gap else 0)))
        equal(len(vals), r["markers"])
        equal(sum(z[2] for z in vals), r["comparisons"])
        equal(sum(z[3] for z in vals), r["comparator_n"])
        equal(fmean(z[4] for z in vals), r["near"])
        estimate = fmean(z[1] for z in vals)
        equal(estimate, r["estimate"])
        chroms = {z[0] for z in vals}
        equal(len(chroms), 22)
        equal(len(chroms), r["chromosomes"])
        omits = [fmean(z[1] for z in vals if z[0] != c) for c in chroms]
        equal(min(omits), r["min_chr"])
        se = pstdev(omits) * sqrt(21)
        equal(se, r["se_chr"])
        lower = estimate - CRITICAL*max(se, float(r["se_person"]))
        equal(lower, r["lower"])
        controls = abs(float(r["placebo"])) <= 2*float(r["placebo_se"])
        check(controls and r["placebo_ok"] == r["positive_ok"] == "1", "Control flag")
        check(len(vals) >= 30 and int(r["comparisons"]) >= 100 and
              (not gap or int(r["comparator_n"]) >= 100), "Pool below minimum")
        status = "supported" if lower > 0 and min(omits) > 0 and float(r["near"]) > 0 else "inconclusive"
        if band == BANDS[0] or (not gap and m != "pattern"):
            status = "context"
        check(status == r["status"], "Incorrect pooled decision")
    return len(pos), fmean(pos)


def verify(root):
    manifest = (ROOT / "outputs.sha256").read_text().splitlines()
    equal(len(manifest), 13)
    for line in manifest:
        digest, name = line.split()
        path = root / name
        if name == "lead.tsv" and not path.exists():
            path = root.parent / name
        check(sha(path) == digest, f"Changed table {name}")
    for r in read(root, "inputs"):
        if "/" in r["input"]:
            check(sha(ROOT.parent / r["input"]) == r["sha256"], r["input"])
    roster = read(root, "roster")
    equal(len(roster), 1853)
    for field in ("person", "master_id", "assay_id"):
        equal(len(set(r[field] for r in roster)), len(roster))
    excluded = read(root, "excluded_pairs")
    blocked = set()
    for r in excluded:
        a, b = int(r["i"]), int(r["j"])
        check(a < b, "Noncanonical blocked pair")
        blocked.update([(a,b), (b,a)])
    equal(len(blocked), 2*len(excluded))
    census, patterns = read(root, "census"), read(root, "patterns")
    equal(sum(int(r["rare"]) for r in census), 65451)
    equal(sum(int(r["retained"]) for r in census), len(patterns))
    equal(len(set(r["single_col"] for r in patterns)), len(patterns))
    for r in patterns:
        cols = r["cols"].split(",")
        equal(len(cols), r["n_markers"])
        check(len(cols) >= 3 and r["tag_col"] in cols and r["single_col"] not in cols, r["key"])
        check(0 <= float(r["end_cm"]) - float(r["start_cm"]) <= 1, "Pattern span")
    keys = {r["key"] for r in patterns}
    table = {(r["key"], r["method"], r["band"]): r for r in read(root, "markers")}
    equal(len(table), len(patterns)*12)
    matches = read(root, "matches")
    equal(len(matches), 3*len(patterns))
    check({(r["key"], r["method"]) for r in matches} == {(k,m) for k in keys for m in METHODS},
          "Incomplete set of comparison markers")
    coverage(roster, blocked, matches, table)
    pos_n, pos_effect = pooled(root, table)
    tests = sorted((r for r in table.values() if r["p"] != "NA"), key=lambda r: float(r["p"]))
    corrected = 0
    for i, r in enumerate(tests):
        corrected = min(1., max(corrected, (len(tests)-i) * float(r["p"])))
        equal(corrected, r["adjusted"])
        passes = corrected <= .05 and float(r["near"]) > 0 and float(r["min_omit"]) > 0
        check(r["status"] == ("supported" if passes else "inconclusive"), "Individual decision")
    inventory = read(root, "inventory")
    check({r["key"] for r in inventory} == keys, "Missing pattern history")
    for r in inventory:
        by_band = {b: table[r["key"], "pattern", b] for b in BANDS[:0:-1]}
        tested = [b for b, x in by_band.items() if x["p"] != "NA"]
        supported = [b for b, x in by_band.items() if x["status"] == "supported"]
        check(r["max_tested_band"] == next(iter(tested), "none"), "Tested gap")
        check(r["max_supported_band"] == next(iter(supported), "none"), "Supported gap")
    lead = read(root if (root / "lead.tsv").exists() else root.parent, "lead")
    best = tests[0]
    check({(r["key"], r["band"]) for r in lead} == {(best["key"], best["band"])}, "Audit selection")
    call = next(r for r in matches if r["key"] == best["key"] and r["method"] == "pattern")
    check(set(items(call["carrier_ids"])) == {r["person"] for r in lead}, "Carrier audit")
    equal(sum(int(r["comparisons"]) for r in lead), 2*int(best["usable"]))
    equal(sum(int(r["comparisons"]) > 0 for r in lead), best["units"])
    for r in lead:
        check(float(r["posterior"]) >= .8 and r["minor_draws"].count("1") >= 2, "Weak call")
        check(r["master_id"] == roster[int(r["person"])]["master_id"], "Wrong assay")
    print(f"Verified {len(keys)} patterns, {len(tests)} individual tests, "
          f"{len(set(r['key'] for r in tests))} tested patterns, "
          f"{sum(r['status']=='supported' for r in tests)} supported.")
    print(f"Long segment control: {pos_n} intervals, {100*pos_effect:.3f} percentage points.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "outputs")
