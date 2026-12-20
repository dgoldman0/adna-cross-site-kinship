"""Check the regional inventory offline or reproduce the extract from a pinned public revision."""
import argparse
import csv
import hashlib
from collections import Counter
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from inventory import FITS, REGIONS, REVISION, READS, check, inventory, key, km, settlement

OUT = Path(__file__).resolve().parent / "outputs"


def table(name):
    with (OUT / (name + ".tsv")).open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    check(all(None not in row and None not in row.values() for row in rows), name)
    return rows


def roster():
    rows = table("people")
    people = {r["id"]: r for r in rows}
    check(len(rows) == len(people) == len({r["master_id"] for r in rows}) == 351, "Unique people")
    for r in rows:
        check(r["region"] in REGIONS and r["build"] == "GRCh37" and r["release"] == "Pass"
              and 1 <= float(r["mean_ce"]) <= 1850 and int(r["snps1240k"]) >= 10000, r["id"])
        check(r["settlement"] == settlement(r["site"]), r["site"])
        if r["id"] in ("syr005.SG", "syr013.SG"):
            check(r["lat"] == r["lon"] == "NA" and r["settlement"] == "Tell Qarassa North", r["id"])
    for region, n, places, late, late_places in (("Anatolia",90,17,41,9), ("Balkans",235,45,36,14),
                                                 ("Levant",26,8,12,3)):
        for year, size, count in ((1,n,places), (1000,late,late_places)):
            group = [r for r in rows if r["region"] == region and float(r["mean_ce"]) >= year]
            check(len(group) == size and len({r["settlement"] for r in group}) == count, region)
    return people


def coverage(people):
    possible = Counter()
    for a,b in combinations(people.values(), 2):
        year = min(float(a["mean_ce"]), float(b["mean_ce"]))
        period = "1-500" if year <= 500 else "501-999" if year < 1000 else "1000-1850"
        possible[period, *sorted((a["region"], b["region"])), int(a["settlement"] == b["settlement"])] += 1
    rows = table("coverage")
    for r in rows:
        band = r["earlier_mean_ce"]
        group = band, r["region_a"], r["region_b"], int(r["same_settlement"])
        check(possible.pop(group) == int(r["possible"]) and
              r["panel"] == ("late" if band == "1000-1850" else "wide"), group)
        check(sum(int(r[k]) for k in ("scored","damage","low_overlap")) == int(r["possible"]), group)
        check(sum(int(r[k]) for k in ("regional_test","single_only","neither")) == int(r["scored"]), group)
    check(not possible, "All regional pairs counted")
    for band, expected in (("1000-1850",(3828,3828,0,0)), ("501-999",(11049,13,462,10574)),
                           ("1-500",(45750,16,525,45209))):
        check(tuple(sum(int(r[k]) for r in rows if r["earlier_mean_ce"] == band)
                    for k in ("scored","regional_test","single_only","neither")) == expected, band)


def regional(people):
    seen, leads = set(), set()
    for r in table("regional"):
        a, b = r["a"], r["b"]
        pair = key(a,b)
        check(a != b and r["fit"] in FITS and (r["fit"],pair) not in seen, pair)
        seen.add((r["fit"],pair))
        check((r["site_a"], r["site_b"]) == (people[a]["settlement"],people[b]["settlement"]), pair)
        if r["joint"] == "1":
            check(r["intervals_cm"] != "none" and 0 <= int(r["priority_votes"]) <= 20 and
                  0 <= int(r["density_votes"]) <= 20, pair)
            check(r["evidence"] == ("stable" if int(r["priority_votes"]) >= 11 else "unstable"), pair)
            if r["archive_degree"] == "-":
                leads.add(pair)
        else:
            check(r["intervals_cm"] == "none" and r["priority_votes"] == "NA", pair)
    check(len(seen) == 96, "Review rows")
    return leads


def comparisons(people):
    refs = [k for k,r in people.items() if r["croatian_reference"] == "1"]
    local = [k for k,r in people.items() if r["sveta_ana"] == "1"]
    check(len(refs) == 45 and len(local) == 6 and set(refs).isdisjoint(local), "Croatian samples")
    pairs = {key(a,b) for ids in (refs,local) for a,b in combinations(ids,2)}
    singles = {}
    cross = []
    for r in table("croatia"):
        a,b = r["a"], r["b"]
        pair = key(a,b)
        check(pair in pairs and (a in refs) == (r["group"] == "reference"), pair)
        pairs.remove(pair)
        total, long_total, longest = [float(r[k]) for k in ("total8","total12","longest")]
        check(0 <= longest <= total and 12*int(r["n12"]) <= long_total <= total and
              (longest == 0 or longest >= 8) and (longest >= 12) == (int(r["n12"]) > 0), pair)
        if people[a]["settlement"] != people[b]["settlement"]:
            cross.append(longest)
        if r["group"] != "First Degree" and total > 0:
            singles[pair] = r
    check(not pairs and (len(cross),sum(x>=8 for x in cross),sum(x>=12 for x in cross)) ==
          (900,25,16), "Cross-settlement comparison")
    rows = table("leads")
    check(len(rows) == 38 and {key(r["a"],r["b"]) for r in rows} == set(singles) | regional(people),
          "Unique leads including prior read checks")
    for r in rows:
        a,b = r["a"], r["b"]
        x,y = people[a], people[b]
        check(r["km"] == km(x,y) and (r["date_a"],r["date_b"]) == (x["full_date"],y["full_date"])
              and (r["site_a"],r["site_b"]) == (x["settlement"],y["settlement"]), (a,b))
        original = singles.get(key(a,b), {})
        check(r["total8_cm"] == original.get("total8","NA") and
              r["longest_cm"] == original.get("longest","NA"), (a,b))
    check(Counter(r["status"] for r in rows) == dict(single_allele_lead=35, discordant_votes=1,
          pedigree_compared=1, regional_reads_only=1), "Evidence states")


def sources(repo):
    inputs = table("inputs")
    check(len({r["file"] for r in inputs}) == len(inputs) == 28, "Source list")
    check(sum(r["revision"] == REVISION for r in inputs) == 24, "Public revision")
    single, = (r for r in inputs if r["file"] == READS+"single.tsv")
    check(hashlib.sha256((OUT/"croatia.tsv").read_bytes()).hexdigest() == single["sha256"], "Single allele source")
    if repo is not None:
        with TemporaryDirectory() as d:
            root = Path(d)
            inventory(repo, root)
            generated = {p.name for p in root.glob("*.tsv")}
            check(generated == {p.name for p in OUT.glob("*.tsv")}, "Table list")
            for filename in generated:
                check((root/filename).read_bytes() == (OUT/filename).read_bytes(), filename)
        print("All six tables match the pinned source reconstruction.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Optional public survey repository")
    sources(parser.parse_args().source)
    people = roster()
    coverage(people)
    comparisons(people)
    print("Verified 351 people, 61,425 pair opportunities, 1,005 Croatian comparisons and 38 review entries.")
