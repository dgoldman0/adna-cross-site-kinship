"""Summarize review rows once per public pair, intersecting every available track."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]/"28_silk_road"
PUBLIC = ("xinjiang", "hetian")


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def track(row):
    if row["intervals"] == "-":
        return []
    result = []
    for field in row["intervals"].split(","):
        m = re.fullmatch(r"(\d+):(-?\d+\.\d+)-(-?\d+\.\d+)", field)
        if m is None:
            raise ValueError("Invalid interval " + field)
        result.append((int(m[1]), round(float(m[2])*100), round(float(m[3])*100)))
    return result


def shared(rows):
    runs = track(rows[0])
    for other in rows[1:]:
        runs = [(c, max(x, a), min(y, b)) for c, x, y in runs for d, a, b in track(other)
                if c == d and max(x, a) < min(y, b)]
    return sorted(runs, key=lambda item: (item[1]-item[2], item))


def comparison(folder):
    people = {r["master_id"]: r for r in read(STUDY/"xinjiang"/"outputs"/"people.tsv")}
    reviews, intervals, estimates = defaultdict(dict), defaultdict(list), defaultdict(list)
    for name, group in [("reviews", reviews), ("segments", intervals), ("omissions", estimates)]:
        for r in read(folder/(name+".tsv")):
            if r["panel"] not in PUBLIC:
                continue
            pair = tuple(sorted((r["a"], r["b"])))
            if name == "reviews":
                group[pair][r["panel"]] = r
            elif name == "segments":
                group[pair].append(r)
            else:
                group[pair, r["panel"], r["markers"]].append(r)
    result = []
    for pair in sorted(reviews):
        a, b = pair
        x, y = people[a], people[b]
        spans = shared(intervals[pair])
        long = [f"{c}:{lo/100:.2f}-{hi/100:.2f}" for c, lo, hi in spans if hi-lo >= 1200]
        rows = reviews[pair]
        entry = dict(a=a, b=b, site_a=x["site"], site_b=y["site"], date_a=x["date"], date_b=y["date"],
                     quality_a=x["assessment"], quality_b=y["assessment"], fits=len(rows),
                     tracks=len(intervals[pair]), longest_cm=(spans[0][2]-spans[0][1])/100 if spans else 0.,
                     intervals_12=",".join(long) or "-")
        for panel in PUBLIC:
            entry[panel+"_cm"] = rows.get(panel, {}).get("common_cm", "NA")
            for mode in ("all", "tv"):
                subset = estimates[pair, panel, mode]
                full = next((r for r in subset if r["omit"] == "0"), {})
                same = sum(r["best"] == full.get("best") for r in subset if r["omit"] != "0")
                prefix = panel+"_"+mode+"_"
                entry[prefix+"best"] = full.get("best", "NA")
                entry[prefix+"within_two"] = full.get("within_two", "NA")
                entry[prefix+"omissions_same"] = same if full else "NA"
        result.append(entry)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    out = parser.parse_args().folder
    rows = comparison(out)
    with (out/"comparison.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
