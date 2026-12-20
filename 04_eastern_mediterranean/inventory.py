"""Build a regional inventory of completed public comparisons, without scoring genomes."""
import argparse
import csv
import hashlib
import io
import math
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

REVISION = "7ccc03adbcd5c20d58b0d4dd5d3339169df1ca5b"
SEARCH = "eastern_mediterranean/02_historical_search/outputs/"
READS = "eastern_mediterranean/03_interval_validation/outputs/"
REGIONS = ("Anatolia", "Balkans", "Levant")
FITS = ("late", "wide", "nile")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def key(a, b):
    return tuple(sorted((a, b)))


def settlement(site):
    # Preserve the historical search's grouping of burial grounds by settlement.
    name = site.split(" (")[0]
    for root in ("Viminacium", "Gardun", "Sirmium", "Timacum-Minus", "Trogir", "Zadar",
                 "Sisak", "Stratonikeia", "İznik"):
        if name.startswith(root):
            return root
    return {"Mursa": "Osijek", "TellQarassa": "Tell Qarassa North"}.get(name, name)


def km(a, b):
    if "NA" in (a["lat"], b["lat"]):
        return "NA"
    x, y, u, v = map(math.radians, map(float, (a["lat"], a["lon"], b["lat"], b["lon"])))
    h = math.sin((x-u)/2)**2 + math.cos(x)*math.cos(u)*math.sin((y-v)/2)**2
    return f"{12742*math.asin(math.sqrt(h)):.2f}"


def write(path, rows):
    rows = list(rows)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def inventory(repo, out):
    inputs = []

    def table(name):
        data = subprocess.check_output(["git", "-C", str(repo), "show", REVISION+":"+name+".tsv"])
        inputs.append(dict(source="dgoldman0/jewish-genetics", revision=REVISION, file=name+".tsv",
                           size_bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
        return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))

    # These hashes identify upstream resources. Only the compact survey files are read.
    for row in table(SEARCH+"inputs"):
        if row["repository"] == "public" and not row["file"].endswith(".npz"):
            inputs.append(dict(source=row["accession"], revision=row["revision"], file=row["file"],
                               size_bytes=row["size_bytes"], sha256=row["sha256"]))
    refs = {r["id"]: r for r in table(READS+"references")}
    fields = ("id master_id region country site mean_ce full_date lat lon sex assay snps1240k build "
              "release library damage mt x hapcon warning review family publication source accession").split()
    people = {}
    for r in table(SEARCH+"people"):
        if r["exclude"] != "none" or r["region"] not in REGIONS:
            continue
        p = {k: r[k] for k in fields}
        p["settlement"] = settlement(p["site"])
        if p["settlement"] == "Tell Qarassa North":
            p.update(site="Tell Qarassa North", lat="NA", lon="NA")
        ref = refs.get(p["id"], {})
        p["croatian_reference"] = ref.get("croatian", "0")
        p["sveta_ana"] = ref.get("cemetery", "0")
        people[p["id"]] = p
    write(out/"people.tsv", people.values())

    # Read actual segment test rosters, including direct checks and repeats.
    tested = defaultdict(dict)
    for fit in FITS:
        parts = ["", "nested/extra/", "direct/"] + (["repeat/"] if fit != "late" else [])
        for part in parts:
            for r in table(SEARCH+fit+"/"+part+"pairs"):
                a, b = r["id1"], r["id2"]
                if a in people and b in people:
                    pair = key(a, b)
                    check(fit not in tested[pair], (fit, pair))
                    tested[pair][fit] = r

    singles = table(READS+"single")
    single_pairs = {key(r["a"], r["b"]) for r in singles}
    # Each pair appears in one time band, determined by the earlier of the two means.
    counts = defaultdict(Counter)
    for fit in ("late", "wide"):
        status = table(SEARCH+fit+"/status")
        for i, row in enumerate(status[:-1]):
            for other, flag in zip(status[i+1:], row["later"], strict=True):
                a, b = row["id"], other["id"]
                if a not in people or b not in people:
                    continue
                x, y = people[a], people[b]
                year = min(float(x["mean_ce"]), float(y["mean_ce"]))
                if (fit == "late") != (year >= 1000):
                    continue
                band = "1000-1850" if year >= 1000 else "501-999" if year > 500 else "1-500"
                same = int(x["settlement"] == y["settlement"])
                counter = counts[band, fit, *key(x["region"], y["region"]), same]
                check(flag in "sdo", (fit, a, b, flag))
                counter[flag] += 1
                if flag == "s":
                    pair = key(a, b)
                    if pair in tested:
                        counter["tested"] += 1
                    elif pair in single_pairs:
                        counter["single"] += 1
    write(out/"coverage.tsv", (
        dict(earlier_mean_ce=band, panel=fit, region_a=a, region_b=b, same_settlement=same,
             possible=c["s"]+c["d"]+c["o"], damage=c["d"], low_overlap=c["o"],
             scored=c["s"], regional_test=c["tested"], single_only=c["single"],
             neither=c["s"]-c["tested"]-c["single"])
        for (band,fit,a,b,same), c in sorted(counts.items())))

    reviews = []
    for r in table(SEARCH+"review"):
        pair = key(r["a"], r["b"])
        if not all(i in people for i in pair):
            continue
        result = tested[pair][r["fit"]]
        check(result["evidence"] == r["evidence"], pair)
        reviews.append({**r, "intervals_cm": result["baseline"]})
    write(out/"regional.tsv", reviews)

    write(out/"croatia.tsv", singles)
    # A background comparison may itself have been measured in a separate resampling exercise.
    comparisons = defaultdict(list)
    for r in table(SEARCH+"reference_pairs"):
        comparisons[key(r["a"],r["b"])].append("/".join(r[k] for k in ("fit","arm","votes")))
    leads = {}
    for r in singles:
        if r["group"] != "First Degree" and float(r["total8"]) > 0:
            leads[key(r["a"],r["b"])] = r
    for r in reviews:
        if r["archive_degree"] == "-" and r["joint"] == "1":
            leads.setdefault(key(r["a"],r["b"]), {})
    states = {key("I35010.TW","I35095.TW"): "pedigree_compared",
              key("syr005.SG","syr013.SG"): "regional_reads_only",
              key("I13833.AG.TW","I13837.AG"): "discordant_votes"}
    queue = []
    for (a,b), r in leads.items():
        x, y = people[a], people[b]
        pair = a, b
        queue.append(dict(a=a, b=b, site_a=x["settlement"], site_b=y["settlement"],
                          km=km(x,y), date_a=x["full_date"], date_b=y["full_date"],
                          total8_cm=r.get("total8","NA"), longest_cm=r.get("longest","NA"),
                          regional_fits=",".join(tested.get(pair, {})) or "none",
                          background_votes=",".join(comparisons[pair]) or "none",
                          review_a=x["review"], review_b=y["review"],
                          status=states.get(pair, "single_allele_lead")))
    write(out/"leads.tsv", sorted(queue, key=lambda r: (r["site_a"] == r["site_b"],
          -float(r["total8_cm"] if r["total8_cm"] != "NA" else 0), r["a"], r["b"])))

    # Keep the source identity of the earlier read checks in the regional notes.
    for name in ("scans", "fits", "conflicts", "syria_exterior", "syria_diversity"):
        table(READS+name)
    write(out/"inputs.tsv", inputs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Public survey checkout with the source revision")
    parser.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    check(not any(args.out.iterdir()), "Choose an empty output directory")
    inventory(args.source, args.out)
