"""Review nominal late hits against source tables, dates and geography after scoring."""
import argparse
from collections import Counter
from io import BytesIO
import json
from math import asin, cos, radians, sin, sqrt
from pathlib import Path
import re
from zipfile import ZipFile

from prepare import TABLE, digest, read, sheet, write

REICH = "https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/"
LIU = "2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip"
SOURCES = {
    LIU: REICH + LIU,
    "Vanuatu_published_online_SupM.pdf": REICH + "Vanuatu_published_online_SupM.pdf",
    "Vanuatu_2020_published.pdf": REICH + "Vanuatu_2020_published.pdf",
    "NaGetty.json": "https://vocab.getty.edu/tgn/1008267.json",
    "NaOSM.json": "https://api.openstreetmap.org/api/0.6/way/23708331/full.json",
}


def point(r):
    return float(r["lat"]), float(r["lon"])


def km(x, y):
    a, b, c, d = map(radians, (*x, *y))
    return 12742 * asin(sqrt(sin((a - c) / 2)**2 + cos(a) * cos(c) * sin((b - d) / 2)**2))


def read_sources(folder):
    inputs = [r for r in read("inputs.tsv") if r["input_id"] not in SOURCES]
    for name, url in SOURCES.items():
        path = folder / name
        inputs.append(dict(input_id=name, public_source_accession=url, size_bytes=path.stat().st_size,
                           sha256=digest(path)))
    assert digest(folder / TABLE) == next(r["sha256"] for r in inputs if r["input_id"] == TABLE)
    with ZipFile(folder / TABLE) as xlsx:
        pair = next(r for r in sheet(xlsx, 17) if "BOU014" in r["A"] and "SIG052" in r["A"])
        assert pair["B"] == "Unrelated" and round(float(pair["D"]), 3) == 9.418
    with ZipFile(folder / LIU) as archive:
        inner = archive.read("2022_Liu_Science_Micronesia_OnilneTables.zip")
    with ZipFile(BytesIO(inner)) as archive:
        xlsx = archive.read("science.abm6536_tables_s1_to_s38.xlsx")
    with ZipFile(BytesIO(xlsx)) as z:
        sites = {r["A"]: r for r in sheet(z, 2) if "Pohnpei" in r.get("F", "")}
        families = " ".join(" ".join(r.values()) for r in sheet(z, 33))
    na = {m for m, r in sites.items() if "Na Island" in r["F"]}
    assert na == {"I7111", "I7112", "I7113"} and len(sites) == 11
    assert all("Nan Madol" in r["F"] for m, r in sites.items() if m not in na)
    assert "I30480-I30481" in families
    assert not any(x in families for x in na | {"I30476", "I30477", "I30478"})
    getty = json.loads((folder / "NaGetty.json").read_text())
    assert getty["_label"] == "Na"
    lon, lat = map(float, getty["defined_by"].removeprefix("POINT(").removesuffix(")").split())
    records = json.loads((folder / "NaOSM.json").read_text())["elements"]
    way, = [p for p in records if p["type"] == "way"]
    assert way["id"] == 23708331 and way["tags"]["name"] == "Na"
    nodes = {p["id"]: point(p) for p in records if p["type"] == "node"}
    coastline = [nodes[key] for key in way["nodes"]]
    return inputs, na, sites, (lat, lon), coastline


def bounds(r):
    m = re.match(r"(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?) (?:cal)?CE", r["full_date"])
    if not m:
        raise ValueError(r["full_date"])
    return tuple(map(float, m.groups()))


def main(folder):
    inputs, na, sites, center, coast = read_sources(folder)
    panel = [r for r in read("roster.tsv") if r["period"] == "late"]
    pairs = [p for p in read("pairs.tsv") if p["run"] == "late"]
    exclusions, regions = {}, Counter()
    for p in pairs:
        x, y = (panel[int(p[k])] for k in ("i", "j"))
        if p["tier"] and p["damage"] == "0" and x["country"] == y["country"]:
            regions[x["country"], "overlap"] += 1
            if float(p["Z_all"]) >= 4.43 and float(p["Z_tv"]) >= 2:
                regions[x["country"], "scores"] += 1
        if (x["master_id"] in na) == (y["master_id"] in na):
            continue
        if y["master_id"] in na:
            x, y = y, x
        old, new = km(point(x), point(y)), km(center, point(y))
        # This correction must not change long-range baselines or seeded background pools.
        assert all((old >= threshold) == (new >= threshold) for threshold in (20, 50, 150, 1000))
        if (old >= 10) == (new >= 10):
            continue
        assert old >= 10 and p["cross"] == "1" and y["master_id"] in sites
        assert p["background"] == "0" and p["tier"] and p["damage"] == "0"
        far = max(km(v, point(y)) for v in coast)
        assert far < 10
        ids = x["genetic_id"], y["genetic_id"]
        exclusions[ids] = dict(id1=ids[0], id2=ids[1], source_site_1="Na Island",
                               source_site_2=sites[y["master_id"]]["F"], original_km=round(old, 3),
                               island_point_km=round(new, 3), max_coast_node_km=round(far, 3),
                               original_tier=p["tier"], reason="under 10 km")
    assert len(exclusions) == 24
    counts = []
    for s in read("summary.tsv"):
        removed = list(exclusions.values()) if s["run"] == "late" else []
        counts.append(dict(run=s["run"], people=s["people"], reclassified=len(removed),
                           cross_site=int(s["cross_site"]) - len(removed),
                           overlap=int(s["overlap"]) - len(removed), clean=int(s["clean"]) - len(removed),
                           tier1=int(s["tier1"]) - sum(x["original_tier"] == "1" for x in removed),
                           tier2=int(s["tier2"]) - sum(x["original_tier"] == "2" for x in removed)))
    lookup = {r["genetic_id"]: r for r in panel}
    profile = {(r["id1"], r["id2"]): [float(r[f"chr{k}"]) for k in range(1, 23)]
               for r in read("chromosomes.tsv")}
    review = []
    for c in read("candidates.tsv"):
        ids = c["id1"], c["id2"]
        x, y = [lookup[k] for k in ids]
        assert x["master_id"] != y["master_id"] and x["skeletal_code"] != y["skeletal_code"]
        assert c["dup_skeleton_flag"] == c["in_aadr_fam"] == "False"
        assert x["country"] == y["country"]
        country = x["country"]
        (a, b), (d, e) = bounds(x), bounds(y)
        if ids in exclusions:
            note = "Liu S2 and S33. Na Island to Nan Madol below 10 km. No listed pair."
        elif country == "Fiji":
            note = "Feldman S1Q. KIN favors unrelated over third degree by 9.418 log likelihood units."
        else:
            assert country == "Vanuatu"
            note = "Lipson 2018 and 2020. Distinct burials. Pairwise kinship unverified."
        review.append(dict(id1=ids[0], id2=ids[1], nominal_tier=c["tier"],
                           retained_cross_site=int(ids not in exclusions),
                           source_interval_gap_years=max(0., max(a, d) - min(b, e)),
                           sex1=x["sex"], sex2=y["sex"], mt1=x["mt_haplo"], mt2=y["mt_haplo"],
                           y1=x["y_haplo"], y2=y["y_haplo"],
                           min_chr_ratio=min(profile[ids]), max_chr_ratio=max(profile[ids]),
                           same_region_eligible=regions[country, "overlap"],
                           same_region_both_scores=regions[country, "scores"], evidence=note))
    write("inputs.tsv", inputs)
    write("reviewed_summary.tsv", counts)
    write("distance_review.tsv", list(exclusions.values()))
    write("candidate_review.tsv", review)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="source supplements and gazetteer downloads")
    main(parser.parse_args().folder)
