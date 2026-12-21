"""Study 20. Public country inventory, eligibility, specimen checks and reported relationships."""
import argparse
import csv
from collections import Counter, defaultdict
from itertools import combinations
import math
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE/"outputs"
LEVANT = ROOT/"04_eastern_mediterranean/levant/bronze_age/outputs"
SEVAN = ROOT/"14_south_caucasus/lake_sevan/outputs"
sys.path.append(str(LEVANT.parent))
from roster import ANNO, IND, GENO, SNP, PIN, check, damage, dates, digest, pins, read, require, write

COUNTRIES = ("Iran", "Iraq", "Bahrain", "Yemen", "Saudi Arabia", "Oman", "Qatar", "Kuwait", "United Arab Emirates")
SOQ = "NIHMS1961394-supplement-Supplementary_Data.xlsx"
PDF = "NIHMS1961394-supplement-Supplementary_Information.pdf"
HASHES = {SOQ: "c76d4914e48350ff84537acacb6c6e23949c6c024a1aa2cba03a75c1de478ce1",
          PDF: "f06e98e82213ac1fb40a830fd1a5c583601a277e0d595df2c6fad3507ed6df94"}
CHAIN = ("I20693", "I20694", "I20695", "I20691")
PARENTS = {16: "I20694", 17: "I20695", 18: "I20694", 21: "I21108"}
COMPARISONS = [LEVANT/"people.tsv", LEVANT/"controls.tsv", SEVAN/"people.tsv", SEVAN/"relationships.tsv"]


def pair(r):
    return r["a"], r["b"]


def gap(a, b):
    return max(0, max(int(a["early"]), int(b["early"])) - min(int(a["late"]), int(b["late"])))


def km(a, b):
    if "NA" in (a["lat"], b["lat"], a["lon"], b["lon"]):
        return None
    x, y, u, v = (math.radians(float(r[k])) for r in (a, b) for k in ("lat", "lon"))
    h = math.sin((x-u)/2)**2 + math.cos(x)*math.cos(u)*math.sin((y-v)/2)**2
    return 12742*math.asin(math.sqrt(h))


def adjacent():
    extra = {}
    for p in read(LEVANT/"people.tsv"):
        if p["region"] in ("Bronze", "Levant"):
            extra[p["genetic_id"]] = ("early_Levant" if p["region"] == "Bronze" else "later_Levant", p)
    for p in read(SEVAN/"people.tsv"):
        extra[p["genetic_id"]] = ("Sevan", p)
    require(len(extra) == 146, "Changed neighboring studies")
    return extra


def select(anno, ind):
    with ind.open() as f:
        names = [line.split()[0] for line in f]
    idx = {x: i for i, x in enumerate(names)}
    require(len(idx) == len(names), "Repeated assay in index")
    extra = adjacent()
    candidates, outside, excluded = defaultdict(list), {}, []
    counts = {k: Counter() for k in COUNTRIES}
    with anno.open(encoding="utf-8", newline="") as f:
        for raw in csv.reader(f, delimiter="\t"):
            if raw[16].strip() not in counts and raw[0].strip() not in extra:
                continue
            r = [v.strip() for v in raw]
            if r[0] in extra:
                outside[r[0]] = r
                continue
            c = counts[r[16]]
            if r[9] == "Modern":
                c["modern"] += 1
                continue
            c["ancient"] += 1
            require(-20000 <= 1950-float(r[10]) <= 1850, "Review date "+r[0])
            if r[0] not in idx:
                reason = "absent"
            elif not r[47].upper().startswith(("PASS", "MERGE_PASS", "PROVISIONAL_PASS")):
                reason = "assessment"
            elif damage(r):
                reason = "damage"
            elif not r[26].isdigit() or int(r[26]) < 10000:
                reason = "coverage"
            else:
                candidates[r[2]].append(r)
                continue
            excluded.append((r, reason))
    require(set(outside) == set(extra), "Missing comparison assay")
    selected = [(r, extra[k][0]) for k, r in outside.items()]
    for options in candidates.values():
        r, *rest = sorted(options, key=lambda v: (-int(v[26]), v[0]))
        selected.append((r, "core" if int(r[26]) >= 50000 else "lower"))
        excluded.extend((v, "alternate") for v in rest)
    people = {}
    for r, group in sorted(selected, key=lambda t: t[0][2]):
        k = r[2]
        require(k not in people and r[0] in idx and r[30] in ("M", "F", "U"), "Unresolved identity "+k)
        prior = extra.get(r[0], (None, {}))[1]
        if prior:
            require((k, r[3], r[30]) == tuple(prior[f] for f in ("master_id", "skeletal_code", "sex")),
                    "Changed comparison identity "+k)
        else:
            counts[r[16]][group] += 1
        site = prior.get("locality", r[15])
        text = prior.get("date", r[12])
        early, late = dates(text)
        require(early <= late, "Dates "+k)
        if not prior:
            require(early <= 1950-float(r[10]) <= late and r[3] not in ("", ".."), "Source "+k)
        basis = ("direct_warning" if r[9].startswith("Direct (WARNING") else "direct" if r[9].startswith("Direct")
                 else "relative" if re.search("family|sibling|relativ", r[9], re.I) else "context")
        people[k] = dict(master_id=k, genetic_id=r[0], source_row=idx[r[0]], group=group,
            country=prior.get("country", r[16]), site=site.split(" (")[0], locality=site,
            lat=prior.get("lat", r[17]), lon=prior.get("lon", r[18]), mean_ce=1950-float(r[10]),
            early=early, late=late, date=text, basis=basis, method=r[9], sex=r[30], age=r[13],
            skeletal_code=r[3], element=r[4], mt=r[38], y=r[34], assay=r[21], markers=int(r[26]),
            assessment=r[47], warnings=r[48], libraries=r[45], family_labels=r[31],
            publication=r[5], doi=r[7], accession=r[8])
    require(Counter(p["group"] for p in people.values()) ==
            dict(core=137, lower=15, early_Levant=68, later_Levant=26, Sevan=52), "Cohort counts")
    require(len({(p["locality"], p["skeletal_code"].casefold()) for p in people.values()}) == len(people),
            "Skeletal code repeated at one locality")
    libs = [x.strip() for p in people.values() for x in p["libraries"].split(",") if x.strip() not in ("", "..")]
    require(len(set(libs)) == len(libs), "Shared library")
    inventory = []
    for country, n in counts.items():
        chosen = [p for p in people.values() if p["country"] == country and p["group"] in ("core", "lower")]
        main = [p for p in chosen if p["group"] == "core"]
        inventory.append(dict(country=country, ancient_assays=n["ancient"], modern_excluded=n["modern"],
            core=n["core"], lower=n["lower"], excluded_assays=n["ancient"]-len(chosen),
            core_sites=len({p["locality"] for p in main}), extended_sites=len({p["locality"] for p in chosen}),
            earliest_mean=min((p["mean_ce"] for p in main), default="NA"),
            latest_mean=max((p["mean_ce"] for p in main), default="NA")))
    omitted = [dict(genetic_id=r[0], master_id=r[2], country=r[16], site=r[15], markers=r[26],
                    assessment=r[47], reason=why) for r, why in sorted(excluded)]
    return people, inventory, omitted


def sheets(path):
    require(digest(path) == HASHES[SOQ], "Check the Soqotra supplement")
    with ZipFile(path) as z:
        strings = ["".join(v.text or "" for v in item.findall(".//{*}t")).strip()
                   for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for i in (1, 2, 12, 13):
            for row in ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml")).find("{*}sheetData"):
                fields = {}
                for cell in row:
                    value = cell.findtext("{*}v")
                    if value:
                        fields[cell.get("r").rstrip("0123456789")] = (strings[int(value)]
                            if cell.get("t") == "s" else value.strip())
                yield i, int(row.get("r")), fields


def archive_edges(people):
    edges = {}
    for p in people.values():
        for rel in p["family_labels"].split(","):
            if rel.count(":") != 2:
                continue
            degree, x, y = rel.split(":")
            if x in people and y in people and x != y:
                edges[tuple(sorted((x, y)))] = degree
    return edges


def publication(path, people):
    lib, source, rels, ibd = defaultdict(set), {}, {}, {}
    for sheet, n, r in sheets(path):
        x, y = r.get("A"), r.get("B")
        if sheet == 1 and y in people:
            lib[y].add(x)
        elif sheet == 2 and x in people:
            p = people[x]
            require(r["R"] == p["sex"] and r["C"] == p["skeletal_code"], "Published specimen "+x)
            require(set(p["libraries"].split(",")) - {""} <= lib[x], "Library "+x)
            source[x] = dict(master_id=x, sample_row=n, skeletal_code=r["C"], site=p["site"], tafone=r["K"],
                             sex=r["R"], reported_mt=r["W"], archive_mt=p["mt"],
                             reported_y=r.get("T",".."), archive_y=p["y"])
        elif sheet in (12, 13) and x in people and y in people:
            pair_id = tuple(sorted((x, y)))
            if sheet == 12:
                ibd[pair_id] = n
            else:
                require(pair_id not in rels, "Repeated source relation")
                label = r["C"].split(" (")[0]
                rels[pair_id] = (n, label, PARENTS.get(n, "-"))
    require(len(source) == 35 and len(ibd) == 28, "Soqotra sample or IBD table")
    edges = archive_edges(people)
    rows = []
    for a, b in sorted(set(edges) | set(rels)):
        if any(people[k]["group"] not in ("core", "lower") for k in (a, b)):
            continue
        n, label, parent = rels.get((a, b), ("-", "-", "-"))
        degree = edges.get((a, b), "-")
        first = label.startswith("1st") or degree.startswith("1.0")
        group = "core" if all(people[k]["group"] == "core" for k in (a, b)) else "lower"
        rows.append(dict(a=a, b=b, group=group, archive=degree, table13=n, published=label,
                         table12=ibd.get((a,b), "-"), first=int(first), parent=parent))
    return list(source.values()), rows, [dict(a=a, b=b, table12=n) for (a,b),n in sorted(ibd.items())]


def components(people, relations):
    parts = {k: {k} for k in people}
    for a, b in sorted(set(archive_edges(people)) | {pair(r) for r in relations}):
        merged = parts[a] | parts[b]
        for k in merged:
            parts[k] = merged
    for k, p in people.items():
        eligible = [x for x in parts[k] if people[x]["group"] != "lower"]
        chosen = min(eligible, key=lambda x: (-int(people[x]["markers"]), x), default=None)
        p.update(family=min(parts[k]), representative=int(k == chosen))


def prepare(anno, ind, book, pdf, out):
    manifest = pins()
    for p in (anno, ind):
        check(p, next(row for row in manifest if row["input_id"] == p.name))
    for filename, p in ((SOQ, book), (PDF, pdf)):
        require(digest(p) == HASHES[filename], "Supplied material "+filename)
        manifest.append(dict(input_id=filename, public_source_accession="doi:10.1038/s41559-024-02322-x PMC11009077.1",
                             size_bytes=p.stat().st_size, sha256=digest(p)))
    for p in COMPARISONS:
        manifest.append(dict(input_id=str(p.relative_to(ROOT)), public_source_accession="Studies 4 and 14 at 60d9918",
                             size_bytes=p.stat().st_size, sha256=digest(p)))
    people, inventory, excluded = select(anno, ind)
    samples, relationships, ibd = publication(book, people)
    components(people, relationships)
    out.mkdir(parents=True, exist_ok=False)
    for name, rows in (("inputs", manifest), ("people", people.values()), ("countries", inventory),
                       ("excluded", excluded), ("soqotra", samples), ("relationships", relationships),
                       ("published_ibd", ibd)):
        write(out, name, rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("anno", "ind", "book", "pdf", "out"):
        cli.add_argument("--"+name, required=True, type=Path)
    prepare(**vars(cli.parse_args()))
