"""Reconcile public archive assays with Southern Arc specimen and family records."""
from collections import Counter, defaultdict
import argparse
import csv
from hashlib import file_digest
from io import BytesIO
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ANNO = "v66.p1_1240K.aadr.PUB.anno"
IND = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
GENO = "2M.geno.zst"
ARC = "10.1126/science.abm4247"
ZIP_SHA = "94fd09590bfb5cdd9aa8ed54afa6a033bb84328dae40fa103da3c19a5ec7e8fa"
TRIO = ("I18483", "I18276", "I19326")  # mother, son, man in Tomb 4
PARENTS = {"I18276": "I18483", "I15731": "I18166"}
SITES = {"Noratus": 19, "Lchashen": 17, "Nerkin-Getashen": 9, "Sarukhan": 5, "Norabak": 2}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with Path(path).open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def read(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(out, name, rows, fields=None):
    rows = list(rows)
    with (out / (name + ".tsv")).open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pins():
    files = [r for r in read(ROOT/"02_pacific/outputs/inputs.tsv")
             if r["input_id"] in (ANNO, IND, SNP, GENO)]
    require(len(files) == 4, "Incomplete archive manifest")
    return files


def check(path, row):
    require(path.name == row["input_id"] and path.stat().st_size == int(row["size_bytes"])
            and digest(path) == row["sha256"], "Public input mismatch " + row["input_id"])


def sheet(data):
    """The Harvard workbooks use shared strings and start data on Excel row 2."""
    with ZipFile(BytesIO(data)) as z:
        strings = ["".join(t.text or "" for t in item.findall(".//{*}t"))
                   for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        doc = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in doc.find("{*}sheetData"):
            cells = {}
            for c in row:
                v = c.findtext("{*}v")
                if v:
                    cells[c.get("r").rstrip("0123456789")] = (strings[int(v)] if c.get("t") == "s" else v).strip()
            yield int(row.get("r")), cells


def publication(path):
    require(digest(path) == ZIP_SHA, "Wrong Southern Arc supplement")
    files = [dict(input_id="ChalcolithicBronzeAge_Supplement .zip", public_source_accession="doi:"+ARC,
                  size_bytes=path.stat().st_size, sha256=ZIP_SHA)]
    data = {}
    with ZipFile(path) as z:
        doc, = [n for n in z.namelist() if n.startswith("8_") and n.endswith(".pdf")]
        data[doc] = z.read(doc)
        with ZipFile(BytesIO(z.read("ChalcolithicBronzeAge_SupplementaryDataTables.zip"))) as inner:
            for n in inner.namelist():
                if n.startswith(("DataS1(", "DataS2(")):
                    data[n] = inner.read(n)
    tables = {}
    for name, content in data.items():
        files.append(dict(input_id=name, public_source_accession="doi:"+ARC+" supplement",
                          size_bytes=len(content), sha256=file_digest(BytesIO(content), "sha256").hexdigest()))
        if name.endswith(".xlsx"):
            tables[name[:6]] = list(sheet(content))
    return files, tables


def select(anno, ind):
    with ind.open() as f:
        names = [line.split()[0] for line in f]
    idx = {key: i for i, key in enumerate(names)}
    require(len(idx) == len(names), "Duplicate archive assay")
    kept, omitted = {}, []
    with anno.open(encoding="utf-8", newline="") as f:
        for raw in csv.reader(f, delimiter="\t"):
            if raw[16] != "Armenia" or "Gegharkunik Province" not in raw[15]:
                continue
            r = [x.strip() for x in raw]
            year = 1950 - float(r[10])
            if not -1500 <= year <= -800:
                why = "date"
            elif r[0] not in idx:
                why = "absent"
            elif not r[47].upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
                why = "assessment"
            elif not r[26].isdigit() or int(r[26]) < 50000:
                why = "coverage"
            elif "_d." in r[0] or r[0].endswith("_d") or r[2].endswith("_pmd"):
                why = "damage"
            else:
                prior = kept.get(r[2])
                if prior is None:
                    kept[r[2]] = r
                    continue
                kept[r[2]], r = sorted([prior, r], key=lambda v: (-int(v[26]), v[0]))
                why = "alternate"
            omitted.append(dict(genetic_id=r[0], master_id=r[2], locality=r[15], date=r[12],
                                markers=r[26], assessment=r[47], reason=why))
    people = {}
    for key, r in sorted(kept.items()):
        lo, hi = (-int(x) for x in re.match(r"^(\d+)-(\d+) (?:cal)?BCE", r[12]).groups())
        mean = 1950 - float(r[10])
        require(lo <= mean <= hi and r[30] in ("M", "F") and all(r[k] not in ("", "..")
                for k in (2, 3, 34, 38)), "Unresolved metadata " + key)
        basis = ("relative" if "relativ" in r[9] else
                 "direct" if r[9].startswith("Direct") else "context")
        people[key] = dict(master_id=key, genetic_id=r[0], source_row=idx[r[0]], skeletal_code=r[3],
            element=r[4], site=r[15].split(" (")[0], locality=r[15], lat=r[17], lon=r[18],
            mean_ce=mean, early=lo, late=hi, date=r[12], basis=basis, method=r[9], age=r[13],
            sex=r[30], mt=r[38], y=r[34], assay=r[21], markers=int(r[26]), libraries=r[45],
            assessment=r[47], warnings=r[48], doi=r[7], accession=r[8], family_labels=r[31],
            location_review="two_codes" if key == "I18478" else "ordinary")
    require(Counter(r["site"] for r in people.values()) == SITES, "Changed site sample")
    require(len({(r["site"], r["skeletal_code"].lower()) for r in people.values()}) == len(people),
            "Repeated skeletal code within site")
    libs = [s.strip() for p in people.values() for s in p["libraries"].split(",") if s.strip() not in ("..", "")]
    require(len(libs) == len(set(libs)), "Repeated library")
    return people, omitted


def crosswalk(people, tables):
    libraries = defaultdict(dict)
    for n, r in tables["DataS2"]:
        key = r.get("B")
        if key in people:
            require(r["C"].startswith("PASS") and r["A"] not in libraries[key], "Library status")
            libraries[key][r["A"]] = n
    sources = {}
    for n, r in tables["DataS1"]:
        key = r.get("B")
        if key not in people:
            continue
        p = people[key]
        require(key not in sources and r["U"] == p["sex"] and r["Z"] == p["mt"], "Identity " + key)
        require(set(libraries[key]) == set(r["AF"].split(",")) == set(p["libraries"].split(",")),
                "Conflicting library codes " + key)
        # Retain exact locations and dates for audit, without copying the family's prose.
        others = sorted(set(re.findall(r"I\d+", r["V"])) - {key})
        sources[key] = dict(master_id=key, s1_row=n, s2_rows=",".join(map(str, libraries[key].values())),
            original_code=r["C"], original_date=r["K"], original_site=r["M"], lat=r["O"], lon=r["P"],
            date_changed=int(r["K"] != p["date"]), other_ids=",".join(others) or "none")
    require(set(sources) == {k for k, r in people.items() if r["doi"].endswith(ARC)}
            and len(sources) == 47 and sum(map(len, libraries.values())) == 48, "Source coverage")
    require(sources["I18478"]["s2_rows"] == "215,216" and
            all("Tomb 4;" in sources[k]["original_code"] for k in (TRIO[0], TRIO[2])), "Tomb records")
    return sources


def labels(people, sources, tables):
    by_row = dict(tables["DataS1"])
    edges = defaultdict(set)
    for key, p in people.items():
        for entry in p["family_labels"].split(","):
            if entry.strip() in ("", ".."):
                continue
            relation, x, y = entry.strip().split(":")
            if x in people and y in people:
                require(x != y and key in (x, y), "Unresolved family")
                edges[tuple(sorted((x, y)))].add((key, relation))
    require(len(edges) == 7, "Family list changed")
    for (a, b), entries in sorted(edges.items()):
        tag, = {t for _, t in entries}
        require({x for x, _ in entries} == {a, b}, "Nonreciprocal entry")
        ra, rb = (sources[k]["s1_row"] for k in (a, b))
        description = by_row[ra]["V"]
        require(description == by_row[rb]["V"], "Inconsistent S1 family")
        parent = b if PARENTS.get(a) == b else "unknown"
        ref = (parent+"-"+a+" have a mother-son" if parent != "unknown" else
               r"(?:"+a+"-"+b+"|"+b+"-"+a+r") (?:have a |are )2(?:nd|d) or 3(?:rd|d)")
        require(re.search(ref, description) and
                tag == ("1.0d son-mother" if parent != "unknown" else "2.5d"), "S1 disagreement "+a)
        yield dict(a=a, b=b, recorded=tag, parent=parent, row_a=ra, row_b=rb)


def families(people, controls):
    groups = {k: k for k in people}
    for r in controls:
        pair = {groups[r["a"]], groups[r["b"]]}
        groups = {k: min(pair) if g in pair else g for k, g in groups.items()}
    for k, p in people.items():
        p["family"] = groups[k]
        p["representative"] = int(k == min((x for x in people if groups[x] == groups[k]),
                                           key=lambda x: (-int(people[x]["markers"]), x)))


def build(anno, ind, supplement, out):
    inputs = pins()
    for path in (anno, ind):
        check(path, next(r for r in inputs if r["input_id"] == path.name))
    files, tables = publication(supplement)
    people, omitted = select(anno, ind)
    sources = crosswalk(people, tables)
    controls = list(labels(people, sources, tables))
    families(people, controls)
    out.mkdir(parents=True, exist_ok=False)
    for name, rows in [("inputs", inputs+files), ("people", people.values()), ("excluded", omitted),
                       ("source_review", sorted(sources.values(), key=lambda r:r["master_id"])),
                       ("relationships", controls)]:
        write(out, name, rows)
    print(len(people), "people,", len(omitted), "excluded assays,", len(controls), "published pairs")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("anno", "ind", "supplement", "out"):
        cli.add_argument("--"+arg, type=Path, required=True)
    build(**vars(cli.parse_args()))
