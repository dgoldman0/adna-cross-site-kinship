"""Resolve the new capture cohort from the published genetic identifiers and library lists."""
import csv
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from genetic_network.identity import Registry

COLLECTION = "5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
BUNDLE = "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
GRAPH = "66c2e6fa6791ca7244814783ac76ebdd4cca0c81e6a85e9c5dface320fafef7e"
CONTROL = "R42.SG"
CAPTURE = "4. New sample (capture)"
COUNTS = {
    CAPTURE: 9426,
    "4. New sample (shotgun)": 71,
    "3. Previously published sample with new capture data": 223,
    "2. Previously published sample with new shotgun data": 296,
    "1. Previously published data (ancient)": 5820,
    "1. Previously published data (modern)": 503,
}


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    with Path(path).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def index(rows, field):
    result = {}
    for row in rows:
        value = row[field]
        require(value and value not in result, f"Missing or repeated {field}: {value}")
        result[value] = row
    return result


def sheet(book, number):
    """Read the pinned workbook's shared strings and sparse cells by column letter."""
    with ZipFile(book) as z:
        strings = ["".join(item.itertext()) for item in
                   ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open(f"xl/worksheets/sheet{number}.xml") as src:
            for _, elem in ElementTree.iterparse(src):
                if not elem.tag.endswith("}row"):
                    continue
                row = {}
                for cell in elem:
                    v = cell.find("{*}v")
                    if v is not None:
                        col = re.sub("[0-9]", "", cell.attrib["r"])
                        row[col] = strings[int(v.text)] if cell.get("t") == "s" else v.text
                if int(elem.attrib["r"]) > 2:
                    yield row
                elem.clear()


def reference(release, panel):
    registry = Registry(release, collection=COLLECTION)
    require(registry.release == GRAPH, "Unexpected graph")
    rows = read(panel / "panel.tsv")
    profiles = [(r["genetic_id"], r["master_id"]) for r in rows]
    selected = registry.screen(profiles)
    counts = Counter(selected.reasons)
    require(counts == {"keep": 14399, "held": 76, "dropped": 3}, f"Reference changed: {counts}")
    return registry, selected


def public_assays(annotation):
    by_master = defaultdict(set)
    with annotation.open(encoding="utf8") as f:
        fields = next(f).split("\t")
        require(fields[2] == "Individual ID", "Wrong AADR annotation")
        for line in f:
            cols = line.split("\t")
            by_master[cols[2]].add(cols[0])
    return by_master, set().union(*by_master.values())


def library_summary(row, libraries):
    ids = {r["A"] for r in libraries}
    require(ids == set(row["D"].split(",")) and len(ids) == len(libraries)
            and all(r["B"] == row["B"] and r["C"] == row["A"] for r in libraries),
            f"Library mismatch for {row['A']}")
    treatments = {r["G"] for r in libraries}
    require(treatments and treatments <= {"partial", "plus", "minus", "USER"}, "Unknown treatment")
    sexes = {r["Y"] for r in libraries} & {"M", "F"}
    labels = {r["U"] for r in libraries} - {"..", "n/a (<2x)"}
    return dict(libraries=len(ids), udg=",".join(sorted(treatments)),
                tv_only_guard=int("minus" in treatments),
                sex=next(iter(sexes)) if len(sexes) == 1 else "U",
                mt_library_labels=",".join(sorted(labels)))


def cohort(ind, book, ena, annotation, aadr_ind, registry, out):
    table = index(sheet(book, 1), "A")
    require(len(table) == len(index(table.values(), "B")) == 22274, "Wrong Table 1")
    libraries = defaultdict(list)
    for row in sheet(book, 3):
        if row.get("D") == "4. New sample":
            libraries[row["C"]].append(row)
    expected = {gid for gid, r in table.items() if r["J"] == CAPTURE}
    require(set(libraries) == expected, "Capture libraries and Table 1 disagree")
    runs = index(read(ena), "sample_alias")
    triples = sorted("\t".join((gid, r["run_accession"], r["sample_accession"]))
                     for gid, r in runs.items())
    ena_digest = hashlib.sha256(("\n".join(triples) + "\n").encode()).hexdigest()
    require(ena_digest == "2b5beee81f122262e10b68bf55beca7a7a3143c0389f71b64e90c20c9f13b76c",
            "ENA assay-to-accession mapping changed")
    require(len(index(runs.values(), "run_accession")) == 10016 and
            runs.keys() == {gid for gid, r in table.items() if r["J"][0] in "234"},
            "ENA accessions differ from the assays with new data")
    source = [line.split() for line in ind.read_text().splitlines()]
    ids = [gid for gid, _, _ in source]
    counts = Counter(table[gid]["J"] for gid in ids)
    require(len(set(ids)) == len(ids) == 16339 and counts == COUNTS, "Changed TGENO membership")
    require(table[CONTROL]["J"] == "1. Previously published data (ancient)", "Wrong control")
    write(out / "source_counts.tsv", [
        dict(table_1_category=key, source_rows=n, selected=n if key == CAPTURE else 0)
        for key, n in COUNTS.items()])

    by_master, annotated = public_assays(annotation)
    aadr = {line.split()[0] for line in aadr_ind.read_text().splitlines()}
    owner = {mid: gid for gid, mid in registry.masters.items()}
    result = []
    for number, gid in enumerate(ids, 1):
        if gid not in expected:
            continue
        r, run = table[gid], runs[gid]
        mid = r["B"]
        require(source[number - 1][2] == "NewAncientSample", f"Unexpected label for {gid}")
        require(r["O"] in {"0", "1"} and r["N"] in {"SE", "N", "C", "E", "SW"}
                and int(r["M"]) > 0 and float(r["L"]) > 0, f"Invalid metadata: {gid}")
        require(r["E"] == r["F"] == r["G"] == "anonymized", "Check source geography")
        names = {gid, registry.dropped.get(gid), owner.get(mid)} & registry.masters.keys()
        match = "exact" if registry.masters.get(gid) == mid else "review" if names else ""
        if names and gid not in names and len(names) == 1 and mid in owner:
            match = "master_only"
        aadr_ids = by_master.get(mid, set()) | ({gid} & aadr) | ({gid} & annotated)
        result.append(dict(
            source_row=number, genetic_id=gid, master_id=mid,
            run_accession=run["run_accession"], sample_accession=run["sample_accession"],
            region=r["N"], mean_bp=int(r["M"]), assay=r["K"],
            mean_coverage=format(float(r["L"]), ".12g"), unrelated_set=r["O"],
            **library_summary(r, libraries[gid]), registry_match=match,
            registry_assays=",".join(sorted(names)), registry_held=int(bool(names & registry.held)),
            aadr_assays=",".join(sorted(aadr_ids)), aadr_2m_exact=int(gid in aadr)))
    require(len(result) == len(index(result, "master_id")) == 9426, "Incomplete capture roster")
    require(sum(r["libraries"] for r in result) == 17880, "Incomplete library list")
    write(out / "capture.tsv", result)
    return ids, result
