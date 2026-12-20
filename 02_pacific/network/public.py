"""Translate the published relationship table and verify the search engine release."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from study import CODE, PILOT, SUPPLEMENT, annotations, digest, pair, read, require


def builder(path):
    """Verify the Python package before importing it. No study registers are opened."""
    root = path.resolve()
    files = sorted((root/"genetic_network").glob("*.py"))
    data = b"".join(f.name.encode()+b"\0"+sha256(f.read_bytes()).digest() for f in files)
    require(sha256(data).hexdigest() == CODE, "Use the pinned Genetic Network Discovery package")
    sys.path.insert(0, str(root))
    from genetic_network import model, reconsider
    for module in (model, reconsider):
        require(Path(module.__file__).resolve().parent == root/"genetic_network",
                "Conflicting network installation")
    return model, reconsider


def supplement(path):
    source, = [r for r in read(PILOT/"inputs.tsv") if r["input_id"] == SUPPLEMENT]
    require(digest(path) == source["sha256"], "Wrong Liu et al. supplement")
    with ZipFile(path) as z:
        inner = z.read("2022_Liu_Science_Micronesia_OnilneTables.zip")
    with ZipFile(BytesIO(inner)) as z:
        workbook = z.read("science.abm6536_tables_s1_to_s38.xlsx")
    with ZipFile(BytesIO(workbook)) as z:
        strings = ["".join(t.text or "" for t in e.findall(".//{*}t"))
                   for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet33.xml"))
    result = {}
    for row in sheet.find("{*}sheetData"):
        if int(row.get("r")) <= 2:
            continue
        cell, = [c for c in row if c.get("r").startswith("E")]
        text = strings[int(cell.findtext("{*}v"))]
        ids = re.findall(r"I\d+", text)
        require(len(ids) == 2, text)
        q = pair(*(i+".AG" for i in ids))
        require(q not in result, text)
        result[q] = (row.get("r"), text)
    require(len(result) == 123, "Incomplete Table S33")
    return result


def relationships(path, people):
    archive = annotations(people)
    published = {q: r for q, r in supplement(path).items() if set(q) <= people.keys()}
    require(not published.keys()-archive.keys() and
            archive.keys()-published.keys() == {("I24499.AG", "I24503.AG")},
            "Recheck archive and source relationship lists")
    for (a, b), tag in sorted(archive.items()):
        row, label = published.get((a, b), ("NA", "no_direct_entry"))
        yield dict(id1=a, id2=b, aadr=tag, s33_row=row, s33=label)
