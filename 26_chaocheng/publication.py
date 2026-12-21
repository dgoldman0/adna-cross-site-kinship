"""Audit public archive identifiers and the published Chaocheng comparisons."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "25_northern_song"))
import xigao as prior
from study import REFS, require, table, url, write

NA = prior.NA
CC = "Shandong_CC_Tang_Song"
OUTLIERS = CC + "_o1"
HRA = "https://ngdc.cncb.ac.cn/gsa-human/browse/HRA021148"
CATALOG_ROWS = "09e3562c54a029d170a9226f2681a7a9183c836358ce99886a131f3d83621141"
BOOKS = {**prior.BOOKS,
         4: "5f305c12791817fed5ea773b57172ca31a0fda9efa459cd9b5bd59dc826bff22",
         14: "1413d976983b7c7c2d18b3e388227c7e8420978695f6349cc4e8e9029ac4fd64",
         15: "621f401d3e38786f109d3c4a7bc6090836d7e83c2a49c31218a0263e8bd630d1"}


def sheets(path, numbers=(1, 2)):
    with zipfile.ZipFile(path) as z:
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t")).strip()
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for i in numbers:
            rows = []
            for row in ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml")).findall(".//{*}row"):
                cells = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value:
                        cells[cell.get("r").rstrip("0123456789")] = (
                            strings[int(value)] if cell.get("t") == "s" else value)
                if cells:
                    rows.append(cells)
            yield rows[1:]


def medieval_source(folder, inputs, roster):
    name = "41598_2025_99743_MOESM1_ESM.xlsx"
    source = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12075576.1/" + name
    digest = "45441d27df10282a5b81ba2e4976f8b149a63099a383bba524c97dd330bfc8b4"
    inputs.append(prior.item(folder / name, source, digest))
    k = "IRN85.TW.SG"
    person = roster[k]
    records = []
    for sheet in sheets(folder / name, (1, 3, 4)):
        row, = [r for r in sheet if r.get("A") == person["master_id"]]
        records.append(row)
    context, capture, combined = records
    require(person["locality"].startswith(context["D"]) and person["sex"] == "F"
            and context["W"].upper() == combined["Z"] == "FEMALE"
            and {capture["E"], combined["E"]} <= set(person["libraries"].split(","))
            and capture["Y"] == combined["S"] == "W3b" and person["mt"] == NA
            and context["Q"] == context["S"] == "CE", "Kalmakareh source identity")
    return (dict(person=k, registry=person["date"], published=context["P"] + "-" + context["R"] + " CE",
                 measurement=context["O"], method=context["T"], calibration=context["U"],
                 capture=capture["E"], combined=combined["E"], mt=combined["S"]), source, digest)


def index(rows, column="A"):
    by_key = {row[column]: row for row in rows}
    require(len(by_key) == len(rows), "Repeated identifier in " + column)
    return by_key


def metadata(folder, inputs, out):
    path = folder / "HRA021148.xlsx"
    people, runs = sheets(path)
    # GSA generates the workbook with fresh ZIP timestamps. Verify the full
    # content of both tables and retain the actual byte digest of each export.
    data = json.dumps([sorted(block, key=lambda r: r["A"]) for block in (people, runs)],
                      sort_keys=True, separators=(",", ":")).encode()
    require(sha256(data).hexdigest() == CATALOG_ROWS, "Changed GSA sample or run metadata")
    inputs.append(dict(input_id=path.name, public_source_accession=HRA,
                       size_bytes=path.stat().st_size, sha256=prior.sha(path)))
    inputs.append(dict(input_id="HRA021148.canonical", public_source_accession=HRA,
                       size_bytes=len(data), sha256=CATALOG_ROWS))
    samples = index(people, "B")
    by_sample = index(runs, "G")
    require(len(index(runs)) == len(index(people)) == len(samples) == 112 and
            index(people, "D").keys() == by_sample.keys(), "Archive sample identities")
    result = {}
    for k in ("CC_32", "CC_35", "LX_8", "LX_9"):
        r = samples[k]
        run = by_sample[r["D"]]
        require(k == r["E"] == r["F"] == run["B"], "Archive run title")
        size = re.fullmatch(run["A"] + r"\.bam \((\d+) bytes\)", run["C"])
        require(size, "Alignment metadata")
        result[k] = dict(person=k, individual=r["A"], sex=r["C"], sample=r["D"],
                         experiment=run["D"], run=run["A"], strategy=run["F"],
                         bam_bytes=size[1], access="controlled", committee="HDAC010170")
    write(out / "archive.tsv", result.values())
    return result


def queries(books, archive, roster, out):
    site = index(books[2])
    qc = index([r for r in books[3] if r.get("Z") in (CC, OUTLIERS)])
    pair = sorted(k for k, r in qc.items() if r["Z"] == OUTLIERS)
    require(pair == ["CC_32", "CC_35"] and len(qc) == 26, "S2 cohort")
    result = {}
    for k, r in sorted(qc.items()):
        a = site[k]
        require(a["H"] == "ChaoChengSanLiYingNan" and a["D"] == "Tang and Song"
                and r["Y"] == "included in this study", "S1 vs S2 " + k)
        if k not in pair:
            continue
        meta = archive[k]
        require(meta["sex"] == {"XX": "female", "XY": "male"}[r["T"]], "Sex " + k)
        aliases = {k, k.replace("_", ""), meta["individual"], meta["sample"], meta["run"]}
        for p in roster.values():
            require(not aliases.intersection([p["master_id"], p["genetic_id"], p["skeletal_code"],
                                              *p["libraries"].split(",")]) and
                    "chaocheng" not in p["locality"].lower(), "Review identity " + k)
        result[k] = dict(person=k, grave=a["B"], site=a["H"], period=a["D"], sex=r["T"],
                         mt=r["I"], Y=r["K"] if r["K"] != "NA" else NA, depth=r["O"],
                         reported_1240k=r["Q"], assay=meta["strategy"])
    write(out / "queries.tsv", result.values())
    # S4 uses CC35 for the second person. Only reconcile the two known aliases.
    alias = {k.replace("_", ""): k for k in pair}
    within = [dict(pair=r["A"], reported=r["B"], p0_mean=r["C"], overlap=r["D"])
              for r in books[5] if sorted(alias.get(k, k) for k in r["A"].split(",")) == pair]
    require(len(within) == 1, "S4 pair")
    write(out / "within.tsv", within)
    return result


def references(rows, roster, out):
    iran = {k: p for k, p in roster.items() if p["country"] == "Iran"}
    require(len(iran) == 100, "Iran roster")
    hasanlu = {p["master_id"] for p in iran.values() if p["locality"].startswith("Hasanlu ")}
    require(len(hasanlu) == 20 and len(rows) == 1067 and
            not any(r["A"].split(".")[0] in hasanlu or "hasanlu" in r.get("K", "").lower()
                    for r in rows), "Review S3 Hasanlu identities")
    review = []
    for r in rows:
        if r.get("L") != "Iran":
            continue
        shared = set(r["AC"].split(","))
        possible = [(k, p) for k, p in iran.items() if p["master_id"] == r["A"] or
                    r["B"] == p["skeletal_code"] or shared.intersection(p["libraries"].split(","))]
        require(len(possible) <= 1, "Multiple potential matches " + r["A"])
        reason, k, overlap = "absent", NA, set()
        if possible:
            (k, p), = possible
            overlap = shared.intersection(p["libraries"].split(","))
            require(overlap and r["S"] == p["sex"] and r["X"] == p["mt"] and
                    p["locality"].startswith(r["K"]), "Review " + k)
            reason = "ID+library" if p["master_id"] == r["A"] else "specimen+library"
            require(reason == "ID+library" or p["skeletal_code"] == r["B"], k)
        review.append(dict(s3_id=r["A"], specimen=r["B"], site=r["K"], group=r["J"],
                           person=k, basis=reason, shared_libraries=",".join(sorted(overlap)) or NA))
    write(out / "references.tsv", review)


def statistics(books, out):
    # Each S13 block is ordered differently. Join on X, never on sheet row.
    header, = [r for r in books[14] if r.get("C") == "X" and r.get("Y") == "X"]
    rows = books[14][books[14].index(header) + 1:]
    groups = []
    for left, group, x, right, columns in [
            ("A", "B", "C", "E", "FGHIJ"), ("L", "M", "N", "P", "QRSTU"),
            ("W", "X", "Y", "AA", ["AB", "AC", "AD", "AE", "AF"])]:
        block = index([r for r in rows if x in r], x)
        require(all(r[left] == "Shandong_H_Fudamen" and r[right] == "Mbuti.DG"
                    and r[group] == (CC if x == "C" else OUTLIERS) for r in block.values()), x)
        groups.append({name: [r[c] for c in columns] for name, r in block.items()})
    other, pair, tv = groups
    require(tv.keys() <= pair.keys() <= other.keys(), "Reference groups")
    values = []
    for name in sorted(other):
        record = dict(reference=name)
        for label, group in zip(("other24", "pair", "tv"), groups):
            for field, value in zip(("f4", "Z", "n1", "n2", "total"), group.get(name, [NA]*5)):
                record[label + "_" + field] = value
        record["same_five_values"] = int(pair[name] == tv[name]) if name in tv else NA
        values.append(record)
    write(out / "contrasts.tsv", values)
    # S14B's printed D:G headings and numeric layout disagree. Keep the original headings.
    cols = "ABCDEFGH"
    heading, = [r for r in books[15] if r.get("C") == "source2"]
    models = [{c + "_" + heading[c]: r[c] for c in cols}
              for r in books[15] if r["A"] == OUTLIERS]
    write(out / "models.tsv", models)


def markers(path, out):
    # Reported derived states in Qin et al., STAR Methods. No read calls here.
    reported = [("M614", 7177189, "G->A"), ("PF6042", 15874245, "C->T"),
                ("M781", 21917832, "T->C"), ("PF6250", 8439542, "G->A"),
                ("PF6463", 16183412, "C->A")]
    positions = {str(p): [] for _, p, _ in reported}
    with path.open() as f:
        for chrom, marker, node, pos, change, a, b in csv.reader(f, delimiter="\t"):
            if chrom == "chry" and pos in positions:
                positions[pos].append((marker, node, change))
    checks = []
    for name, pos, change in reported:
        entries = positions[str(pos)]
        matches = {n for m, n, c in entries if m == name and c == change}
        if name == "PF6250":
            require(matches == {"R1b"} and {(n, c) for m, n, c in entries} == {("R1b", change)},
                    "R1b marker anchor")
        checks.append(dict(marker=name, position=pos, reported=change,
                           reference=",".join("/".join(r) for r in sorted(entries)) or NA,
                           concordant_node=",".join(sorted(matches)) or NA,
                           used=int(name == "PF6250")))
    write(out / "markers.tsv", checks)


def read_sources(folder, inputs, roster, out):
    books = {}
    for i, h in sorted(BOOKS.items()):
        name = f"{prior.BASE}{i}.xlsx"
        inputs.append(prior.item(folder / name, "https://ars.els-cdn.com/content/image/" + name, h))
        books[i] = list(prior.workbook(folder / name))
    for name, ref in REFS.items():
        inputs.append(prior.item(folder / name, url(name), ref[-1]))
    archive = metadata(folder, inputs, out)
    selected = queries(books, archive, roster, out)
    references(books[4], roster, out)
    statistics(books, out)
    markers(folder / "markers.txt", out)
    return selected
