"""Cross-check all five historical specimens and their nominated capture libraries."""
from collections import Counter
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "screen"))
from collect import check, read, sha, write

PAPERS = [
    ("10.1038/s41586-025-08913-3", "b654d734f55d00787b76fdc4708e95faa7e37f114db8ff6ea91d94ba453a4e63"),
    ("10.1038/s41586-026-10358-1", "0f1ffa445752d37c2df5a2686b972a9d6092c6b8e1e3767c7132702819a1a0c1"),
]


def rows(book, number):
    with ZipFile(book) as archive:
        strings = ["".join(item.itertext()) for item in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        with archive.open(f"xl/worksheets/sheet{number}.xml") as stream:
            for _, element in ET.iterparse(stream):
                if element.tag.endswith("}row"):
                    r = {}
                    for c in element:
                        v = c.find("{*}v")
                        if v is not None:
                            r[re.sub(r"\d", "", c.get("r"))] = strings[int(v.text)] if c.get("t") == "s" else v.text
                    yield int(element.get("r")), r
                    element.clear()


def extract(out, punic, akbari):
    pins = []
    for path, (doi, checksum) in zip((punic, akbari), PAPERS):
        check(sha(path) == checksum, "Workbook changed: " + doi)
        pins.append(dict(input="doi:" + doi + " supplementary tables", bytes=path.stat().st_size, sha256=checksum))
    original = [r for r in read(out / "inputs.tsv") if not r["input"].startswith("doi:")]
    people = {r["id"]: r for r in read(out / "people.tsv")}
    nominations = {r["a"]: r["b"] for r in read(out / "targets.tsv")
                   if r["run"] == "punic" and r["role"] == "lead"}
    ids = {people[g]["master"] for g in nominations}
    new = {people[g]["master"].split(":")[1] for g in nominations.values()}
    def lookup(book, n, labels):
        matches = [(i, r) for i, r in rows(book, n) if r.get("B") in labels]
        result = {r["B"]: (i, r) for i, r in matches}
        check(len(matches) == len(result), "Ambiguous individual")
        return result
    published = lookup(punic, 3, ids | new)
    dates = lookup(punic, 4, ids)
    captures = lookup(akbari, 1, ids | new)
    check(set(published) == ids and new <= captures.keys(), "Specimen crosswalk changed")
    pair_counts = {}
    for table in (8, 11):
        counts = Counter()
        for _, r in rows(punic, table):
            endpoints = {r.get("A"), r.get("B")}
            check(not endpoints & new, "Recheck published kinship")
            counts.update(endpoints & ids)
        pair_counts[table] = counts
    results = []
    for a, b in sorted(nominations.items()):
        hist, sample = people[a], people[b]
        master = hist["master"]
        i, old = published[master]
        j, previous = captures.get(master, ("", {}))
        k, query = captures[sample["master"].split(":")[1]]
        idx, dated = dates.get(master, ("", {}))
        code = old["C"].split()[0]
        check(code in hist["skeletal_code"] and old["L"] == "Tunis, Carthage"
              and hist["sex"] == old["T"] and float(old["G"]) == float(hist["mean_bp"]), "Historical record")
        check(old["I"] == hist["date_raw"] and bool(dated) == old["F"].startswith("Direct")
              and (not dated or (dated["D"] == code and dated["R"] in old["I"])), "Carthage date")
        check(query["A"] == b.split(":")[1] and query["E"] == "anonymized"
              and query["M"] == sample["mean_bp"] and query["N"] == sample["region"]
              and query["O"] == sample["unrelated"], "Capture mismatch")
        if previous:
            check(old["AH"] in previous["C"].split(",") and previous["M"] == old["G"],
                  "Original library or mean differs")
        prior = set(previous.get("C", old["AH"]).split(","))
        check(prior.isdisjoint(query["C"].split(",")), "Library overlap")
        results.append(dict(historical=a, capture=b, ringbauer_table3_row=i, specimen=old["C"],
            tissue=old["D"], original_library=old["AH"], original_markers=old["S"],
            original_mt=old["AB"], original_category=old["K"], original_assessment=old["AJ"],
            original_family=old["U"], dating_basis=old["F"],
            table8_pairs=pair_counts[8][master], table11_pairs=pair_counts[11][master],
            ringbauer_table4_row=idx, c14_lab=dated.get("R", ""), date=old["I"],
            method="direct" if idx else "context", akbari_table1_prior_row=j,
            prior_assay=previous.get("A", ""), prior_libraries=",".join(sorted(prior)),
            akbari_table1_new_row=k, capture_libraries=query["C"],
            capture_location=query["E"], capture_mean_bp=query["M"]))
    write(out / "specimens.tsv", results)
    write(out / "inputs.tsv", original + pins)


if __name__ == "__main__":
    extract(*map(Path, sys.argv[1:]))
