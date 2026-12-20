"""Identify published comparisons without supplying labels to the scanner."""
import re
import subprocess
from zipfile import ZipFile

from cohorts import OUT, WORK, read
from summaries import key

PAPER = "10.1038/s41586-020-03053-2"
BRAZIL = "10.1038/s41559-023-02114-9"
SOURCES = {
    "fernandes.pdf": ("Supplementary information 4 and 7, Table S5",
                      "bf69f9f2e9771230e49be6f8920706ce5777869420d4141ed8c1f668d09eb33f"),
    "fernandes.xlsx": ("Supplementary Data 13",
                       "78e5fcb691c5730e57b804f1b1f1f81e2ca8b7f1408d05d17a512642cf55adde"),
    "ferraz1_ESM.pdf": ("Supplementary information",
                        "90e35c00a998d51bf32bb78579295c36311d218b14ca2cfb1dae1d59d0551dd5"),
    "ferraz3_ESM.xlsx": ("Data S1A",
                          "b8df6bbbf454778fec8f256f86aa07707636cc7d0f0b36c22b33cd9cc36a7341"),
    "ferraz11_ESM.xlsx": ("Supplementary Data 9",
                          "60ff0638510e507f1aff454da76cf1e2b981e32d3ceeeb8f92a3132eed1e44e3"),
}


def check_sources():
    from assemble import digest
    manifest = []
    for name, (sheet, sha) in SOURCES.items():
        path = WORK / name
        if digest(path) != sha:
            raise ValueError(name)
        doi = BRAZIL if name.startswith("ferraz") else PAPER
        manifest.append(dict(input_id=name, public_source_accession=f"doi:{doi} {sheet}",
                             size_bytes=path.stat().st_size, sha256=sha))
    return manifest


def extract(out):
    from assemble import prepare, write
    manifest = check_sources()
    text = subprocess.check_output(["pdftotext", "-layout", WORK / "fernandes.pdf", "-"], text=True)
    table = text.split("Table S5: Identified pairs")[1].split("Consanguinity analysis")[0]
    pairs = re.findall(r"(\b[A-Z]{1,3}\d{3,5})\s+([A-Z]{1,3}\d{3,5})\s+([123])(?:st|nd|rd) degree", table)
    with ZipFile(WORK / "fernandes.xlsx") as z:
        segments = [r for r in prepare.sheet(z, 13) if r.get("D", "").startswith("X chromosome IBD")]
    with ZipFile(WORK / "ferraz11_ESM.xlsx") as z:
        brazil = [r for r in prepare.sheet(z, 1) if float(r["I"]) in (1, 2, 3)]
    if len(pairs) != 57 or len(segments) != 53 or len(brazil) != 11:
        raise ValueError("Check publication table structure")
    people = {r["master_id"] for r in read("people", OUT)}
    controls = {(r["a"], r["b"]) for r in read("controls", OUT)}
    labels = {"1": "first", "2": "second", "3": "third_or_higher"}
    rows = []

    def entry(source, x, y, label, cm="NA"):
        a, b = key(x, y)
        rows.append(dict(source=source, a=a, b=b, report=label, x_cm=cm,
                         both_in_roster=int(a in people and b in people),
                         control=int((a, b) in controls)))

    for x, y, degree in pairs:
        entry("S5", x, y, labels[degree])
    aliases = {"JBT014": "I9055", "JBT015": "I9054"}
    for r in brazil:
        x, y = (aliases.get(r[c], r[c]) for c in ("A", "B"))
        degree = int(float(r["I"]))
        entry("Ferraz", x, y, ("first", "second", "third")[degree-1])
    for r in segments:
        length = float(re.search(r"of ([0-9.]+) cM", r["D"])[1])
        label = "within_island" if r["C"].startswith("Same island") else "between_islands"
        entry("Data13", r["A"], r["B"], label, length)
    write(out / "public_sources.tsv", manifest)
    write(out / "published.tsv", sorted(rows, key=lambda r: (r["source"], r["a"], r["b"])))


if __name__ == "__main__":
    extract(OUT)
