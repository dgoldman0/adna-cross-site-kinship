"""Read a frozen public registry and use Discovery's inclusive birth intervals."""
import csv
from hashlib import sha256


def checked_release(registry, revision):
    folder = registry / "releases" / revision
    manifest = folder / "checksums.tsv"
    if sha256(manifest.read_bytes()).hexdigest() != revision:
        raise ValueError(f"Registry manifest does not match {revision}")
    with manifest.open() as stream:
        files = {r["file"]: r for r in csv.DictReader(stream, delimiter="\t")}

    def checked(name):
        path = folder / name
        if sha256(path.read_bytes()).hexdigest() != files[name]["sha256"]:
            raise ValueError(f"Changed registry input {name}")
        return path
    return checked


def load(registry, revision, networks, *, projection=False):
    from genetic_network.chronology import calendar
    from genetic_network.lineages import read
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.lineages.projection import project
    from genetic_network.model import Panel

    checked = checked_release(registry, revision)
    panel = Panel.read(checked("merged.jsonl"))
    mapping = read(checked("context/merged/lineages.jsonl"))
    sources = {n: (Panel.read(checked(f"{n}.jsonl")), read(checked(f"context/{n}/lineages.jsonl")))
               for n in networks}
    evidence = Evidence(panel, mapping, sources)
    if projection:
        project(panel, evidence, read(checked("context/merged/projection.jsonl")))
    births = {}
    for row in read(checked("context/merged/pedigrees.jsonl")):
        if row["kind"] == "birth":
            if row["release"] != panel.digest or row["person"] in births:
                raise ValueError("Wrong release or duplicate birth")
            births[row["person"]] = row
    times, audit = calendar(panel.people, births=births)
    return panel, evidence, times, audit


def minimum_gap(left, right):
    """Unknown dates remain unknown. Birth bounds already include age at death."""
    if left is None or right is None:
        return None
    return max(0, left.first - right.last, right.first - left.last)


def within(gap):
    return gap is not None and gap <= 180


def sort_gap(row):
    gap = row["min_birth_gap_yr"]
    return float("inf") if gap == "NA" else gap
