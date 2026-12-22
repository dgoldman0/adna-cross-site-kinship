"""Bind public historical memberships to the archive without loading genotypes."""
import argparse
import csv
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT), str(ROOT / "28_silk_road")]
from registry_dates import checked_release
from cohort import ANNO, IND, REGISTRY_RELEASE, assign_families, extract_relationships, load_anno_and_ind

OLD = ("mediterranean", "lake_sevan", "middle_east", "pacific", "jewish")
OUT = HERE / "outputs"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prepare(registry, archive):
    from genetic_network.chronology import calendar, calendar_bounds
    from genetic_network.lineages import read as records

    checked = checked_release(registry, REGISTRY_RELEASE)
    inputs = read(ROOT / "28_silk_road/outputs/inputs.tsv")[:4]
    for f in inputs:
        if f["input_id"] in (ANNO, IND) and sha256((archive/f["input_id"]).read_bytes()).hexdigest() != f["sha256"]:
            raise ValueError("Unexpected archive input")
    annotations, indices = load_anno_and_ind(archive)
    ann = {r[0]: r for r in annotations}
    out, controls, skipped = [], [], []
    for name in OLD:
        people = {r["id"]: r for r in records(checked(name+".jsonl")) if r["kind"] == "person"}
        records_in_panel = records(checked(f"context/{name}/pedigrees.jsonl"))
        births = {r["person"]: r for r in records_in_panel if r["kind"] == "birth"}
        times, audit = calendar(people, births)
        members = {}
        for who, person in people.items():
            if who not in ann or who not in indices:
                skipped.append(dict(panel=name, person=who, reason="outside archive"))
                continue
            r = ann[who]
            m = r[2]
            if (person["reserved"] or m in members or person.get("master_id",m) != m
                    or r[47] not in ("Pass","PROVISIONAL_PASS","MERGE_PASS")):
                raise ValueError(f"Unexpected historical membership {who}")
            t = times[who]
            dates = calendar_bounds(person["date"].replace("calBCE-", "calBCE - "))
            members[m] = dict(panel=name, genetic_id=who, master_id=m, source_row=indices[who],
                group="focal", site=r[15].split(" (")[0], locality=r[15], lat=r[17], lon=r[18],
                date=person["date"], early=dates[0] if dates else "NA", late=dates[1] if dates else "NA",
                first_birth=t.first if t else "NA", last_birth=t.last if t else "NA", date_basis=audit[who][0],
                markers=r[26], assessment=r[47], damage=int("_d." in who or "_pmd" in who or who.endswith("_d")),
                skeletal_code=r[3], sex=r[30], mt=r[38], y=r[34], family_labels=r[31])
        rel = extract_relationships(members)
        assign_families(members, rel)
        out.extend(members[m] for m in sorted(members))
        by_id = {r["genetic_id"]: m for m, r in members.items()}
        labels = {(r["a"],r["b"]):r["archive_relation"] for r in rel}
        evidence = {tuple(sorted((by_id[r["a"]],by_id[r["b"]]))):r["evidence"]
                    for r in records_in_panel if r["kind"] == "arm" and r["a"] in by_id and r["b"] in by_id}
        links = {tuple(sorted((by_id[r["a"]],by_id[r["b"]]))) for r in records(checked(name+".jsonl"))
                 if r["kind"] == "link" and r["a"] in by_id and r["b"] in by_id}
        for a,b in combinations(sorted(members),2):
            x,y = members[a],members[b]
            if (x["skeletal_code"] not in ("","..","n/a") and x["skeletal_code"] == y["skeletal_code"]
                    and x["locality"] == y["locality"]):
                evidence[a,b] = "hold"
        for key in sorted(set(labels) | set(evidence) | links):
            controls.append(dict(panel=name, a=key[0], b=key[1], archive=labels.get(key,"-"),
                                 evidence=evidence.get(key,"-"), link=int(key in links)))
    inputs.append(dict(input_id="checksums.tsv", public_source_accession="genetic-networks release "+REGISTRY_RELEASE,
                       size_bytes=(registry/"releases"/REGISTRY_RELEASE/"checksums.tsv").stat().st_size,
                       sha256=REGISTRY_RELEASE))
    for file, rows in (("people",out),("excluded",skipped),("comparisons",controls),("inputs",inputs)):
        write(OUT/(file+".tsv"),rows)
    print(len(out), "eligible historical memberships,",len({r["genetic_id"] for r in out}),"distinct assays")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","registry","builder"):
        p.add_argument("--"+arg, type=Path, required=True)
    args = p.parse_args()
    sys.path.insert(0, str(args.builder.resolve()))
    prepare(args.registry, args.archive)
