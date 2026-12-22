"""Study 33 public sources, frozen selection and portable table I/O."""
import csv
from hashlib import sha256
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
OLD = ROOT / "31_inverted_search/outputs"
FAMILY = ROOT / "30_family_haplotypes/outputs"
REV = "2688a5c833703862ab6b4e6164706f88024634cc"
INTERNAL = [
    "02_pacific/prepare.py", "03_adaptive_kinship/followup/archive.py", "registry_dates.py",
    *("30_family_haplotypes/" + s for s in
      ("outputs/anchors.tsv", "outputs/inputs.tsv", "scan.py", "freeze.py", "model.py")),
    *("31_inverted_search/outputs/" + s + ".tsv" for s in
      ("people", "holds", "regional_blocks", "relationships", "review", "inputs",
       "regional_shortlist", "pooled_shortlist")),
]
ENGINE = ["adaptive_kinship/__init__.py", "adaptive_kinship/panels.py",
          "adaptive_kinship/implementation.tsv",
          *("genetic_kinship/" + s + ".py" for s in
            ("__init__", "copies", "markers", "inference", "model", "_native"))]


def check(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(folder, name, rows):
    records = list(rows)
    with (folder / (name + ".tsv")).open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4194304), b""):
            h.update(chunk)
    return h.hexdigest()


def source(path, name, label):
    return dict(input_id=name, public_source_accession=label,
                size_bytes=path.stat().st_size, sha256=digest(path))


def inputs(toolkit):
    files = read(OLD / "inputs.tsv")[:7]
    check(files == read(FAMILY / "inputs.tsv")[:7], "Study 30 and 31 sources differ")
    return files + [source(ROOT / s, s, "adna-cross-site-kinship") for s in INTERNAL] + [
        source(toolkit / s, s, "genetic-network-discovery@" + REV) for s in ENGINE]


def population():
    raw = read(OLD / "people.tsv")
    rows = [p for p in raw if p["hold"] == p["damage"] == "0"]
    check(len(raw) == 1154 and len(rows) == 1145, "Roster changed")
    for key in ("master_id", "genetic_id", "source_row"):
        check(len(set(p[key] for p in rows)) == len(rows), "Duplicate " + key)
    codes = [(p["site"], p["skeletal_code"]) for p in rows
             if p["skeletal_code"] not in ("", "..", "n/a")]
    check(len(set(codes)) == len(codes), "Repeated site and skeletal code")
    groups = {p["person"]: p["block"] for p in read(OLD / "regional_blocks.tsv")}
    lookup = {p["master_id"]: p for p in rows}
    check(lookup.keys() == groups.keys() and list(lookup) == sorted(lookup), "Block roster")
    held = {tuple(sorted((r["a"], r["b"]))) for r in read(OLD / "holds.tsv")}
    check(len(held) == 12, "Pair holds")
    return lookup, groups, held


def plan():
    people, blocks, held = population()
    prior = {(p, r["key"]): r for p in ("regional", "pooled")
             for r in read(OLD / (p + "_shortlist.tsv"))}
    selected = {}
    for r in sorted(read(OLD / "review.tsv"), key=lambda x: x["policy"] != "regional"):
        key, policy = r["key"], r["policy"]
        if r["k"] == "2" or key in selected:
            continue
        src = prior[policy, key]
        names = r["people"].split(",")
        check(sorted(set(names)) == names and len(names) == int(r["k"]) and
              all(n in people for n in names) and not held.intersection(combinations(names, 2)),
              "Invalid group " + key)
        check(src["people"] == r["people"] and src["start"] == r["lo_cm"] and
              src["chrom"] == r["chrom"], "Prior core")
        selected[key] = dict(key=key, people=r["people"], chrom=r["chrom"], start=r["lo_cm"],
                             k=r["k"], policy=policy, flag=r["map_flag"], info=src["info"],
                             strength=src["strength"], earlier_stress=r["stress"])
    check(len(selected) == 72 and sum(x["k"] == "4" for x in selected.values()) == 50,
          "Unexpected review inventory")
    records = {(r["a"], r["b"]) for r in read(OLD / "relationships.tsv")
               if r["evidence"] == "parent_child"}
    anchors = []
    for a in read(FAMILY / "anchors.tsv"):
        q = a["first"], a["second"]
        check(q in records, "Unrecorded relationship")
        reason = ("no_direction" if a["included"] != "1" else
                  "unavailable" if not all(x in people for x in q) else
                  "pair_hold" if q in held else "eligible")
        anchors.append(dict(panel=a["panel"], first=q[0], second=q[1], parent=a["parent"],
                            child=a["child"], status=reason))
    check(len(records) == len(anchors) == 21, "Parent–child inventory")
    return [selected[k] for k in sorted(selected)], anchors


def reference(names, people, blocks, held):
    panels = {p for name in names for p in people[name]["panels"].split(",")}
    used = {blocks[n] for n in names}
    bank = []
    for k, r in people.items():
        if blocks[k] in used or not panels.intersection(r["panels"].split(",")):
            continue
        if any(tuple(sorted((n, k))) in held for n in names):
            continue
        used.add(blocks[k])
        bank.append(k)
    return bank
