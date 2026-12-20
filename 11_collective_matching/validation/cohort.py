"""Frozen public AADR sample inventory for the independent family comparison."""
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from evidence import ROOT, PAC, MODES, pair, read, require
from search import components, withhold

REV = "1cbe3c71bf4acaadd45a8caa8f830645e25e3031"
SOURCE = "dgoldman0/adna-cross-site-kinship@" + REV
ANNO = "v66.p1_1240K.aadr.PUB.anno"
IND = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
GENO = "2M.geno.zst"
PANELS = {
    # Country, publication DOI, people, unlinked references, edges, eligible pairs, groups
    "Cassidy": ("United Kingdom", "10.1038/s41586-024-08409-6", 26, 30, 31, 24, 3),
    "Furtwaengler": ("Switzerland", "10.2144/btn-2020-0100", 41, 33, 61, 46, 3),
    "Gretzinger": ("United Kingdom", "10.1038/s41586-022-05247-2", 34, 56, 28, 10, 2),
    "Liu": ("China", "10.1038/s41467-025-56555-w", 24, 53, 29, 23, 3),
    "Narasimhan": ("Russia", "10.1126/science.aat7487", 24, 56, 19, 8, 2),
    "Villalba-Mouco": ("Spain", "10.1126/sciadv.abi7038", 53, 56, 52, 37, 6),
}
FILES = [PAC / "inputs.tsv", PAC / "people.tsv", HERE.parent / "search.py",
         HERE.parent / "evidence.py", ROOT / "02_pacific/prepare.py",
         ROOT / "08_joint_pedigrees/observations.py", ROOT / "08_joint_pedigrees/study.py",
         ROOT / "03_adaptive_kinship/pedigree_model.py", ROOT / "03_adaptive_kinship/pedigree.cpp"]


def sha(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def write(folder, name, rows):
    rows = list(rows)
    with (folder / (name + ".tsv")).open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sources(archive=None):
    expected = {r["input_id"]: r for r in read(PAC / "inputs.tsv")}
    for name in (ANNO, IND, SNP, GENO):
        if archive is not None:
            require(sha(archive / name) == expected[name]["sha256"], name)
        yield expected[name]
    for p in FILES:
        yield dict(input_id=p.relative_to(ROOT).as_posix(), public_source_accession=SOURCE,
                   size_bytes=str(p.stat().st_size), sha256=sha(p))


def choose(anno, ind):
    names = [line.split()[0] for line in ind.read_text().splitlines()]
    index = {g: i for i, g in enumerate(names)}
    require(len(names) == len(index), "Duplicate assay in public order")
    panels = {(v[0], "https://doi.org/" + v[1]): k for k, v in PANELS.items()}
    rows = defaultdict(dict)
    counts = defaultdict(Counter)
    with anno.open(encoding="utf8", newline="") as stream:
        for r in csv.reader(stream, delimiter="\t"):
            panel = panels.get((r[16], r[7]))
            if not panel:
                continue
            reason = counts[panel]
            reason["total"] += 1
            if r[0] not in index or r[10] in ("", ".", "..") or float(r[10]) <= 0:
                reason["absent_or_modern"] += 1
            elif not r[47].upper().startswith(("PASS", "MERGE_PASS", "PROVISIONAL_PASS")):
                reason["assessment"] += 1
            elif not r[26].isdigit() or int(r[26]) < 50000:
                reason["coverage"] += 1
            elif "_d." in r[0] or r[0].endswith("_d") or r[2].endswith("_pmd"):
                reason["damage"] += 1
            else:
                if r[2] in rows[panel]:
                    reason["alternate"] += 1
                rows[panel][r[2]] = min(r, rows[panel].get(r[2], r), key=lambda a: (-int(a[26]), a[0]))
    previous = read(PAC / "people.tsv")
    people, labels, inventory = [], [], []
    for panel, meta in PANELS.items():
        data, degree = rows[panel], {}
        for x, r in data.items():
            for item in r[31].split(","):
                if item.strip() in ("", ".."):
                    continue
                tag, a, b = item.strip().split(":")
                if a not in data or b not in data:
                    continue
                d = tag.split()[0]
                require(a != b and x in (a, b) and d in ("1.0d", "2.0d", "2.5d", "3.0d") and
                        degree.setdefault(pair(a, b), d) == d, "Ambiguous relationship")
        tested = set().union(*degree)
        refs = sorted((x for x, r in data.items() if r[31] == ".." and x not in tested),
                      key=lambda x: (-int(data[x][26]), data[x][0]))[:56]
        groups = components(tested, degree)
        eligible = [q for q in degree if withhold(tested, degree, q).status == "eligible"]
        n = (len(tested), len(refs), len(degree), len(eligible), len({groups[q[0]] for q in eligible}))
        require(n == meta[2:], (panel, n))
        for x in sorted(tested.union(refs)):
            r = data[x]
            people.append(dict(panel=panel, person=x, assay=r[0], source_row=index[r[0]], specimen=r[3],
                locality=r[15], country=r[16], mean_bp=r[10], date=r[12], sex=r[30], mt=r[38], y=r[34],
                markers=int(r[26]), assessment=r[47], warning=r[48], doi=r[7], family_relations=r[31],
                role="family" if x in tested else "reference", component=groups[x][0] if x in tested else "NA"))
        labels.extend(dict(panel=panel, a=a, b=b, degree=degree[a, b]) for a, b in sorted(degree))
        tally = counts[panel]
        fields = ("total", "absent_or_modern", "assessment", "coverage", "damage", "alternate")
        inventory.append(dict(panel=panel, **{k: tally[k] for k in fields}, unused=len(data)-n[0]-n[1],
            family_people=n[0], references=n[1], edges=n[2], pair_queries=n[3], source_groups=n[4],
            comparisons=n[0]*(n[0]-1)//2))
    for new, old in [("person", "master_id"), ("assay", "person")]:
        values = {r[new] for r in people}
        require(len(values) == len(people) and values.isdisjoint(r[old] for r in previous), new)
    check_specimens(people, previous)
    return len(names), people, labels, inventory


def check_specimens(people, previous):
    samples = {(r["specimen"].casefold().strip(), r["locality"].casefold().strip()) for r in people}
    require(len(samples) == len(people) and samples.isdisjoint(
        (p["skeletal_code"].casefold().strip(), p["locality"].casefold().strip()) for p in previous),
        "Repeated specimen within locality")
    require(all(r["specimen"] not in ("", "..") and r["sex"] in ("M", "F", "U")
                and r["mt"] and r["y"] and r["date"] for r in people), "Incomplete metadata")
