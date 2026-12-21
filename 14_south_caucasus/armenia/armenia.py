"""Prepare the wider public Armenian sample without opening genotype data."""

import argparse
import csv
from collections import Counter, defaultdict
from io import TextIOWrapper
from itertools import combinations
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "20_middle_east"))
from cohort_east import (  # noqa: E402
    ANNO,
    IND,
    SEVAN,
    archive_edges,
    check,
    components,
    damage,
    dates,
    digest,
    gap,
    km,
    pair,
    pins,
    read,
    require,
    write,
)
from cohort import publication, sheet  # noqa: E402

BASE = "76930455b0826c90bb6bfff4ffad0958b87eb7a6"
TOOL = "9918977b19a82bdccd97ec60a1e3246dcb81660a"
LEARN = "41586_2024_8113_MOESM4_ESM.xlsx"
SUPP = {
    2: "2b45e6c7cccb26806a232fec812b5fb03ffe0c4189ff7fdbb00c64c64859a61d",
    3: "7ae722e28882e65bdf38eeae7cc7e0262c16920d4e7b99e172d6b5c53cdb52ea",
}
BEN = {"R11536", "R11545", "R11668", "R11675"}
NER = {"I15732", "I15733"}
FOCUS = BEN | NER | {"I18467", "I19323", "I18470", "I19321", "I18481"}
TESTS = {("I18467", "R11536"), ("I18470", "R11675")}
OLD = ("I18470", "I18481")
PARENTS = {
    ("I14617", "I14619"): "I14619",
    ("I14618", "I14621"): "I14621",
    ("I16536", "I16546"): "I16546",
}
FITS = {"main": (121, 7260), "outside": (69, 2346), "lower": (126, 615)}
ADDITIONAL = ROOT / "23_levant_sevan/hazor/outputs"


def select(archive):
    for record in pins():
        if record["input_id"] in (ANNO, IND):
            check(archive / record["input_id"], record)
    with (archive / IND).open() as f:
        names = [line.split()[0] for line in f]
    idx = {k: i for i, k in enumerate(names)}
    require(len(idx) == len(names), "Assay index")
    old = {r["master_id"]: r for r in read(SEVAN / "people.tsv")}
    tally = Counter()
    options = defaultdict(list)
    omitted = []
    with (archive / ANNO).open(encoding="utf-8", newline="") as f:
        for raw in csv.reader(f, delimiter="\t"):
            if raw[16].strip() != "Armenia" or raw[9].strip() == "Modern":
                continue
            r = [x.strip() for x in raw]
            mean = 1950 - float(r[10])
            tally["nonmodern_assays"] += 1
            if not -1500 <= mean <= -800:
                continue
            tally["within_dates"] += 1
            if r[0] not in idx:
                reason = "index"
            elif not r[47].upper().startswith(("PASS", "MERGE_PASS", "PROVISIONAL_PASS")):
                reason = "assessment"
            elif damage(r):
                reason = "damage"
            elif not r[26].isdigit() or int(r[26]) < 10000:
                reason = "coverage"
            else:
                options[r[2]].append(r)
                continue
            omitted.append((r, reason))
    people = {}
    for k, opts in sorted(options.items()):
        r, *others = sorted(opts, key=lambda x: (-int(x[26]), x[0]))
        omitted.extend((x, "alternate") for x in others)
        early, late = dates(r[12])
        mean = 1950 - float(r[10])
        group = "lower" if int(r[26]) < 50000 else "sevan" if k in old else "outside"
        basis = (
            "relative"
            if "relativ" in r[9].lower()
            else "direct"
            if r[9].partition(":")[0] == "Direct"
            else "context"
        )
        people[k] = dict(
            master_id=k,
            genetic_id=r[0],
            source_row=idx[r[0]],
            group=group,
            country=r[16],
            site=r[15].split(" (")[0],
            locality=r[15],
            lat=r[17],
            lon=r[18],
            mean_ce=mean,
            early=early,
            late=late,
            date=r[12],
            basis=basis,
            method=r[9],
            sex=r[30],
            age=r[13],
            skeletal_code=r[3],
            element=r[4],
            mt=r[38],
            y=r[34],
            assay=r[21],
            markers=int(r[26]),
            assessment=r[47],
            warnings=r[48],
            libraries=r[45],
            family_labels=r[31],
            publication=r[5],
            doi=r[7],
            accession=r[8],
        )
        require(early <= mean <= late and r[30] in ("F", "M") and r[3] not in ("", ".."), k)
        if k in old:
            require(
                all(str(v) == old[k][key] for key, v in people[k].items() if key in old[k]),
                k,
            )
        tally[group] += 1
    require({k for k, p in people.items() if p["group"] == "sevan"} == set(old), "Sevan census")
    require((tally["sevan"], tally["outside"], tally["lower"]) == (52, 69, 5), "Group sizes")
    require(
        len(set((p["site"], p["skeletal_code"].casefold()) for p in people.values()))
        == len(people),
        "Skeletal overlap",
    )
    libraries = [
        s.strip()
        for p in people.values()
        for s in p["libraries"].split(",")
        if s.strip() not in ("", "..")
    ]
    require(len(libraries) == len(set(libraries)), "Shared libraries")
    require(tally["within_dates"] == len(people) + len(omitted), "Unaccounted assays")
    excluded = [
        dict(master_id=r[2], assay=r[0], site=r[15], markers=r[26], reason=reason)
        for r, reason in sorted(omitted)
    ]
    return people, [dict(tally)], excluded


def beniamin(folder, people, inputs):
    tables = {}
    for n, sha in SUPP.items():
        path = folder / f"supp{n}.zip"
        require(digest(path) == sha, "Beniamin supplement")
        url = f"https://cdn.elifesciences.org/articles/79714/elife-79714-supp{n}-v1.zip"
        inputs.append(
            dict(
                input_id=path.name,
                public_source_accession=url,
                size_bytes=path.stat().st_size,
                sha256=sha,
            )
        )
        with ZipFile(path) as z, z.open(z.namelist()[0]) as f:
            tables[n] = {
                r["sample_id"]: (line, r)
                for line, r in enumerate(csv.DictReader(TextIOWrapper(f), delimiter="\t"), 2)
            }
    result = {}
    for k in sorted(BEN):
        i, r = tables[2][k]
        j, t = tables[3][k]
        p = people[k]
        require(
            r["excluded"] == t["excluded"] == "False"
            and r["locality"] == "Beniamin"
            and r["sex (genetic)"][0] == p["sex"]
            and p["skeletal_code"] == r["burial_id"] == t["burial_id"]
            and ("UCIAMS-" + t["UCIAMS_ID"]) in p["date"]
            and str(int(float(t["14C age (BP)"]))) + "±" + str(int(float(t["± (14C age)"])))
            in p["date"],
            k,
        )
        lo, hi = (float(t["calibrated " + s + " (95% CI)"]) for s in ("lower", "upper"))
        require(
            [float(r["date " + s + " (95% CI)"].split()[0]) for s in ("lower", "upper")]
            == [-lo, -hi],
            k,
        )
        result[k] = dict(
            source="Antonio 2024",
            row=i,
            extra_rows=j,
            code=r["burial_id"],
            source_date=f"{-lo:g}–{-hi:g} calBCE",
            source_early=lo,
            source_late=hi,
            note=r["notes"],
        )
    bad = tables[2]["R11655"][1]
    require(
        "R11655" not in people
        and bad["excluded"] == "True"
        and "CONTAM" in bad["notes"]
        and "11536" in bad["notes"]
        and "11655" in result["R11536"]["note"],
        "Contamination guard",
    )
    return result


def lernakert(path, people, inputs):
    rec = next(
        r for r in read(ROOT / "20_middle_east/outputs/inputs.tsv") if r["input_id"] == LEARN
    )
    check(path, rec)
    inputs.append(rec)
    result = {}
    for i, r in sheet(path.read_bytes()):
        k = r.get("A", "")
        if not k.startswith("LER00") or k not in people:
            continue
        p = people[k]
        require(
            r["H"] in p["skeletal_code"]
            and r["O"] in p["date"]
            and r["AL"] == {"F": "XX", "M": "XY"}[p["sex"]]
            and r["AB"] == p["libraries"]
            and r["AT"] == p["mt"],
            k,
        )
        lo, hi = -int(r["R"]), -int(r["S"])
        result[k] = dict(
            source="Ghalichi 2024",
            row=i,
            extra_rows="..",
            code=r["G"],
            source_date=f"{-lo}–{-hi} calBCE",
            source_early=lo,
            source_late=hi,
            note=r["H"],
        )
    require(len(result) == 5, "Lernakert")
    with ZipFile(path) as z:
        strings = [
            "".join(t.text or "" for t in item.findall(".//{*}t"))
            for item in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        rows = ET.fromstring(z.read("xl/worksheets/sheet3.xml")).find("{*}sheetData")
        pairs = {}
        for row in rows:
            vals = {
                c.get("r").rstrip("0123456789"): strings[int(c.findtext("{*}v"))]
                for c in row
                if c.get("t") == "s"
            }
            for method, ids, v in [("BREADR", "B", "C"), ("READv2", "N", "O")]:
                obs = re.findall("LER00[1-5]", vals.get(ids, ""))
                if len(obs) == 2:
                    a, b = sorted(obs)
                    require(vals[v] == "Unrelated" and (a, b, method) not in pairs, method)
                    pairs[a, b, method] = dict(
                        a=a, b=b, method=method, row=row.get("r"), classification=vals[v]
                    )
    require(
        len(pairs) == 20 and {p[:2] for p in pairs} == set(combinations(sorted(result), 2)),
        "Relatedness checks",
    )
    return result, [pairs[p] for p in sorted(pairs)]


def southern(arc, people, inputs):
    records, tables = publication(arc)
    inputs.extend(records)
    libs = defaultdict(dict)
    for i, r in tables["DataS2"]:
        k = r.get("B")
        if k in people:
            require(r["C"].startswith("PASS") and r["A"] not in libs[k], k)
            libs[k][r["A"]] = i
    result, families = {}, {}
    for i, r in tables["DataS1"]:
        k = r.get("B")
        if k == "I14603":
            families[i] = r["V"]
        if k not in people:
            continue
        p = people[k]
        require(k not in result and p["sex"] == r["U"] and p["mt"] in (r["Z"], ".."), k)
        require(set(libs[k]) == set(p["libraries"].split(",")) == set(r["AF"].split(",")), k)
        lo, hi = dates(r["K"])
        families[i] = r["V"]
        result[k] = dict(
            source="Southern Arc",
            row=i,
            extra_rows=",".join(map(str, libs[k].values())),
            code=r["C"],
            source_date=r["K"],
            source_early=lo,
            source_late=hi,
            note=",".join(sorted(set(re.findall(r"I\d+", r["V"])) - {k})) or "..",
        )
    require(
        len(result) == 110 and len(libs) == 110 and sum(map(len, libs.values())) == 113,
        "Southern Arc coverage",
    )
    return result, families


def relationships(people, sources, families):
    old = {pair(r): r for r in read(SEVAN / "relationships.tsv")}
    edges = archive_edges(people)
    require(len(edges) == 20 and TESTS <= set(edges) and set(old) <= set(edges), "Archives")
    out = []
    for (a, b), degree in sorted(edges.items()):
        for k in (a, b):
            require(
                any(
                    v.split(":")[0] == degree and sorted(v.split(":")[1:]) == [a, b]
                    for v in people[k]["family_labels"].split(",")
                ),
                k,
            )
        row = old.get((a, b))
        group = category(people[a], people[b])
        parent = PARENTS.get((a, b), "unknown")
        if row:
            require(
                row["recorded"] == degree
                and row["row_a"] == str(sources[a]["row"])
                and row["row_b"] == str(sources[b]["row"]),
                a,
            )
            parent = row["parent"]
        citations = [
            str(n)
            for n, text in sorted(families.items())
            if {a, b} <= set(re.findall(r"I\d+", text))
        ]
        if (a, b) in TESTS:
            support = "archive_only"
        else:
            require(citations, (a, b))
            support = "Southern_Arc_family"
            if parent != "unknown":
                require(degree.startswith("1.0") and parent in (a, b), a)
        out.append(
            dict(
                a=a,
                b=b,
                group=group,
                recorded=degree,
                parent=parent,
                support=support,
                family_rows=",".join(citations) or "..",
                source_row_a=sources[a]["row"],
                source_row_b=sources[b]["row"],
            )
        )
    return out


def category(a, b):
    x, y = a["group"], b["group"]
    return "lower" if "lower" in (x, y) else x if x == y else "between"


def calendar(a, b):
    return max(
        0.0,
        max(float(a["source_early"]), float(b["source_early"]))
        - min(float(a["source_late"]), float(b["source_late"])),
    )


def plan(people, relations, src):
    labels = {pair(r): r["recorded"] for r in relations}
    for a, b in combinations(people, 2):
        x, y = people[a], people[b]
        yield dict(
            a=a,
            b=b,
            group=category(x, y),
            same_site=int(x["site"] == y["site"]),
            km=round(km(x, y), 2),
            direct_both=int(x["basis"] == y["basis"] == "direct"),
            gap=gap(x, y),
            source_gap=calendar(src[a], src[b]),
            relative_date=int("relative" in (x["basis"], y["basis"])),
            recorded=labels.get((a, b), ".."),
            focus=int(a in FOCUS and b in FOCUS),
        )


def fit(people, plans, name):
    selected = {
        k: p
        for k, p in people.items()
        if name == "lower" or p["group"] == name or name == "main" and p["group"] != "lower"
    }
    targets = [
        pair(r) for r in plans if r["group"] == name or name == "main" and r["group"] != "lower"
    ]
    require((len(selected), len(targets)) == FITS[name], name)
    return selected, targets


def dependencies(builder):
    repo = {r["path"] for r in read(SEVAN / "provenance.tsv") if r["role"] == "research"}
    repo.update(
        r["path"]
        for r in read(ROOT / "20_middle_east/outputs/dependencies.tsv")
        if r["source"] == "adna-cross-site-kinship" and r["path"].startswith("04_eastern")
    )
    repo.update("20_middle_east/" + n for n in ["cohort_east.py", "score.py", "plan.py"])
    repo.update("21_lineage_branches/" + n for n in ["ranges.py", "reads.py", "study.py"])
    repo.update("23_levant_sevan/" + n for n in ["design.py", "specimens.py"])
    repo.update(
        "23_levant_sevan/hazor/outputs/" + n + ".tsv"
        for n in ["substitutions", "comparison_markers"]
    )
    repo.update(
        str((SEVAN / (n + "." + ext)).relative_to(ROOT))
        for n, ext in [
            ("panel", "jsonl"),
            ("evidence", "jsonl"),
            ("map", "tsv"),
            ("cases", "tsv"),
            ("screen", "tsv"),
            ("source_review", "tsv"),
        ]
    )
    repo.add("20_middle_east/outputs/inputs.tsv")
    for key in sorted(repo):
        yield dict(source="study", revision=BASE, path=key, sha256=digest(ROOT / key))
    for f in sorted((builder / "genetic_network").rglob("*.py")):
        yield dict(
            source="discovery", revision=TOOL, path=str(f.relative_to(builder)), sha256=digest(f)
        )


def run(archive, folder, arc, ler, builder, out):
    inputs = pins()
    people, census, excluded = select(archive)
    sources, families = southern(arc, people, inputs)
    sources.update(beniamin(folder, people, inputs))
    sites, ler_pairs = lernakert(ler, people, inputs)
    sources.update(sites)
    review = {}
    for k, p in people.items():
        rec = sources.get(
            k,
            dict(
                source="archive_only",
                row="..",
                extra_rows="..",
                code=p["skeletal_code"],
                source_date=p["date"],
                source_early=p["early"],
                source_late=p["late"],
                note="..",
            ),
        )
        review[k] = dict(
            master_id=k,
            **rec,
            archive_date=p["date"],
            disjoint=int(max(p["early"], rec["source_early"]) > min(p["late"], rec["source_late"])),
        )
    require(
        {k for k, r in review.items() if r["disjoint"]} == {"I18470", "I20436"}, "Changed calendars"
    )
    rel = relationships(people, review, families)
    components(people, rel)
    plans = list(plan(people, rel, review))
    overlaps = [r for r in plans if r["group"] == "between" and r["gap"] == 0]
    require(
        (len(overlaps), sum(r["direct_both"] for r in overlaps)) == (2148, 199),
        "Date overlap denominators",
    )
    for name in FITS:
        fit(people, plans, name)
    ena = read(folder / "ena.tsv")
    samples = [
        r for r in ena if r["sample_alias"] in BEN and r["experiment_alias"].endswith("_mapped")
    ]
    require(
        len(samples) == 4 and {r["sample_alias"] for r in samples} == BEN, "Beniamin accessions"
    )
    out.mkdir(parents=True, exist_ok=True)
    for n, rows in [
        ("inputs", inputs),
        ("people", people.values()),
        ("inventory", census),
        ("excluded", excluded),
        ("relationships", rel),
        ("dates", review.values()),
        ("lernakert", ler_pairs),
        ("plan", plans),
        ("alignments", sorted(samples, key=lambda r: r["sample_alias"])),
        ("dependencies", dependencies(builder)),
    ]:
        write(out, n, rows)
    print(census, Counter(r["group"] for r in rel), Counter(r["group"] for r in plans))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--builder", type=Path, required=True)
    cli.add_argument("--folder", type=Path, default=HERE / "work")
    cli.add_argument("--arc", type=Path, default=SEVAN.parent / "work/arc.zip")
    cli.add_argument("--ler", type=Path, default=ROOT / "20_middle_east/work" / LEARN)
    cli.add_argument("--out", type=Path, default=OUT)
    run(**vars(cli.parse_args()))
