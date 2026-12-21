"""Trace date assignments across public releases by master and specimen identifiers."""

import argparse
import csv
from io import TextIOWrapper
from pathlib import Path
import re
from zipfile import ZipFile
from families import ARMENIA, OUT, HERE, require, digest, write
from armenia import ANNO, SEVAN, publication, check, pins, beniamin
from families import roster

PREVIOUS = {
    "54": (
        "7052552",
        "aadr_v54.1.p1_1240K_public.anno",
        "a7c17ae86bba605a3515748018d4afed4a77a3072b06e83ea07241004e3c1616",
    ),
    "62": (
        "13994492",
        "v62.0.p1_1240k_public.anno",
        "1935ecee2cce87421fde1180ea9b139566718864ced8ae9edeeed6724fb5c089",
    ),
}
# Master, specimen, method, date, locality, sex, sum of long runs, family.
COLUMNS = {
    "54": (1, 2, 6, 9, 12, 22, None, 23),
    "62": (1, 2, 8, 11, 14, 24, 26, None),
    "66": (2, 3, 9, 12, 15, 30, 32, 31),
}


def snapshot(path, version):
    values = {}
    key, code, method, date, locality, sex, long, family = COLUMNS[version]
    with path.open(encoding="utf-8", newline="") as f:
        records = csv.reader(f, delimiter="\t")
        head = next(records)
        require(
            "Full Date" in head[date]
            and "Sex" in head[sex]
            and (long is None or ">20" in head[long]),
            "Heading",
        )
        for row, r in enumerate(records, 2):
            if not any(place in r[locality] for place in ("Noratus", "Beniamin")):
                continue
            k = r[key].strip()
            require(k not in values, "Duplicate " + k)
            values[k] = dict(
                person=k,
                version=version,
                row=row,
                assay=r[0].strip(),
                sex=r[sex],
                locality=r[locality],
                code=r[code].strip(),
                method=r[method].strip(),
                date=r[date].strip(),
                roh20=r[long] if long else "..",
                family=(r[family].strip() or "..") if family else "no_column",
                assessment=r[47].strip() if version == "66" else "..",
            )
    require(len(values) == 39, "Site census")
    return values


def tables(folder):
    for i in (2, 3):
        with ZipFile(folder / f"supp{i}.zip") as z, z.open(z.namelist()[0]) as f:
            yield {
                r["sample_id"]: (j, r)
                for j, r in enumerate(csv.DictReader(TextIOWrapper(f), delimiter="\t"), 2)
                if "Beniamin" in r["burial_id"]
            }


def rebuild(
    archive, out, old=HERE / "work", folder=ARMENIA / "work", arc=SEVAN.parent / "work/arc.zip"
):
    inputs = pins()
    annotation = archive / ANNO
    check(annotation, next(r for r in inputs if r["input_id"] == ANNO))
    releases = {}
    for version, (code, label, sha) in PREVIOUS.items():
        path = old / code
        require(digest(path) == sha, label)
        inputs.append(
            dict(
                input_id=label,
                public_source_accession="https://dataverse.harvard.edu/api/access/datafile/" + code,
                size_bytes=path.stat().st_size,
                sha256=sha,
            )
        )
        releases[version] = snapshot(path, version)
    last = releases["66"] = snapshot(annotation, "66")
    for other in releases.values():
        require(
            last.keys() == other.keys() and all(last[k]["sex"] == other[k]["sex"] for k in last),
            "IDs",
        )
    records, books = publication(arc)
    inputs.extend(records)
    libraries = {}
    keys = {k for k in last if k.startswith("I")}
    for j, r in books["DataS2"]:
        if r.get("B") in keys:
            require(r["A"] not in libraries and r["C"].startswith("PASS"), "Library")
            libraries[r["A"]] = (j, r["B"])
    nor = []
    for i, r in books["DataS1"]:
        if r.get("M") != "Noratus":
            continue
        k = r["B"]
        codes = set(re.findall(r"P\d{4}", r["C"]))
        require(
            k in keys
            and len(codes) > 0
            and r["U"] == last[k]["sex"]
            and all(any(c in v[k]["code"] for c in codes) for v in releases.values()),
            k,
        )
        libs = r["AF"].split(",")
        require(all(libraries[x][1] == k for x in libs), k)
        nor.append(
            dict(
                person=k,
                row=i,
                code=r["C"],
                age=r["D"],
                method=r["H"],
                published=r["K"],
                v66=last[k]["date"],
                sex=r["U"],
                libraries=r["AF"],
                rows=",".join(str(libraries[x][0]) for x in libs),
            )
        )
    require(len(nor) == len(keys) == 20, "Southern Arc samples")
    beniamin(folder, roster(), inputs)
    people, carbon = tables(folder)
    ben = []
    for k, (i, p) in sorted(people.items()):
        j, t = carbon.get(k, ("..", {}))
        require(p["sex (genetic)"][0] == last[k]["sex"], k)
        if t:
            lab = "UCIAMS-" + t["UCIAMS_ID"]
            require(t["burial_id"] == p["burial_id"] and lab in last[k]["date"], k)
        ben.append(
            dict(
                person=k,
                row=i,
                code=p["burial_id"],
                dated_row=j,
                lab=lab if t else "..",
                bp=t.get("14C age (BP)", ".."),
                sd=t.get("± (14C age)", ".."),
                early=p["date lower (95% CI)"],
                late=p["date upper (95% CI)"],
                method=p["date inference"],
                v66=last[k]["date"],
                excluded=p["excluded"],
                notes=p["notes"],
            )
        )
    require(len(ben) == 18 and len(carbon) == 12, "Beniamin coverage")
    out.mkdir(parents=True, exist_ok=True)
    write(out, "inputs", inputs)
    write(out, "versions", [v[k] for k in sorted(last) for v in releases.values()])
    write(out, "noratus", nor)
    write(out, "beniamin", ben)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=OUT)
    for name in ("old", "folder", "arc"):
        cli.add_argument("--" + name, type=Path, default=argparse.SUPPRESS)
    rebuild(**vars(cli.parse_args()))
