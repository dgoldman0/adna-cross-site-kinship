"""Prepare primary rosters and genotype matrices from the two public collections."""
import argparse
import csv
import io
import sys
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
BASE = STUDY.parent
OUT = HERE / "outputs"
WORK = HERE / "work"
sys.path[:0] = [str(STUDY), str(BASE / "02_pacific"), str(BASE / "03_adaptive_kinship")]
import inventory
import prepare
from panels import read, write, digest

PACKAGE = "2026_Sirak_Colombia"
PINS = {
    "colombia.zip": ("Poseidon 2026_Sirak_Colombia 1.0.0 PRJEB110479",
                     "36cced09edc37a0a2d4342fcdecc0b389db5d31066ce19e5206079a366078e98"),
    "sirak.zip": ("doi:10.1016/j.cell.2026.10.010 Data S2 Table S1",
                  "28554125f90c40e0f675a2011ef94ae627242e44d4053bd4751c51bf8d89e3a7"),
    "maravall.zip": ("doi:10.1038/s41586-025-09731-3 Supplementary Data 1 sheet 2",
                     "34968d26ce4e86a3c24b9123db46b28f68c3e2ca0ed59fdce349cef820e68b55"),
}


def require(ok, note):
    if not ok:
        raise ValueError(note)


def manifest(folder):
    pins = [(folder / r["input_id"], r["public_source_accession"], r["sha256"])
            for r in read(BASE / "02_pacific/outputs/inputs.tsv")
            if r["input_id"] in (prepare.ANNO, prepare.IND, prepare.SNP, prepare.GENO)]
    require(len(pins) == 4, "Incomplete archive pins")
    pins.extend((WORK / file, source, sha) for file, (source, sha) in PINS.items())
    pins.extend((STUDY / "outputs" / (name + ".tsv"), "Study 5 archive inventory 0579bee", None)
                for name in ("people", "relations"))
    result = []
    for path, source, expected in pins:
        actual = digest(path)
        require(expected is None or expected == actual, path.name)
        result.append(dict(input_id=path.name, public_source_accession=source,
                           size_bytes=path.stat().st_size, sha256=actual))
    return result


def inner(z, end):
    name, = [n for n in z.namelist() if not n.startswith("__MACOSX") and n.endswith(end)]
    return ZipFile(io.BytesIO(z.read(name)))


def archive(folder, *, entire=False, select=None):
    with (folder / prepare.IND).open() as stream:
        ids = [s.split()[0] for s in stream]
    with (folder / prepare.ANNO).open(encoding="utf-8") as stream:
        entries = {r[0].strip(): [s.strip() for s in r] for r in csv.reader(stream, delimiter="\t")}
    with ZipFile(WORK / "maravall.zip") as z, inner(z, ".zip") as t, inner(t, "_Data_1.xlsx") as x:
        argentina = {r["C"]: r.get("AK", "..") for r in prepare.sheet(x, 2) if "C" in r}
    rows = []
    for p in read(STUDY / "outputs/people.tsv"):
        area = p["country"]
        if area == "USA" and "California" in p["locality"]:
            area = "California"
        if not entire and area not in ("California", "Mexico", "Argentina", "Peru", "Bolivia", "Colombia"):
            continue
        if select is not None:
            p = select(p, ids, entries)
            if p is None:
                continue
        gid, m, i = p["genetic_id"], p["master_id"], int(p["source_row"])
        r = entries[gid]
        require(ids[i] == gid and r[2] == m and (entire or p["location_check"] == "in_bounds"), gid)
        dates_ok = p["date_check"] == "ok"
        rows.append(dict(master_id=m, genetic_id=gid, source="AADR", source_row=i, role="PRIMARY",
                         damage=int(p["damage"]), area=area, locality=r[15], lat=r[17], lon=r[18],
                         year=float(p["mean_year"]), lo=int(p["start_year"]) if dates_ok else "NA",
                         hi=int(p["end_year"]) if dates_ok else "NA",
                         basis=p["date_basis"], full_date=r[12], method=r[9], panel=p["panel"],
                         skeletal_code=r[3], sex=r[30], mt=r[38], y=r[34], assay=r[21],
                         snps=int(r[26]), assessment=r[47], warning=r[48] or "..",
                         doi=r[7], source_family=argentina.get(m, "..")))
    return rows, len(ids)


def colombia(z):
    with ZipFile(WORK / "sirak.zip") as pack, inner(pack, ".xlsx") as table:
        source = {r["B"]: r for r in prepare.sheet(table, 1) if r.get("C") == "yes"}
    fam = [line.split()[1].decode() for line in z.open(PACKAGE + ".fam")]
    meta = list(csv.DictReader(io.StringIO(z.read(PACKAGE + ".janno").decode()), delimiter="\t"))
    require(fam == [r["Poseidon_ID"] for r in meta] and len(set(fam)) == 212, "Colombia order")
    rows, labels = [], defaultdict(set)
    for i, (gid, p) in enumerate(zip(fam, meta, strict=True)):
        r = source[gid]
        m = r["A"]
        snps = int(float(r["O"]))
        require(snps == int(p["Nr_SNPs"]) and snps >= 15000 and r["I"] == "Colombia", gid)
        if p["Date_BC_AD_Median"] == "n/a":
            lo, hi, flag = inventory.date_range(r["G"], 0)
            require(flag == "ok", r["G"])
            year = (lo + hi) / 2
            method = "S1 midpoint. " + r["F"]
        else:
            lo, year, hi = [int(p["Date_BC_AD_" + k]) for k in ("Start", "Median", "Stop")]
            method = r["F"]
        require(lo <= year <= hi and float(r["K"]) < 0, gid)
        for token in r.get("R", "..").split(","):
            if token.strip() == "..":
                continue
            label, ab = token.split(":")
            a, b = sorted(s.strip() for s in ab.split("-"))
            require(m in (a, b), token)
            labels[a, b].add(label.strip())
        rows.append(dict(master_id=m, genetic_id=gid, source="Poseidon", source_row=i, role="PRIMARY",
                         damage=int("_d." in gid), area="Colombia", locality=r["H"], lat=r["J"], lon=r["K"],
                         year=float(year), lo=lo, hi=hi, basis=inventory.date_basis(r["F"]),
                         full_date=r["G"], method=method, panel="none", skeletal_code=r["D"],
                         sex=r["Q"], mt=r.get("V", ".."), y=r.get("S", ".."), assay=r["L"],
                         snps=snps, assessment="S1 yes", warning=r.get("AC", ".."),
                         doi="https://doi.org/10.1016/j.cell.2026.10.010", source_family=r.get("R", "..")))
    return rows, labels


def panels(p):
    area = p["area"]
    year = p["year"]
    yield "all"
    if 1000 <= year <= 1491:
        if area in ("Argentina", "California"):
            yield area.lower()
        if area in ("Peru", "Bolivia"):
            yield "andes"
        if p["source"] == "Poseidon":
            yield "colombia"
    if area == "Mexico" and 600 <= year <= 1199:
        yield "mexico"
    if p["panel"] == "mexico_colonial":
        yield "colonial"
    if p["panel"] == "santiago_1492_1700":
        yield "santiago"


def assemble(folder, *, out=OUT, work=WORK, roster=panels, expected=803, entire=False, select=None):
    require(__debug__, "Run Python without -O for archive checks")
    out.mkdir(exist_ok=True)
    work.mkdir(exist_ok=True)
    inputs = manifest(folder)
    aadr, n = archive(folder, entire=entire, select=select)
    with ZipFile(WORK / "colombia.zip") as z:
        col, links = colombia(z)
        people = sorted(aadr + col, key=lambda r: (r["area"], r["master_id"]))
        ids = {p["master_id"] for p in people}
        require(len(ids) == len({p["genetic_id"] for p in people}) == len(people) == expected, "Duplicates")
        codes = [(p["area"], p["locality"], p["skeletal_code"]) for p in people
                 if p["skeletal_code"] not in ("", "..", "n/a")]
        require(len(codes) == len(set(codes)) and "I11216" not in ids, "Review skeletons")
        for r in read(STUDY / "outputs/relations.tsv"):
            links[r["master_a"], r["master_b"]].add(r["labels"])
        controls = [dict(a=a, b=b, labels="|".join(sorted(v)))
                    for (a, b), v in sorted(links.items()) if a in ids and b in ids]
        # Use the same checked single-allele converter in a separate process and directory.
        prepare.PACKAGE, prepare.OUT = PACKAGE, out
        markers, data, dest = prepare.harmonize(folder / prepare.SNP, z, col, len(col))
    data.update(prepare.stream_aadr(folder / prepare.GENO, n, markers, aadr))
    arrays = [data[p["genetic_id"]] for p in people]
    orientation = prepare.check_panel(people, arrays, dest, "all")
    write(out / "orientation.tsv", [orientation])
    snp_hash, = [r["sha256"] for r in inputs if r["input_id"] == prepare.SNP]
    write(out / "controls.tsv", controls)
    write(out / "inputs.tsv", inputs)
    by_panel = defaultdict(list)
    for p in people:
        names = list(roster(p))
        p["panels"] = ",".join(names)
        for name in names:
            by_panel[name].append(p)
    write(out / "people.tsv", people)
    for name, part in by_panel.items():
        gids = [r["genetic_id"] for r in part]
        write(work / (name + ".tsv"), [{k: r[k] for k in ("master_id", "genetic_id", "role", "damage")}
                                      for r in part])
        np.savez(work / (name + ".npz"), genetic_id=gids, packed_mat=np.stack([data[k] for k in gids]),
                 snp_sha256=snp_hash)
        print(name, len(part), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Public AADR cache directory")
    assemble(parser.parse_args().folder)
