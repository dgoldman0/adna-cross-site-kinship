"""Compare all contemporaries at Hajji Firuz and check both published assay identities."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cohort_east import OUT, require, read, write, digest, pair
from cohort import sheet
from report import decision
from hajji_firuz.refit import FIVE, FOCUS, LIMITS

LOCAL = Path(__file__).resolve().parent/"outputs"


def specimens(arc, paper, out):
    data = read(LOCAL/"inputs.tsv")
    for path, entry in ((arc, data[0]), (paper, data[2])):
        require(digest(path) == entry["sha256"], "Study source "+entry["input_id"])
    with ZipFile(arc) as z, ZipFile(BytesIO(z.read("ChalcolithicBronzeAge_SupplementaryDataTables.zip"))) as inner:
        blob = inner.read(data[1]["input_id"])
    require(sha256(blob).hexdigest() == data[1]["sha256"], "Southern Arc workbook")
    people = {r["master_id"]:r for r in read(OUT/"people.tsv")}
    results = []
    for n, r in sheet(blob):
        k = r.get("B")
        if k not in (FOCUS, "I4241"):
            continue
        p = people[k]
        code = p["skeletal_code"].replace(" (", "; ").replace(")", "")
        require((code, p["site"], p["date"], p["sex"]) == (r["C"], r["M"], r["K"], r["U"]),
                "Specimen mismatch "+k)
        require(set(p["libraries"].split(",")) <= set(r["AF"].split(",")), "Changed libraries")
        results.append(dict(master_id=k, row=n, skeletal_code=p["skeletal_code"], sex=p["sex"], date=p["date"],
                            reported_family=r["V"], published_assay=r["A"], chosen_assay=p["genetic_id"],
                            reported_mt=r["Z"], archive_mt=p["mt"], reported_y=r["X"], archive_y=p["y"],
                            reported_libraries=r["AF"], archive_libraries=p["libraries"]))
    require([r["row"] for r in results] == [382,383], "Southern Arc identities")
    write(out, "specimens", results)


def compare(out):
    known = {pair(r) for r in read(OUT/"relationships.tsv")}
    rows = []
    for name in ("main", "lower", *LIMITS):
        src = LOCAL if name in LIMITS else OUT
        n = read(src/(name+"_fit.tsv"))[0]["people"]
        for r in read(src/(name+".tsv")):
            if not set(pair(r)) <= set(FIVE):
                continue
            role = ("published" if pair(r) in known else "comparator" if "I4241" in pair(r) else "lead_test")
            rows.append(dict(fit=name, people=n, role=role, **r, **decision(r)))
    require(len(rows) == 30, "Incomplete contemporaries")
    write(out, "comparison", rows)


if __name__ == "__main__":
    compare(LOCAL)
