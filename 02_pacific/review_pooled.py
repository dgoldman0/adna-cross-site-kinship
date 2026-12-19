"""Compare pooled flags with the Liu and Feldman source tables."""
import argparse
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

from audit import LIU
from compare import available, ids, pooled, score_counts
from prepare import TABLE, digest, read, sheet, write


def review(folder):
    for r in read("inputs.tsv"):
        if r["input_id"] in (TABLE, LIU):
            assert digest(folder / r["input_id"]) == r["sha256"]
    with ZipFile(folder / LIU) as archive:
        inner = archive.read("2022_Liu_Science_Micronesia_OnilneTables.zip")
    with ZipFile(BytesIO(inner)) as archive:
        xlsx = archive.read("science.abm6536_tables_s1_to_s38.xlsx")
    with ZipFile(BytesIO(xlsx)) as z:
        source, = [r for r in sheet(z, 2) if r.get("A") == "I24239"]
        assert source["E"] == "[1000-1700 CE]"
        assert all("I24239" not in r.values() for r in sheet(z, 5))
    roster = pooled("roster")
    anchor, = [r for r in roster if r["master_id"] == source["A"]]
    assert source["B"] in anchor["skeletal_code"] and source["C"] == anchor["skeletal_code"].split(",")[0]
    assert (source["J"], source["N"]) == (anchor["sex"], anchor["mt_haplo"])
    assert "PSUAMS-11594" in anchor["full_date"]
    write("pooled/date_review.tsv", [dict(genetic_id=anchor["genetic_id"], burial=source["C"],
          skeleton=source["B"], liu_s2_context=source["E"], archive_date=anchor["full_date"],
          archive_status=anchor["assessment"], assigned_by_mean=anchor["period"])])

    # Change the reporting denominator only. The fitted background remains pooled.
    subsets = {"all": [], "omit_I24239": []}
    for p in pooled("pairs"):
        x, y = (roster[int(p[k])] for k in ("i", "j"))
        if x["period"] != y["period"] and available(p):
            subsets["all"].append(p)
            if anchor["genetic_id"] not in (x["genetic_id"], y["genetic_id"]):
                subsets["omit_I24239"].append(p)
    write("pooled/date_sensitivity.tsv", [dict(sample=k, **score_counts(v)) for k, v in subsets.items()])

    with ZipFile(folder / TABLE) as workbook:
        kin = {frozenset(r["A"].split("_._")): r for r in sheet(workbook, 17)}
    fiji = []
    for pair in pooled("flag_comparison"):
        if pair["region1"] == pair["region2"] == "Fiji":
            match = kin[frozenset(ids(pair))]
            fiji.append(dict(id1=pair["id1"], id2=pair["id2"], interval_gap=pair["interval_gap"],
                             pooled_tier=pair["pooled_tier"], kin_best=match["B"],
                             kin_second=match["C"], log_likelihood_ratio=round(float(match["D"]), 3)))
    write("pooled/fiji_review.tsv", fiji)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="directory with the Liu archive and Feldman workbook")
    review(parser.parse_args().folder)
