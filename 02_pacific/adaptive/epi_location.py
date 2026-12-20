"""Compare the Epi perturbations under the benchmark location requirements."""
from toolkit import OUT
from location import FIELDS, MINIMUM, audit, coincident
from panels import read, write


def epi():
    tracts = read(OUT/"epi/tracts.tsv")
    shared = {r["chrom"] for r in read(OUT/"epi/intersections.tsv")}
    rows = []
    for r in read(OUT/"epi/tests.tsv"):
        test = r["test"]
        source = "plain_regional" if test.startswith(("omit_", "only_")) else test
        selected = [t for t in tracts if t["test"] == source]
        if test in ("omit_shared", "only_shared"):
            selected = [t for t in selected if (t["chrom"] in shared) == (test == "only_shared")]
        elif test.startswith("omit_"):
            selected = [t for t in selected if t["chrom"] != test[5:]]
        parts = coincident(selected)
        if sum(b-a for _, a, b in parts)/100 != float(r["overlap_cm"]):
            raise ValueError(test)
        item = audit({k: float(r[k]) for k in FIELDS}, selected, r["disposition"])
        rows.append(dict(test=test, before=r["disposition"], total_cm=sum(
            b-a for _, a, b in parts if b-a >= MINIMUM)/100, **{
                f: "segment" if item and item[f] else r["disposition"] if not item else "genome"
                for f in ("any_12", "joint")}))
    return rows


if __name__ == "__main__":
    write(OUT/"location/epi.tsv", epi())
