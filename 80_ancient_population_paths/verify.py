"""Check sampling counts and the independent-site floors without allele values."""

import csv
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

BASE = Path(__file__).resolve().parent


def rows(name):
    with (BASE / (name + ".tsv")).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def main():
    inputs = (BASE / "outputs" / "inputs.tsv").read_bytes()
    assert sha256(inputs).hexdigest() == "528888d478c9ea8f975c1ed273ed65d7b4b2aa27c8b6ae99abdf4fd90a303d35"
    assert not any(field.startswith(b"/") for line in inputs.splitlines() for field in line.split(b"\t"))
    definitions = list(rows("definition_triples"))
    assert len(definitions) == 31
    assert sum(int(r["common_endpoint_chromosomes"]) == 0 for r in definitions) == 24
    sampling = defaultdict(list)
    for r in rows("outputs/sampling"):
        sampling[r["shift"], r["start"], r["anchor"]].append(r)
    for r in rows("outputs/windows"):
        if r["components"] != "primary":
            continue
        selected = sampling[r["shift"], r["start"], r["anchor"]]
        test = [x for x in selected if x["role"] == "fit" and x["nonfocal"] == "1"]
        train = [x for x in selected if x["role"] == "catalog"]
        assert len(test) == int(r["replication"]) >= 5
        assert len(train) == int(r["discovery"]) >= 8
        assert len({x["site"] for x in test}) == int(r["sites"]) >= 2
        assert not {x["site"] for x in test} & {x["site"] for x in train}
    for r in rows("outputs/layouts"):

        def keep(x):
            return x["shift"] == r["shift"] and x["components"] == r["components"]

        assert sum(keep(x) for x in rows("outputs/windows")) == int(r["floors"])
        rival = [x for x in rows("outputs/rivals") if keep(x)]
        assert len(rival) == int(r["rivals"])
        assert sum(int(x["omit_nearest"]) for x in rival) == int(r["omit_nearest"])
        assert len(rival) == (207 if r["shift"] == "250" and r["components"] != "all_arms" else 0)
        assert all(x["example1"] != x["example2"] for x in rival)
    print("Verified both date allocations and three definitions of family components.")


if __name__ == "__main__":
    main()
