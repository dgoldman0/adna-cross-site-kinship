"""Check the family inventory and every independent simulation decision."""

import csv
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

BASE = Path(__file__).resolve().parent / "outputs"


def rows(name):
    with (BASE / (name + ".tsv")).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def main():
    inputs = (BASE / "inputs.tsv").read_bytes()
    assert sha256(inputs).hexdigest() == "528888d478c9ea8f975c1ed273ed65d7b4b2aa27c8b6ae99abdf4fd90a303d35"
    assert not any(field.startswith(b"/") for line in inputs.splitlines() for field in line.split(b"\t"))
    status = [x for x in rows("selection") if x["components"] == "primary"]
    assert {int(r["chain"]) for r in status} == set(range(153))
    assert Counter(r["status"] for r in status) == {
        "one_parent": 61,
        "dates": 7,
        "role_or_hold": 29,
        "eligible": 56,
    }
    assert len(list(rows("evidence"))) == 56 * 3
    assert all(int(r["pedigrees"]) <= 6 for r in rows("family_counts"))
    assert all(float(r["power"]) < 0.8 for r in rows("power"))
    regions = {
        int(r["seed"]): tuple(int(r[k]) for k in ("chr5", "chr6", "chr7", "chr12"))
        for r in rows("inheritance")
        if r["trial"] == "local"
    }
    assert set(regions) == set(range(512, 1024))
    partial_or_none = {i for i, codes in regions.items() if 2 not in codes}
    assert len(partial_or_none) == 34
    assert sum(not any(codes) for codes in regions.values()) == 31
    assert sum(min(codes) == 2 for codes in regions.values()) == 28
    seen = defaultdict(set)
    counts = Counter()
    for r in rows("simulated"):
        key = (r["mask"], r["trial"], r["method"])
        i = int(r["seed"])
        assert i not in seen[key]
        seen[key].add(i)
        assert 0 <= int(r["template"]) < 56
        if r["trial"] in ("broken", "decoy"):
            assert r["truth"] == "-1"
        k = "abstain" if r["selected"] == "-1" else "correct" if r["truth"] == r["selected"] else "incorrect"
        counts[key, k] += 1
        if key == ("measured", "local", "genome") and i in partial_or_none:
            counts["partial_or_none", k] += 1
    assert counts["partial_or_none", "correct"] == 32
    for r in rows("benchmark"):
        key = (r["mask"], r["trial"], r["method"])
        assert seen[key] == set(range(512, 1024))
        for k in ["correct", "incorrect", "abstain"]:
            assert counts[key, k] == int(r[k])
    assert len(seen) == 2 * 7 * 9
    assert [
        counts[("measured", "local", k), "correct"] for k in ["genome", "two_sides", "ordinary", "augmented"]
    ] == [468, 13, 415, 414]
    print("Verified the 153 original paths and 64,512 simulated decisions.")


if __name__ == "__main__":
    main()
