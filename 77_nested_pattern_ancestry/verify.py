"""Check the discovery comparisons and simulated contact intervals offline."""

import csv
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import mean

BASE = Path(__file__).resolve().parent / "outputs"


def rows(label):
    with (BASE / (label + ".tsv")).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def main():
    inputs = (BASE / "inputs.tsv").read_bytes()
    assert sha256(inputs).hexdigest() == "528888d478c9ea8f975c1ed273ed65d7b4b2aa27c8b6ae99abdf4fd90a303d35"
    assert not any(field.startswith(b"/") for line in inputs.splitlines() for field in line.split(b"\t"))
    q = list(rows("quartets"))
    assert len(q) == 1820
    assert {tuple(map(int, r["chromosomes"].split(","))) for r in q} == set(
        combinations(sorted(set(range(1, 23)) - {8, 13, 17, 19, 20, 21}), 4)
    )
    assert q[0]["chromosomes"] == "5,6,7,12"
    assert sum(float(r["mse"]) < float(q[0]["mse"]) for r in q) == 1629
    fits = {(r["model"], r["terms"]): float(r["mse"]) for r in rows("tuning")}
    for (model, method), v in fits.items():
        records = [r for r in rows("site_errors") if r["model"] == model and r["terms"] == method]
        assert len(records) == 59 and sum(int(r["n"]) for r in records) == 115
        assert abs(mean(float(r["mse"]) for r in records) - v) < 1e-11
    assert round(100 * (float(q[0]["mse"]) / fits["adjusted", "additive"] - 1), 2) == 1.53
    assert all(float(r["mse"]) > fits["adjusted", "additive"] for r in q)
    assert len([r for r in rows("reserved") if r["main"] == "1"]) == 352
    assert all(float(r["exact_power"]) < 0.8 for r in rows("power"))
    assert len(list(rows("age_pool"))) == 3072
    by = defaultdict(list)
    for r in rows("age_predictions"):
        by[r["labels"], r["method"], r["matched_set"]].append(r)
    for item in rows("recency"):
        k = (item["labels"], item["method"])
        loss = []
        for i in range(510):
            group = by[(*k, str(i))]
            assert sorted(int(r["generations"]) for r in group) == [5, 10, 20]
            f = [float(r["fraction"]) for r in group]
            assert max(f) - min(f) <= 0.02000001
            loss.extend(abs(float(r["prediction"]) - int(r["generations"])) for r in group)
        assert abs(mean(loss) - float(item["mae_gen"])) < 0.000001
    print("Verified 1,820 quartets, site errors and 510 matched test sets.")


if __name__ == "__main__":
    main()
