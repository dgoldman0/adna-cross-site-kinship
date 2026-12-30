"""Offline checks of the published experiment. No external data required."""

import csv
from collections import Counter
from hashlib import sha256
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent


def table(name):
    with (ROOT / "outputs" / (name + ".tsv")).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def main():
    inputs = (ROOT / "outputs" / "inputs.tsv").read_bytes()
    assert sha256(inputs).hexdigest() == "528888d478c9ea8f975c1ed273ed65d7b4b2aa27c8b6ae99abdf4fd90a303d35"
    assert not any(field.startswith(b"/") for line in inputs.splitlines() for field in line.split(b"\t"))
    assert Counter(r["status"] for r in table("harmonization")) == {
        "aligned": 1091,
        "absent": 203,
        "ambiguous": 109,
    }
    assert len(list(table("quarantine"))) == 206
    assert len([r for r in table("markers") if r["routes"] == "1"]) == 25
    assert all(int(r["markers"]) > int(r["aligned"]) for r in table("markers") if r["routes"] == "1")
    for r in table("inputs"):
        assert len(r["sha256"]) == 64
        if r["input"] in ["identity.tsv", "markers.tsv", "skeletal.tsv", "quarantine.tsv"]:
            assert sha256((ROOT / "outputs" / r["input"]).read_bytes()).hexdigest() == r["sha256"]
    for contrast in ("europe", "wide"):
        x = list(table(contrast + "_grid"))
        assert len({r["chr"] for r in x}) == 22
        assert {r["column"] for r in x if r["background"] == "0"} == {
            r["column"] for r in table("harmonization") if r["status"] == "aligned"
        }
    truth = {(r["contrast"], int(r["gap"]), int(r["pair"])): r for r in table("truth")}
    assert set(truth) == {
        (s, g, i) for s in ["europe", "wide"] for g in [5, 10, 20] for i in range(544, 1056)
    }
    for r in truth.values():
        assert 0 <= float(r["A_fraction"]) <= float(r["source_through"]) <= 1
        if r["descendants"] == "0":
            assert float(r["A_fraction"]) == 0
    main = [truth["europe", 20, i] for i in range(544, 1056)]
    assert all(r["descendants"] == "20" for r in main)
    assert min(float(r["A_fraction"]) for r in main) > 0
    assert round(median(float(r["A_fraction"]) for r in main), 4) == 0.0591
    assert sum(int(r["peak"]) for r in main) == 1
    assert not any(int(r["peak"]) and abs(float(r["r"])) < 0.1 for r in main)
    ordered = {r["pair"] for r in main if int(r["peaks"]) > 0}
    interrupted = {r["pair"] for r in main if int(r["false_peaks"]) > 0}
    assert (len(ordered), len(interrupted), len(ordered & interrupted)) == (62, 74, 50)
    op = {(r["contrast"], int(r["gap"]), r["view"], r["method"]): r for r in table("operating")}
    assert len(op) == 19 * 16
    for r in op.values():
        assert int(r["correct"]) + int(r["wrong"]) + int(r["abstain"]) == 512
    grouped = op["europe", 20, "sparse8", "grouped"]
    assert (grouped["correct"], grouped["broken"], grouped["wrong"]) == ("13", "12", "0")
    counts = Counter()
    seen = set()
    classes = ["broken", "drift", "bypass", "shared", "replacement", "isolated"]
    for r in table("paired"):
        tag = (r["contrast"], int(r["gap"]), int(r["pair"]))
        key = (*tag[:2], "sparse8", r["method"])
        assert (tag, r["method"]) not in seen
        seen.add((tag, r["method"]))
        counts[key, "correct"] += int(r["correct"])
        counts[key, "wrong"] += int(r["wrong"])
        for j, label in enumerate(classes):
            counts[key, label] += int(r["false_bits"][j])
        if r["method"] == "grouped":
            i = truth[tag]["B_slot"]
            choices = []
            for case in ["through", "broken"]:
                choices.append(float(r[case + i]) > float(r[case + str(1 - int(i))]))
                counts[key, case + "_choice"] += choices[-1]
            counts[key, "both_choices"] += all(choices)
            counts[key, "same_choice"] += choices[0] == choices[1]
            counts[key, "called_broken_B"] += choices[1] and r["false_bits"][0] == "1"
    assert len(seen) == len(truth) * 4
    for (key, k), n in counts.items():
        if k in ["correct", "wrong", *classes]:
            assert int(op[key][k]) == n
    key = ("europe", 20, "sparse8", "grouped")
    assert (counts[key, "through_choice"], counts[key, "broken_choice"]) == (496, 503)
    assert (counts[key, "both_choices"], counts[key, "same_choice"]) == (489, 491)
    assert counts[key, "called_broken_B"] == 12
    for r in table("gain"):
        sub = (r["contrast"], int(r["gap"]), r["view"])
        assert int(r["gain"]) == int(r["correct"]) - int(r["baseline"])
        assert int(r["baseline"]) == max(
            int(op[(*sub, k)]["correct"])
            for k in ["endpoints", "conventional", "inclusive", "separate", "linked"]
        )
        assert r["pass"] == "0"
    for r in table("branches"):
        claims = [x for x in table("branch_pairs") if x["method"] == r["method"]]
        assert len(claims) == 512
        assert sum(int(x["correct"]) for x in claims) == int(r["correct"])
        assert sum(int(x["false_bits"][0]) for x in claims) == int(r["broken"])
        assert r["recovered"] == "2044"
    assert all(r["identical_correct"] == "512" for r in table("imposed"))
    assert len(list(table("score_hashes"))) == len(list(table("bank_hashes"))) == 6
    print("Verified 3,072 paired evaluations, six rival classes and the separate family-division test.")


if __name__ == "__main__":
    main()
