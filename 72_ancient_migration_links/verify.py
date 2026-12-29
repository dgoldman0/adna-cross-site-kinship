"""Offline checks and an optional exact metadata replay for Study 72."""

import argparse
from hashlib import sha256
from math import isclose
from pathlib import Path

from direction import contrasts, replicated
from prepare import Sample, distance, opportunities, render, representatives, require, rows

ROOT = Path(__file__).resolve().parent
DIGESTS = {
    "coverage.tsv": "06a47e09b7da6a94ce6b5ba18caf1db06e1b8f87d377a542c1620c04d22b1656",
    "inputs.tsv": "8ae7f8ca51571f2d81ad98e0213559c8966449885026c360491ddc147f10aadd",
    "opportunities.tsv": "bc428f8f76857836d71d348f51619a1908a4b4426eb90f46ac63a4a06eb9521f",
}


def check_tables():
    folder = ROOT / "outputs"
    for name, digest in DIGESTS.items():
        require(sha256((folder / name).read_bytes()).hexdigest() == digest, f"Changed {name}")
    for row in rows(folder / "coverage.tsv"):
        n = {k: int(x) for k, x in row.items() if k != "role"}
        require(n["people"] >= n["families"] >= n["with_link"], "Invalid family counts")
        require(n["families"] == n["unlocated"] + n["broad_dates"] + n["retained"],
                "Unreconciled metadata exclusions")
    report = (ROOT / "README.md").read_text(encoding="utf-8")
    total = 0
    for row in rows(folder / "opportunities.tsv"):
        seq = [int(row[k]) for k in ("distant", "ordered", "local", "four_cells",
                                     "both_baselines", "destinations")]
        require(seq == sorted(seq, reverse=True) and min(seq) >= 0, "Invalid opportunity counts")
        total += seq[4]
        values = [f"{int(row['bin_center_gap_years']):,} years"] + [f"{n:,}" for n in seq[:5]]
        require("| " + " | ".join(values) + " |" in report,
                "README comparison counts disagree")
    require(f"{total:,} overlapping comparisons" in report, "README total disagrees")


def check_sampling():
    a = Sample(("country", "a"), (0, 0), -20, -1, "catalog")
    b = Sample(("country", "b"), (0, 5), 0, 1, "catalog")
    require((a.period, b.period) == (-1, 0), "Calendar boundary")
    require(221 < distance((0, -179), (0, 179)) < 223, "Date line distance")
    members = [dict(person_id=i, family_unit="f", split_role="fit") for i in ("z", "a")]
    require([x["person_id"] for x in representatives(members)] == ["a"], "Family tie")
    members[1]["split_role"] = "catalog"
    try:
        representatives(members)
    except ValueError:
        pass
    else:
        raise ValueError("Family split leakage")

    # Two ordered anchors. Drop one family from a minimally sampled cell.
    local = [Sample(("country", str(i % 3)), (0, 5.1), -20, -1, "catalog")
             for i in range(20)]
    held = [Sample(("country", f"{x}-{i % 2}"), (0, x), year, year, "fit")
            for x in (0.1, 5.1) for year in (-10, 10) for i in range(5)]
    source = [Sample(("country", f"a-{i % 3}"), (0, 1.0), -20, -1, "catalog")
              for i in range(20)]
    data = [a, b, *local, *source, *held]
    require(next(opportunities(data)) == (1, 500, 1, 1, 1, 1, 1, 1), "Complete comparison")
    sparse = [a, b, *local, *source[:-1], *held]
    require(next(opportunities(sparse))[5:] == (1, 0, 0), "Insufficient earlier source")
    require(next(opportunities(data[:-1]))[5] == 0, "Missing validation family")
    touching = Sample(a.site, a.point, -20, 0, a.role)
    require(next(opportunities([touching, b]))[2:4] == (1, 0), "Overlapping dates")
    require(next(opportunities([a, b, *local[:-1], *held]))[4] == 0, "Small local pool")
    same_site = [Sample(b.site, x.point, x.early, x.late, x.role) for x in local]
    require(next(opportunities([a, b, *same_site, *held]))[4] == 0, "Anchor reuse")


def check_recurrence():
    nominees = {"earlier_only", "later_only", "unknown", "stable", "rising"}
    a = {k: 0.2 for k in nominees | {"other"}}
    a["later_only"] = 0.0
    b = {"earlier_only": 0, "later_only": 0, "stable": 0.2, "rising": 0.1, "other": 0}
    later = dict(a, earlier_only=0, later_only=0.2)
    require(replicated(nominees, a, b, later) == ("rising",), "Substitution or missing data")
    require(not replicated(nominees, a, {}, later), "Unobserved local background")


def check_direction():
    # These are arithmetic fixtures, not simulated estimates of recovery.
    for a1, b1, forward, reverse in (
        (0.8, 0.2, 0.0, 0.0),   # stable background
        (0.8, 0.5, 0.3, -0.3),  # B approaches A
        (0.5, 0.2, -0.3, 0.3),  # A approaches B
        (0.6, 0.4, 0.0, 0.0),   # symmetric convergence
        (0.9, 0.3, 0.0, -0.2),  # parallel change
    ):
        score = contrasts(a0=0.8, b0=0.2, a1=a1, b1=b1)
        require(isclose(score.toward_b, forward, abs_tol=1e-12)
                and isclose(score.toward_a, reverse, abs_tol=1e-12), "Direction mismatch")
    for bad in (None, float("nan"), float("inf")):
        try:
            contrasts(a0=0.8, b0=bad, a1=0.8, b1=0.5)
        except ValueError:
            continue
        raise ValueError("Missing observation treated as a score")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--store", type=Path)
    args = parser.parse_args()
    if bool(args.registry) != bool(args.store):
        parser.error("Pass --registry and --store together")
    check_tables()
    check_sampling()
    check_recurrence()
    check_direction()
    print("Study 72 tables, sampling rules, pattern replication and directional examples passed.")
    if args.registry:
        replay = render(args.registry, args.store)
        require(replay.keys() == DIGESTS.keys(), "Unexpected output set")
        for name, content in replay.items():
            require(content.encode("utf-8") == (ROOT / "outputs" / name).read_bytes(),
                    f"Replay mismatch: {name}")
        print("All three metadata tables reproduced byte for byte. No genetic scoring.")


if __name__ == "__main__":
    main()
