"""Offline checks and optional metadata replay for Study 72 (preparation + Stage 1 calibration)."""

import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path

from direction import contrasts, replicated
from prepare import Sample, distance, opportunities, render, representatives, require, rows

ROOT = Path(__file__).resolve().parent
PREP_DIGESTS = {
    "coverage.tsv": "06a47e09b7da6a94ce6b5ba18caf1db06e1b8f87d377a542c1620c04d22b1656",
    "inputs.tsv": "8ae7f8ca51571f2d81ad98e0213559c8966449885026c360491ddc147f10aadd",
    "opportunities.tsv": "bc428f8f76857836d71d348f51619a1908a4b4426eb90f46ac63a4a06eb9521f",
}
STAGE1_DIGESTS = {
    "post_collapse_opportunities.tsv": "c62b52bb877a3aad060381d09c3e9cfd6c2293710bc15bce59b812e69240b9aa",
    "corridor_breakdown.tsv": "7159529558da96156b0526bc61ccb51e1ebb7c4d6aa361174237653f4aa087ff",
    "step1_identity_audit.tsv": "2eb5c4b2b33658d9bfe2252d800f4b72ec6792c2d01e8fdbacc4c467464d5d8e",
    "calibration_thresholds.tsv": "d26280335de4cd714ffa75c8d64da25b7e8697cb6d1789e116193fbb5d7c8743",
    "calibration_summary.tsv": "6a275aca69a6f8613e8b50638c06ae3467341b5f4cceddc10d0eb64750c01b5c",
    "study72_stage1_summary.json": "edc092fe8ecfb5ac313d8233ebf37115eeb4943f9ab8ce0ac78db90e8c381df6",
}


def check_tables():
    folder = ROOT / "outputs"
    for name, digest in PREP_DIGESTS.items():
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


def check_stage1():
    folder = ROOT / "outputs"
    for name, digest in STAGE1_DIGESTS.items():
        path = folder / name
        require(path.exists(), f"Missing Stage 1 output: {name}")
        require(sha256(path.read_bytes()).hexdigest() == digest, f"Changed {name}")

    # Check post-collapse funnel invariants
    funnel = rows(folder / "post_collapse_opportunities.tsv")
    require(len(funnel) == 9, "Expected 3 collapse modes x 3 lags")
    by_mode = {}
    for r in funnel:
        mode = r["collapse_mode"]
        pre = int(r["pre_collapse_both_baselines"])
        post = int(r["post_component_and_anchor_excl"])
        span = int(r["post_spanning_comp_excl"])
        b59, b1019, b20 = int(r["band_5_9"]), int(r["band_10_19"]), int(r["band_20_plus"])
        full = int(r["fully_assessable_and_calibrated"])
        require(pre >= post >= span >= full >= 0, f"Non-monotone funnel in {mode}")
        require(b59 + b1019 + b20 == span, f"Band sum mismatch in {mode}")
        require(b1019 == 0 and b20 == 0, "Unexpected >=10 validation band comparison")
        by_mode.setdefault(mode, 0)
        by_mode[mode] += full
    require(by_mode["links_and_accepted_rels"] == 317, "Primary assessable count mismatch")
    require(by_mode["links_accepted_no_unresolved"] == 317, "No-unresolved count mismatch")
    require(by_mode["plus_pedigree_arms"] == 269, "Pedigree-arms count mismatch")

    # Check calibration table completeness (3 regimes x 3 bands x 13 conditions x 7 methods = 819 rows)
    cal = rows(folder / "calibration_summary.tsv")
    require(len(cal) == 3 * 3 * 13 * 7, f"Unexpected calibration row count: {len(cal)}")
    for r in cal:
        n = int(r["n_draws"])
        require(n == 200, f"Expected 200 draws, got {n}")
        require(int(r["n_kpos"]) + int(r["n_kzero"]) == n, "Realized k partition mismatch")
        require(int(r["n_even_fwd"]) + int(r["n_even_rev"]) == int(r["n_even_any"]),
                "Even directional sum mismatch")

    # Check Stage 1 JSON summary and stopping rule verdict
    sj = json.loads((folder / "study72_stage1_summary.json").read_text(encoding="utf-8"))
    require(sj["proceed_to_unblinding"] is False, "Expected pre-unblinding stopping rule halt")
    require(sj["draws_per_condition"] == 200, "Summary draw count mismatch")
    require(sj["step1_primary"]["total_assessable"] == 317, "Summary primary count mismatch")
    require(sj["step1_primary"]["max_min_cell"] == 8, "Summary max_min_cell mismatch")
    require(sj["step1_primary"]["fit_rep_22auto_dup_hits"] == 0, "Unexpected uncollapsed fit duplicate")

    # Check figure outputs exist and scripts contain no hardcoded private paths
    for ext in ("png", "pdf"):
        fig = ROOT / "figures" / f"fig1_study72_calibration_and_bottleneck.{ext}"
        require(fig.exists() and fig.stat().st_size > 10000, f"Missing or empty figure: {fig.name}")
    for py_file in (ROOT / "calibrate_migration.py", ROOT / "make_figures.py", ROOT / "prepare.py", ROOT / "direction.py"):
        text = py_file.read_text(encoding="utf-8")
        for forbidden in ("/home/kir", "/media/projectspace", "jewish-genetics"):
            require(forbidden not in text, f"Forbidden hardcoded path {forbidden!r} in {py_file.name}")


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
    check_stage1()
    check_sampling()
    check_recurrence()
    check_direction()
    print("Study 72 metadata tables, Stage 1 calibration outputs, stopping-rule checks, and fixtures passed.")
    if args.registry:
        replay = render(args.registry, args.store)
        require(replay.keys() == PREP_DIGESTS.keys(), "Unexpected output set")
        for name, content in replay.items():
            require(content.encode("utf-8") == (ROOT / "outputs" / name).read_bytes(),
                    f"Replay mismatch: {name}")
        print("All three metadata tables reproduced byte for byte. Historical validation alleles remain blinded.")


if __name__ == "__main__":
    main()
