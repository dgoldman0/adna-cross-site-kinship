#!/usr/bin/env python3
"""Verify the compact study records offline. No access to the genotype archive is required."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import re
import struct
import sys

from collect import HERE, RUNS, check, groups, pair, read, sha
from validation import interval_ok, shared_chromosomes, stable_tv


def flag(r, field):
    return r[field] == "1"


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def check_flags(r):
    if r.get("eligibility") == "excluded":
        check(r["primary"] == "NA", "Excluded control was tested")
        return
    a, t = int(r["ov_all"]), int(r["ov_tv"])
    ra, rt, za, zt = (float(r[k]) for k in ("r_all", "r_tv", "z_all", "z_tv"))
    assess = a >= 20000 and t >= 4000
    primary = assess and ra <= f32(.975) and za >= 4.5 and zt >= 2.5
    expected = dict(assessable=assess, primary=primary,
                    conservative=primary and max(ra, rt) <= f32(.85),
                    tv_pass=t >= 4000 and rt <= f32(.85) and zt >= 4.5,
                    review=primary and min(ra, rt) <= f32(.65))
    check(a >= t >= 0 and all(flag(r, k) == v for k, v in expected.items()), f"Wrong flags {pair(r)}")


def provenance(out):
    files = {p.name: sha(p) for p in out.glob("*.tsv")}
    if out == HERE / "outputs":
        check(files == {r["file"]: r["sha256"] for r in read(HERE / "checksums.tsv")},
              "Study tables changed")
    for name in files:
        check(not re.search(r"/(?:home|media|tmp|Users)/|[A-Za-z]:\\", (out / name).read_text()),
              f"Local path in {name}")
    pins = {r["name"]: r["sha256"] for r in read(out / "inputs.tsv")}
    parent = HERE.parent
    check(sha(parent / "checksums.tsv") == pins["intake_checksums.tsv"] ==
          "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02", "Different intake")
    for r in read(parent / "checksums.tsv"):
        check(sha(parent / "outputs" / r["file"]) == r["sha256"] == pins[r["file"]], "Intake mismatch")
    for name in ("ingest.py", "identity.py", "roster.py"):
        check(sha(parent / name) == pins[name], "Intake code changed")
    original = {r["name"]: r["sha256"] for r in read(parent / "outputs/inputs.tsv")}
    for name in ("checksums.tsv", "merge_manifest.tsv", "merged.jsonl", "TGENO.geno", "TGENO.snp"):
        check(pins[name] == original[name], f"Wrong binding {name}")
    check(pins["reference_markers.snp"] == original["markers.snp"], "Reference grid")
    fits = {r["screen"]: r for r in read(out / "fit.tsv")}
    calibration = read(out / "calibration.tsv")
    for m in RUNS:
        a = fits[m]
        joint = m == "joint"
        check((int(a["basis"]), int(a["profiles"]), int(a["queries"]), int(a["reference"])) ==
              ((7918, 23770, 9371, 14399) if joint else (7965, 9426, 9426, 0)), f"Changed roster {m}")
        check((a["rank"], a["folds"], a["seed"], a["het_profiles"], a["basis_mode"]) ==
              ("25", "3", "42", "0", "reference_projection"), f"Changed fit {m}")
        markers = (1139235, 226222) if m == "native" else (704968, 137825)
        for mode, n, field in zip(("all", "tv"), markers, ("markers", "transversions")):
            stats = [r for r in calibration if r["screen"] == m and r["mode"] == mode]
            check(len(stats) == 1 and abs(float(stats[0]["med_z"])) < .05, "Calibration median")
            counts = [r for r in read(out / "counter_checks.tsv") if r["screen"] == m and r["mode"] == mode]
            check([int(r["chrom"]) for r in counts] == list(range(1, 23)) and
                  all((r["checked_cells"], r["disagreements"]) == ("256", "0") for r in counts)
                  and sum(int(r["markers"]) for r in counts) == n == int(a[field]), "Counting or mask")


def survey(out):
    source = HERE.parent / "outputs"
    capture = {"akbari4:" + r["genetic_id"]: r for r in read(source / "capture.tsv")}
    holds = read(source / "identity_review.tsv")
    held = {r["capture"] for r in holds}
    previous = {r["other"] for r in holds}
    focus = {g for g, r in capture.items() if r["region"] == "SE" and r["mean_bp"] in {"2075", "2026"}}
    check((len(capture), len(held), len(focus)) == (9426, 55, 27) and not held & focus, "Intake sets")
    controls = read(out / "controls.tsv")
    for r in controls:
        check_flags(r)
    joint = [r for r in controls if r["screen"] == "joint"]
    check(len(joint) == 1384 and Counter(r["eligibility"] for r in joint) ==
          {"assessed": 1361, "sparse": 15, "excluded": 8}, "Control accounting")
    check(Counter(r["pool"] for r in joint if flag(r, "primary")) ==
          {"parent_child": 861, "full_sibling": 500}, "Control detection")
    check(sorted(r["screen"] for r in controls if r["screen"] != "joint" and flag(r, "primary")
                 and set(pair(r)) <= held) == ["common", "native"], "Internal control")
    counts = {(r["screen"], r["pool"]): r for r in read(out / "pools.tsv")}
    sets = defaultdict(dict)
    review, hist, strong = set(), set(), {}
    for m in RUNS:
        q = 9371 if m == "joint" else 9426
        expected = dict(internal=comb(q, 2), common_people=comb(9371, 2),
                        overlap_involved=comb(q, 2)-comb(9371, 2), focus_internal=comb(27, 2),
                        focus_other=27*(q-27))
        if m == "joint":
            expected.update(historical=q*14399, focus_historical=27*14399)
        data = read(out / (m + "_leads.tsv"))
        check(len(data) == len({pair(r) for r in data}), "Duplicate nomination")
        subsets = defaultdict(list)
        for r in data:
            check_flags(r)
            key = pair(r)
            new = set(key) & capture.keys()
            check(len(new) == (2 if r["pool"] == "internal" else 1) and flag(r, "primary")
                  and (m != "joint" or not held.intersection(key)), "Invalid pair or hold")
            check(flag(r, "overlap_involved") == bool(held & new) and
                  flag(r, "reference_under_review") == bool(previous.intersection(key)), "Review status")
            subsets[r["pool"]].append(r)
            if r["pool"] == "internal":
                subsets["overlap_involved" if held & new else "common_people"].append(r)
                if focus & new:
                    subsets["focus_internal" if new <= focus else "focus_other"].append(r)
                if flag(r, "review"):
                    review.add(key)
            else:
                if new & focus:
                    subsets["focus_historical"].append(r)
                if flag(r, "conservative") and not flag(r, "review"):
                    hist.add(key)
        for pool, n in expected.items():
            c = counts[m, pool]
            usable, tv = {"historical": (130028557, 130613406),
                          "focus_historical": (372577, 374389)}.get(pool, (n, n))
            check((int(c["tested"]), int(c["assessable"]), int(c["tv_assessable"])) == (n, usable, tv)
                  and c["tv_extra"] == "0", f"Pool coverage {m} {pool}")
            for field in ("primary", "conservative", "review", "tv_pass"):
                check(sum(flag(r, field) for r in subsets[pool]) == int(c[field]), f"{m} {pool} {field}")
        inside = [r for r in read(out / "focus_internal.tsv") if r["screen"] == m]
        check(len(inside) == 351 and {pair(r) for r in inside} == set(combinations(sorted(focus), 2)),
              "Missing focal comparison")
        for r in inside:
            check_flags(r)
            check(flag(r, "assessable") and not flag(r, "primary"), "Focal result")
        for field in ("primary", "conservative", "tv_pass"):
            sets[field][m] = {pair(r) for r in subsets["internal"] if flag(r, field)}
        strong[m] = {pair(r) for r in subsets["internal"] if flag(r, "conservative") and not flag(r, "review")}
    changes = {}
    for rule, modes in sets.items():
        agreement = Counter()
        for k in set.union(*modes.values()):
            overlap = held.intersection(k)
            pool = "overlap_involved" if overlap else "common_people"
            agreement[pool, *(("NA" if m == "joint" and overlap else str(int(k in modes[m]))) for m in RUNS)] += 1
            if rule != "tv_pass" and not overlap and k not in modes["joint"]:
                changes.setdefault(k, rule)
        check(agreement == {(r["pool"], r["joint"], r["common"], r["native"]): int(r["pairs"])
                            for r in read(out / "agreement.tsv") if r["rule"] == rule}, "Agreement")
    check(Counter(changes.values()) == {"primary": 44, "conservative": 2}, "Internal gains")
    check(len(review) == 8 and review == {pair(r) for r in read(out / "identity_review.tsv")}, "Holds")
    shared = set.intersection(*strong.values())
    check(len(shared) == 1456 and shared == {pair(r) for r in read(out / "shared.tsv")}, "Shared set")
    check(len(hist) == 32 and hist == {tuple(sorted((r["capture"], r["historical"])))
                                       for r in read(out / "historical.tsv")}, "Historical candidates")
    components = read(out / "components.tsv")
    for name, edges in dict(**strong, shared=shared, historical=hist).items():
        check(groups(edges) == [(r["members"].split(","), int(r["pairs"]))
                                for r in components if r["fit"] == name], f"Components {name}")
    return changes, hist


def validation(out, changes, hist):
    def key(r):
        return (r["screen"], pair(r))

    tests = read(out / "validation.tsv")
    summaries = {key(r): r for r in tests}
    check(len(summaries) == len(tests) == 188, "Repeated or missing test")
    manifests = read(out / "validation_manifest.tsv")
    batch_sizes = Counter((r["screen"], r["batch"]) for r in tests)
    check(len(manifests) == 7 and batch_sizes == {
        (r["screen"], r["batch"]): int(r["pairs_validated"]) for r in manifests}, "Batches")
    check(all(r["peer_ratios"] == "adjusted" and r["loco"] == "1" and r["workers"] == "4"
              for r in manifests), "Validation settings")
    peers = defaultdict(set)
    for r in read(out / "peers.tsv"):
        k = key(r)
        check(k in summaries and r["peer_id"] not in pair(r) and int(r["n_called"]) >= 200000 and
              min(float(r["r_endpoint_a"]), float(r["r_endpoint_b"])) >= .94, "Peer selection")
        peers[k].add(r["peer_id"])
    intervals, passed, spans = Counter(), Counter(), defaultdict(list)
    for r in read(out / "tracts.tsv"):
        k = key(r)
        check(k in summaries and flag(r, "interval_pass") == interval_ok(r) and
              int(r["start_bp"]) < int(r["end_bp"]), "Tract audit")
        intervals[k] += 1
        passed[k] += interval_ok(r)
        if interval_ok(r) and stable_tv(summaries[k]):
            spans[k].append(r)
    for k, r in summaries.items():
        check(len(peers[k]) == 30 and intervals[k] == int(r["n_tracts_4way"]) and
              passed[k] == int(r["n_strict_intervals"]) and flag(r, "stable_tv") == stable_tv(r)
              and flag(r, "numerical_pass") == (passed[k] > 0 and stable_tv(r)), "Pair evidence")
    check({pair(r) for r in tests if r["reason"] == "historical"} == hist, "Historical tests")
    check(sum(flag(r, "numerical_pass") for r in tests if r["reason"] == "historical") == 28,
          "Historical follow-up")
    target = [r for r in tests if r["reason"] == "focus_historical"]
    check(len(target) == 1 and target[0]["n_tracts_4way"] == "0" and
          target[0]["gk_best_tv"] == target[0]["gk_best_all"] == "unrelated", "Focal follow-up")
    comparison = read(out / "changes.tsv")
    check(len(comparison) == 138 and {(r["fit"], pair(r)) for r in comparison} ==
          {(m, k) for m in RUNS for k in changes}, "Comparison coverage")
    for r in comparison:
        check_flags(r)
        v = summaries[r["fit"], pair(r)]
        check(r["pool"] == changes[pair(r)] and all(r[k] == v[k] for k in ("ov_all", "ov_tv")),
              "Comparison inputs")
    records = read(out / "recovered.tsv")
    check(len(records) == 46 and {pair(r): r["rule"] for r in records} == changes, "Change summary")
    for r in records:
        for m in RUNS:
            check(r[m + "_pass"] == summaries[m, pair(r)]["numerical_pass"], "Sensitivity result")
        for field, modes in [("all_overlap_chr", RUNS), ("internal_overlap_chr", ("common", "native"))]:
            check(r[field] == shared_chromosomes([spans[m, pair(r)] for m in modes]), "Interval overlap")
    primary = [r for r in records if r["rule"] == "primary"]
    matches = {pair(r) for r in primary if r["all_overlap_chr"] != "NA"}
    check(len(matches) == 8 and sum(r["internal_overlap_chr"] != "NA" for r in primary) == 9,
          "Replicated candidates")
    overlap = [r for r in read(out / "overlap.tsv") if r["rule"] == "primary"]
    check(len(overlap) == 10 and {pair(r) for r in overlap} == matches and
          all(.5 < float(r["fraction"]) <= 1 for r in overlap), "Overlapping physical spans")
    new = [r for r in records if r["rule"] == "primary" and flag(r, "native_pass")]
    check(len(new) == 21 and sum(float(r["mean_gap_years"]) <= 100 for r in new) == 14,
          "Native map checks")
    print(f"{len(tests)} pair tests, {len({pair(r) for r in tests})} distinct pairs. "
          f"{len(new)} additional primary candidates pass the numerical check on the capture map.")


def dates(out):
    checks = read(out / "date_controls.tsv")
    holds = {r["other"]: r for r in read(HERE.parent / "outputs/identity_review.tsv")
             if r["identifier_match"] == "exact"}
    check(len(checks) == 35 and {r["assay"] for r in checks} == set(holds), "Date controls")
    for r in checks:
        t = 1950 - int(r["akbari_mean_bp"])
        check(t == int(r["akbari_mean_ce"]) and r["mismatches"] == holds[r["assay"]]["mismatches"] == "0"
              and r["joint"] == holds[r["assay"]]["joint"] and flag(r, "outside_interval") ==
              (not float(r["carrion_early_ce"]) <= t <= float(r["carrion_late_ce"])), "Date conflict")
    check(sum(flag(r, "outside_interval") for r in checks) == 10 and
          sum(float(r["mean_gap_years"]) > 100 for r in checks) == 5, "Date audit counts")
    comparison = read(out / "date_review.tsv")
    reviewed = {pair(r) for r in read(out / "validation.tsv") if "historical" in r["reason"]}
    check(len(comparison) == 33 and reviewed ==
          {tuple(sorted((r["capture"], r["historical"]))) for r in comparison}, "Historical dates")
    check(all(abs(float(r["capture_mean_bp"])-float(r["historical_mean_bp"])) ==
              float(r["mean_gap_years"]) for r in comparison), "Date differences")


def verify(out):
    provenance(out)
    changes, hist = survey(out)
    validation(out, changes, hist)
    dates(out)
    print("Verified the three surveys, controls, holds, nominations, follow-up and date comparisons.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE / "outputs")
