#!/usr/bin/env python3
"""Verify the Pacific adaptive analyses and case studies from the saved public tables."""
from collections import Counter, defaultdict
from decimal import Decimal
import hashlib
from itertools import combinations
import xml.etree.ElementTree as ET

from toolkit import OUT
from figure import draw, OUTPUT
from verify_common import P, STATUS, VARIANTS, get, key, numbers, table, verify_panel, verify_structure
from verify_epi_reads import verify_reads
from verify_saipan import verify_saipan
from verify_pedigree import verify_pedigree
from verify_marianas import verify_marianas


def verify_periods():
    def follow(name):
        return get("periods/"+name)

    roster = [r for r in table(P/"pooled/roster.tsv") if r["role"] == "PRIMARY"]
    by_id = {r["genetic_id"]: r for r in roster}
    stages = {(r["run"], r["group"]): r for r in follow("stages")}
    trace = {(r["run"], key(r)): r for r in follow("trace")}
    assert len(trace) == len(follow("trace"))
    for name, leaves, count, markers in (("early", (3, 4, 5), 3, 434900),
                                          ("late", (16, 12, 12), 5, 470580),
                                          ("early_fixed", (3, 5, 4), 3, 517511),
                                          ("late_fixed", (16, 10, 12), 6, 517511)):
        people = [r for r in roster if r["period"] == name.split("_")[0]]
        verify_structure("periods/"+name, people, leaves, count)
        summary, = follow(name+"/summary")
        assert numbers(summary, "people", "markers") == (len(people), markers)
        assert numbers(summary, *STATUS, "triggers") == numbers(stages[name, "all"], *STATUS, "triggers")
        assert follow(name+"/sources")[-1] == get("pacific/sources")[-1]
        for r in follow(name+"/screen"):
            a, b = key(r)
            assert by_id[a]["period"] == by_id[b]["period"] == name.split("_")[0]
            assert trace[name, (a, b)]["screen"] == r["call"]
            assert float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["adjusted"]) <= .95
    for (name, group), r in stages.items():
        assert sum(numbers(r, *STATUS)) == int(r["possible"])
        seq = numbers(r, "scored", "pass_all", "pass_both", "triggers", "flags", "segments")
        assert seq == tuple(sorted(seq, reverse=True))
        subset = [t for (run, k), t in trace.items() if name == run and group in t["groups"].split(",")]
        assert sum(t["score_fail"] in ("none", "deficit") for t in subset) == int(r["pass_both"])
        for column, label in (("screen", ""), ("no_floor", "without_floor_")):
            assert sum(t[column] in ("genome", "segment") for t in subset) == int(r[label+"flags"])
            assert sum(t[column] == "segment" for t in subset) == int(r[label+"segments"])
    for name, total, flags in (("pooled", 128, 93), ("early", 14, 14), ("late", 114, 72),
                               ("late_fixed", 114, 78), ("viking", 68, 66), ("medieval", 7, 5)):
        assert numbers(stages[name, "known"], "scored", "flags") == (total, flags)
    for name in ("pooled", "early", "late"):
        assert numbers(stages[name, "cross"], "flags", "without_floor_flags") == (0, 0)
    for r in follow("matched"):
        assert int(r["left_scored"]) == sum(numbers(r, "matched", "scored_lost"))
        assert int(r["right_scored"]) == sum(numbers(r, "matched", "scored_gained"))
        if r["group"] == "known":
            def hit(run):
                return {k for (name, k), t in trace.items() if run == name and
                        by_id[k[0]]["period"] == r["period"] and "known" in t["groups"].split(",")
                        and t["screen"] in ("genome", "segment")}
            a, b = hit(r["left"]), hit(r["right"])
            assert numbers(r, "retained", "lost", "gained") == (len(a & b), len(a - b), len(b - a))
    for r in follow("losses"):
        sample = [t for (run, k), t in trace.items() if r["run"] == run and
                  r["group"] in t["groups"].split(",") and t["screen"] == "none"]
        assert len(sample) == int(r["missed"]) == int(r["diagnostic_segments"])
        for t in sample:
            assert t["diagnostic"] == "segment"
            assert abs(float(t["new_se_all"])**2 - float(t["sampling_se_all"])**2
                       - float(t["residual_se_all"])**2) < 1e-8
            assert abs((1-float(t["adjusted"]))/float(t["new_se_all"])-float(t["z"])) < .001
    for run, n, passes in (("pooled", 35, 5), ("late", 42, 12)):
        held = [r for r in follow("withheld_pairs") if r["run"] == run]
        assert len(held) == n and sum(int(r["passes_scores"]) for r in held) == passes
        assert all(trace[run, key(r)]["screen"] == "none" for r in held)
    previous = {r["group"]: r for r in follow("prior_flags")}
    assert sum(int(r["pairs"]) for r in previous.values()) == 3536
    assert numbers(previous["guam_saipan"], "pairs", "triggered", "diagnostic_segment") == (3375, 0, 907)
    shared = [r for r in follow("temporal_overlap") if r["tree"] == "consensus" and r["scope"] == "locality"]
    assert len(shared) == 4 and all(min(numbers(r, "early", "late")) == 1 for r in shared)
    for r in follow("temporal_overlap"):
        if r["scope"] != "panel":
            continue
        leaves = [b for b in follow("branch_periods") if b["tree"] == r["tree"]]
        for p in ("early", "late"):
            assert sum(int(b[p+"_top"]) for b in leaves) == int(r[p])
        common = sum(min(float(b["early_mass"])/79, float(b["late_mass"])/223) for b in leaves)
        assert abs(common - float(r["overlap"])) < 1e-6
    print("Separate periods, matched pairs, temporal overlap and diagnostic exclusions verified.")


def verify_epi():
    from epi_figure import OUTPUT as epi_svg, draw as epi_draw

    def rows(name):
        return get("epi/"+name)

    sources = rows("inputs")
    assert sources[:3] == get("pacific/sources") and len(sources) == 8
    for entry, path in zip(sources[3:7], [OUT/"pacific/memberships.tsv", OUT/"regional/pooled/checks.tsv",
                                         P/"pooled/controls.tsv", P/"pooled/flag_comparison.tsv"]):
        assert hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"]
    assert sources[-1]["sha256"] == "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
    roster = {r["genetic_id"]: r for r in table(P/"pooled/roster.tsv") if r["role"] == "PRIMARY"}
    ids = ("I4096.AG", "I4106.AG")
    assert tuple(r["genetic_id"] for r in rows("people")) == ids
    for r in rows("people"):
        assert all(roster[r["genetic_id"]][name] == value for name, value in r.items())
    assert {r["skeletal_code"] for r in rows("people")} == {"BURU5B", "WAMB2"}
    date, = [r for r in table(P/"pooled/flag_comparison.tsv") if key(r) == ids]
    assert float(date["gap_years"]) == 1165 and int(date["interval_gap"]) == 960
    saved = {key(r): r for r in get("regional/pooled/checks")}
    assert numbers(saved[ids], "base_pass", "new_pass") == (0, 0)
    selected = [k for k, r in saved.items() if "prior_across" in r["groups"].split(",")
                and r["plain_regional"] == "segment"]
    assert len(selected) == 6 and max(selected, key=lambda k: float(saved[k]["plain_regional_overlap_cm"])) == ids
    chrom = rows("chromosomes")
    assert [int(r["chrom"]) for r in chrom] == list(range(1, 23))
    assert all(.89 < float(r["ratio"]) < 1.02 and not int(r["shared_component"]) for r in chrom)
    tests = {r["test"]: r for r in rows("tests")}
    assert len(tests) == len(rows("tests")) == 30
    assert all(tests[f"omit_{c}"]["disposition"] == "segment" for c in range(1, 23))
    assert tests["omit_shared"]["disposition"] == "segment" and float(tests["omit_shared"]["overlap_cm"]) == 0
    assert tests["only_shared"]["disposition"] == "genome" and tests["only_shared"]["routes"] == "none"
    for v in VARIANTS:
        assert tests[v]["disposition"] == saved[ids][v]
        assert tests[v]["overlap_cm"] == saved[ids][v+"_overlap_cm"]
    for k in ("ibd_cm_all", "ibd_cm_tv", "llr_all", "llr_tv", "overlap_cm"):
        assert abs(float(tests["plain_regional"][k]) - sum(float(tests[t][k])
                   for t in ("only_shared", "omit_shared"))) < .011
    # Reconstruct intersections on an integer grid in hundredths of a centimorgan.
    tracks = defaultdict(set)
    counts = Counter()
    for t in rows("tracts"):
        c, a, b, n = numbers(t, "chrom", "start_bp", "end_bp", "n_snps")
        lo, hi = (round(100*float(t[f])) for f in ("start_cm", "end_cm"))
        assert 1 <= c <= 22 and a < b and n >= 14 and abs(hi-lo-100*float(t["len_cm"])) < 1.01
        k = t["test"], t["mode"]
        cells = set(range(c*100000+lo, c*100000+hi))
        assert tracks[k].isdisjoint(cells)
        tracks[k].update(cells)
        counts[k] += 1
    joint = {}
    for v in (*VARIANTS, "disjoint", "reverse"):
        for m in ("all", "tv"):
            assert counts[v, m] == int(tests[v]["n_tracts_"+m])
        joint[v] = tracks[v, "all"] & tracks[v, "tv"]
        assert len(joint[v]) == round(100*float(tests[v]["overlap_cm"]))
    assert tracks["disjoint", "tv"] == tracks["plain_regional", "tv"]
    assert {x//100000 for x in joint["reverse"]} == {4, 11}
    focus = {r["region"]: r for r in rows("intersections")}
    assert len(focus) == 2 and {int(r["chrom"]) for r in focus.values()} == {9, 13}
    for r in focus.values():
        c = int(r["chrom"])
        part = {x for x in joint["plain_regional"] if x//100000 == c}
        assert part == set(range(*[c*100000+round(100*float(r[k])) for k in ("start_cm", "end_cm")]))
        for v, sites in joint.items():
            assert len(part & sites) == round(100*float(r[v+"_cm"]))
        assert len(part.intersection(*(joint[v] for v in VARIANTS))) == round(100*float(r["stable_cm"]))
    windows = rows("window_support")
    assert len(windows) == 14 and sum(int(r["supported"]) for r in windows) == 1
    for r in windows:
        assert (int(r["eligible"]) >= 6) == bool(int(r["supported"]))
        if not int(r["supported"]):
            assert float(r["multiplier"]) == 1
        else:
            assert numbers(r, "chrom", "start_cm") == (9, 50) and r["markers"] == "all"
    markers = {(r["region"], r["markers"]): r for r in rows("markers")}
    assert len(markers) == len(rows("markers")) == 40
    for (tag, mode), r in markers.items():
        assert abs(100*(1-float(r["observed"])/float(r["expected"]))-float(r["deficit_pct"])) < .00003
        if tag in ("genome", "joint"):
            parts = ("joint", "remainder") if tag == "genome" else tuple(focus)
            for col in ("n", "observed", "expected", "corrected_markers"):
                assert abs(sum(float(markers[t, mode][col]) for t in parts)-float(r[col])) < .00002
    for tag, r in focus.items():
        count = sum(int(markers[tag, m]["n"]) for m in ("thinned_all", "thinned_tv", "unused"))
        assert count-int(r["shared_markers"]) == int(markers[tag, "called"]["n"])
    assert int(markers["genome", "called"]["n"]) == int(saved[ids]["overlap"])
    assert int(markers["joint", "unused"]["n"]) == 5535
    eligible = rows("eligibility")
    people = sorted(x for x, r in roster.items() if r["country"] == "Vanuatu")
    assert {key(r) for r in eligible} == set(combinations(people, 2))
    assert Counter(r["status"] for r in eligible) == {"scored": 66, "low_overlap": 19, "damage": 105}
    peers = rows("peers")
    assert len(peers) == len({(key(r), r["region"]) for r in peers}) == 130
    for r in peers:
        assert key(r) != ids and int(r["included"]) and int(r["common_markers"]) >= 30
        assert (float(r["other_mismatch"]) <= float(r["focal_mismatch"])) == int(r["as_similar"])
        assert 2*float(r["common_cm"]) < float(focus[r["region"]]["length_cm"]) and int(r["half_span"]) == 0
    for r in rows("peer_summary"):
        group = [x for x in peers if (x["group"], x["region"]) == (r["group"], r["region"])]
        assert numbers(r, "pairs", "comparable", "half_span", "as_similar") == (
            len(group), len(group), 0, sum(int(x["as_similar"]) for x in group))
    controls = rows("controls")
    assert {key(r) for r in controls} == {key(r) for r in table(P/"pooled/controls.tsv") if r["control"] != "self"}
    usable = [r for r in controls if r["status"] == "scored"]
    assert len(usable) == 128 and len(controls) == 129
    for r in usable:
        prior = saved[key(r)]
        assert r["combined"] == prior["plain_regional"] and r["screen"] == prior["new_pass"]
        assert r["combined_cm"] == prior["plain_regional_overlap_cm"]
        for v in ("reverse", "disjoint"):
            assert 0 <= float(r[v+"_retained_cm"]) <= min(float(r["combined_cm"]), float(r[v+"_cm"]))
    positive = [r for r in usable if r["combined"] == "segment" and float(r["combined_cm"]) > 0]
    assert len(positive) == 123 and sum(float(r["reverse_retained_cm"]) == 0 for r in positive) == 7
    ET.parse(epi_svg)
    assert epi_svg.read_text(encoding="utf-8") == epi_draw()
    print("Epi pair, chromosome omissions, interval positions, local support, controls and figure verified.")


def verify_epi_location():
    epi = {r["test"]: r for r in get("location/epi")}
    assert len(epi) == len(get("epi/tests"))
    for r in get("epi/tests"):
        case = epi[r["test"]]
        assert case["before"] == r["disposition"]
        assert Decimal(case["total_cm"]) == Decimal(r["overlap_cm"])
        assert (case["any_12"] == "segment") == (r["test"] not in ("omit_shared", "only_shared"))
        assert (case["joint"] == "segment") == (r["test"] not in ("omit_9", "omit_13", "omit_shared", "only_shared"))


def main():
    if not __debug__:
        raise RuntimeError("Run verify.py with assertions enabled")
    groups = {r["group"]: r for r in get("comparison") if r["study"] == "pacific"}
    known = verify_panel("pacific", groups)
    assert known == {key(r) for r in table(P/"pooled/controls.tsv") if r["control"] != "self"}
    verify_periods()
    verify_epi()
    verify_epi_location()
    verify_reads(get)
    verify_saipan(get)
    verify_pedigree(get)
    verify_marianas(get)
    ET.parse(OUTPUT)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Pacific adaptive panels, location checks, case studies and figures verified.")


if __name__ == "__main__":
    main()
