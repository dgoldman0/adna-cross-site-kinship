#!/usr/bin/env python3
"""Verify all benchmark tables and the associated Pacific studies without genotype files."""
from collections import Counter, defaultdict
import hashlib
import re
from statistics import median
import subprocess
import sys

from study_paths import PACIFIC_STUDY
from verify_common import CALLS, P, PANEL, V, VARIANTS, get, key, numbers, table, verify_panel
from verify_stability import verify_stability
from verify_background import verify_background


def verify_intervals():
    path = V / "c1_ibd_tracts.tsv"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "4e11a9fddc1c4ee7eb7a451b0bd30f8522db5243d7e3227d690ec2797d94149e")
    reference = {numbers(r, "chrom", "start_bp", "end_bp"): r["len_cm"] for r in table(path)
                 if r["engine"] == "ancIBD_v0.8" and float(r["len_cm"]) >= 8 and int(r["chrom"]) <= 22}
    assert len(reference) == 13
    spans = defaultdict(list)
    for r in get("regional/viking/coordinates"):
        c, a, b = numbers(r, "chrom", "start_bp", "end_bp")
        assert r["variant"] in VARIANTS and r["mode"] in ("all", "tv") and 1 <= c <= 22
        assert a < b and float(r["length_cm"]) > 0
        spans[r["variant"], r["mode"], c].append((a, b))
    for chunks in spans.values():
        assert all(b <= u for (_, b), (u, _) in zip(chunks, chunks[1:]))
    seen = set()
    totals = Counter()
    for r in get("regional/viking/intervals"):
        v = r["variant"]
        c, a, b = numbers(r, "chrom", "start_bp", "end_bp")
        assert reference[c, a, b] == r["reference_cm"] and v in VARIANTS
        assert (v, c, a, b) not in seen
        seen.add((v, c, a, b))
        for mode in ("all", "tv"):
            bases = sum(min(b, d) - max(a, s) for s, d in spans[v, mode, c] if s < b and d > a)
            assert float(r[mode+"_fraction"]) == round(bases/(b-a), 7)
            assert int(r[mode+"_half"]) == (2*bases >= b-a)
            totals[v, mode] += int(r[mode+"_half"])
        totals[v, "both"] += int(r["all_half"]) * int(r["tv_half"])
    assert len(seen) == 4*len(reference)
    for v in VARIANTS:
        assert (totals[v, "all"], totals[v, "tv"], totals[v, "both"]) == (5, 3 if "regional" in v else 2, 2)


def verify_windows(run, summary, prediction):
    windows = get(f"regional/{run}/windows")
    totals = {}
    for mode, label in (("all", "markers"), ("tv", "transversions")):
        rows = [r for r in windows if r["markers"] == mode]
        cells = set()
        for r in rows:
            c, start, held = numbers(r, "chrom", "start_cm", "held")
            assert 1 <= c <= 22 and start % 10 == 0 and (c-1) % 3 == held
            cells.add((c, start))
            n, m = numbers(r, "evaluated", "supported")
            assert 0 <= m <= n <= int(summary["scored"])
            assert 0 <= float(r["abs_change"]) <= .25*m
            assert min(float(r[x]) for x in ("squared_base", "squared_regional")) >= 0
        assert len(cells) == len(rows)
        totals[mode] = cells
        assert sum(int(r["sites"]) for r in rows) == int(summary[label])
        n, m = [sum(int(r[col]) for r in rows) for col in ("evaluated", "supported")]
        p = prediction[run, mode]
        assert numbers(p, "evaluated", "supported") == (n, m)
        assert float(p["supported_fraction"]) == round(m/n, 6)
        assert float(p["mean_abs_change"]) == round(sum(float(r["abs_change"]) for r in rows)/n, 7)
        a, b = [(sum(float(r[col]) for r in rows)/n)**.5 for col in ("squared_base", "squared_regional")]
        assert (float(p["original_rmse"]), float(p["regional_rmse"])) == (round(a, 8), round(b, 8))
        assert float(p["error_change_pct"]) == round(100*(b/a-1), 5)
    assert totals["all"] == totals["tv"] and len(windows) == 2*len(totals["all"])


def verify_regional():
    roots = {"pooled": "pacific", "early": "periods/early", "late": "periods/late",
             "medieval": "medieval", "viking": "viking"}
    calls = {(r["study"], r["group"]): r for r in get("regional/calls")}
    evidence = {(r["study"], r["group"], r["variant"]): r for r in get("regional/support")}
    prediction = {(r["study"], r["markers"]): r for r in get("regional/prediction")}
    assert len(calls) == len(get("regional/calls")) and len(evidence) == len(get("regional/support"))
    assert len(prediction) == len(get("regional/prediction")) == 2*len(roots)
    prior = {(r["run"], r["group"]): r for r in get("periods/stages")}
    trace = {(r["run"], key(r)): r for r in get("periods/trace")}
    groups_checked = set()
    for run, base in roots.items():
        assert get(f"regional/{run}/inputs") == get(base+"/sources")
        summary, = get(base+"/summary")
        verify_windows(run, summary, prediction)
        screen = {key(r): r for r in get(base+"/screen")}
        rows = get(f"regional/{run}/checks")
        assert len(rows) == len({key(r) for r in rows})
        assert {key(r) for r in rows if int(r["base_pass"])} == set(screen)
        grouped = defaultdict(list)
        for r in rows:
            k = key(r)
            assert k[0] != k[1] and int(r["overlap"]) >= 3000 and int(r["tv"]) >= 600
            assert .95 <= float(r["multiplier"]) <= 1.15
            for prefix in ("base", "new"):
                passed = (float(r[prefix+"_ratio"]) <= .95 and float(r[prefix+"_z"]) >= 4.43
                          and float(r[prefix+"_z_tv"]) >= 2.)
                assert passed == int(r[prefix+"_pass"])
            if k in screen:
                s = screen[k]
                assert s["call"] == r["original"]
                assert all(r[f"original{suffix}"] == s[f"ibd_cm_{mode}"]
                           for suffix, mode in (("_cm", "all"), ("_tv_cm", "tv")))
            if (run, k) in trace:
                t = trace[run, k]
                assert t["diagnostic"] == r["original"] and t["status"] == "scored"
                assert t["z"] == r["base_z"] and t["z_tv"] == r["base_z_tv"]
            for v in VARIANTS:
                assert r[v] in CALLS
                # Each tract and endpoint is rounded to hundredths of a centimorgan.
                assert 0 <= float(r[v+"_overlap_cm"]) <= min(float(r[v+s]) for s in ("_cm", "_tv_cm"))+.05
            for tag in r["groups"].split(","):
                grouped[tag].append(r)
        assert len(grouped["all"]) == len(rows)
        for study, tag in calls:
            if study != run:
                continue
            c, sample = calls[run, tag], grouped[tag]
            fields = ("possible", "scored", "old_triggers", "old_flags", "old_segments")
            if (run, tag) in prior:
                assert numbers(c, *fields) == numbers(prior[run, tag], "possible", "scored", "triggers",
                                                       "flags", "segments")
            old = {key(r) for r in sample if int(r["base_pass"]) and r["original"] in ("genome", "segment")}
            new = {key(r) for r in sample if int(r["new_pass"]) and r["regional"] in ("genome", "segment")}
            assert numbers(c, "old_flags", "new_flags", "lost", "gained") == (
                len(old), len(new), len(old-new), len(new-old))
            for flag, variant, prefix in (("base_pass", "original", "old"), ("new_pass", "regional", "new")):
                count = Counter(r[variant] for r in sample if int(r[flag]))
                assert numbers(c, prefix+"_triggers", prefix+"_segments") == (sum(count.values()), count["segment"])
            assert numbers(c, "new_identity", "new_asymmetric") == (count["check_identity"], count["asymmetric"])
            assert len(sample) <= int(c["scored"]) <= int(c["possible"])
            if not sample or len(sample) < int(c["scored"]):
                continue
            for v in VARIANTS:
                groups_checked.add((run, tag, v))
                s = evidence[run, tag, v]
                hits = [r for r in sample if r[v] == "segment"]
                assert numbers(s, "inspected", "segments", "overlap_any") == (
                    len(sample), len(hits), sum(float(r[v+"_overlap_cm"]) > 0 for r in hits))
                assert numbers(s, "lost", "gained") == (
                    sum(r["original"] == "segment" and r[v] != "segment" for r in sample),
                    sum(r["original"] != "segment" for r in hits))
                for suffix, col in (("_cm", "all_cm"), ("_tv_cm", "tv_cm"), ("_overlap_cm", "overlap_cm")):
                    assert float(s["median_"+col]) == round(median(float(r[v+suffix]) for r in sample), 3)
    assert groups_checked == set(evidence)
    for run, expected in zip(roots, ((93, 1, 1), (14, 0, 0), (68, 4, 0), (5, 0, 0), (66, 0, 0))):
        assert numbers(calls[run, "known"], "new_flags", "lost", "gained") == expected
        assert int(calls[run, "cross"]["new_flags"]) == (5 if run == "viking" else 0)
    for run, tag, counts in (("pooled", "guam_saipan", (907, 677, 19, 7)),
                             ("late", "guam_saipan", (925, 784, 16, 9)),
                             ("pooled", "missed_known", (35, 35, 35, 35)),
                             ("late", "missed_known", (42, 42, 41, 42)),
                             ("pooled", "fiji_unrelated", (9, 9, 9, 9)),
                             ("pooled", "prior_across", (8, 9, 6, 6)),
                             ("pooled", "prior_across_local", (7, 5, 0, 0)),
                             ("viking", "prior_segment", (5, 5, 5, 5)),
                             ("viking", "background", (0, 0, 0, 0)),
                             ("medieval", "norwich_siblings", (1, 1, 0, 0))):
        assert tuple(int(evidence[run, tag, v]["segments"]) for v in VARIANTS) == counts
    verify_intervals()
    print("Regional predictions, matched calls, diagnostic segments and Viking intervals verified.")


def verify_location():
    """Reapply both criteria from the published intervals and archived calls."""
    from decimal import Decimal
    modes = ("original", "regional", "plain", "plain_regional")
    positives = get("location/positives")
    by_pair = {(r["study"], key(r), r["variant"]): r for r in positives}
    assert len(by_pair) == len(positives)
    summary = get("location/summary")
    groups = {(r["study"], r["group"], r["variant"]): r for r in summary}
    old = get("regional/calls")
    assert len(groups) == len(summary) == 4*len(old)
    for study in {r["study"] for r in old}:
        rows = get(f"regional/{study}/checks")
        counts = defaultdict(Counter)
        for r in rows:
            for mode in modes:
                p = by_pair.pop((study, key(r), mode), None)
                assert (p is not None) == (r[mode] == "segment")
                trigger = int(r["new_pass" if mode.endswith("regional") else "base_pass"])
                if p:
                    assert int(p["trigger"]) == trigger
                    prev = (0, 0)
                    lengths = []
                    for span in p["overlaps"].split(",") if p["overlaps"] != "none" else []:
                        chrom, bounds = span.split(":")
                        match = re.fullmatch(r"(-?\d+\.\d+)-(-?\d+\.\d+)", bounds)
                        assert match
                        lo, hi = map(Decimal, match.groups())
                        assert 1 <= int(chrom) <= 22 and prev <= (int(chrom), lo) and lo < hi
                        prev = int(chrom), hi
                        lengths.append(hi-lo)
                    assert sum(lengths) == Decimal(r[mode+"_overlap_cm"])
                    support = [x for x in lengths if x >= 12]
                    total, longest = sum(support), max(support, default=0)
                    assert total == Decimal(p["total_cm"]) and longest == Decimal(p["longest_cm"])
                    a, b = float(p["llr_all"]), float(p["llr_tv"])
                    assert min(float(p["tract_k1_"+allele+"_all"]) for allele in ("alt", "ref")) >= .15
                    passed = ((total >= 80 and a >= 10 and b >= 3.5) or
                              (total >= 50 and longest >= 20 and a >= 8 and b >= 3.5) or
                              (total >= 50 and a >= 5.5 and b >= 8))
                    assert numbers(p, "any_12", "joint") == (bool(support), passed)
                for tag in r["groups"].split(","):
                    c = counts[tag, mode]
                    c["inspected"] += 1
                    c["flags"] += trigger and r[mode] in ("genome", "segment")
                    if p:
                        for field in ("before", "any_12", "joint"):
                            n = 1 if field == "before" else int(p[field])
                            c["direct_"+field] += n
                            c["screen_"+field] += trigger*n
        for archived in (a for a in old if a["study"] == study):
            for mode in modes:
                tag = archived["group"]
                row = groups[study, tag, mode]
                assert numbers(row, "possible", "scored") == numbers(archived, "possible", "scored")
                assert int(row["possible"])-int(row["scored"]) == int(row["unscored"])
                for f in list(row)[6:]:
                    if f.startswith("direct_") and row["inspected"] != row["scored"]:
                        assert row[f] == "NA"
                    else:
                        assert int(row[f]) == counts[tag, mode][f]
    assert not by_pair
    print("Location requirements and control denominators verified.")


def main():
    if not __debug__:
        raise RuntimeError("Run verify.py with assertions enabled")
    comparison = get("comparison")
    inputs = get("inputs")
    assert len(inputs) == 6 and all(r in table(P/"inputs.tsv") for r in inputs)
    replay = {r["study"]: r for r in get("replay")}
    for study in PANEL:
        groups = {r["group"]: r for r in comparison if r["study"] == study}
        known = verify_panel(study, groups)
        if study == "pacific":
            assert known == {key(r) for r in table(P/"pooled/controls.tsv") if r["control"] != "self"}
        if study == "viking":
            assert known == {key(r) for r in table(V/"self_and_known_controls.tsv") if r["master1"] != r["master2"]}
        r = replay[study]
        assert r["same_tables"] == r["same_pairs"] == "yes" and int(r["tables"]) == 11
        assert re.fullmatch("[0-9a-f]{64}", r["pairs_sha256"])
        print(study, "verified", groups["all"]["possible"], "pairs")
    expected = {
        "pacific": {"known": (128, 93), "known_1.0d": (20, 20), "known_2.0d": (21, 21),
                    "known_2.5d": (76, 41), "known_published": (11, 11), "original_six": (6, 0),
                    "late_guam_saipan": (3375, 0), "fiji_unrelated": (9, 0), "across": (16109, 0),
                    "across_local": (103, 0), "across_omit_I24239": (15970, 0), "cross_site": (36490, 0)},
        "viking": {"known": (68, 66), "prior_segment": (5, 2), "background": (594, 0)},
        "medieval": {"erfurt_known": (4, 4), "norwich_siblings": (3, 1), "cross_site": (146, 0)}}
    for r in comparison:
        value = expected[r["study"]].pop(r["group"], None)
        if value:
            assert numbers(r, "scored", "flags") == value
    assert not any(expected.values())
    verify_regional()
    verify_location()
    verify_stability(get)
    verify_background(get)
    sys.stdout.flush()
    subprocess.run([sys.executable, "-B", str(PACIFIC_STUDY/"verify.py")], check=True)
    print("Public inputs, rotations, controls and replay record verified.")


if __name__ == "__main__":
    main()
