#!/usr/bin/env python3
"""Check the saved study with the Python standard library and no genotype files."""
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations
from pathlib import Path
import re
from statistics import median
import xml.etree.ElementTree as ET

from figure import draw, OUTPUT
from verify_epi_reads import verify_reads
from verify_stability import verify_stability
from verify_background import verify_background
from verify_saipan import verify_saipan
from verify_pedigree import verify_pedigree
from verify_marianas import verify_marianas

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
P = ROOT.parent / "02_pacific" / "outputs"
V = ROOT.parent / "01_viking_age_pilot" / "outputs"
PANEL = {
    "pacific": (P/"pooled/roster.tsv", 302, 517511, 99883, (17, 14, 13), 5),
    "medieval": (OUT/"medieval_roster.tsv", 36, 483133, 104230, (2, 1, 2), 1),
    "viking": (V/"viking_roster.tsv", 1090, 756691, 158179, (1, 1, 1), 1)
}
STATUS = ("scored", "low_overlap", "few_peers", "iteration_limit", "unstable_prediction", "damage")
CALLS = ("asymmetric", "check_identity", "genome", "segment")


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def get(name):
    return table(OUT / (name+".tsv"))


def key(row):
    return tuple(sorted((row["id1"], row["id2"])))


def numbers(row, *names):
    return tuple(int(row[k]) for k in names)


def verify_structure(study, people, expected, shared):
    def rows(name):
        return get(f"{study}/{name}")
    valid = rows("validation")
    assert len(valid) == 6 and len(rows("agreement")) == 6
    for r in valid:
        assert set(numbers(r, "train", "validate", "held")) == {0, 1, 2}
        assert int(r["leaves"]) == expected[int(r["held"])] and r["stable"] == "1"
        if r["leaves"] == "1":
            assert r["flat_rmse"] == r["adaptive_rmse"]
        if study == "pacific":
            assert float(r["adaptive_rmse"]) < float(r["flat_rmse"])
    leaves = {}
    for k in range(3):
        nodes = {r["path"]: r for r in rows("nodes") if int(r["held"]) == k}
        leaves[k] = {p for p, r in nodes.items() if r["decision"] != "split"}
        assert "R" in nodes and len(leaves[k]) == expected[k]
        for p, r in nodes.items():
            if r["decision"] == "split":
                assert float(r["gain"]) >= .01 and len(p) <= 6
                for b in "01":
                    assert float(nodes[p+b]["effective"]) >= 6
        trace = [r for r in rows("iterations") if int(r["held"]) == k]
        assert len(trace) <= 6 and numbers(trace[-1], "added", "leaves") == (0, expected[k])
        for a, b in zip(trace, trace[1:]):
            assert int(a["masked_edges"]) + int(a["added"]) == int(b["masked_edges"])
            assert int(a["components"]) > int(b["components"])
    m = defaultdict(dict)
    components = {}
    for r in rows("memberships"):
        k, i, family = numbers(r, "held", "idx", "component")
        assert people[i]["genetic_id"] == r["genetic_id"]
        assert components.setdefault((k, i), family) == family
        assert r["path"] in leaves[k] and r["path"] not in m[k, i]
        assert 0 <= float(r["weight"]) <= 1
        m[k, i][r["path"]] = float(r["weight"])
    assert len(m) == 3*len(people) and all(abs(sum(v.values())-1) < 1e-7 for v in m.values())
    nodes = {r["path"]: r for r in rows("consensus")}
    terminal = [p for p in nodes if nodes[p]["decision"] != "split"]
    assert len(terminal) == shared
    weights = {(r["genetic_id"], r["path"]): float(r["weight"]) for r in rows("consensus_memberships")}
    totals = Counter()
    for p, r in nodes.items():
        vectors = []
        for k in range(3):
            prefix = r[f"rotation{k}"]
            vectors.append([sum(x for j, x in m[k, i].items() if j.startswith(prefix))
                            for i in range(len(people))])
        if p in terminal:
            for i, person in enumerate(people):
                x = weights.get((person["genetic_id"], p), 0)
                assert abs(x - sum(v[i] for v in vectors)/3) < 1e-7
                region = person["country"]
                if region == "USA" and study == "pacific":
                    region = "Saipan"
                totals[p, region] += x
        else:
            assert float(r["min_overlap"]) >= .75
            overlaps = []
            for child in (nodes[p+"0"], nodes[p+"1"]):
                mass = [[sum(x for j, x in m[k, i].items() if j.startswith(child[f"rotation{k}"]))
                         for i in range(len(people))] for k in range(3)]
                for a, b in combinations(mass, 2):
                    overlaps.append(sum(map(min, a, b))/sum(map(max, a, b)))
            assert abs(float(r["min_overlap"])-min(overlaps)) < 1e-6
        assert abs(sum(map(sum, vectors))/3-float(r["mass"])) < .0001
    assert abs(sum(totals.values())-len(people)) < .0001
    if study.startswith("periods/"):
        return
    saved = {(r["path"], r["region"]): float(r["mass"]) for r in get("composition") if r["study"] == study}
    assert all(abs(v-saved.get(k, 0)) < 1e-6 for k, v in totals.items())


def verify_panel(study, summary):
    roster, n, markers, tv, expected, shared = PANEL[study]
    rows = [r for r in table(roster) if r["role"] == "PRIMARY"]
    ids = {r["genetic_id"] for r in rows}
    assert len(ids) == len(rows) == n == len({r["master_id"] for r in rows})
    sources = get(f"{study}/sources")
    assert sources[0]["sha256"] == hashlib.sha256(roster.read_bytes()).hexdigest()
    assert sources[2]["sha256"] == next(r["sha256"] for r in get("inputs") if r["input_id"].endswith(".snp"))
    assert all(re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in sources)
    s, = get(f"{study}/summary")
    assert numbers(s, "people", "markers", "transversions", "pairs") == (n, markers, tv, n*(n-1)//2)
    assert numbers(s, *STATUS, *CALLS) == numbers(summary["all"], *STATUS, *CALLS)
    for field in ("possible", *STATUS, *CALLS):
        assert int(summary["all"][field]) == sum(int(summary[j][field]) for j in ("local", "cross_site"))
    verify_structure(study, rows, expected, shared)
    screen = {key(r): r for r in get(f"{study}/screen")}
    identity = {key(r): r for r in get("identity") if r["study"] == study}
    profiles = {key(r): r for r in get(f"{study}/chromosomes")}
    assert set(screen) == set(profiles) == set(identity) and len(screen) == int(s["triggers"])
    for k, r in screen.items():
        assert set(k) <= ids and k[0] != k[1] and r["status"] == "scored"
        assert int(r["overlap"]) >= 3000 and int(r["tv"]) >= 600
        assert float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["adjusted"]) <= .95
        assert r["score_fail"] == "none" and r["call"] == identity[k]["call"]
        values = [float(v) for j, v in profiles[k].items() if j.startswith("chr") and v != "NA"]
        assert len(profiles[k]) == 24 and len(values) == int(identity[k]["chromosomes"])
        if r["call"] in ("genome", "segment"):
            assert all(float(r[f"k1_{allele}_gw_{mode}"]) > 0 for mode in ("all", "tv")
                       for allele in ("alt", "ref"))
    for r in get(f"{study}/tracts"):
        assert screen[key(r)]["call"] in ("genome", "segment")
        assert 1 <= int(r["chrom"]) <= 22 and float(r["len_cm"]) > 0
    review = [r for r in get("review") if r["study"] == study]
    assert len(review) == len({key(r) for r in review})
    assert {key(r) for r in review if r["call"] in CALLS} == set(screen)
    for name, group in summary.items():
        assert sum(numbers(group, *STATUS)) == int(group["possible"])
        assert sum(numbers(group, *CALLS)) == int(group["triggers"])
        assert sum(numbers(group, "genome", "segment")) == int(group["flags"])
        sample = [r for r in review if name in r["groups"].split(",")]
        calls = Counter(r["call"] for r in sample)
        assert tuple(calls[t] for t in CALLS) == numbers(group, *CALLS)
        if name.startswith(("known", "prior")) or name in ("original_six", "fiji_unrelated", "background",
                                                          "erfurt_known", "norwich_siblings"):
            assert len(sample) == int(group["possible"])
            assert sum(int(r["flat_trigger"]) for r in sample) == int(group["flat_triggers"])
            for field in ("all", "tv", "deficit"):
                assert sum(field in r["score_fail"].split(",") for r in sample) == int(group["failed_"+field])
    return {key(r) for r in review if "known" in r["groups"].split(",")}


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


VARIANTS = ("original", "regional", "plain", "plain_regional")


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
    epi = {r["test"]: r for r in get("location/epi")}
    assert len(epi) == len(get("epi/tests"))
    for r in get("epi/tests"):
        case = epi[r["test"]]
        assert case["before"] == r["disposition"]
        assert Decimal(case["total_cm"]) == Decimal(r["overlap_cm"])
        assert (case["any_12"] == "segment") == (r["test"] not in ("omit_shared", "only_shared"))
        assert (case["joint"] == "segment") == (r["test"] not in ("omit_9", "omit_13", "omit_shared", "only_shared"))
    print("Location requirements, control denominators and Epi perturbations verified.")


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
    verify_periods()
    verify_regional()
    verify_epi()
    verify_location()
    verify_reads(get)
    verify_stability(get)
    verify_background(get)
    verify_saipan(get)
    verify_pedigree(get)
    verify_marianas(get)
    ET.parse(OUTPUT)
    assert OUTPUT.read_text(encoding="utf-8") == draw()
    print("Public inputs, rotations, consensus, controls, replay record and figure verified.")


if __name__ == "__main__":
    main()
