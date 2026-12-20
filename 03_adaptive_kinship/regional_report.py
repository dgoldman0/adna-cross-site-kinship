"""Summarize matched calls and distinguish them from forced segment checks."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations
import math
from statistics import median

import numpy as np

from benchmark import P, cross_site, geography, key, pair, roster_path
from panels import read, write
from benchmark_panels import PERIODS
from regional import REGIONS, SCRATCH, STUDIES, previous
from study_paths import regional_dir
from regional_segments import MODES, FLAGS, control_groups


def predict(name):
    rows = read(regional_dir(name)/"windows.tsv")
    for mode in ("all", "tv"):
        subset = [r for r in rows if r["markers"] == mode]
        def total(k):
            return sum(float(r[k]) for r in subset)
        n, m = int(total("evaluated")), int(total("supported"))
        old = math.sqrt(total("squared_base")/n)
        new = math.sqrt(total("squared_regional")/n)
        yield dict(study=name, markers=mode, evaluated=n, supported=m, supported_fraction=round(m/n, 6),
                   mean_abs_change=round(total("abs_change")/n, 7),
                   original_rmse=round(old, 8), regional_rmse=round(new, 8),
                   error_change_pct=round(100*(new/old-1), 5))


def outcome(r, variant):
    if r is None:
        return "none"
    return r[variant] if int(r["new_pass" if variant.endswith("regional") else "base_pass"]) else "none"


def evidence_stats(name, tag, group, total):
    """Only report conditional evidence for groups whose eligible pairs were all tested."""
    if total != len(group) or not total:
        return []
    results = []
    for mode in MODES:
        hits = [r for r in group if r[mode] == "segment"]
        matched = [r for r in hits if float(r[mode+"_overlap_cm"]) > 0.]
        results.append(dict(study=name, group=tag, variant=mode, inspected=total,
                            segments=len(hits), overlap_any=len(matched),
                            median_overlap_cm=round(median(float(r[mode+"_overlap_cm"]) for r in group), 3),
                            median_all_cm=round(median(float(r[mode+"_cm"]) for r in group), 3),
                            median_tv_cm=round(median(float(r[mode+"_tv_cm"]) for r in group), 3),
                            lost=sum(r["original"] == "segment" and r[mode] != "segment" for r in group),
                            gained=sum(r["original"] != "segment" and r[mode] == "segment" for r in group)))
    return results


def compare(name):
    study = name if name in ("viking", "medieval") else "pacific"
    people = {r["genetic_id"]: r for r in read(roster_path(study)) if r["role"] == "PRIMARY"}
    ids = [a for a, r in people.items() if name not in PERIODS or r["period"] == name]
    places = geography(people)
    removed = {key(r) for r in read(P/"distance_review.tsv")} if study == "pacific" else set()
    controls = defaultdict(list)
    for tag, keys in control_groups(name, people).items():
        for k in keys:
            controls[k].append(tag)
    rows = read(SCRATCH/f"{name}_checks.tsv")
    records = {key(r): r for r in rows}
    with np.load(SCRATCH/f"{name}.npz", allow_pickle=False) as saved:
        eligible = np.zeros((len(ids), len(ids)), bool)
        i, j = saved["i"], saved["j"]
        eligible[i, j] = True
        for r in rows:
            p = int(r["index"])
            assert (r["id1"], r["id2"]) == (ids[i[p]], ids[j[p]])
        assert int(saved["trigger"].sum()) == sum(int(r["new_pass"]) for r in rows)
        assert int(saved["original"].sum()) == sum(int(r["base_pass"]) for r in rows)
    details, counts, inspected = [], defaultdict(Counter), defaultdict(list)
    for i, j in combinations(range(len(ids)), 2):
        a, b = ids[i], ids[j]
        k = pair(a, b)
        cross = k not in removed and cross_site(places[a], places[b])
        groups = ["all", "cross" if cross else "local", *controls.get(k, ())]
        if study == "pacific" and people[a]["period"] != people[b]["period"]:
            groups.append("across" if cross else "across_local")
        r = records.get(k)
        ok = eligible[i, j]
        old, new = outcome(r, "original"), outcome(r, "regional")
        if ok and old not in FLAGS:
            if "known" in groups:
                groups.append("missed_known")
            if "prior_segment" in groups:
                groups.append("missed_prior_segment")
        if r is not None:
            assert ok
            details.append(dict(groups=",".join(groups), **{k: v for k, v in r.items() if k != "index"}))
        for group in groups:
            c = counts[group]
            c["possible"] += 1
            if not ok:
                continue
            c["scored"] += 1
            if r is not None:
                inspected[group].append(r)
                c["old_triggers"] += int(r["base_pass"])
                c["new_triggers"] += int(r["new_pass"])
                c["old_flags"] += old in FLAGS
                c["new_flags"] += new in FLAGS
                c["old_segments"] += old == "segment"
                c["new_segments"] += new == "segment"
                c["lost"] += old in FLAGS and new not in FLAGS
                c["gained"] += new in FLAGS and old not in FLAGS
                c["new_identity"] += new == "check_identity"
                c["new_asymmetric"] += new == "asymmetric"
    assert len(details) == len(rows)
    write(regional_dir(name)/"checks.tsv", details)
    baseline, = read(previous(name)/"summary.tsv")
    for keyname in ("scored", "triggers", "segment"):
        field = {"scored": "scored", "triggers": "old_triggers", "segment": "old_segments"}[keyname]
        assert counts["all"][field] == int(baseline[keyname])
    fields = ("possible", "scored", "old_triggers", "new_triggers", "old_flags", "new_flags",
              "lost", "gained", "old_segments", "new_segments", "new_identity", "new_asymmetric")
    summary = [dict(study=name, group=tag, **{k: c[k] for k in fields}) for tag, c in counts.items()]
    diagnostics = []
    for tag, c in counts.items():
        diagnostics.extend(evidence_stats(name, tag, inspected[tag], c["scored"]))
    return summary, diagnostics


def main(studies):
    calls, evidence, prediction = [], [], []
    for name in studies:
        rows, support = compare(name)
        calls.extend(rows)
        evidence.extend(support)
        prediction.extend(predict(name))
        print(name, next(r for r in rows if r["group"] == "known"), flush=True)
    if tuple(studies) == STUDIES:
        write(REGIONS/"calls.tsv", calls)
        write(REGIONS/"support.tsv", evidence)
        write(REGIONS/"prediction.tsv", prediction)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--studies", nargs="+", choices=STUDIES, default=STUDIES)
    main(cli.parse_args().studies)
