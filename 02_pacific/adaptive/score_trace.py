"""Compare the two score calibrations and diagnose early exclusions without new calls."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import median
import warnings

import numpy as np

import toolkit
from adaptive import (PILOT_FILE, Z_MIN, TV_MIN, REASONS, cross_fit, apply_quality,
                      inspect_pairs, pair_metrics, screen_mask)
from benchmark import V, P, references, key, pair, geography, cross_site, roster_path
from study_paths import panel_dir
from panels import ROOT, moments, read, write
from periods import WORK, REPORT, PERIODS, original, separate, cache, fixed

FLAGS = ("genome", "segment")


def pilot_records(name):
    """Archived all-marker and transversion scores on the same markers as the new run."""
    if name == "viking":
        return {key(r): r for file in ("bonferroni_cross_site_discoveries", "self_and_known_controls",
                                        "negative_control_null") for r in read(V/f"{file}.tsv")}
    if name in ("pooled", "early", "late"):
        run = "early20" if name == "early" else name
        base = P / "pooled" if name == "pooled" else P
        roster = [r for r in read(base/"roster.tsv") if name == "pooled" or r["period"] == name]
        return {pair(*(roster[int(r[k])]["genetic_id"] for k in ("i", "j"))): r
                for r in read(base/"model.tsv") if r["run"] == run}
    return {}


def pilot_background(stats, rows):
    """Reconstruct the pilot on each identical primary and marker set, including its centering."""
    n = len(rows)
    positions = geography({r["genetic_id"]: r for r in rows})
    loc, lat, lon = map(np.asarray, zip(*positions.values()))
    country = np.array([r["country"] for r in rows])
    hav = np.sin(np.subtract.outer(lat, lat)/2)**2 + np.outer(np.cos(lat), np.cos(lat))*np.sin(
        np.subtract.outer(lon, lon)/2)**2
    km = 2*6371*np.arcsin(np.minimum(1., np.sqrt(np.maximum(0., hav))))
    distant = ((loc[:, None] != loc) & ((km >= 150) | ((country[:, None] != country) &
                (np.isnan(km) | (km >= 50)))))
    data = stats.sum(axis=0, dtype=float)
    reference = np.triu(distant & (data[0, 0] >= 15000) & (data[1, 0] >= 3000), 1)
    if not reference.any():
        raise ValueError("Pilot background unavailable")
    panels = []
    for mode, (ov, mis, exp) in enumerate(data):
        raw = np.divide(mis, exp, out=np.full((n, n), np.nan), where=exp > 0)
        raw[ov < (3000, 600)[mode]] = np.nan
        np.fill_diagonal(raw, np.nan)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "All-NaN slice encountered", RuntimeWarning)
            center = np.nanmedian(raw, axis=1)
        med = np.nanmedian(center)
        center = np.where(np.isnan(center), med, center)
        adjusted = raw/(np.outer(center, center)/med)
        ref = adjusted[reference]
        m = np.median(ref)
        sampling = .65/np.maximum(exp, 1.)
        var = max(0., (1.4826*np.median(abs(ref-m)))**2 - np.median(sampling[reference]))
        scale = np.sqrt(sampling+var)
        z = (m-ref)/scale[reference]
        scale *= max(.5, 1.4826*np.median(abs(z-np.median(z))))
        panels.append((adjusted, m, scale))
    return panels


def old_scores(models, r, i, j, res):
    """Express both standard errors in fractional deficits from their own null values."""
    trace = {}
    for mode, suffix in enumerate(("all", "tv")):
        fields = ("prior_ratio", "prior_z", "prior_deficit", "prior_se", "new_se",
                  "new_deficit_prior_se_z", "prior_deficit_new_se_z")
        v = ["NA"]*len(fields)
        if r and not res.reason[i, j]:
            ratios, center, se = models[mode]
            old = ratios[i, j]
            prior_z = (center-old)/se[i, j]
            if abs(float(r[f"Rdc_{suffix}"])-old) > .0002 or abs(float(r[f"Z_{suffix}"])-prior_z) > .02:
                raise ValueError(f"Pilot reconstruction mismatch for {i} {j} {suffix} {old} {prior_z}")
            prior_deficit = 1-old/center
            prior_se = se[i, j]/center
            deficit = 1-res.ratio[mode, i, j]
            z = res.score[mode, i, j]
            sigma = deficit/z if z else np.nan
            v = [round(float(x), 8) if np.isfinite(x) else "NA" for x in
                 (old, prior_z, prior_deficit, prior_se, sigma, deficit/prior_se, prior_deficit/sigma)]
        trace.update({f"{k}_{suffix}": x for k, x in zip(fields, v)})
    return trace


def evaluate(name, study, panel, stats, pilot):
    print("Tracing", name, flush=True)
    res = cross_fit(stats)
    apply_quality(res, panel.rows)
    folder = panel_dir(study) if name in ("pooled", "viking", "medieval") else REPORT / name
    full = {r["genetic_id"]: r for r in read(roster_path(study)) if r["role"] == "PRIMARY"}
    ids = [r["genetic_id"] for r in panel.rows]
    ix = {gid: i for i, gid in enumerate(ids)}
    places = geography(full)
    groups, _ = references(study, full)
    removed = {key(r) for r in read(P/"distance_review.tsv")} if study == "pacific" else set()
    labels = defaultdict(list)
    for group, group_pairs in groups.items():
        for k in group_pairs:
            if set(k) <= ix.keys():
                labels[k].append(group)
    enrolled = {(r["id1"], r["id2"]): r["call"] for r in read(folder/"screen.tsv")}
    normal = screen_mask(res)
    if {(ids[i], ids[j]) for i, j in zip(*np.where(np.triu(normal, 1)))} != set(enrolled):
        raise ValueError("Cannot reproduce saved triggers")
    both = (res.score[0] >= Z_MIN) & (res.score[1] >= TV_MIN) & (res.reason == 0)
    inspect = set(zip(*np.where(np.triu(both, 1))))
    for a, b in labels:
        i, j = sorted((ix[a], ix[b]))
        if not res.reason[i, j]:
            inspect.add((i, j))
    evidence, profiles, _ = inspect_pairs(panel, res, pilot, WORK, sorted(inspect))
    checks = {key(r): r for r in evidence}
    profiles = {key(r): r for r in profiles}
    if any(checks[pair(i, j)]["call"] != call for (i, j), call in enrolled.items()):
        raise ValueError("Cannot reproduce saved segment checks")
    prior = pilot_records(name)
    models = pilot_background(stats, [full[k] for k in ids]) if prior else []
    counts, review, statuses = defaultdict(Counter), [], {}
    for i, j in combinations(range(len(ids)), 2):
        a, b = ids[i], ids[j]
        k = pair(a, b)
        cross = k not in removed and cross_site(places[a], places[b])
        tags = ["all", "cross" if cross else "local", *labels.get(k, ())]
        if study == "pacific":
            x, y = full[a], full[b]
            if x["period"] == y["period"]:
                if cross and x["period"] == "late" and {x["country"], y["country"]} == {"USA", "Guam"}:
                    tags.append("guam_saipan")
            else:
                tags.append("across" if cross else "across_local")
                if cross and "I24239.AG" not in k:
                    tags.append("across_omit_I24239")
                if not cross and "I24239.AG" not in k:
                    tags.append("across_local_omit_I24239")
        status = REASONS[res.reason[i, j]]
        kept = status == "scored"
        call = enrolled.get((a, b), "none" if kept else "unresolved")
        inspected = checks.get(k, {})
        downstream = inspected.get("call", "NA")
        passed_both = bool(both[i, j])
        lifted = downstream if passed_both else "none"
        if study == "pacific" and full[a]["period"] == full[b]["period"]:
            statuses[k] = (full[a]["period"], status, call, tags)
        for tag in tags:
            c = counts[tag]
            c["possible"] += 1
            c[status] += 1
            if kept:
                c["pass_all"] += int(res.score[0, i, j] >= Z_MIN)
                c["pass_both"] += int(passed_both)
                c["triggers"] += int(normal[i, j])
                c["flags"] += int(call in FLAGS)
                c["segments"] += int(call == "segment")
                c["identity"] += int(call == "check_identity")
                c["asymmetric"] += int(call == "asymmetric")
                c["without_floor_flags"] += int(lifted in FLAGS)
                c["without_floor_segments"] += int(lifted == "segment")
        if k not in labels and not passed_both:
            continue
        info = pair_metrics(panel, res, i, j)
        old = old_scores(models, prior.get(k), i, j, res)
        sampling, residual = "NA", "NA"
        if kept and old["new_se_all"] != "NA":
            expected = np.dot(stats[:, 0, 2, i, j], res.predictions[:, 0, i, j])
            sampling = round(float(np.sqrt(.70/max(expected, 1.))), 8)
            residual = round(float(np.sqrt(max(0., old["new_se_all"]**2 - sampling**2))), 8)
        chromosomes = [float(v) for col, v in profiles.get(k, {}).items()
                       if col.startswith("chr") and v != "NA"]
        review.append(dict(run=name, groups=",".join(tags), **info, screen=call,
                           no_floor=lifted if kept else "unresolved", diagnostic=downstream,
                           **{f: inspected.get(f, "NA") for f in ("ibd_cm_all", "ibd_cm_tv", "llr_all", "llr_tv")},
                           chr_min=min(chromosomes, default="NA"), chr_max=max(chromosomes, default="NA"),
                           sampling_se_all=sampling, residual_se_all=residual, **old))
    columns = ("possible", *REASONS, "pass_all", "pass_both", "triggers", "asymmetric", "identity",
               "flags", "segments", "without_floor_flags", "without_floor_segments")
    report = [dict(run=name, group=tag, **{f: c[f] for f in columns}) for tag, c in counts.items()]
    return report, review, statuses


def paired(statuses):
    rows = []
    for period in PERIODS:
        for left, right in (("pooled", period), ("pooled", period+"_fixed"), (period+"_fixed", period)):
            counts = defaultdict(Counter)
            full = {k: v for k, v in statuses[left].items() if v[0] == period}
            if set(full) != set(statuses[right]):
                raise ValueError("Different eligible rosters")
            for k, (_, x, call_a, tags) in full.items():
                _, y, call_b, other = statuses[right][k]
                if other != tags:
                    raise ValueError("Pair groups changed")
                a, b = x == "scored", y == "scored"
                for tag in tags:
                    c = counts[tag]
                    c["possible"] += 1
                    c["left_scored"] += a
                    c["right_scored"] += b
                    c["left_flags"] += call_a in FLAGS
                    c["right_flags"] += call_b in FLAGS
                    c["left_segments"] += call_a == "segment"
                    c["right_segments"] += call_b == "segment"
                    c["scored_lost"] += a and not b
                    c["scored_gained"] += b and not a
                    if a and b:
                        c["matched"] += 1
                        c["retained"] += call_a in FLAGS and call_b in FLAGS
                        c["lost"] += call_a in FLAGS and call_b not in FLAGS
                        c["gained"] += call_b in FLAGS and call_a not in FLAGS
            columns = ("possible", "left_scored", "right_scored", "scored_lost", "scored_gained",
                       "matched", "left_flags", "right_flags", "retained", "lost", "gained",
                       "left_segments", "right_segments")
            rows.extend(dict(period=period, left=left, right=right, group=tag,
                             **{f: c[f] for f in columns}) for tag, c in counts.items())
    return rows


def summarize(review):
    """Keep geographic counts and conditional segment checks beside the score comparison."""
    people = {r["genetic_id"]: r for r in read(roster_path("pacific"))}
    summary = []
    for name, group in (("pooled", "known"), ("late", "known"), ("viking", "known"),
                        ("viking", "prior_segment")):
        missed = [r for r in review if r["run"] == name and group in r["groups"].split(",")
                  and r["status"] == "scored" and r["screen"] == "none"]
        def region(row):
            if name == "viking":
                return "other"
            a, b = (people[row[f]]["country"] for f in ("id1", "id2"))
            return a if a == b else "other"
        def hybrid(column):
            return sum(r[column+"_all"] >= Z_MIN and r[column+"_tv"] >= TV_MIN for r in missed)
        fields = ("prior_deficit_all", "prior_se_all", "new_se_all", "sampling_se_all",
                  "residual_se_all", "prior_z_all", "z", "ibd_cm_all", "ibd_cm_tv")
        summary.append(dict(run=name, group=group, missed=len(missed),
                            guam=sum(region(r) == "Guam" for r in missed),
                            saipan=sum(region(r) == "USA" for r in missed),
                            **{f"failed_{f}": sum(f in r["score_fail"].split(",") for r in missed)
                               for f in ("deficit", "all", "tv")},
                            only_deficit=sum(r["score_fail"] == "deficit" for r in missed),
                            prior_scores=hybrid("prior_z"), prior_deficit_new_se=hybrid("prior_deficit_new_se_z"),
                            new_deficit_prior_se=hybrid("new_deficit_prior_se_z"),
                            new_scores=sum(r["no_floor"] in FLAGS for r in missed),
                            diagnostic_segments=sum(r["diagnostic"] == "segment" for r in missed),
                            median_new_deficit=round(median(1-r["adjusted"] for r in missed), 8),
                            **{"median_"+f: round(median(r[f] for r in missed), 8) for f in fields}))
    return summary


def main(snp, pilot):
    summary, review, statuses = [], [], {}

    def check(name, study, panel, path):
        rows, detail, matched = evaluate(name, study, panel, moments(panel, path), pilot)
        summary.extend(rows)
        review.extend(detail)
        if study == "pacific":
            statuses[name] = matched
        print(next(r for r in rows if r["group"] == "known"), flush=True)

    pooled = original("pacific", snp)
    check("pooled", "pacific", pooled, ROOT / "work/pacific.moments.npz")
    for period in PERIODS:
        check(period, "pacific", separate(period, snp), cache(period))
        check(period+"_fixed", "pacific", fixed(pooled, period), None)
    del pooled
    for study in ("medieval", "viking"):
        check(study, study, original(study, snp), ROOT / "work" / f"{study}.moments.npz")
    write(REPORT/"matched.tsv", paired(statuses))
    write(REPORT/"stages.tsv", summary)
    write(REPORT/"trace.tsv", review)
    write(REPORT/"losses.tsv", summarize(review))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    args = cli.parse_args()
    main(args.snp, args.pilot)
