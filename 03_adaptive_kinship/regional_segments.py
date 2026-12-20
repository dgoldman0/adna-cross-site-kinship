"""Pair the frozen segment engine with regional expectations on the same markers."""
import argparse
from collections import defaultdict
from functools import partial
import inspect
import multiprocessing as mp
from pathlib import Path
import tempfile

import numpy as np

from adaptive import (PILOT_FILE, chromosome_multiplier, pinned_model, profile,
                      segment_disposition, screen_mask)
from benchmark import P, V, key, pair, references, roster_path
from panels import digest, read, write
from regional import STUDIES, SCRATCH, frozen_fit, load_study, previous
from study_paths import regional_dir

MODES = ("original", "regional", "plain", "plain_regional")
FLAGS = ("segment", "genome")
VK = pair("VK20.SG", "wes056.SG")


def engine(pilot, tmp, *, thinning=False):
    """Expose the expectation lookup and optionally the thinning call in the pinned engine."""
    api = pinned_model(pilot, tmp)
    source = inspect.getsource(api["run_pair_hmm"])
    target = "np.ascontiguousarray(hs_arr[s:e][kidx], dtype=np.float32)"
    if source.count(target) != 1:
        raise ValueError("Unexpected marker lookup in pinned segment engine")
    # Both the emissions and the tract log likelihood consume this same vector.
    source = source.replace(target, "hs_arr(mode, c, s, e, kidx)")
    if thinning:
        target = "lib.greedy_thin_cm("
        if source.count(target) != 1:
            raise ValueError("Unexpected thinning call in pinned segment engine")
        source = source.replace(target, "lib.thin(mode, c, ")
    namespace = dict(api)
    exec(compile(source, "<verified pilot with marker callback>", "exec"), namespace)
    return api["compile_hmm"](), namespace["run_pair_hmm"]


def intersection(a, b):
    """Intersection length of two internally disjoint lists on one chromosome."""
    return sum(max(0, min(y, v)-max(x, u)) for x, y in a for u, v in b)


def overlap(tracts):
    intervals = defaultdict(list)
    for t in tracts:
        intervals[t["chrom"], t["mode"]].append((t["start_cm"], t["end_cm"]))
    return round(sum(intersection(intervals[c, "all"], intervals[c, "tv"]) for c in range(1, 23)), 2)


def physical(panel, selected, tracts, label):
    """Convert endpoints through the actual retained GRCh37 SNP indices."""
    rows = []
    for t in tracts:
        indices = selected[t["mode"], t["chrom"]]
        pos = []
        for field in ("start_cm", "end_cm"):
            gap = np.abs(panel.cm[indices]-t[field])
            if gap.min() > .005001 or (gap <= .005001).sum() != 1:
                raise ValueError("Ambiguous thinned marker coordinate")
            pos.append(int(panel.bp[indices[gap.argmin()]]))
        if pos[1] < pos[0]:
            raise ValueError("Unordered physical positions")
        rows.append(dict(variant=label, mode=t["mode"], chrom=t["chrom"],
                         start_bp=pos[0], end_bp=pos[1], length_cm=t["len_cm"]))
    return rows


def compare_viking(tracts):
    result = []
    reference = [r for r in read(V/"c1_ibd_tracts.tsv") if r["engine"] == "ancIBD_v0.8"
                 and float(r["len_cm"]) >= 8 and int(r["chrom"]) <= 22]
    if len(reference) != 13:
        raise ValueError("Unexpected Viking reference set")
    for r in reference:
        c, start, end = (int(r[k]) for k in ("chrom", "start_bp", "end_bp"))
        for variant in MODES:
            row = dict(variant=variant, chrom=c, start_bp=start, end_bp=end, reference_cm=r["len_cm"])
            for mode in ("all", "tv"):
                spans = [(t["start_bp"], t["end_bp"]) for t in tracts
                         if t["variant"] == variant and t["mode"] == mode and t["chrom"] == c]
                fraction = intersection([(start, end)], spans)/(end-start)
                row[mode+"_fraction"] = round(fraction, 7)
                row[mode+"_half"] = int(fraction >= .5)
            result.append(row)
    return result


# Fork after loading the read-only genotype and factor arrays on the compute host.
_CONTEXT = None


def inspect_one(k, audit=None):
    panel, result, data, lib, hmm, hs, slices = _CONTEXT
    i, j = int(data["i"][k]), int(data["j"][k])
    a, b = panel.rows[i]["genetic_id"], panel.rows[j]["genetic_id"]
    if result.reason[i, j] or i >= j:
        raise ValueError("Unscorable pair")
    values = [r for r in profile(panel, result, i, j) if r is not None]
    multiplier = chromosome_multiplier(values)
    row = dict(id1=a, id2=b, overlap=int(result.overlap[0, i, j]), tv=int(result.overlap[1, i, j]),
               multiplier=round(multiplier, 6), base_ratio=round(float(result.ratio[0, i, j]), 7),
               new_ratio=round(float(data["ratio"][0, k]), 7), base_z=round(float(result.score[0, i, j]), 6),
               new_z=round(float(data["z"][0, k]), 6), base_z_tv=round(float(result.score[1, i, j]), 6),
               new_z_tv=round(float(data["z"][1, k]), 6),
               base_pass=int(data["original"][k]), new_pass=int(data["trigger"][k]))
    output = []
    viking = pair(a, b) == VK
    coordinates = {}
    for variant in MODES:
        local = variant.endswith("regional")
        def markers(mode, c, s, e, idx):
            if viking:
                coordinates[mode, c] = idx+s
            h = hs[s:e][idx]
            if local:
                h = h*data["factor"][int(mode == "tv"), k, data["index"][s:e][idx]]
            return np.ascontiguousarray(h, dtype=np.float32)
        scales = result.adjustment[:, i, j] * (1. if variant.startswith("plain") else multiplier)
        h, tracts = hmm(lib, panel.g[i], panel.g[j], slices, panel.cm, panel.freq, markers,
                        panel.tv, float(scales[0]), float(scales[1]), row["tv"])
        ratio_tv = data["ratio"][1, k] if local else result.ratio[1, i, j]
        row[variant] = segment_disposition(h, values, ratio_tv)
        row[variant+"_cm"] = h["ibd_cm_all"]
        row[variant+"_tv_cm"] = h["ibd_cm_tv"]
        row[variant+"_overlap_cm"] = overlap(tracts)
        if audit is not None:
            row[variant+"_audit"] = audit(h, tracts, row[variant])
        if viking:
            output.extend(physical(panel, coordinates, tracts, variant))
    return k, row, output


def control_groups(name, people):
    study = {"pooled": "pacific", "early": "pacific", "late": "pacific"}.get(name, name)
    controls, _ = references(study, people)
    if study == "pacific":
        controls["guam_saipan"] = {pair(a, b) for a, x in people.items() if x["country"] == "Guam"
                                    and x["period"] == "late" for b, y in people.items() if
                                    y["country"] == "USA" and y["period"] == "late"}
        if name == "pooled":
            for r in read(P/"pooled/flag_comparison.tsv"):
                if r["group"] == "across" and r["pooled_tier"] in ("1", "2"):
                    tag = "prior_across_local" if r["local"] == "1" else "prior_across"
                    controls.setdefault(tag, set()).add(key(r))
    return controls


def select_pairs(name, panel, data, result):
    study = name if name in ("viking", "medieval") else "pacific"
    full = {r["genetic_id"]: r for r in read(roster_path(study)) if r["role"] == "PRIMARY"}
    ids = [r["genetic_id"] for r in panel.rows]
    ix = {x: i for i, x in enumerate(ids)}
    labels = defaultdict(list)
    for group, keys in control_groups(name, full).items():
        for x, y in keys:
            if x in ix and y in ix:
                i, j = sorted((ix[x], ix[y]))
                labels[i, j].append(group)
    # Include all triggers of either screen. Additional pairs are inspected only
    # for diagnosis and are kept separate in the results.
    selected = set(np.flatnonzero(data["trigger"] | data["original"]).tolist())
    positions = np.zeros(result.reason.shape, np.int32)
    positions[data["i"], data["j"]] = np.arange(len(data["i"]))
    for i, j in labels:
        if not result.reason[i, j]:
            selected.add(int(positions[i, j]))
    return sorted(selected)


def frozen_context(name, snp):
    """Validate the fitted panel, marker map and pair order against the regional cache."""
    panel, sums = load_study(name, snp)
    result = frozen_fit(name, panel, sums)
    with np.load(SCRATCH/f"{name}.npz", allow_pickle=False) as f:
        data = {k: f[k] for k in f.files}
    if (str(data["fingerprint"]) != panel.fingerprint() or
            str(data["membership"]) != digest(previous(name)/"memberships.tsv")):
        raise ValueError("Wrong regional cache")
    i, j = data["i"], data["j"]
    eligible = np.where(np.triu(result.reason == 0, 1))
    if any(not np.array_equal(u, v) for u, v in zip((i, j), eligible)):
        raise ValueError("Changed scorable pairs")
    if not np.array_equal(data["original"], screen_mask(result)[i, j]):
        raise ValueError("Missing original scores")
    return panel, result, data


def replay(name, snp, pilot, workers, audit=None):
    """Return the checked segment calls, optionally measuring each pair's tracts."""
    global _CONTEXT
    panel, result, data = frozen_context(name, snp)
    selected = select_pairs(name, panel, data, result)
    print(name, "segment comparisons", len(selected), "per variant", flush=True)
    original_calls = {key(r): r for r in read(previous(name)/"screen.tsv")}
    records, coordinates = {}, []
    with tempfile.TemporaryDirectory(dir=SCRATCH) as tmp:
        lib, hmm = engine(pilot, tmp)
        _CONTEXT = panel, result, data, lib, hmm, panel.hs.astype(np.float32), panel.slices
        try:
            with mp.get_context("fork").Pool(workers) as pool:
                for done, (k, row, physical_rows) in enumerate(pool.imap_unordered(
                        partial(inspect_one, audit=audit), selected, chunksize=8), 1):
                    if row["base_pass"]:
                        saved = original_calls[key(row)]
                        if (saved["call"] != row["original"] or
                                float(saved["ibd_cm_all"]) != row["original_cm"] or
                                float(saved["ibd_cm_tv"]) != row["original_tv_cm"]):
                            raise ValueError(f"Failed baseline for {key(row)}")
                    records[k] = row
                    coordinates.extend(physical_rows)
                    if done % 1000 == 0:
                        print(name, done, flush=True)
        finally:
            _CONTEXT = None
    return records, coordinates


def evaluate(name, snp, pilot, workers):
    records, coordinates = replay(name, snp, pilot, workers)
    if name == "viking":
        write(regional_dir(name)/"coordinates.tsv", coordinates)
        write(regional_dir(name)/"intervals.tsv", compare_viking(coordinates))
    # Keep the full coefficient matrices in work. Publish only compact results.
    write(SCRATCH/f"{name}_checks.tsv", [dict(index=k, **records[k]) for k in sorted(records)])
    print(name, "completed", len(records), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=6)
    cli.add_argument("--studies", nargs="+", choices=STUDIES, default=STUDIES)
    args = cli.parse_args()
    for study in args.studies:
        evaluate(study, args.snp, args.pilot, args.workers)
