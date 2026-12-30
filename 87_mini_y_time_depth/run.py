#!/usr/bin/env python3
"""Study 87. Discover compact patterns, then test masked DNA across calendar gaps."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "86_mini_y_lineage_benchmark"))

import adaptive_kinship
import genetic_kinship
import genetic_network
import pattern_atlas
from genetic_network.chronology import calendar, read_dates
from genetic_network.model import Panel
from pattern_atlas.models.baselines import fit_loco_pca, project_pca_ridge
from pattern_atlas.models.recognition import extract_rare_clusters
from pattern_atlas.research.inputs import catalog_pins, load_catalog

from discover import discover, screen, splits
from measure import BANDS, costs, holm, individual, mean, score, units, windows
from run_study86 import REGIONS_12, _classify_region_12, _classify_udg, _site_bucket
from summarize import summarize

CHROMS = range(1, 23)
SHARED = {}


def format_field(x):
    if isinstance(x, (float, np.floating)):
        return f"{x:.11g}" if np.isfinite(x) else "NA"
    return x


def save(path, rows):
    if not rows:
        raise RuntimeError(f"Empty table {path.name}")
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(rows[0])
        for row in rows:
            if row.keys() != rows[0].keys():
                raise ValueError(f"Different fields in {path.name}")
            writer.writerow([format_field(row[field]) for field in rows[0]])


def prepare(cat, release):
    cohort = cat.cohort
    if tuple(map(len, (cohort.reference, cohort.catalog, cohort.fit_only))) != (2069, 8273, 1853):
        raise ValueError("Unexpected roster")
    people = [cohort.members[i] for i in cohort.fit_only]
    if len(set(x.family for x in people)) != len(people):
        raise ValueError("Repeated family")
    panel = Panel.read(release / "merged.jsonl")
    merged = release / "context/merged"
    births, blocked = {}, np.eye(len(people), dtype=bool)
    ids = {m.genetic_id: i for i, m in enumerate(people)}
    def block(a, b):
        if a in ids and b in ids:
            i, j = ids[a], ids[b]
            blocked[i, j] = blocked[j, i] = True
    for row in map(json.loads, (merged / "pedigrees.jsonl").read_text().splitlines()):
        if row["release"] != panel.digest:
            raise ValueError("Bad pedigree release")
        if row["kind"] == "birth":
            if row["person"] in births:
                raise ValueError("Duplicate birth")
            births[row["person"]] = row
        if row["kind"] == "arm":
            block(row["a"], row["b"])
    with (merged / "relationships.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["release"] != panel.digest:
                raise ValueError("Bad relationship release")
            block(row["a"], row["b"])
    segments = defaultdict(list)
    for link in panel.links:
        a, b, span = link.a, link.b, link.span
        block(a, b)
        if a in ids and b in ids and panel.link_maps[link] == "grch37_1240k_std" and span.length >= 12:
            segments[span.chrom].append((ids[a], ids[b], float(span.start_cm), float(span.end_cm)))
    times, audit = calendar(panel.people, births, read_dates(merged / "date_overrides.tsv"), panel.digest)
    dates = [times[m.genetic_id] for m in people]
    early = np.array([x.first if x else np.nan for x in dates])
    late = np.array([x.last if x else np.nan for x in dates])
    roster = []
    for i, m in enumerate(people):
        site = _site_bucket(str(m.registry.get("site") or m.roster.get("site") or ""))
        roster.append(dict(person=i, master_id=m.master_id, assay_id=m.genetic_id, assay=m.assay,
                           treatment=_classify_udg(m), first=early[i], last=late[i],
                           date_source=audit[m.genetic_id][0], site=site,
                           country=m.country(prefer_registry=False) or "Unknown",
                           region=REGIONS_12[_classify_region_12(m.owning_panel, m.country(prefer_registry=False))]))
    return roster, segments, blocked, early, late


def models(cat, blocked, midpoint):
    cohort = cat.cohort
    train = [cohort.members[i] for i in cohort.catalog]
    assay = np.array([m.assay for m in train])
    families = [m.family for m in train]
    test_assay = np.array([cohort.members[i].assay for i in cohort.fit_only])
    ref = cohort.panel_rows[cohort.reference]
    out = {}
    for parity in (0, 1):
        pcmodel = fit_loco_pca(cat.packed, cat.tv, ref,
                               exclude_chroms=[c for c in CHROMS if c % 2 == parity], n_components=10)
        tpc, tcov = project_pca_ridge(cat.packed, cohort.panel_rows[cohort.catalog], pcmodel)
        pca, cov = project_pca_ridge(cat.packed, cohort.panel_rows[cohort.fit_only], pcmodel)
        out[parity] = (splits(families, tpc, assay, tcov), costs(pca, cov, test_assay, midpoint, blocked))
    return out


def positive_controls(sc, chrom, segments):
    """Check for elevated agreement on the known segment against the same pair off-segment."""
    rows = []
    cm = sc.common_cm
    for i, j, lo, hi in segments:
        mid = (hi + lo) / 2
        selected = np.abs(cm - mid) < .5
        off = np.zeros(len(cm), dtype=bool)
        for offset in (-30, -20, 20, 30):
            off |= np.abs(cm - mid - offset) < .5
        off &= (cm < lo) | (cm > hi)
        a, b = sc.common[i], sc.common[j]
        good = (a >= 0) & (b >= 0)
        near, far = selected & good, off & good
        same = a == b
        delta = same[near].mean() - same[far].mean() if near.sum() >= 5 and far.sum() >= 10 else np.nan
        rows.append(dict(chrom=chrom, i=i, j=j, start=lo, end=hi, inside=near.sum(),
                         outside=far.sum(), effect=delta))
    return rows


def worker(chrom):
    s = SHARED
    sc = screen(s["cat"], chrom)
    strata, cost = s["models"][chrom % 2]
    patterns, cnt = discover(chrom, sc, strata, s["atlas"])
    pos = positive_controls(sc, chrom, s["segments"][chrom])
    calls, counts, records, details = [], [], {}, {}
    for p in patterns:
        key = p["key"]
        lo, hi = p["start_cm"], p["end_cm"]
        single = p.pop("single")
        tag = p.pop("tag")
        states = p.pop("states")
        for method, calls_at, start, end in (
            ("pattern", states, lo, hi),
            ("constituent", sc.test[:, tag], lo, hi),
            ("separate", sc.test[:, single], sc.cm[single], sc.cm[single]),
        ):
            pairs = units(calls_at, cost)
            carriers = np.flatnonzero(calls_at == 1)
            calls.append(dict(key=key, method=method, carriers=len(carriers),
                              dated=np.isfinite(s["early"][carriers]).sum(), controls=(calls_at == 0).sum(),
                              ambiguous=(calls_at < 0).sum(), matched=len(pairs),
                              carrier_ids=",".join(map(str, carriers)) or ".",
                              units=",".join(f"{a}:{b}" for a, b in pairs) or "."))
            for band, row, obs in score(sc.common, pairs, windows(sc.common_cm, start, end),
                                         s["early"], s["late"], s["blocked"]):
                stats = individual(key, band, obs) if method == "pattern" else dict(
                    units=np.unique(obs.persons[:, ::2]).size, p=np.nan, min_omit=np.nan, adjusted=np.nan)
                counts.append(dict(key=key, chrom=chrom, method=method, band=band, **row,
                                   **stats, near=mean(obs.near), distant=mean(obs.distant),
                                   effect=mean(obs.effect), placebo=mean(obs.placebo),
                                   mid=mean(obs.mid), far=mean(obs.far), stable=obs.stable.sum()))
                if len(obs.near):
                    records[key, method, band] = obs
                    details[f"{key}_{method}_{band}"] = np.column_stack(
                        [obs.persons, obs.near, obs.distant, obs.placebo, obs.mid, obs.far, obs.stable])
    np.savez_compressed(s["work"] / f"chr{chrom:02d}.npz", **details)
    print(f"chromosome {chrom}: {len(patterns)} mini-Y candidates, {len(records)} nonempty rows", flush=True)
    return cnt, patterns, pos, calls, counts, records


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    start = time.monotonic()
    ap = argparse.ArgumentParser()
    for name in ("store", "panel", "release", "out", "work"):
        ap.add_argument("--" + name, type=Path, required=True)
    ap.add_argument("--workers", type=int, choices=range(2, 17), default=12)
    args = ap.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    args.work.mkdir(parents=True, exist_ok=False)
    versions = {m.__name__: m.__version__ for m in
                (adaptive_kinship, genetic_kinship, genetic_network, pattern_atlas, np, scipy)}
    print("Imported", versions, flush=True)
    if list(versions.values())[:4] != ["0.5.0", "0.2.6", "0.9.0", "0.1.0"]:
        raise RuntimeError("Toolkit version mismatch")
    cat = load_catalog(args.store, args.panel, args.release)
    roster, segments, blocked, early, late = prepare(cat, args.release)
    print("Dated representatives", np.isfinite(early).sum(), flush=True)
    save(out / "roster.tsv", roster)
    save(out / "excluded_pairs.tsv", [dict(i=i, j=j) for i,j in zip(*np.where(np.triu(blocked, 1)))])
    pins = {**catalog_pins(), "pedigrees": sha(args.release/"context/merged/pedigrees.jsonl"),
            "relationships": sha(args.release/"context/merged/relationships.tsv"),
            "calendar": sha(args.release/"context/merged/date_overrides.tsv"),
            "network": sha(args.release/"merged.jsonl")}
    for path in [HERE / "DESIGN.md", HERE / "discover.py", HERE / "measure.py", HERE / "run.py",
                 HERE / "summarize.py", HERE.parent / "86_mini_y_lineage_benchmark/run_study86.py",
                 HERE.parent / "73_regional_lineage_markers/classify_lineage_markers.py"]:
        pins[str(path.relative_to(HERE.parent))] = sha(path)
    save(out / "inputs.tsv", [dict(input=k, sha256=v) for k,v in pins.items()])
    save(out / "versions.tsv", [dict(package=k, version=v) for k,v in versions.items()])
    atlas = {tuple(cl.cols): cl.cluster_id for cl in extract_rare_clusters(cat.store)}
    SHARED.update(cat=cat, atlas=atlas, blocked=blocked, early=early, late=late, segments=segments,
                  models=models(cat, blocked, (early+late)/2), work=args.work)
    print("Reference projections complete", round(time.monotonic()-start, 2), flush=True)
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("fork")) as pool:
        results = list(pool.map(worker, CHROMS))
    census, patterns, positive, matches, markers = [
        [row for r in results for row in (r[i] if i else [r[i]])] for i in range(5)]
    records = {k: v for r in results for k,v in r[5].items()}
    holm(markers)
    summaries = summarize(roster, positive, markers, matches, records)
    for name, table in dict(census=census, patterns=patterns, positive=positive,
                            matches=matches, markers=markers, **summaries).items():
        save(out / (name + ".tsv"), table)
    print("Completed in seconds", round(time.monotonic()-start, 2), flush=True)


if __name__ == "__main__":
    main()
