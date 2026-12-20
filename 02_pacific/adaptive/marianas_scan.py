"""Recover inter-island comparisons with family-disjoint background membership."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np

from marianas_context import CHROMS, PAIR, RELATIVE
from pedigree_checks import EXPECTED
from pedigree_model import FIELDS, grid, infer, observation, segments
from pedigree_scan import frequencies, reconstruct

CONTROL_MODELS = {**EXPECTED, "degree1": ["direct_1", "full_1"],
                  "degree2": ["direct_2", "full_2", "half_2"]}
TRIAD = (PAIR, (PAIR[0], RELATIVE), (RELATIVE, PAIR[1]))


def relationship(tag):
    if tag in ("1.0d brothers", "1.0d sisters", "1.0d siblings"):
        return "siblings"
    if tag.startswith("1.0d ") and ("mother" in tag or "father" in tag):
        return "parent"
    return {"1.0d": "degree1", "2.0d": "degree2", "2.5d": "degree2or3"}[tag]


def population(archive):
    meta, data, family, recorded = archive
    island = {k: "Guam" if v["country"] == "Guam" else "Saipan" for k, v in meta.items()}
    guam, saipan = (sorted(k for k in meta if island[k] == name) for name in ("Guam", "Saipan"))
    labels = {q: relationship(tag) for q, tag in recorded.items()}
    if (len(guam) != 75 or len(saipan) != 45 or PAIR[0] not in guam or PAIR[1] not in saipan
            or set(map(family.get, guam)) & set(map(family.get, saipan))
            or any(island[a] != island[b] for a, b in labels)
            or labels[TRIAD[2]] != "degree2or3" or Counter(labels.values()) !=
            dict(parent=8, siblings=6, degree1=4, degree2=20, degree2or3=72)):
        raise ValueError("Local membership or relationships changed")
    reps = {}
    for k in sorted(meta, key=lambda k: (-int(meta[k]["snps_1240k"]), k)):
        reps.setdefault(family[k], k)
    excluded = {family[k] for k in PAIR}
    refs = [k for group, k in reps.items() if group not in excluded]
    others = [k for k in sorted(meta) if family[k] not in excluded]
    records = [dict(person=k, island=island[k], family=family[k], representative=int(k in reps.values()),
                    reference=int(k in refs), outside=int(k in others), markers=meta[k]["snps_1240k"])
               for k in sorted(meta)]
    if len(refs) != 54 or len(others) != 114:
        raise ValueError("Changed focal reference membership")
    return records, data, family, labels, reps, refs, others, guam, saipan


def overlap(spans, regions):
    parts = []
    for row in regions:
        a, b = row["start_cm"], row["end_cm"]
        parts.append(round(sum(max(0, min(end, b)-max(start, a))
                               for c, start, end, _, _ in spans if c == row["chrom"]), 2))
    x, y = parts
    return dict(chr15=x, chr22=y, both=round(x+y, 2))


def ranks(rows):
    base = [r for r in rows if r["group"] == "background"]
    target, = [r for r in rows if (r["id1"], r["id2"]) == PAIR]
    records = []
    for key in (*FIELDS, "chr15", "chr22", "both"):
        x = target[key]
        above = sum(r[key] > x for r in base)
        equal = sum(r[key] == x for r in base)
        records.append(dict(measure=key, observed=x, background=len(base), greater=above, equal=equal,
                            positive=sum(r[key] > 0 for r in base), first=above+1, last=above+equal+1))
    return records


def triad(g, paths, regions):
    def report(label, path):
        spans = list(segments(g, path))
        return dict(comparison=label, total8=float(path.sum()/2), **overlap(spans, regions),
                    intervals=",".join(f"{c}:{lo}:{hi}" for c, lo, hi, _, _ in spans) or "none")
    rows = [report("/".join(q), paths[q]) for q in TRIAD]
    rows.append(report("three_way", np.bitwise_and.reduce([paths[q] for q in TRIAD])))
    return rows


def comparisons(lib, p, g, regions, data, family, labels, reps, others, guam, saipan, workers):
    freq = frequencies(data, reps.values())
    lookup = {k: data[v] for k, v in reps.items()}
    eligible = set(others)

    def evaluate(q):
        a, b = q
        exclude = {family[a], family[b]}
        x, y = freq[0].copy(), freq[1].copy()
        for i in exclude:
            v = lookup[i]
            x -= (v == 1)
            y -= (v == 0)
        group = labels.get(q, "background" if a in eligible and b in eligible else "linked")
        obs = observation(lib, p, g, (x, y), data[a], data[b])
        path, length = infer(lib, g, obs.score)
        spans = list(segments(g, path))
        result = dict(id1=a, id2=b, group=group, refs=len(reps)-len(exclude),
                      markers=len(obs.idx), segments=len(spans), **length, **overlap(spans, regions))
        return result, obs.score, path, obs if q in labels else None

    jobs = [*product(guam, saipan), *sorted(labels)]
    records, background, proxy, controls, paths = [], [], [], [], {}
    with ThreadPoolExecutor(workers) as pool:
        for q, (row, score, path, obs) in zip(jobs, pool.map(evaluate, jobs), strict=True):
            records.append(row)
            if row["group"] == "background":
                background.append(score)
                proxy.append(path)
            if obs is not None:
                controls.append((row, obs))
            if q in TRIAD:
                paths[q] = path
    if len(background) != 2960 or len(controls) != 110 or len(records) != 3485:
        raise ValueError("Incomplete archive scan")
    tables = dict(local=records, ranks=ranks(records), triad=triad(g, paths, regions))
    return tables, np.stack(background), np.stack(proxy), controls


def scan(tables, p, samples, inside, archive, lib, workers):
    g = grid(p)
    records, data, family, labels, reps, refs, others, guam, saipan = population(archive)
    tables["members"] = records
    tables["maps"] = [dict(chrom=i+1, start=first/2, end=(first+g.edges[i+1]-g.edges[i])/2,
                           bins=int(g.edges[i+1]-g.edges[i])) for i, first in enumerate(g.first)]
    base = frequencies(data, refs)
    extra = {k: frequencies(data, [i for i in refs if i in island])
             for k, island in (("guam_refs", guam), ("saipan_refs", saipan))}
    regions = [r for r in tables["intervals"] if r["region"] in {f"chr{c}" for c in CHROMS}]
    scans, stretches, observations = reconstruct(
        lib, p, g, samples, data, base, frequencies(data, others), inside,
        pair=PAIR, original=regions, extra_refs=extra)
    tables["scans"], tables["segments"] = scans, stretches
    for row in stretches:
        del row["recurrent_cm"]  # Neither 12 cM window was stable.
    print("Read scan", scans[0], flush=True)
    checks, background, proxy, controls = comparisons(
        lib, p, g, regions, data, family, labels, reps, others, guam, saipan, workers)
    tables.update(checks)
    single, = [r for r in scans if r["arm"] == "single"]
    target, = [r for r in tables["local"] if (r["id1"], r["id2"]) == PAIR]
    if any(single[k] != target[k] for k in ("markers", "segments", *FIELDS)):
        raise ValueError("Changed comparison for the focal single-allele scan")
    print(len(background), "inter-island backgrounds and", len(controls), "recorded controls", flush=True)
    return g, observations, background, proxy, controls
