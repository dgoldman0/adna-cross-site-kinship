"""Build the two-person read map and a parallel local archive comparison."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import tempfile

import numpy as np

from toolkit import OUT, TOOLKIT, result_path
from epi_alignments import compile_counter, source, stream
from epi_reads import qc
from panels import PACIFIC, digest, primary_rows, read
from pedigree_model import grid, infer, observation, segments
from saipan import CACHE, FILES, IDS, PROJECT, context, groups, profile
from saipan_regions import PAIR

BASE = OUT/"saipan"
ROSTER = PACIFIC/"outputs/pooled/roster.tsv"
CONTROLS = PACIFIC/"outputs/pooled/controls.tsv"
FAMILIES = result_path("background/families.tsv")


def identity(path):
    return dict(input_id=path.name, size_bytes=path.stat().st_size, sha256=digest(path))


def inputs(snp, workers):
    p, original, regions, _, _ = context(snp)
    mid = int(np.median(p.bp[regions["core"]]))
    with tempfile.TemporaryDirectory(dir=CACHE) as tmp, ThreadPoolExecutor(workers) as pool:
        files = list(pool.map(lambda item: source(item, CACHE, PROJECT), FILES))
        counter = compile_counter(tmp)
        jobs = [pool.submit(stream, person, CACHE/row["input_id"], counter, p,
                            read_groups=groups, extra_windows=((2, mid-125000),))
                for person, row in zip(IDS, files[::2], strict=True)]
        people = [j.result() for j in jobs]
    samples = [profile(s.counts, p.minor_first) for s in people]
    original["inputs"] = files
    original["recounts"] = [dict(person=s.person, **r) for s in people for r in s.checks]
    original["quality"] = qc(p, people, samples)
    for r, s, v in zip(original["quality"], people, samples, strict=True):
        r.update(library="S"+s.person[1:]+".Y1.E2.L1", groups=len(s.groups),
                 first=int(v.a.sum()), second=int(v.b.sum()), other=int(v.other.sum()))
    for name, rows in original.items():
        if [{k: str(v) for k, v in r.items()} for r in rows] != read(BASE/(name+".tsv")):
            raise ValueError(f"Original Saipan input check failed for {name}")
    sources = [identity(path) for path in (ROSTER, TOOLKIT/"work/pacific.npz", snp, FAMILIES, CONTROLS,
               *(BASE/(name+".tsv") for name in original))]
    return p, samples, regions, sources


def archive_data(p, member, pair, size):
    roster = read(ROSTER)
    with np.load(TOOLKIT/"work/pacific.npz", allow_pickle=False) as f:
        rows, indices = primary_rows(roster, f["genetic_id"].astype(str))
        packed = f["packed_mat"]
    local = {r["genetic_id"]: i for r, i in zip(rows, indices, strict=True) if member(r)}
    meta = {k: roster[i] for k, i in local.items()}
    if len(meta) != size or not set(pair) <= set(meta) or any(r["damage"] != "0" for r in meta.values()):
        raise ValueError("Local panel changed")
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    data = {}
    for k, i in local.items():
        x = lut[packed[i]].ravel()[p.archive_index]
        if (x == 1).any():
            raise ValueError("Expected one allele per position")
        if k in pair and not np.array_equal(x, (p.left, p.right)[pair.index(k)]):
            raise ValueError("Order of public panel changed")
        data[k] = np.where(x == 3, 2, x//2).astype(np.uint8)
    # Union over the full panel so even a path through a different site is excluded.
    family = {r["genetic_id"]: int(r["family"]) for r in read(FAMILIES) if r["study"] == "pooled"}
    labels = {}
    for row in read(CONTROLS):
        if row["control"] == "self":
            continue
        a, b = sorted((row["id1"], row["id2"]))
        lo, hi = sorted((family[a], family[b]))
        if lo != hi:
            family = {k: lo if v == hi else v for k, v in family.items()}
        if a not in meta or b not in meta:
            continue
        if row["usable"] != "1" or row["control"] != "AADR":
            raise ValueError("Changed local controls")
        ids = {meta[a]["master_id"], meta[b]["master_id"]}
        tag, = [x.split(":")[0] for x in meta[a]["aadr_family_rel"].split(",")
                if set(x.split(":")[1:]) == ids]
        labels[a, b] = tag
    return meta, data, family, labels


def local_data(p):
    meta, data, family, raw = archive_data(p, lambda r: "Saipan" in r["locality"], PAIR, 45)
    groups = {"1.0d mother-son": "parent", "1.0d brothers": "siblings",
              "1.0d siblings": "siblings", "2.5d": "degree2or3"}
    labels = {k: groups[tag] for k, tag in raw.items()}
    if Counter(labels.values()) != dict(parent=3, siblings=3, degree2or3=13):
        raise ValueError("Changed family annotations")
    if any(set(k) & set(PAIR) for k in labels):
        raise ValueError("Focal person among relatives")
    others = sorted(set(meta)-set(PAIR))
    selected = {}
    for k in sorted(others, key=lambda k: (-int(meta[k]["snps_1240k"]), k)):
        if family[k] not in {family[v] for v in PAIR}:
            selected.setdefault(family[k], k)
    refs = list(selected.values())
    records = [dict(person=k, family=family[k], reference=int(k in refs),
                    focal=int(k in PAIR), markers=meta[k]["snps_1240k"]) for k in sorted(meta)]
    return data, family, others, labels, refs, records


def frequencies(data, names):
    alleles = np.array([data[k] for k in names])
    return tuple((alleles == i).sum(axis=0, dtype=np.int16) for i in (1, 0))


def comparisons(lib, p, g, data, family, others, labels, refs, freq, workers):
    lookup = {family[k]: data[k] for k in refs}

    def evaluate(pair):
        a, b = pair
        excluded = {family[a], family[b]} & lookup.keys()
        x, y = freq[0].copy(), freq[1].copy()
        for component in excluded:
            v = lookup[component]
            x -= (v == 1)
            y -= (v == 0)
        kind = labels.get(pair, "linked" if family[a] == family[b] else "background")
        obs = observation(lib, p, g, (x, y), data[a], data[b])
        path, length = infer(lib, g, obs.score)
        result = dict(id1=a, id2=b, group=kind, refs=len(refs)-len(excluded),
                      markers=len(obs.idx), segments=len(list(segments(g, path))), **length)
        return result, obs.score, path, obs if pair in labels else None

    with ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(evaluate, combinations(others, 2)))
    background = [r for r in rows if r[0]["group"] == "background"]
    controls = [(r[0], r[3]) for r in rows if r[3] is not None]
    return ([r[0] for r in rows], np.stack([r[1] for r in background]),
            np.stack([r[2] for r in background]), controls)


def reconstruct(lib, p, g, samples, data, refs, alternate, regions, *,
                pair=PAIR, original=None, extra_refs=None):
    x, y = samples
    main = observation(lib, p, g, refs, x, y)
    tv = observation(lib, p, g, refs, x, y, tv=True)
    single = observation(lib, p, g, refs, *(data[v] for v in pair))
    runs = dict(reads=(main, 10), tv=(tv, 10), single=(single, 10), cost8=(main, 8),
                cost12=(main, 12), sparse=(observation(lib, p, g, refs, x, y, gap=.04), 10),
                all_refs=(observation(lib, p, g, alternate, x, y), 10))
    both = (x.g >= 0) & (y.g >= 0)
    opposite = both & (np.abs(x.g-y.g) == 2)
    high = x.high & y.high
    strict = opposite & x.unanimous & y.unanimous
    paths, summary, stretches = {}, [], []
    for name, freqs in (extra_refs or {}).items():
        runs[name] = observation(lib, p, g, freqs, x, y), 10
    if original is None:
        original = read(BASE/"intervals.tsv")
    for arm, (obs, cost) in runs.items():
        path, result = infer(lib, g, obs.score, cost)
        paths[arm] = path
        spans = list(segments(g, path))
        summary.append(dict(arm=arm, cost=cost, markers=len(obs.idx), nonempty=int((obs.counts > 0).sum()),
                            segments=len(spans), shared_primary=float((paths["reads"] & path).sum()/2),
                            **result))
    for arm, path in paths.items():
        obs, cost = runs[arm]
        for chrom, lo, hi, u, v in segments(g, path):
            i, j = np.searchsorted(g.bins, [u, v])
            sites = slice(i, j)
            def overlap(core):
                return round(sum(max(0, min(hi, float(r["end_cm"]))-max(lo, float(r["start_cm"])))
                                 for r in original if int(r["chrom"]) == chrom and
                                 (r["region"] == "core") == core), 2)
            stretches.append(dict(arm=arm, chrom=chrom, start=lo, end=hi, cm=hi-lo,
                                  first_bp=p.bp[i], last_bp=p.bp[j-1], markers=obs.counts[u:v].sum(),
                                  score=round(float(obs.score[u:v].sum(dtype=float))-.025*(v-u)-cost, 5),
                                  original_cm=overlap(False), recurrent_cm=overlap(True),
                                  called=both[sites].sum(), opposite=opposite[sites].sum(),
                                  high=high[sites].sum(), strict=strict[sites].sum(),
                                  tv_opposite=(opposite[sites] & p.tv[sites]).sum(),
                                  **{"with_"+s: float(w[u:v].sum()/2) for s, w in paths.items()}))
    if pair != PAIR:
        return summary, stretches, (main, tv, single)
    for metric, arr in (("called", both), ("opposite", opposite), ("strict", strict)):
        prior, = [r for r in read(BASE/"coverage.tsv") if r["region"] == "six" and r["markers"] == "all"]
        if arr[regions["six"]].sum() != int(prior[metric]):
            raise ValueError(f"Earlier read calls changed for {metric}")
    return summary, stretches, (main, tv, single)


def collect(snp, lib, workers):
    p, samples, regions, sources = inputs(snp, workers)
    g = grid(p)
    data, family, others, labels, refs, members = local_data(p)
    freq = frequencies(data, refs)
    pooled = frequencies(data, [k for k in others if family[k] not in {family[v] for v in PAIR}])
    maps = [dict(chrom=i+1, start=first/2, end=(first+g.edges[i+1]-g.edges[i])/2,
                 bins=int(g.edges[i+1]-g.edges[i])) for i, first in enumerate(g.first)]
    summaries, stretches, observations = reconstruct(lib, p, g, samples, data, freq, pooled, regions)
    print("Recovered 22 chromosome maps and", len(refs), "local reference families", flush=True)
    pairs, background, proxy, controls = comparisons(lib, p, g, data, family, others, labels, refs, freq, workers)
    print(len(pairs), "local comparisons of which", len(proxy), "are across families", flush=True)
    tables = dict(sources=sources, members=members, maps=maps, scans=summaries, segments=stretches, local=pairs)
    return tables, g, observations, background, proxy, controls, samples
