"""Regenerate all 7,140 archive comparisons on the common two-island reference."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

from study import OLD, ROOT, MODES, annotations, identity, key, members, read, require, write

sys.path.insert(0, str(ROOT.parent/"adaptive"))
from marianas_context import IDS, PAIR, archive_data, local, panel_targets
from marianas_scan import frequencies, overlap, population
from pedigree_model import engine, grid, infer, observation, segments


def measure(snp, workers, dest):
    people = members()
    labels = annotations(people)
    p = panel_targets(snp, IDS, local, 118)
    g = grid(p)
    ts = SimpleNamespace(tv=~p.tv, chrom=p.chrom, cm=p.cm)
    archive = archive_data(p, local, PAIR, 120)
    recorded, data, family, known, reps, *_ = population(archive)
    require(set(labels) == set(known) and [{k: str(v) for k, v in r.items()} for r in recorded]
            == read(OLD/"members.tsv"), "Reference family assignments changed")
    freq = frequencies(data, reps.values())
    lookup = {i: data[k] for i, k in reps.items()}
    prior = {key(r): r for r in read(OLD/"local.tsv")}
    targets = [dict(chrom=int(r["chrom"]), start_cm=float(r["start_cm"]), end_cm=float(r["end_cm"]))
               for r in read(OLD/"intervals.tsv") if r["region"] in ("chr15", "chr22")]
    require(len(prior) == 3485 and len(targets) == 2, "Missing replay targets")
    # The frequencies used in thinning and scoring exclude both tested groups.
    def one(q):
        a, b = q
        excluded = {family[a], family[b]}
        x, y = freq[0].copy(), freq[1].copy()
        for i in excluded:
            x -= lookup[i] == 1
            y -= lookup[i] == 0
        summary, intervals = [], []
        for mode in MODES:
            obs = observation(lib, ts if mode == "ts" else p, g, (x, y),
                              data[a], data[b], tv=mode != "all")
            if mode != "all":
                require(np.all(p.tv[obs.idx] == (mode == "tv")), "Marker partition mismatch")
            path, lengths = infer(lib, g, obs.score)
            spans = list(segments(g, path))
            row = dict(refs=len(reps)-len(excluded), markers=len(obs.idx), segments=len(spans),
                       **lengths)
            if mode == "all":
                if q in prior:
                    checks = dict(**row, **overlap(spans, targets))
                    require(all(float(prior[q][k]) == v for k, v in checks.items()),
                            f"Earlier measurement changed for {a}, {b}")
                ch = p.chrom[obs.idx]
                mismatch = data[a][obs.idx] != data[b][obs.idx]
                counts = list(zip(np.bincount(ch[mismatch], minlength=23)[1:].tolist(),
                                  np.bincount(ch, minlength=23)[1:].tolist(), strict=True))
            summary.append(dict(id1=a, id2=b, mode=mode, **row))
            for i, (c, lo, hi, u, v) in enumerate(spans, 1):
                left, right = np.searchsorted(g.bins, [u, v])
                intervals.append(dict(id1=a, id2=b, mode=mode, segment=i, chrom=c,
                                      start_cm=lo, end_cm=hi, first_bp=p.bp[left],
                                      last_bp=p.bp[right-1], markers=obs.counts[u:v].sum()))
        return q, summary, intervals, counts

    pairs, spans, counts = [], [], {}
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(workers) as pool:
        lib = engine(tmp)
        for q, rows, intervals, sites in pool.map(one, combinations(sorted(people), 2)):
            pairs.extend(rows)
            spans.extend(intervals)
            counts[q] = sites
    require(len(counts) == 7140 and prior.keys() <= counts.keys(), "Missing comparisons")
    checks = list(identity(people, counts))
    print("Pairs", len(counts), "replayed", len(prior), "segments", len(spans),
          "identity holds", sum(r["status"] != "usable" for r in checks), flush=True)
    write(dest/"pairs.tsv", pairs)
    write(dest/"segments.tsv", spans)
    write(dest/"identity.tsv", checks)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=6)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    measure(args.snp, args.workers, args.out)
