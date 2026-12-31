"""Descriptive checks added after the main run. No change to the primary decision."""
from collections import defaultdict
from math import fsum, log
from pathlib import Path
import argparse
import numpy as np

from fragments import ROOT, balance, bootstrap, complete, read, site_table, write


def union_width(intervals, width):
    """Measure start positions covering at least one whole interval on a unit circle."""
    pieces = []
    for left, right in intervals:
        if right-left >= width:
            continue
        a, b = right-width, left
        if a < 0:
            pieces.append((1+a, 1.))
        pieces.append((max(0., a), b))
    total = end = 0.
    for a, b in sorted(pieces):
        total += max(0., b-max(a, end))
        end = max(b, end)
    return total


def tails(probabilities):
    """Probabilities of at least one, two and three distinct hit chromosomes."""
    a = b = c = 0.
    for p in probabilities:
        c += (b-c)*p
        b += (a-b)*p
        a += (1.-a)*p
    return a, b, c


def opportunity():
    cm = {r["chrom"]: (float(r["start_cm"]), float(r["end_cm"])) for r in read(ROOT/"outputs/chromosomes.tsv")}
    people = read(ROOT/"outputs/donors.tsv")
    blocks = defaultdict(list)
    for r in read(ROOT/"outputs/events.tsv"):
        start, end = cm[r["chrom"]]
        a, b = ((float(r[k])-start)/(end-start) for k in ("lo", "hi"))
        weak = r["score"] != "NA" and log(1.1) <= abs(float(r["score"])) < log(3.)
        for panel in (["regional", "all_clusters"] if r["regional"] == "1" else ["all_clusters"]):
            blocks[panel, r["row"], r["chrom"], "any"].append((a, b))
            if weak:
                blocks[panel, r["row"], r["chrom"], "weak"].append((a, b))
    for r in read(ROOT/"outputs/coverage.tsv"):
        if r["pair"] != "all" or r["panel"] not in ("regional", "all_clusters"):
            continue
        for kind in ("any", "weak"):
            def hits(person):
                return tails(union_width(blocks[r["panel"], person["row"], c, kind],
                                         2*float(r["fraction"])) for c in cm)
            rates = list(zip(*(hits(u) for u in people)))
            field = "" if kind == "any" else "weak_"
            counts = [int(r[field+k]) for k in ("one", "two", "three_plus")]
            for i, values in enumerate(rates):
                rate = fsum(values)/len(people)
                yield dict(fraction=r["fraction"], panel=r["panel"], kind=kind, minimum=i+1,
                           possible_donors=sum(v > 0 for v in values), rate=rate,
                           expected=rate*int(r["trials"]), observed=sum(counts[i:]))


def uncertainty():
    """Site bootstrap for the comparison of three or more weak chromosome scores."""
    donors = {r["row"]: r for r in read(ROOT/"outputs/donors.tsv")}
    rows = read(ROOT/"outputs/placements.tsv")
    rng = np.random.default_rng([9001, 400])
    for f in ("0.02", "0.05", "0.1"):
        for panel in ("all_clusters", "common"):
            scores = []
            for r in rows:
                n = int(r["weak_three_plus"])
                if r["fraction"] != f or r["panel"] != panel or not n:
                    continue
                scores.append(dict(pair=r["pair"], site=donors[r["row"]]["site"], side=int(r["side"]),
                                   pooled=float(r["pooled3"])/n, best=float(r["best3"])/n))
            sites = site_table(scores, ["pooled", "best"])
            valid = complete(sites)
            p, s = balance(sites, valid)
            v = bootstrap(sites, valid, rng)
            lo, hi = np.quantile(v[:, 0]-v[:, 1], [.025, .975])
            gains = [np.subtract(*balance(sites, [q for q in valid if q != drop])) for drop in valid]
            yield dict(fraction=f, panel=panel, donors=sum(r["pair"] in valid for r in scores),
                       pairs=len(valid), pooled=p, best=s, gain=p-s, low=lo, high=hi,
                       least_omission=min(gains), greatest_omission=max(gains))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    dest = parser.parse_args().out
    dest.mkdir(exist_ok=True)
    write(dest/"opportunity.tsv", opportunity())
    write(dest/"uncertainty.tsv", uncertainty())
