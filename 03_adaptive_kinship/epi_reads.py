"""Assess the four preselected Epi stretches using observed capture reads."""
import argparse
from itertools import combinations, product
from pathlib import Path
import tempfile
from types import SimpleNamespace

import numpy as np

from adaptive import PILOT_FILE
from epi_alignments import DEST, IDS, OUT, alignments, targets
from epi_case import Model, TARGET
from panels import read, write


def genotype(a, b):
    """First-allele count. Missing calls have value -1. Inputs are read counts."""
    d = a+b
    log_good, log_error = np.log(.99), np.log(.01)
    ll = np.column_stack((b*log_good+a*log_error, d*np.log(.5), a*log_good+b*log_error))
    best = ll.argmax(axis=1).astype(np.int8)
    ll.sort(axis=1)
    best[(d < 6) | (ll[:, 2]-ll[:, 1] < np.log(20))] = -1
    return best


def calls(counts, minor_first):
    a, b, other = counts.sum(axis=1, dtype=np.int32).T
    ab = counts[:, :, :2]
    depth = a+b
    g = genotype(a, b)
    dosage = np.where(minor_first, g, 2-g)
    supports = np.where(minor_first[:, None], ab[:, :, 0], ab[:, :, 1])
    carrier = (g >= 0) & (dosage > 0) & (np.count_nonzero(supports, axis=1) >= 2)
    adequate = (depth >= 10) & ((ab.sum(axis=2) >= 2).sum(axis=1) >= 2)
    unanimous = adequate & (other == 0) & ((a == 0) | (b == 0))
    return SimpleNamespace(depth=depth, g=g, a=a, b=b, other=other, carrier=carrier,
                           adequate=adequate, unanimous=unanimous)


def intervals():
    records = read(OUT/"epi/tracts.tsv")
    spans = []
    for test, direction in (("plain_regional", "forward"), ("reverse", "reverse")):
        selected = [r for r in records if r["test"] == test]
        for a, b in product(selected, repeat=2):
            if a["mode"] != "all" or b["mode"] != "tv" or a["chrom"] != b["chrom"]:
                continue
            left = max(float(r["start_cm"]) for r in (a, b))
            right = min(float(r["end_cm"]) for r in (a, b))
            if right <= left:
                continue
            start = max(int(r["start_bp"]) for r in (a, b))
            end = min(int(r["end_bp"]) for r in (a, b))
            if not start < end:
                raise ValueError("Unordered span")
            spans.append(dict(direction=direction, region="chr"+a["chrom"], chrom=int(a["chrom"]),
                              start_bp=start, end_bp=end, start_cm=left, end_cm=right))
    if [s["chrom"] for s in spans] != [9, 13, 4, 11]:
        raise ValueError("Changed Epi intersections")
    return spans


def regions(p):
    """Each chromosome has one selected span. Pair it with its own remainder."""
    inside, outside = {}, {}
    for r in intervals():
        c = p.chrom == r["chrom"]
        mask = c & (p.bp >= r["start_bp"]) & (p.bp <= r["end_bp"])
        inside[r["region"]] = np.flatnonzero(mask)
        outside[r["region"]] = np.flatnonzero(c & ~mask)
    for name, pair in (("forward", ("chr9", "chr13")), ("reverse", ("chr4", "chr11"))):
        for mapping in (inside, outside):
            mapping[name] = np.concatenate([mapping[k] for k in pair])
    return inside, outside


def fraction(n, d):
    return round(float(n/d), 7) if d else "NA"


def mismatch(x, y):
    """Expected difference between one read sampled independently from each set."""
    a, b = (s[:, 0] / np.maximum(s[:, :2].sum(axis=1), 1) for s in (x, y))
    return a*(1-b)+b*(1-a)


def strata(p, left_depth, right_depth):
    """Group positions by chromosome, frequency, marker class, prior use and depth."""
    bands = np.searchsorted([0., .005, .01, .02, .03, .04, .05, .10, .15, .20,
                             .25, .30, .35, .40, .45, .50], p.maf)
    group = ((p.chrom*16+bands)*2+p.tv)*2+p.retained
    for depth in (left_depth, right_depth):
        group = group*6+np.searchsorted([1, 2, 5, 9, 14], depth)
    return group


def matched(focal, control, group, values):
    """Weight available control cells to the exact focal cell counts."""
    if not len(focal) or not len(control):
        return dict(matched=0, seen=0, expected=0, focal_rate="NA", matched_rate="NA")
    cells = group[focal]
    comparison = group[control]
    counts = np.bincount(comparison, minlength=int(cells.max())+1)
    totals = np.bincount(comparison, weights=values[control], minlength=len(counts))
    common = counts[cells] > 0
    chosen = cells[common]
    n = len(chosen)
    observed = values[focal[common]].sum()
    expected = (totals[chosen]/counts[chosen]).sum()
    return dict(matched=n, seen=round(float(observed), 6), expected=round(float(expected), 6),
                focal_rate=fraction(observed, n), matched_rate=fraction(expected, n))


def contrast(focal, control, group, values):
    f, b = values[focal].sum(), values[control].sum()
    return dict(sites=len(focal), observed=round(float(f), 6), rate=fraction(f, len(focal)),
                control_sites=len(control), control_events=round(float(b), 6),
                control_rate=fraction(b, len(control)), **matched(focal, control, group, values))


def components(a, b, read_difference):
    """Partition read mismatch and separately count the diploid genotype combinations."""
    def within(sample):
        # Sampling two different reads without replacement corrects for finite depth.
        return 2.*sample.a*sample.b / (sample.depth.astype(float)*np.maximum(1, sample.depth-1)).clip(min=1)
    x, y = within(a), within(b)
    h1, h2 = a.g == 1, b.g == 1
    return dict(between=read_difference, within_left=x, within_right=y,
                residual=read_difference-(x+y)/2, het_left=h1, het_right=h2,
                one_het=h1 ^ h2, both_het=h1 & h2, opposite=np.abs(a.g-b.g) == 2)


def decompose(a, b, base, group, called, p, inside, outside):
    """Use the identical focal positions and control cells for every term."""
    rows = []
    measures = components(a, b, base)
    for name, index in inside.items():
        for mode, test in panels(p, index):
            bg = outside[name]
            if mode == "tv":
                bg = bg[p.tv[bg]]
            for subset, mask in band_masks(p):
                eligible = called if subset == "all" else called & mask
                f = test[eligible[test]]
                c = bg[eligible[bg]]
                row = dict(region=name, markers=mode, subset=subset)
                for label, values in measures.items():
                    result = matched(f, c, group, values)
                    row["matched"] = result["matched"]
                    row[label] = result["seen"]
                    row[label+"_expected"] = result["expected"]
                rows.append(row)
    write(DEST/"components.tsv", rows)


def qc(p, people, profiles):
    rows = quality_records(p, people, profiles)
    for row in rows:
        if row["concordant"] < .95*row["archive_homo_sites"] or row["archive_homo_sites"] < 100000:
            raise ValueError(f"Check allele orientation and individual for {row['person']}")
    return rows


def quality_records(p, people, profiles):
    rows = []
    for s, x, ref in zip(people, profiles, (p.left, p.right), strict=True):
        consistent = np.isin(x.g, [0, 2]) & np.isin(ref, [0, 2])
        same = int((x.g[consistent] == ref[consistent]).sum())
        rows.append(dict(person=s.person, primary=int(s.stats[0]), filtered=int(s.stats[1]),
                         sites=len(p.bp), nonunique=p.excluded, raw_sites=int((s.raw > 0).sum()),
                         raw_bases=int(s.raw.sum()), filtered_bases=int(s.counts.sum()),
                         covered=int((x.depth > 0).sum()), dp6=int((x.depth >= 6).sum()),
                         calls=int((x.g >= 0).sum()), heterozygous=int((x.g == 1).sum()),
                         archive_homo_sites=int(consistent.sum()), concordant=same,
                         concordance=fraction(same, consistent.sum())))
    return rows


def panels(p, index):
    yield "all", index
    yield "tv", index[p.tv[index]]


def selected_markers(p, snp, pilot):
    """Recover the exact thinned markers without changing either model run."""
    selected = np.zeros(len(p.bp), bool)
    code = p.chrom.astype(np.int64)*10**9+p.bp
    saved = {r["test"]: r for r in read(OUT/"epi/tests.tsv")}
    with tempfile.TemporaryDirectory(dir=OUT.parent/"work") as tmp:
        model = Model(snp, pilot, tmp)
        for direction, label in (("forward", "plain_regional"), ("reverse", "reverse")):
            h, _, indices = model.run(TARGET, reverse=direction == "reverse")
            for key in ("llr_all", "llr_tv", "ibd_cm_all", "ibd_cm_tv", "overlap_cm"):
                if h[key] != float(saved[label][key]):
                    raise ValueError("Changed segment test")
            chromosomes = {r["chrom"] for r in intervals() if r["direction"] == direction}
            for (_, c), loc in indices.items():
                if c in chromosomes:
                    coordinates = int(c)*10**9+model.panel.bp[loc].astype(np.int64)
                    idx = np.searchsorted(code, coordinates)
                    if not np.array_equal(code[idx], coordinates) or not p.retained[idx].all():
                        raise ValueError("Changed marker positions")
                    selected[idx] = True
    inside, _ = regions(p)
    if selected[inside["forward"]].sum() != 1303:
        raise ValueError("Changed number of selected markers on Epi")
    return selected


def band_masks(p):
    return (("all", slice(None)), ("common", (p.called >= 100) & (p.maf > .05)),
            ("retained", p.retained), ("excluded", ~p.retained),
            ("selected", p.selected), ("unused", p.retained & ~p.selected))


def evidence(p, people, profiles, inside, outside):
    a, b = profiles
    raw = (people[0].raw > 0) & (people[1].raw > 0)
    covered = (a.depth > 0) & (b.depth > 0)
    dp6 = (a.depth >= 6) & (b.depth >= 6)
    called = (a.g >= 0) & (b.g >= 0)
    opposite = called & (np.abs(a.g-b.g) == 2)
    adequate = a.adequate & b.adequate & called
    strict = opposite & a.unanimous & b.unanimous
    base = mismatch(*(s.counts.sum(axis=1) for s in people))
    group = strata(p, a.depth, b.depth)
    all_sites = np.arange(len(p.bp))
    regions = dict(inside, **{name+"_outside": v for name, v in outside.items()})
    selected = np.zeros(len(p.bp), bool)
    for direction in ("forward", "reverse"):
        selected[inside[direction]] = True
        regions[direction+"_rest"] = np.setdiff1d(all_sites, inside[direction], assume_unique=True)
    regions["rest"] = all_sites[~selected]
    regions["genome"] = all_sites
    totals, comparisons, bins = [], [], []

    def count(name, mode, indices):
        v = indices[called[indices]]
        return dict(region=name, markers=mode, targets=len(indices), archive=int(p.joint[indices].sum()),
                    retained=int(p.retained[indices].sum()), raw=int(raw[indices].sum()),
                    covered=int(covered[indices].sum()), depth6=int(dp6[indices].sum()), called=len(v),
                    opposite=int(opposite[v].sum()), high_depth=int(adequate[v].sum()),
                    strict=int(strict[v].sum()), strict_excluded=int((strict[v] & ~p.retained[v]).sum()),
                    mismatch=fraction(base[v].sum(), len(v)))

    for name, index in regions.items():
        for mode, indices in panels(p, index):
            totals.append(count(name, mode, indices))
    for r in intervals():
        idx = inside[r["region"]]
        # Consecutive 5 cM bins anchored to the start. Include the right endpoint.
        steps = int(np.ceil((r["end_cm"]-r["start_cm"])/5))
        labels = np.clip(np.floor((p.cm[idx]-r["start_cm"])/5).astype(int), 0, steps-1)
        for k in range(steps):
            for mode, indices in panels(p, idx[labels == k]):
                bins.append(dict(lo_cm=round(r["start_cm"]+5*k, 2),
                                 hi_cm=min(round(r["start_cm"]+5*(k+1), 2), r["end_cm"]),
                                 **count(r["region"], mode, indices)))
    for label, subset in band_masks(p):
        for metric, use, values in (("opposite", called, opposite), ("strict", adequate, strict),
                                    ("mismatch", called, base)):
            if label != "all":
                use = use & subset
            for name, index in inside.items():
                for mode, test in panels(p, index):
                    bg = outside[name]
                    if mode == "tv":
                        bg = bg[p.tv[bg]]
                    comparisons.append(dict(region=name, markers=mode, subset=label, metric=metric,
                                             targets=len(test) if label == "all" else int(subset[test].sum()),
                                             **contrast(test[use[test]], bg[use[bg]], group, values)))
    write(DEST/"coverage.tsv", totals)
    write(DEST/"bins.tsv", bins)
    write(DEST/"contrasts.tsv", comparisons)
    decompose(a, b, base, group, called, p, inside, outside)


def uncommon(p, profiles, inside, outside):
    x, y = profiles
    callable_pair = (x.g >= 0) & (y.g >= 0)
    group = strata(p, x.depth, y.depth)
    either = x.carrier | y.carrier
    both = x.carrier & y.carrier
    rows = []
    for band, lo, hi in (("to_1", 0, .01), ("1_to_5", .01, .05), ("to_5", 0, .05)):
        frequency = (p.called >= 100) & (p.maf > lo) & (p.maf <= hi)
        for restriction in ("all", "no_observed_local"):
            valid = frequency if restriction == "all" else frequency & (p.vanminor == 0)
            for name, index in inside.items():
                for mode, test in panels(p, index):
                    bg = outside[name]
                    if mode == "tv":
                        bg = bg[p.tv[bg]]
                    eligible = test[valid[test]]
                    f = eligible[callable_pair[eligible]]
                    b = bg[valid[bg] & callable_pair[bg]]
                    metrics = contrast(f, b, group, both)
                    carriers = contrast(f[either[f]], b[either[b]], group, both)
                    rows.append(dict(region=name, markers=mode, band=band, restriction=restriction,
                                     eligible=len(eligible), archive=int(p.joint[eligible].sum()),
                                     local_median=float(np.median(p.vancalls[f])) if len(f) else "NA",
                                     local_none=int((p.vancalls[f] == 0).sum()),
                                     local_under5=int((p.vancalls[f] < 5).sum()),
                                     excluded=int((~p.retained[f]).sum()),
                                     shared_excluded=int((both[f] & ~p.retained[f]).sum()),
                                     left=int(x.carrier[f].sum()), right=int(y.carrier[f].sum()),
                                     **metrics, **{"carrier_"+k: v for k, v in carriers.items()}))
    write(DEST/"uncommon.tsv", rows)


def library_comparisons(p, people, inside, outside):
    rows, controls = [], []
    labels = [(k, i) for k in range(2) for i in range(3)]
    data = {}
    for person, lib in labels:
        counts = people[person].counts[:, lib].astype(np.int32)
        a, b, other = counts.T
        data[person, lib] = SimpleNamespace(
            label=IDS[person]+".L"+str(lib+1), counts=counts, depth=a+b,
            g=genotype(a, b), clean=(a+b >= 10) & (other == 0) & ((a == 0) | (b == 0)))
    for left, right in combinations(labels, 2):
        x, y = data[left], data[right]
        pair = dict(kind="within" if left[0] == right[0] else "between", first=x.label, second=y.label)
        valid = (x.depth > 0) & (y.depth > 0)
        values = mismatch(x.counts, y.counts)
        group = strata(p, x.depth, y.depth)
        called = (x.g >= 0) & (y.g >= 0)
        opp = called & (np.abs(x.g-y.g) == 2)
        for mode, idx in panels(p, np.flatnonzero(valid)):
            high = idx[(x.depth[idx] >= 10) & (y.depth[idx] >= 10)]
            controls.append(dict(**pair, markers=mode, covered=len(idx),
                                 mismatch=fraction(values[idx].sum(), len(idx)),
                                 calls=int(called[idx].sum()), opposite=int(opp[idx].sum()),
                                 depth10=len(high),
                                 unanimous_opposite=int((opp[high] & x.clean[high] & y.clean[high]).sum())))
        for name, index in inside.items():
            for mode, test in panels(p, index):
                bg = outside[name]
                if mode == "tv":
                    bg = bg[p.tv[bg]]
                rows.append(dict(**pair, region=name, markers=mode,
                                 **contrast(test[valid[test]], bg[valid[bg]], group, values)))
    write(DEST/"replication.tsv", rows)
    write(DEST/"controls.tsv", controls)


def analyze(p, people):
    profiles = [calls(s.counts, p.minor_first) for s in people]
    inside, outside = regions(p)
    write(DEST/"quality.tsv", qc(p, people, profiles))
    write(DEST/"intervals.tsv", intervals())
    evidence(p, people, profiles, inside, outside)
    uncommon(p, profiles, inside, outside)
    library_comparisons(p, people, inside, outside)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    args = cli.parse_args()
    panel = targets(args.snp)
    panel.selected = selected_markers(panel, args.snp, args.pilot)
    analyze(panel, alignments(panel))
    print("Epi capture read comparisons complete")
