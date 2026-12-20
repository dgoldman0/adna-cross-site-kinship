"""Summaries of opposite homozygotes, mismatch and co-carriage at fixed positions."""
from types import SimpleNamespace

import numpy as np

from epi_reads import components, contrast, fraction, genotype, matched, mismatch, panels, strata
from saipan_regions import bins


def profile(counts, minor_first):
    """Treat sequencing lanes of a single library as one source of reads."""
    a, b, other = counts.sum(axis=1, dtype=np.int32).T
    depth = a+b
    g = genotype(a, b)
    valid = g >= 0
    minor = np.where(minor_first, a, b)
    carrier = valid & (np.where(minor_first, g, 2-g) > 0) & (minor >= 2)
    high = valid & (depth >= 10)
    unanimous = high & (other == 0) & ((a == 0) | (b == 0))
    return SimpleNamespace(a=a, b=b, other=other, g=g, depth=depth, carrier=carrier,
                           high=high, unanimous=unanimous)


def footprints(p, forward, core):
    spans = {"core": core, **{f"chr{r[0]}": r for r in forward["pooled"]}}
    return target_sites(p, forward, spans, {"six": set(), "other_five": {"chr2"}})


def target_sites(p, forward, spans, aggregates):
    ticks = np.rint(p.cm*100).astype(int)

    def sites(c, lo, hi):
        return (p.chrom == c) & (lo <= ticks) & (ticks <= hi)

    excluded = np.zeros(len(ticks), bool)
    for chosen in forward.values():
        for interval in chosen:
            excluded |= sites(*interval)
    records, inside, controls = [], {}, {}
    for name, (c, lo, hi) in spans.items():
        idx = np.flatnonzero(sites(c, lo, hi))
        if not len(idx):
            raise ValueError("Empty target interval")
        inside[name] = idx
        ctrl = np.flatnonzero((p.chrom == c) & ~excluded)
        controls[name] = ctrl
        records.append(dict(region=name, chrom=c, start_cm=lo/100, end_cm=hi/100,
                            length_cm=(hi-lo)/100, first_bp=int(p.bp[idx[0]]),
                            last_bp=int(p.bp[idx[-1]]), targets=len(idx), controls=len(ctrl)))
    for name, skip in aggregates.items():
        use = [k for k in inside if k.startswith("chr") and k not in skip]
        inside[name] = np.concatenate([inside[k] for k in use])
        controls[name] = np.concatenate([controls[k] for k in use])
    return records, inside, controls, ticks


def statistics(f, b, groups, comp):
    summary = {}
    for name, v in comp.items():
        data = matched(f, b, groups, v)
        summary["matched"] = data["matched"]
        summary[name] = data["seen"]
        summary[name+"_expected"] = data["expected"]
    return summary


def uncommon(p, a, b, groups, inside, outside):
    callable_pair = (a.g >= 0) & (b.g >= 0)
    either = a.carrier | b.carrier
    both = a.carrier & b.carrier
    rows = []
    for band, lo, hi in (("to_1", 0, .01), ("1_to_5", .01, .05), ("to_5", 0, .05)):
        frequency = (p.called >= 100) & (p.maf > lo) & (p.maf <= hi)
        for label, mask in (("all", frequency), ("no_observed_local", frequency & (p.local_minor == 0))):
            valid = mask & callable_pair
            for name, idx in inside.items():
                for mode, test in panels(p, idx):
                    control = outside[name]
                    if mode == "tv":
                        control = control[p.tv[control]]
                    f, c = test[valid[test]], control[valid[control]]
                    carrier = contrast(f[either[f]], c[either[c]], groups, both)
                    rows.append(dict(region=name, markers=mode, band=band, restriction=label,
                                     eligible=int(mask[test].sum()), left=int(a.carrier[f].sum()),
                                     right=int(b.carrier[f].sum()),
                                     local_median=float(np.median(p.local_calls[f])) if len(f) else "NA",
                                     local_none=int((p.local_calls[f] == 0).sum()),
                                     local_under5=int((p.local_calls[f] < 5).sum()),
                                     shared_unused=int((both[f] & ~p.retained[f] & ~p.retained_late[f]).sum()),
                                     **contrast(f, c, groups, both),
                                     **{"carrier_"+k: v for k, v in carrier.items()}))
    return rows


def analyze(p, people, a, b, inside, outside, ticks, tables, selection=None):
    raw = (people[0].raw > 0) & (people[1].raw > 0)
    covered = (a.depth > 0) & (b.depth > 0)
    depth6 = (a.depth >= 6) & (b.depth >= 6)
    called = (a.g >= 0) & (b.g >= 0)
    opposite = called & (np.abs(a.g-b.g) == 2)
    high = a.high & b.high
    strict = opposite & a.unanimous & b.unanimous
    diff = mismatch(*(s.counts.sum(axis=1) for s in people))
    measures = components(a, b, diff)
    groups = strata(p, a.depth, b.depth)*2+p.retained_late
    either_screen = p.retained | p.retained_late
    subsets = dict(all=np.ones(len(p.bp), bool), pooled=p.retained, unused=~either_screen,
                   missing_pair=~p.joint, common=(p.called >= 100) & (p.maf > .05))
    coverage, comparisons, breakdown, windows = [], [], [], []
    extra = selection or {}
    placements = []

    def count(name, mode, idx):
        f = idx[called[idx]]
        return dict(region=name, markers=mode, targets=len(idx), raw=int(raw[idx].sum()),
                    covered=int(covered[idx].sum()), depth6=int(depth6[idx].sum()), called=len(f),
                    joint_archive=int(p.joint[idx].sum()), retained=int(p.retained[idx].sum()),
                    opposite=int(opposite[f].sum()), high_depth=int(high[f].sum()),
                    strict=int(strict[f].sum()), mismatch=fraction(diff[f].sum(), len(f)))

    for name, idx in dict(inside, genome=np.arange(len(p.bp))).items():
        for mode, sites in panels(p, idx):
            coverage.append(count(name, mode, sites))
            if name == "genome":
                continue
            bg = outside[name]
            if mode == "tv":
                bg = bg[p.tv[bg]]
            coverage.append(count(name+"_outside", mode, bg))
            for label, mask in (subsets | extra).items():
                case = dict(region=name, markers=mode, subset=label)
                f, c = sites[mask[sites]], bg[mask[bg]]
                if label in subsets:
                    x, y = f[called[f]], c[called[c]]
                    breakdown.append(dict(**case, sites=len(x), **statistics(x, y, groups, measures)))
                target = placements if label in extra else comparisons
                for metric, use, value in (("opposite", called, opposite),
                                           ("strict", high, strict), ("mismatch", called, diff)):
                    target.append(dict(**case, metric=metric, **contrast(
                        f[use[f]], c[use[c]], groups, value)))
    for row in tables["intervals"]:
        name = row["region"]
        idx, bg = inside[name], outside[name]
        for lo, hi, endpoint in bins(round(100*row["start_cm"]), round(100*row["end_cm"])):
            test = idx[(ticks[idx] >= lo) & (ticks[idx] < hi+int(endpoint))]
            for mode, sites in panels(p, test):
                data = count(name, mode, sites)
                for metric, use, value in (("opposite", called, opposite), ("strict", high, strict)):
                    # The group code contains marker type, chromosome, screen use, frequency and depths.
                    v = matched(sites[use[sites]], bg[use[bg]], groups, value)
                    for k in ("matched", "seen", "expected"):
                        data[metric+"_"+k] = v[k]
                windows.append(dict(lo_cm=lo/100, hi_cm=hi/100, **data))
    if extra:
        tables["placement"] = placements
    tables.update(coverage=coverage, contrasts=comparisons, components=breakdown, bins=windows,
                  uncommon=uncommon(p, a, b, groups, inside, outside))
