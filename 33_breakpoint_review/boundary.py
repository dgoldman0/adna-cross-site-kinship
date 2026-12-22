"""Blind fitting of partner changes and parent–child continuity checks."""
from collections import Counter
import numpy as np
from genetic_kinship.copies import TRIPLE, PAIR
from ledger import check, reference
from markers33 import by_bin, largest, pattern, sites, stream, table

STEP = .25
BINS = 96
N = 40
LABEL = ("constant", "switch", "reverse", "gap", "common", "opposite")
CASES = ("none", "continuous", "both", "switch", "gap1", "gap4", "common1",
         "common4", "opposite4", "masked")
CUTS = np.arange(16, BINS - 16 + 1)


def optimum(ts, tv, pair=False):
    """Maximize each shape on transitions. Collect transversions at exactly those cuts."""
    # Each piecewise score = total(last state) plus contrast prefixes at its cuts.
    models = ([(1, 0), (0, 1), (1, 0, 1)] if pair else
              [(2, 3), (3, 2), (2, 0, 3), (2, 1, 3), (2, 5, 3)])
    label = ("constant", "loss", "gain", "gap") if pair else LABEL
    rows = np.arange(len(ts))
    out, held = [], []
    start, stop = [], []
    a, b = (np.cumsum(x, axis=2) for x in (ts, tv))
    state = a[:, :, -1].argmax(axis=1)
    out.append(a[rows, state, -1])
    held.append(b[rows, state, -1])
    start.append(np.full(len(rows), -1))
    stop.append(start[0])
    for model in models:
        before, after = model[:2]
        x = (a[:, before]-a[:, after])[:, CUTS-1]
        if len(model) == 2:
            i = x.argmax(axis=1)
            j = None
        else:
            y = (a[:, after]-a[:, model[2]])[:, CUTS-1]
            j = (np.maximum.accumulate(x[:, :-2], axis=1) + y[:, 2:]).argmax(axis=1)+2
            i = np.where(np.arange(len(CUTS)) <= j[:, None]-2, x, -np.inf).argmax(axis=1)
        start.append(CUTS[i])
        stop.append(CUTS[j] if j is not None else CUTS[i])
        for m, values in ((a, out), (b, held)):
            v = m[:, model[-1], -1] + m[rows, before, CUTS[i]-1] - m[rows, after, CUTS[i]-1]
            if j is not None:
                v += m[rows, after, CUTS[j]-1] - m[rows, model[2], CUTS[j]-1]
            values.append(v)
    return dict(labels=label, ts=np.column_stack(out), tv=np.column_stack(held),
                edges=np.array([0]+[len(m)-1 for m in models]),
                left=np.column_stack(start), right=np.column_stack(stop), state=state)


def margin(values, pick):
    different = np.arange(values.shape[1]) != pick[:, None]
    return values[np.arange(len(pick)), pick] - np.where(different, values, -np.inf).max(axis=1)


def choose(fit, coverage):
    def penalized(cost):
        return fit["ts"] - cost * fit["edges"]
    i = np.arange(len(fit["ts"]))
    best = penalized(4).argmax(axis=1)
    stable = (margin(penalized(2), best) > 0) & (margin(penalized(8), best) > 0)
    supported = margin(fit["tv"] - 4*fit["edges"], best) > 0
    clear = (margin(penalized(4), best) >= 2) & stable & supported & coverage
    return (np.array(fit["labels"])[best], clear, fit["left"][i, best]*STEP,
            fit["right"][i, best]*STEP, stable, supported)


def shape(case):
    if case in ("none", "continuous", "both"):
        return "constant"
    return case.rstrip("14")


def draw(rng, case, f, pos, stress):
    """Draw founder alleles and physical copies before randomly sampling one allele."""
    size = N, len(f)
    center = 12 + rng.uniform(-3, 3, N)
    width = int(case[-1]) if case[-1].isdigit() else 0
    l, r = center-width/2, center+width/2
    a, b, c, d, e, h = rng.random((6, *size)) < f
    tag = rng.integers(2, size=size, dtype=np.uint8).astype(bool)
    focal = np.where(tag, a, b)
    left = pos < l[:, None]
    right = pos >= r[:, None]
    kind = shape(case)
    if kind == "constant":
        first = c if case == "none" else a
        second = a if case == "both" else e
    else:
        first = np.where(~right if kind in ("common", "opposite") else left, a, c)
        if kind == "opposite":
            second = np.where(~left, b, e)
        else:
            second = np.where(~left if kind == "common" else right, a, e)
    calls = [focal, np.where(rng.integers(2, size=size, dtype=np.uint8), first, d),
             np.where(rng.integers(2, size=size, dtype=np.uint8), second, h)]
    if stress:
        for arm in calls:
            arm ^= rng.random(size) < .01
    return np.stack(calls, axis=1), tag, l, r


def phase_control(calls, tags, f, pos):
    """A tagged focal call shares directly with one of the partner's two copies."""
    contrast = []
    for j, mask in [(1, pos < 6), (2, pos >= 18)]:
        x = calls[:, 0, mask]
        y = calls[:, j, mask]
        p = np.where(x, f[mask], 1-f[mask])
        weight = np.log(.5 + .5*(x == y)/p)
        # Exchanging the parental labels changes the sign on this flank.
        contrast.append(np.where(tags[:, mask], weight, -weight).sum(axis=1))
    a, b = contrast
    certain = (abs(a) >= 2) & (abs(b) >= 2)
    same = np.sign(a) == np.sign(b)
    return int((same & certain).sum()), int((~same & certain).sum()), int((~certain).sum())


def partner(key, w, center, stress):
    lo, hi = center-12, center+12
    base = dict(key=key, stress=stress)
    results = []
    for hole in (False, True):
        ix = sites(w, 3, lo, hi, stress, hole)
        f, pos = w.f[ix], w.cm[ix]-lo
        tv = w.tv[ix]
        sel = [np.flatnonzero(tv == mode) for mode in (False, True)]
        gap = largest(pos, 0, 24)
        enough = gap <= 2 and all(len(j) for j in sel)
        bins = np.floor(pos/STEP).astype(int)
        model = table(TRIPLE, f)
        for case in CASES:
            if (case == "masked") != hole:
                continue
            rng = stream(key, "partners", stress, case)
            calls, tag, l, r = draw(rng, case, f, pos, stress)
            code = pattern(calls)
            ts, vs = [by_bin(model, code, bins, BINS, s) for s in sel]
            fit = optimum(ts, vs)
            # Reflection plus partner exchange must preserve the optimum per shape.
            if case == "switch":
                rev = [0, 1, 3, 2, 4, 5, 7, 6, 8]
                other = optimum(ts[:, rev, ::-1], vs[:, rev, ::-1])
                np.testing.assert_allclose(fit["ts"], other["ts"], atol=1e-8, rtol=0)
                phase = []
                for truth in ("same", "opposite"):
                    # Paired construction. Exchange the focal homologues AND which
                    # was sampled past the cut, keeping all unlabelled calls fixed.
                    origin = tag if truth == "same" else tag ^ (pos >= r[:, None])
                    good, bad, uncertain = phase_control(calls, origin, f, pos)
                    if truth == "opposite":
                        good, bad = bad, good
                    phase.append(dict(**base, truth=truth, trials=N, tagged_correct=good,
                                      tagged_wrong=bad, tagged_unresolved=uncertain,
                                      untagged_unresolved=N))
            winner, clear, x, y, stable, repeated = choose(fit, enough)
            truth = shape(case)
            hit = winner == truth
            err = np.maximum(abs(x-l), abs(y-r))
            if case == "masked":
                check(not clear.any(), "Unobserved boundary called")
            raw = Counter(winner)
            specific = Counter(winner[clear])
            record = dict(**base, case=case, truth=truth, trials=N,
                          ts=len(sel[0]), tv=len(sel[1]), gap_cm=round(gap, 5),
                          coverage_ok=int(enough), stable=int(stable.sum()),
                          replicated=int(repeated.sum()), unresolved=int((~clear).sum()))
            record.update({"best_"+v: raw[v] for v in LABEL})
            record.update({"call_"+v: specific[v] for v in LABEL})
            for name, limit in (("025", .25), ("050", .5)):
                for field, select in (("best", hit), ("call", hit & clear)):
                    record[field+"_within"+name] = (int((select & (err <= limit)).sum())
                                                    if truth in LABEL[1:] else "NA")
            results.append(record)
    return results, phase


def family_control(data, row):
    names = row["parent"], row["child"]
    bank = reference(names, data.people, data.blocks, data.held)
    results = []
    for c in range(1, 23):
        lower, upper = data.starts[c:c+2]
        a, b = data.m.cm[lower], data.m.cm[upper-1]
        windows = [lo for lo in range(0, int(b), 24) if a <= lo and lo+24 <= b]
        if not windows:
            continue
        w = data.window(names, c, 0, windows[-1]+24, bank)
        for lo in windows:
            ix = sites(w, 2, lo, lo+24, False)
            pos = w.cm[ix]-lo
            bins = np.floor(pos/STEP).astype(int)
            tv = w.tv[ix]
            gap = largest(pos, 0, 24)
            code = pattern(w.calls[None, :, :][:, :, ix])
            model = table(PAIR, w.f[ix])
            ts, vs = [by_bin(model, code, bins, BINS, np.flatnonzero(tv == mode))
                      for mode in (False, True)]
            fit = optimum(ts, vs, pair=True)
            enough = gap <= 2 and 0 < tv.sum() < len(ix)
            win, ok, l, r, _, _ = choose(fit, enough)
            winner = str(win[0])
            if winner == "constant":
                winner = "continuous" if fit["state"][0] else "none"
            results.append(dict(panel=row["panel"], parent=names[0], child=names[1],
                                chrom=c, start_cm=lo, refs=len(bank), ts=int((~tv).sum()),
                                tv=int(tv.sum()), gap_cm=round(gap, 5), coverage_ok=int(enough),
                                best=winner, call=winner if ok[0] else "unresolved",
                                sharing_ts=round(float(ts[0, 1].sum()), 5),
                                sharing_tv=round(float(vs[0, 1].sum()), 5)))
    return results
