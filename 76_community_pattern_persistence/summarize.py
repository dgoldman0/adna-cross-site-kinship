"""Summarize whole-history replicates, with cutoffs learned only on unchanged histories."""
import argparse
from pathlib import Path

import numpy as np

from communities import ARMS, SWITCHES
from observe import LOOKS, METHODS, MOMENTS, VIEWS
from prepare import CONTRASTS, check, table
from simulate import SCALE, TEST, END, fingerprint

N = END-TEST
DIRECTIONS = (("isolated", -1), ("open", 1), ("assortative", -1))


def fmt(x):
    return f"{x:.8f}" if np.isfinite(x) else "."


def interval(x):
    x = np.array(x, dtype=float)
    m = x.mean()
    r = 1.96*x.std(ddof=1)/np.sqrt(len(x))
    return tuple(map(fmt, (m, m-r, m+r)))


def wilson(k):
    p = k/N
    t = 1.96**2/N
    a = p+t/2
    w = np.sqrt(t*p*(1-p)+t*t/4)
    return fmt((a-w)/(1+t)), fmt((a+w)/(1+t))


def trajectories(name, raw):
    # Means and intervals use the held-out bank only, including unchanged worlds.
    traces = raw[TEST:]
    check(np.equal(traces[..., 2]-traces[..., 3], traces[..., 4]-traces[..., 5]).all(),
          "Pair gain/loss accounting")
    check(np.allclose(traces[..., 6], traces[..., 7]+traces[..., 8]), "Decomposition")
    for a, arm in enumerate(ARMS):
        ref = ARMS.index(arm.split("_to_")[0]) if "_to_" in arm else 0
        for j in range(20):
            for group in range(4):
                obs, base = traces[:, a, j], traces[:, ref, j]
                if group:
                    obs, base = obs[:, group-1], base[:, group-1]
                else:
                    obs, base = obs.mean(axis=1), base.mean(axis=1)
                means = obs.mean(axis=0)
                dif = obs[:, 6]-base[:, 6]
                yield (name, arm, j+1, group or "all", N, *map(fmt, means),
                       fmt(means[4]/means[2]), fmt(means[5]/means[3]),
                       *interval(obs[:, 6])[1:], ARMS[ref], *interval(dif))


def calibrate(control):
    """Protect against the maximum over all six looks. Missing looks cannot signal."""
    center = np.nanmean(control[:SCALE], axis=0)
    sd = np.nanstd(control[:SCALE], axis=0, ddof=1)
    check(np.all(np.isfinite(sd) & (sd > 0)), "Uncalibrated delay")
    z = (control[SCALE:TEST]-center)/sd
    maximum = np.where(np.isfinite(z), z, -np.inf).max(axis=1)
    threshold = np.quantile(maximum, .975, method="higher")
    check(np.isfinite(threshold), "Too few eligible calibration histories")
    return center, sd, threshold


def crossing(x, ref):
    center, sd, cutoff = ref
    hits = np.isfinite(x) & ((x-center)/sd > cutoff)
    return np.maximum.accumulate(hits, axis=1)


def first(hits):
    return np.where(hits.any(axis=1), LOOKS[hits.argmax(axis=1)], 0)


def detect(name, windows, records):
    for old, sign in DIRECTIONS:
        branches = [old] + [f"{a}_to_{b}" for a, b in SWITCHES if a == old]
        for v, view in enumerate(VIEWS):
            data = windows[:, :, v, :, 2:] * sign
            methods = METHODS if view == "census" else METHODS[:-1]
            bank = data[:, ARMS.index(old)]
            cutoffs = []
            for m, method in enumerate(methods):
                ref = calibrate(bank[:, :, m])
                cutoffs.append(ref)
                for j, gen in enumerate(LOOKS):
                    records["thresholds"].append((name, old, view, method, gen, sign,
                        np.isfinite(bank[:SCALE, j, m]).sum(), fmt(ref[0][j]), fmt(ref[1][j]), fmt(ref[2])))
            calls = {}
            for arm in branches:
                i = ARMS.index(arm)
                x = data[TEST:, i]
                hits = [crossing(x[:, :, m], cut) for m, cut in enumerate(cutoffs)]
                calls[arm] = hits
                for m, method in enumerate(methods):
                    f = first(hits[m])
                    t = hits[m].sum(axis=0)
                    eligible = np.isfinite(x[:, :, m])
                    false = calls[old][m][:, -1].sum()
                    passed = false/N <= .05
                    reaches = np.flatnonzero(t/N >= .8)
                    when = int(LOOKS[reaches[0]]) if passed and len(reaches) else "."
                    records["detection"].append((name, old, arm, view, method, N, int(eligible.any(axis=1).sum()),
                        int(false), int(passed), *map(int, t), int((f == 0).sum()), when, *wilson(t[-1])))
                    records["first_calls"].append((name, old, arm, view, method,
                        "".join("A" if j == 10 else str(j) for j in f)))
                    for j, gen in enumerate(LOOKS):
                        records["by_delay"].append((name, old, arm, view, method, gen,
                            int(eligible[:, j].sum()), int((f == gen).sum()), int(t[j]), *wilson(t[j]),
                            fmt(np.nanmean(x[:, j, m])*sign)))
                if arm == old:
                    continue
                for m in (1, 2):
                    for j, gen in enumerate(LOOKS):
                        a, b = hits[0][:, j], hits[m][:, j]
                        records["paired"].append((name, arm, view, methods[m], gen,
                            int((a & ~b).sum()), int((b & ~a).sum()),
                            *interval(a.astype(float)-b)))
    for v, view in enumerate(VIEWS):
        for j, gen in enumerate(LOOKS):
            n = windows[TEST:, 0, v, j, :2]
            records["support"].append((name, view, gen, *map(fmt, np.mean(n, axis=0)),
                                        *map(int, n.min(axis=0))))


HEADERS = {
    "trajectory": ("contrast arm generation group n " + " ".join(MOMENTS) +
                   " assembled_fraction loss_fraction excess_lo excess_hi reference diff diff_lo diff_hi"),
    "thresholds": "contrast prior view method delay sign scale_n center sd max_cutoff",
    "detection": ("contrast prior arm view method n any_assessable false_n calibrated "
                  "by1 by2 by4 by6 by8 by10 no_alert delay80 final_lo final_hi"),
    "first_calls": "contrast prior arm view method delay_codes_in_seed_order",
    "by_delay": "contrast prior arm view method delay assessable first cumulative lo hi mean_change",
    "paired": "contrast arm view comparator delay only_pattern only_comparator difference lo hi",
    "support": "contrast view delay mean_pre mean_post minimum_pre minimum_post",
}


def main(folder):
    records = {k: [] for k in HEADERS}
    checks = (folder / "stream_hashes.tsv").read_text().splitlines()
    for contrast in CONTRASTS:
        raw = dict(np.load(folder / (contrast+".npz"), allow_pickle=False))
        check(np.array_equal(raw["seeds"], np.arange(END)), "Wrong seed bank")
        check(f"{contrast}\thistories\t{fingerprint(raw)}" in checks, "Raw stream mismatch")
        check(raw["traces"].shape == (END, len(ARMS), 20, 3, len(MOMENTS)), "Trace shape")
        check(raw["windows"].shape == (END, len(ARMS), 4, 6, 7), "Window shape")
        records["trajectory"].extend(trajectories(contrast, raw["traces"]))
        detect(contrast, raw["windows"], records)
    for key, rows in records.items():
        table(folder / (key+".tsv"), HEADERS[key], rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    main(parser.parse_args().folder)
