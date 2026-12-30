"""Calibrate the search maxima and evaluate complete sets of counterfactuals."""

import hashlib
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import fit_logistic_ridge
from scipy.special import expit
from scipy.stats import norm
from simulate import CASES, LAYOUT, VIEWS
from sources import four, save, versions

BASE = {"endpoints": 15, "conventional": 45, "inclusive": 51, "separate": 63, "linked": 69}
ADDITIONS = ["plus_1_10", "plus_1_16", "plus_9_10", "plus_9_16"]
GROUPS = ["grouped", "adjusted", "joint_only"]
BINS = ["zero", "to_1pct", "to_5pct", "over_5pct"]
TEST = slice(512, None)
CAL = slice(256, 512)


def model(x, valid):
    # Each candidate gets half its history's weight, divided over eligible triples.
    y = np.zeros(x.shape[:-1])
    y[:, 0, 0, :] = 1
    w = valid / np.maximum(1, valid.sum(-1, keepdims=True))
    w[:, 1:] /= len(CASES) - 1
    w *= 0.5
    take = w.ravel() > 0
    m = fit_logistic_ridge(x.reshape(-1, x.shape[-1])[take], y.ravel()[take], w.ravel()[take], lam=1.0)
    beta = m.beta[1:] / m.scale
    return np.r_[m.beta[0] - m.mean @ beta, beta]


def group_features(s):
    a, b, c = [
        np.stack([s[:, LAYOUT[:, k]][:, :, :, i] for k in ks], axis=2)
        for i, ks in enumerate([(0, 0), (1, 2), (3, 3)])
    ]
    valid = np.minimum(np.minimum(a[..., 4], b[..., 4]), c[..., 4]) >= 2
    xs = [a[..., :4], b[..., :4], c[..., :4]]
    joint = [
        np.abs(a[..., 1] - b[..., 0]),
        np.abs(b[..., 1] - c[..., 0]),
        a[..., 1] * b[..., 0],
        b[..., 1] * c[..., 0],
        np.minimum.reduce([a[..., 2], b[..., 2], c[..., 2]]),
    ]
    return np.concatenate(xs + [np.stack(joint, -1)], -1), valid


def scores(d, view):
    x = d["base"][:, view].astype(float)
    assert x.shape == (1024, len(CASES), 2, 69)
    proba = {}
    fits = {}
    which = {}
    for k, p in BASE.items():
        obs = x[..., :p]
        coef = model(obs[:256, :, :, None, :], np.ones(obs[:256].shape[:-1] + (1,)))
        proba[k] = expit(obs @ coef[1:] + coef[0])
        fits[k] = coef.tolist()
    assert np.allclose(proba["endpoints"][:, :, 0], proba["endpoints"][:, :, 1])
    proba["endpoints"][:, :, 1] = proba["endpoints"][:, :, 0]
    proba["overlap"] = np.zeros_like(proba["endpoints"])
    for k in GROUPS:
        adj = int(k == "adjusted")
        g, valid = group_features(d["parts"][:256, view, adj].astype(float))
        if k != "joint_only":
            g = np.concatenate([np.broadcast_to(x[:256, :, :, None, :], g.shape[:-1] + (69,)), g], -1)
        coef = model(g, valid)
        fits[k] = coef.tolist()
        ranking = []
        for i in range(0, 1024, 64):
            g, ok = group_features(d["parts"][i : i + 64, view, adj].astype(float))
            logit = g @ coef[-g.shape[-1] :] + coef[0]
            if k != "joint_only":
                logit += (x[i : i + 64] @ coef[1:70])[..., None]
            ranking.append(np.where(ok, expit(logit), -1))
        rank = np.concatenate(ranking)
        proba[k] = rank.max(-1)
        which[k] = rank.argmax(-1)
        if k == "grouped":
            for option, start in zip(
                ["inventory", "fixed", "larger", *ADDITIONS], [0, 0, large_index, 48, 50, 52, 54]
            ):
                proba[option] = rank[..., start : 48 if option == "inventory" else start + 2].max(-1)
    return proba, fits, which


def interval(k, n):
    if n == 0:
        return ["NA", "NA"]
    z = norm.ppf(0.975)
    p = k / n
    a = 1 + z * z / n
    m = (p + 0.5 * z * z / n) / a
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / a
    return [round(m - h, 6), round(m + h, 6)]


def result(setting):
    name, gap = setting
    prefix = name + str(gap)
    files = [root / f"{prefix}_{i}.npz" for i in range(32, 1056, 32)]
    chunks = [np.load(f) for f in files]
    d = {k: np.concatenate([f[k] for f in chunks]) for k in chunks[0].files}
    for f in chunks:
        f.close()
    common = [name, gap]
    elapsed = time.monotonic()
    ledger = []
    operating = []
    strata = []
    decisions = []
    weights = {}
    raw = {}
    tallies = []
    truth = d["truth"][TEST]
    a = truth[:, 5, 0]
    broad = truth[:, 5, 1]
    desc = truth[:, 5, 2].astype(int)
    sides = d["flip"][TEST]
    assert (truth[:, 6, 0] == 0).all() and (truth[:, 6, 2] == 0).all()
    assert (a[desc == 0] == 0).all()
    peak = d["peak"][TEST]
    for j in range(len(a)):
        ledger.append(
            [
                *common,
                544 + j,
                sides[j],
                desc[j],
                *(f"{x:.8f}" for x in [a[j], broad[j], truth[j, 6, 1]]),
                *(
                    v
                    for i in [0, 1]
                    for k in [0, 1]
                    for v in (
                        int(peak[j, i, k, 0, 0]),
                        f"{peak[j, i, k, 0, 1]:.8f}",
                        int(peak[j, i, k, :48, 0].sum()),
                    )
                ),
            ]
        )
    for v in range(d["base"].shape[1]):
        key = VIEWS[v]
        cols = common + [key]
        proba, fits, which = scores(d, v)
        weights[key] = fits
        correct = {}
        wrong = {}
        false = {}
        calls = {}
        for method, allp in proba.items():
            parent = "grouped" if method in ["inventory", "fixed", "larger", *ADDITIONS] else method
            null = proba[parent][CAL, 1:].max(2)
            cut = max(0.0, np.sort(null, axis=0)[int(np.ceil(0.975 * 256)) - 1].max())
            p = allp[TEST]
            # Candidate order is a random display property. No labels enter fitting features.
            display = np.where(sides[:, None, None].astype(bool), p[:, :, ::-1], p)
            high = display.max(2)
            call = (high > cut) & (display[:, :, 0] != display[:, :, 1])
            top = display.argmax(2)
            calls[method] = call
            right = top[:, 0] == sides
            yes = call[:, 0] & right
            bad = call[:, 0] & ~right
            correct[method] = yes
            wrong[method] = bad
            false[method] = call[:, 1:].sum(0)
            any_signal = (high[:, 0] > cut).sum()
            paired = (p[:, 0].max(1) > p[:, 1].max(1)).sum()
            operating.append(
                [
                    *cols,
                    method,
                    f"{cut:.9g}",
                    512,
                    yes.sum(),
                    bad.sum(),
                    512 - yes.sum() - bad.sum(),
                    *interval(yes.sum(), 512),
                    *false[method],
                    any_signal,
                    paired,
                    (p[:, 0, 0] > p[:, 0, 1]).sum(),
                    (p[:, 0, 0] == p[:, 0, 1]).sum(),
                ]
            )
            raw[key + "_" + method] = display
            if method in which:
                win = which[method][TEST, :, 0]
                raw[key + "_" + method + "_triple"] = which[method][TEST]
                for arm in [0, 1]:
                    t = peak[np.arange(512), 0, arm, win[:, arm], 0].astype(bool)
                    tallies.append([*cols, method, CASES[arm], t.sum(), (t & call[:, arm]).sum()])
        baseline = np.column_stack([correct[k] for k in BASE])
        rng = np.random.default_rng([78001, gap, int(name == "wide"), 899])
        boot = rng.multinomial(512, np.full(512, 1 / 512), 10000)
        best = baseline.sum(0).argmax()
        for k in ["grouped", "adjusted", "inventory", "fixed", "larger", *ADDITIONS]:
            diff = correct[k][:, None].astype(int) - baseline
            draws = (boot @ diff).min(1)
            lo, hi = np.quantile(draws, [0.025, 0.975])
            passed = correct[k].sum() >= 410 and max(false[k]) <= 25 and diff.sum(0).min() >= 26 and lo > 0
            decisions.append(
                [
                    *cols,
                    k,
                    list(BASE)[best],
                    correct[k].sum(),
                    baseline.sum(0).max(),
                    max(false[k]),
                    diff.sum(0).min(),
                    round(lo / 512, 6),
                    round(hi / 512, 6),
                    int(passed),
                ]
            )
        for k in ["fixed", "grouped", "linked", "conventional", "adjusted"]:
            testsets = {s: np.digitize(a, [0, 0.01, 0.05], right=True) == j for j, s in enumerate(BINS)}
            testsets["lost_genealogy"] = desc == 0
            testsets["dna_lost"] = (desc > 0) & (a == 0)
            testsets["realized"] = a > 0
            # Match on observed support of the two realized source-fraction distributions.
            u = truth[:, 6, 1]
            testsets["common_range"] = (broad >= max(broad.min(), u.min())) & (
                broad <= min(broad.max(), u.max())
            )
            for adj in [0, 1]:
                for arm in [0, 1]:
                    pk, r = peak[:, adj, arm, 0].T
                    for label, band in [
                        ("low", np.abs(r) < 0.1),
                        ("mid", (np.abs(r) >= 0.1) & (np.abs(r) < 0.3)),
                        ("high", np.abs(r) >= 0.3),
                        ("constant", ~np.isfinite(r)),
                        ("ordered", pk > 0),
                        ("both", (pk > 0) & (np.abs(r) < 0.1)),
                    ]:
                        selected = band.astype(bool)
                        strata.append(
                            [
                                *cols,
                                k,
                                CASES[arm],
                                ["raw", "adjusted"][adj] + "_" + label,
                                selected.sum(),
                                (selected & calls[k][:, arm]).sum(),
                                (selected & correct[k]).sum() if arm == 0 else 0,
                            ]
                        )
            for s, t in testsets.items():
                strata.append(
                    [*cols, k, "through", s, t.sum(), (t & calls[k][:, 0]).sum(), (t & correct[k]).sum()]
                )
        if key == "sparse8":
            for i in range(512):
                for k in ["conventional", "linked", "grouped", "fixed"]:
                    p = raw[key + "_" + k][i]
                    idx = which["grouped"][i + 512, 0, 0] if k == "grouped" else -1
                    chosen.append(
                        [
                            *common,
                            544 + i,
                            k,
                            idx,
                            int(correct[k][i]),
                            int(wrong[k][i]),
                            "".join(str(int(x)) for x in calls[k][i, 1:]),
                            *[f"{x:.8g}" for x in p[:2].ravel()],
                        ]
                    )
    (root / (prefix + ".json")).write_text(json.dumps(weights, sort_keys=True))
    np.savez(root / (prefix + "_scores.npz"), **raw)
    md = hashlib.sha256()
    for k, v in sorted(raw.items()):
        md.update(v.tobytes())
    print("fit", prefix, time.monotonic() - elapsed, flush=True)
    ret = ledger, operating, strata, decisions, tallies, chosen.copy(), [common + [md.hexdigest()]]
    chosen.clear()
    return ret


if __name__ == "__main__":
    versions()
    root, out = map(Path, sys.argv[1:3])
    info = json.loads((root.parent / "prep/terms.json").read_text())
    large_index = 2 * info["triples"].index([four.ENDPOINTS[0], four.MIDDLES[1], four.ENDPOINTS[1]])
    chosen = []
    with mp.get_context("fork").Pool(int(sys.argv[3])) as pool:
        runs = pool.map(result, [(name, g) for name in ["europe", "wide"] for g in [20, 10, 5]])
    headers = {
        "truth": "pair B_slot descendants A_fraction source_through source_broken peak r peaks false_peak false_r false_peaks adj_peak adj_r adj_peaks adj_false_peak adj_false_r adj_false_peaks",
        "operating": "view method cutoff n correct wrong abstain low high broken drift bypass shared replacement isolated signal beats_broken forced ties",
        "strata": "view method arm subset n calls correct",
        "gain": "view method best correct baseline max_false gain lower upper pass",
        "selected": "view method arm ordered called_ordered",
        "paired": "pair method through_triple correct wrong false_bits through0 through1 broken0 broken1",
        "score_hashes": "sha256",
    }
    for (label, header), items in zip(headers.items(), zip(*runs)):
        save(out / (label + ".tsv"), "contrast gap " + header, [r for run in items for r in run])
