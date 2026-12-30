"""Known parent routes under the actual call masks of the eligible family cases."""

import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from adaptive_kinship.baselines import fit_logistic_ridge
from observations import Bank
from simulate import split
from sources import read, save, script, versions

communities = script(76, "communities")
CONDITIONS = ["local", "mixed", "related", "dropout", "reassembly", "broken", "decoy"]
RANKS = [*range(0, 100, 10), 95, 97.5, 99]


def masked_cases(path, b):
    cases = read(path / "candidates.tsv")
    rows = np.array([[int(row[k]) for k in ["g", "first", "second", "child"]] for row in cases])
    grid = np.load(path / "grid.npz")
    calls = np.load(path / "masks.npz")
    mask = np.zeros((len(rows), 4, b.length), bool)
    for ch in grid.files:
        cols = grid[ch][1].astype(int)
        use = np.flatnonzero(b.d["chrom"] == int(ch))
        pos = np.searchsorted(cols, b.d["cols"][use])
        assert (cols[pos] == b.d["cols"][use]).all()
        mask[:, :, use] = np.unpackbits(calls[ch][rows], axis=-1, count=len(cols))[:, :, pos]
    return mask


def avg(x):
    return np.nansum(x, axis=-1) / np.maximum(1, np.isfinite(x).sum(-1))


def score(x):
    # The same overlap and the same set of assignments must be observable for both candidates.
    a = x[:, 0, None] * x[:, 1:3]
    c = x[:, 3, None] * x[:, 1:3]
    a = np.where(np.isfinite(a).all(1, keepdims=True), a, np.nan)
    c = np.where(np.isfinite(c).all(1, keepdims=True), c, np.nan)
    return a, c


def assignment(a, c):
    def part(x, m):
        n = np.isfinite(x).astype(float) @ m.T
        return np.where(n >= 2, (np.nan_to_num(x) @ m.T) / np.maximum(n, 1), -np.inf)

    left = part(a, M[:, 0])
    right = part(c, M[:, 1])
    ok = np.isfinite(left) & np.isfinite(right)
    valid = ok.any(2)

    def top(l, r):
        return np.where(valid, np.where(ok, np.minimum(l, r), -np.inf).max(2), np.nan)

    return [avg(a), avg(c), top(left, right), top(left, right[:, ::-1])]


def simulate(arg):
    condition, batch = arg
    n = 64
    r = np.random.default_rng([79001, condition, batch])
    d = bank.d
    name = CONDITIONS[condition]
    ix = np.array([r.choice(d["pool0"], 7, replace=False) for _ in range(n)])
    if name == "mixed":
        ix[:, 2] = r.choice(d["pool1"], n)
    # Carry public founder and copy identifiers in the high bits through each meiosis.
    g = d["gt"][ix] | (np.arange(14, dtype=np.int8).reshape(1, 7, 2, 1) << 1)

    def gametes(x):
        return communities.gametes(x, np.arange(n), rates, r)

    def birth(a, b):
        return np.stack([gametes(a), gametes(b)], 1)

    gp = g[:, 0]
    parent = birth(gp, g[:, 1])
    other = birth(g[:, 1], g[:, 2]) if name == "related" else g[:, 2]
    child = birth(parent, other)
    if name == "reassembly":
        # Independent reassembly of observed grandparent alleles at disjoint chromosomes
        # via an unrelated second parental copy, with ordinary inheritance at each locus.
        other = birth(g[:, 3], g[:, 4])
        child = birth(parent, other)
    if name == "broken":
        gp = g[:, 3]
    if name == "decoy":
        parent, other = g[:, 5], g[:, 6]
    # Count whether none, some or all of the retained positions on the child's
    # copy came from the sampled grandparent. This tracks origin at the markers.
    members = bank.info["patterns"]["hpat_a23560e85d63"]
    origins = []
    for key in sorted(members, key=lambda k: bank.info["terms"][k]["chrom"]):
        cols = bank.models[bank.keys.index(key)].cols
        source = child[:, 0, cols] >> 2
        actual = (source == 0) if name != "broken" else (source == 3)
        origins.append(np.where(actual.all(1), 2, actual.any(1).astype(int)))
    origins = np.stack(origins, 1)
    which = r.integers(2, size=n)
    truth = np.stack([gp, parent, other, child], 1) & 1
    flip = which == 1
    truth[flip] = truth[flip][:, [0, 2, 1, 3]]
    view = r.integers(len(masks), size=n)
    mask = masks[view].copy()
    x = np.where(r.integers(2, size=mask.shape), truth[:, :, 0], truth[:, :, 1])
    x ^= r.random(x.shape) < 0.005
    if name == "dropout":
        mask &= r.random(mask.shape) < 0.5
    # Repeat after additional thinning of each candidate.
    outputs = []
    for j in range(2):
        if j:
            mask[:, 1:3] &= r.random(mask[:, 1:3].shape) < 0.5
        reads = np.where(mask, x, -1)
        flat = reads.reshape(-1, bank.length)
        p = bank.states(flat, True)
        mu, sd, beta = bank.norm[True]
        z = (p - mu[: p.shape[1]]) / sd[: p.shape[1]] - bank.covariates(flat, True) @ beta[:, : p.shape[1]]
        a, c = score(z.reshape(n, 4, -1))
        raw = np.where(reads >= 0, (reads - bank.center) / bank.scale, np.nan)
        vals = []
        for ix in [np.arange(bank.length), bank.bg, bank.focal]:
            vals += list(map(avg, score(raw[:, :, ix])))
        vals.extend(assignment(a, c))
        outputs.append(np.stack(vals, -1))
    return which, np.stack(outputs), view, origins


def threshold(x, y):
    high = x.max(-1)
    delta = np.abs(x[:, :, 0] - x[:, :, 1])
    guess = x.argmax(-1)
    null = high[-2:, 256:512]
    margins = delta[-2:, 256:512]
    best = (0, np.inf, np.inf)
    measured = null > -1e6
    for h in np.percentile(null[measured], RANKS):
        for m in np.percentile(margins[measured], RANKS):
            if ((null > h) & (margins > m)).sum(1).max() > 6:
                continue
            calls = (high > h) & (delta > m)
            correct = ((guess == y) & calls)[:-2, 256:512].sum()
            best = max(best, (correct, m, h))
    _, m, h = best
    return (high > h) & (delta > m), guess, h, m


def main():
    global bank, masks, M, rates
    versions()
    t = time.monotonic()
    path, out = map(Path, sys.argv[1:3])
    bank = Bank(path, "europe")
    masks = masked_cases(path, bank)
    rates = communities.switch_rates(bank.d["chrom"], bank.d["cm"])
    M = split(bank)[:48, 1]
    with mp.get_context("fork").Pool(int(sys.argv[3])) as pool:
        runs = pool.map(simulate, [(i, b) for i in range(len(CONDITIONS)) for b in range(16)])
    y, x, view, origins = map(np.array, zip(*runs))
    y = y.reshape(len(CONDITIONS), 1024)
    view = view.reshape(y.shape)
    origins = origins.reshape(*y.shape, 4)
    assert not origins[CONDITIONS.index("broken")].any()
    save(
        out / "inheritance.tsv",
        "trial seed chr5 chr6 chr7 chr12",
        [[c, i, *origins[j, i]] for j, c in enumerate(CONDITIONS) for i in range(512, 1024)],
    )
    x = x.transpose(1, 0, 2, 3, 4).reshape(2, len(CONDITIONS), 1024, 2, -1)
    report = []
    detail = []
    gains = []
    for scenario, z in zip(["measured", "half"], x):
        labels = (np.arange(2) == y[:, :, None]).astype(float)
        labels[-2:] = 0
        scores = {
            "genome": z[..., 0],
            "outside": z[..., 2],
            "additive": z[..., 4] + z[..., 5],
            "grandparent": z[..., 6],
            "separate": z[..., 6] + z[..., 7],
            "two_sides": z[..., 8],
            "swapped": z[..., 9],
        }
        for label, keys in [("ordinary", [0, 1, 2, 3, 4, 5, 6, 7]), ("augmented", list(range(9)))]:
            predictors = z[..., keys]
            valid = np.isfinite(predictors).all(3)
            w = np.ones_like(labels)
            w[:-2] /= len(CONDITIONS) - 2
            w[-2:] /= 2
            w *= 0.5
            train = valid & (np.arange(1024)[None, :, None] < 256)
            m = fit_logistic_ridge(predictors[train], labels[train], w[train])
            scores[label] = m.predict(np.nan_to_num(predictors).reshape(-1, len(keys))).reshape(labels.shape)
            scores[label][~valid] = np.nan
        success = {}
        for label, s in scores.items():
            ok = np.isfinite(s).all(2)
            call, guess, h, m = threshold(np.where(ok[:, :, None], s, -1e6), y)
            call &= ok
            hit = (guess == y) & call
            hit[-2:] = False
            success[label] = hit[:, 512:]
            for j, c in enumerate(CONDITIONS):
                q = call[j, 512:]
                n = hit[j, 512:].sum()
                nc = q.sum()
                report.append(
                    [
                        scenario,
                        c,
                        label,
                        512,
                        ok[j, 512:].sum(),
                        n,
                        nc - n,
                        512 - nc,
                        round(n / nc, 6) if nc else "NA",
                        round(h, 8),
                        round(m, 8),
                    ]
                )
                for k in range(512, 1024):
                    detail.append(
                        (
                            scenario,
                            c,
                            label,
                            k,
                            view[j, k],
                            y[j, k] if j < len(CONDITIONS) - 2 else -1,
                            int(guess[j, k]) if call[j, k] else -1,
                            *s[j, k].round(8),
                        )
                    )
        for j, c in enumerate(CONDITIONS[:-2]):
            r = np.random.default_rng([79001, 222, j])
            boot = r.multinomial(512, np.full(512, 1 / 512), 10000)
            diff = np.stack(
                [
                    success["augmented"][j].astype(int) - success[k][j]
                    for k in ["ordinary", "genome", "outside", "additive", "grandparent", "separate"]
                ],
                1,
            )
            ci = np.quantile((boot @ diff).min(1) / 512, [0.025, 0.975])
            gains.append([scenario, c, diff.sum(0).min(), *ci.round(6)])
    save(
        out / "benchmark.tsv",
        "mask trial method n usable correct incorrect abstain precision score_cut margin_cut",
        report,
    )
    save(out / "simulated.tsv", "mask trial method seed template truth selected score0 score1", detail)
    save(out / "gain.tsv", "mask trial extra lower upper", gains)
    print("pedigree time", time.monotonic() - t, flush=True)


if __name__ == "__main__":
    main()
