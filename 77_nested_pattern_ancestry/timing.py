"""Separate contact-time comparison. Ages are withheld from the matched evaluation sets."""

import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from observations import Bank, sample
from sources import four, save, versions


def simulate(i):
    age = [5, 10, 20][i % 3]
    g, f, t, r = bank.simulate(i, 20, age)
    choose = sample(r, f[1], 8)
    obs = g[1, choose]
    ix = r.choice(len(bank.d["mask"]), 8, replace=False)
    x = np.where(r.integers(2, size=obs[:, 0].shape), obs[:, 0], obs[:, 1])
    x ^= r.random(x.shape) < 0.005
    x[~bank.d["mask"][ix]] = -1
    p = bank.states(x, True, len(bank.keys))[:, parent]
    mu, sd, _ = bank.norm[True]
    z = (p - mu[parent]) / sd[parent]
    ii, jj = np.triu_indices(16, 1)
    pairs = z[:, ii] * z[:, jj]
    avg = lambda y: np.nansum(y, 0) / np.maximum(1, np.isfinite(y).sum(0))

    def joint(u):
        return avg(avg(u.T))

    quartet = (ii < 4) & (jj < 4)
    rest = ii >= 4
    cross = (ii < 4) & (jj >= 4)
    pc = bank.covariates(x, True)[:, :11]
    # Compare source-controlled models including an oracle for ancestry tract length.
    features = [
        np.r_[pc.mean(0), (pc**2).mean(0)],
        [t[1, 0]],
        [t[1, 3]],
        avg(np.where(x[:, cols] < 0, np.nan, x[:, cols])),
        np.r_[avg(p), np.isfinite(p).mean(0)],
        [joint(pairs)],
        [joint(pairs[:, quartet])],
        [joint(pairs[:, rest]), joint(pairs[:, cross])],
        avg(pairs),
    ]
    return [i, age, t[1, 0], t[1, 3]], features


def match(info):
    # Independent replicated triples within each split, without replacement.
    pool = [list(np.where(info[:, 1] == y)[0]) for y in [5, 10, 20]]
    triples = []
    for group in pool:
        group.sort(key=lambda i: (info[i, 2], i))
    while all(pool):
        ids = [g[0] for g in pool]
        a = info[ids, 2]
        if np.ptp(a) <= 0.02:
            triples.append(ids)
            for g in pool:
                g.pop(0)
        else:
            pool[np.argmin(a)].pop(0)
    return np.array(triples).ravel()


def ridge(x, y, nfit, ntrain):
    def predictions(n):
        train = x[:n]
        z = (x - train.mean(0)) / np.maximum(train.std(0), 1e-6)
        K = z @ z[:n].T
        target = y[:n] - y[:n].mean()
        return np.array(
            [
                y[:n].mean() + K[n:] @ np.linalg.solve(K[:n] + lam * np.eye(n), target)
                for lam in [0.1, 1, 10, 100]
            ]
        )

    tune = predictions(nfit)[:, : ntrain - nfit]
    k = np.abs(tune - y[nfit:ntrain]).mean(1).argmin()
    return predictions(ntrain)[k], [0.1, 1, 10, 100][k]


def main():
    global bank, parent, cols
    versions()
    t = time.monotonic()
    path, out = map(Path, sys.argv[1:3])
    bank = Bank(path, "europe")
    pat = bank.info["patterns"]
    parent = [
        bank.keys.index(v) for v in pat[four.GROUP] + sorted(set(pat[four.PARENT]) - set(pat[four.GROUP]))
    ]
    cols = np.unique(np.concatenate([bank.models[j].cols for j in parent]))
    with mp.get_context("fork").Pool(int(sys.argv[3])) as pool:
        a, b = zip(*pool.map(simulate, range(96, 3168), chunksize=6))
    a = np.array(a)
    parts = [match(a[l:r]) + l for l, r in [(0, 768), (768, 1536), (1536, 3072)]]
    ids = np.concatenate(parts)
    nfit = len(parts[0])
    ntrain = nfit + len(parts[1])
    models = {
        "ancestry": [0],
        "known_fraction": [0, 1],
        "tracts": [0, 1, 2],
        "alleles": [0, 1, 2, 3],
        "states": [0, 1, 2, 3, 4],
        "whole": [0, 1, 2, 3, 4, 5],
        "quartet": [0, 1, 2, 3, 4, 6],
        "nested": [0, 1, 2, 3, 4, 5, 6, 7],
        "pairs": [0, 1, 2, 3, 4, 8],
        "observable_alleles": [0, 3],
        "observable_states": [0, 3, 4],
        "observable_whole": [0, 3, 4, 5],
        "observable_quartet": [0, 3, 4, 6],
        "observable_nested": [0, 3, 4, 5, 6, 7],
        "observable_pairs": [0, 3, 4, 8],
    }
    y = a[ids, 1]
    rng = np.random.default_rng(77001)
    control = rng.permuted(y.reshape(-1, 3), axis=1).ravel()
    rows = []
    detail = []
    for label, target in [("true", y), ("permuted", control)]:
        loss = []
        for k, which in models.items():
            x = np.array([np.concatenate([np.atleast_1d(b[i][h]) for h in which]) for i in ids])
            pred, lam = ridge(x, target, nfit, ntrain)
            ae = np.abs(pred - target[ntrain:])
            loss.append(ae.reshape(-1, 3).mean(1))
            for j, i in enumerate(parts[2]):
                detail.append(
                    [
                        label,
                        k,
                        j // 3,
                        int(a[i, 0]),
                        int(target[ntrain + j]),
                        round(a[i, 2], 8),
                        round(a[i, 3], 8),
                        round(pred[j], 8),
                    ]
                )
            rows.append([label, k, lam, *[len(v) // 3 for v in parts], round(ae.mean(), 6)])
        d = np.stack(loss, 1)
        samples = rng.multinomial(len(d), np.full(len(d), 1 / len(d)), 10000) @ d / len(d)
        for j, row in enumerate(rows[-len(models) :]):
            base = [0, 1, 2, 3, 4, 8] if j < 9 else [0, 9, 10, 14]
            gain = samples[:, base].min(1) - samples[:, j]
            row.extend(
                [
                    round(np.mean(d, 0)[base].min() - d[:, j].mean(), 6),
                    *np.quantile(gain, [0.025, 0.975]).round(6),
                ]
            )
    save(
        out / "recency.tsv",
        "labels method penalty fit_sets tuning_sets test_sets mae_gen gain_gen lower upper",
        rows,
    )
    save(
        out / "age_predictions.tsv",
        "labels method matched_set index generations fraction tract_cm prediction",
        detail,
    )
    matched = set(ids)
    save(
        out / "age_pool.tsv",
        "index age source_fraction tract_cm retained",
        [[int(q[0]), int(q[1]), *q[2:].round(9), int(i in matched)] for i, q in enumerate(a)],
    )
    print("time-depth", time.monotonic() - t, flush=True)


if __name__ == "__main__":
    main()
