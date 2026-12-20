"""Supplemental checks registered after the first Saipan pedigree comparison."""
from hashlib import sha256
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

import toolkit
from pedigree_model import (CONDITIONS, RUNS, SEED, SIZE, aggregate, diploid, infer, models,
                            profiles, segments, simulate)

EXPECTED = dict(parent=["direct_1"], siblings=["full_1"],
                degree2or3=[f"{kind}_{d}" for kind in ("direct", "full", "half") for d in (2, 3)])


def matched_controls(pool, lib, g, controls, background, proxy, tables, scoring, expected=EXPECTED):
    features, vector, distances, tail = scoring
    prior = {(r["id1"], r["id2"], r["model"]): r for r in tables["controls"]}
    n = RUNS//2

    def evaluate(item):
        control, obs = item
        banks = np.stack([profiles(obs, h, 0., SEED+9+h) for h in range(3)])[None]
        results = []
        for idx, model in enumerate(models()):
            if model[0] not in expected[control["group"]]:
                continue
            values, _ = simulate(lib, g, banks, background, proxy, model, SEED+100+idx, single_only=True)
            sims = values[:, 0]*[.5, .5, 1., .5]
            coords = vector(sims)
            tree = cKDTree(coords[:n])
            calibration = np.sort(distances(tree, coords[n:]))
            observed = features(control)
            p = tail(calibration, distances(tree, vector([observed])))[0]
            lo, mid, hi = np.percentile(sims[:, 0], [5, 50, 95])
            old = prior[control["id1"], control["id2"], model[0]]
            results.append(dict(id1=old["id1"], id2=old["id2"], group=old["group"], model=model[0],
                                markers=len(obs.idx), nonempty=int((obs.counts > 0).sum()),
                                total8=observed[0], p05=round(lo, 3), median=mid, p95=round(hi, 3),
                                initial=old["tail"], tail=round(float(p), 7), compatible=int(p >= .05),
                                sha256=sha256(values.tobytes()).hexdigest()))
        return results
    tables["matched"] = [r for rows in pool.map(evaluate, controls) for r in rows]


def second_copy(obs, samples):
    """Compare two shared alleles to one. Both copies imply a single common genotype."""
    alt = SimpleNamespace(**vars(obs))
    prior = obs.matrix[1]
    joint = np.zeros_like(prior)
    for i in range(3):
        joint[i, i] = prior[i].sum(axis=0)
    alt.matrix = np.stack([prior, joint])
    alt.loglr = diploid(alt, *(sample.a[obs.idx] for sample in samples))
    alt.score = aggregate(alt, alt.loglr)
    return alt


def overlap_check(pool, lib, g, obs, samples, background, proxy, tables):
    main, tv = [second_copy(t, samples) for t in obs[:2]]
    primary, _ = infer(lib, g, obs[0].score)
    extra = {}
    for arm in CONDITIONS[:-1]:
        one = tv if arm == "tv" else main
        cost = {"cost8": 8, "cost12": 12}.get(arm, 10)
        path, summary = infer(lib, g, one.score, cost)
        calls = [f"{c}:{lo:.1f}-{hi:.1f}" for c, lo, hi, *_ in segments(g, path)]
        extra[arm] = dict(arm=arm, intervals=",".join(calls) or "none", **summary,
                          overlap=float((primary & path).sum()/2))
    tables["two_copy"] = list(extra.values())
    banks = np.zeros((4, 3, SIZE, g.size), np.float32)

    def generate(i):
        b, k = divmod(i, 3)
        banks[b, k] = profiles(tv if b == 2 else main, k, .003 if b == 1 else .01, SEED+i)
    list(pool.map(generate, range(9)))

    def test(job):
        idx, model = job
        out, truth = simulate(lib, g, banks, background, proxy, model, SEED+100+idx)
        previous = tables["transmission"][idx]
        for h, label in enumerate(("one", "two")):
            if round(float((truth[:, h]/g.size).mean()), 8) != previous["observed_"+label]:
                raise ValueError("Inheritance changed between analyses")
        result = []
        for h, arm in enumerate(CONDITIONS[:-1]):
            totals, longest = out[:, h, 0]/2, out[:, h, 3]/2
            detected = int(np.count_nonzero(totals))
            result.append(dict(arm=arm, model=model[0], replicates=RUNS, detected=detected,
                               rate=round(detected/RUNS, 7), median=float(np.median(totals)),
                               total_95=round(float(np.percentile(totals, 95)), 3),
                               longest_95=round(float(np.percentile(longest, 95)), 3),
                               at_least_total=int((totals >= extra[arm]["total8"]).sum()),
                               at_least_longest=int((longest >= extra[arm]["longest"]).sum()),
                               sha256=sha256(out[:, h].tobytes()).hexdigest()))
        return result
    tables["two_simulated"] = [r for rows in pool.map(test, enumerate(models())) for r in rows]
