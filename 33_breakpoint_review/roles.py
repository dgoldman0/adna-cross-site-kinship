"""Audit the order of the additional people in a parent–child quartet."""
from itertools import product
import numpy as np
from genetic_kinship.copies import FAMILY, TRIPLE, PAIR, coefficients
from genetic_kinship import compare_copies
from ledger import check
from markers33 import pattern, reorder, sampled, sites, stream, table

SWAP = (0, 1, 3, 2)
OTHER = reorder(FAMILY, SWAP)
UNION = FAMILY + OTHER
N = 40


def patterns(states):
    return {a.tobytes() for a in coefficients(states).transpose(1, 0, 2)}


def structure():
    base, other = patterns(FAMILY), patterns(OTHER)
    check(patterns(UNION) == patterns(reorder(UNION, SWAP)), "Union depends on order")
    # Changing the target copy for a single match has no effect without phase.
    iso = (("AB", "CD", "AE"), ("AB", "CD", "BE"))
    both = (("AB", "AC", "AD"), ("AB", "AC", "BD"))
    check(len(patterns(iso)) == 1 and len(patterns(both)) == 2, "Phase symmetry")
    return dict(assignments=len(FAMILY), distinct=len(base), shared=len(base & other),
                union=len(base | other), unphased_equivalent=1, overlap_distinct=1)


def independent(states, f):
    """Sum the genotypes of all founder copies, then marginalize the sampled alleles."""
    m = len(states[0])
    out = np.zeros((2**m, len(states)))
    for j, state in enumerate(states):
        alleles = sorted(set("".join(state)))
        for genotype in product((0, 1), repeat=len(alleles)):
            lookup = dict(zip(alleles, genotype))
            a = sum(genotype)
            prob = f**a * (1-f)**(len(alleles)-a)
            dist = np.ones(1)
            for x, y in state:
                p = (lookup[x]+lookup[y])/2
                dist = np.r_[dist*(1-p), dist*p]
            out[:, j] += prob*dist
    return out


def audit():
    detail = structure()
    for states in (PAIR, TRIPLE, FAMILY, OTHER):
        for f in (.1, .5, .87):
            p = independent(states, f)
            np.testing.assert_allclose(table(states, np.array([f]))[:, :, 0],
                                       np.log(p/p[:, :1]), atol=1e-12, rtol=0)
    rng = stream("api")
    n = 120
    obs = dict(chrom=np.ones(n, int), bp=10+np.arange(n), cm=np.arange(n)/10,
               zeros=rng.integers(8, 20, n), ones=rng.integers(8, 20, n),
               calls=rng.integers(2, size=(n, 4)), tv=np.arange(n)%3 == 0)
    compared = compare_copies(obs, [(1, 0, 12)], parent_child=True)["assignments"][0]
    for r in compared:
        cols = [int(k)-1 for k in r["columns"].split(",")]
        states = {2: PAIR, 3: TRIPLE, 4: FAMILY}[len(cols)]
        selected = obs["tv"] == (r["markers"] == "tv")
        code = pattern(obs["calls"][selected][:, cols].T[None])[0]
        freq = ((obs["ones"]+.5)/(obs["zeros"]+obs["ones"]+1))[selected]
        j = states.index(tuple(r["assignment"].split("/")))
        score = table(states, freq)[code, j, np.arange(len(freq))].sum()
        check(abs(score-r["log_ratio"]) < 6e-9, "API comparison")
    return dict(**detail, api_rows=len(compared))


def margin(scores, states):
    yes = np.array([all("T" in v for v in row) for row in states])
    return np.column_stack([scores[:, select].max(axis=1) for select in (yes, ~yes)])


def direction(x):
    return np.sign(np.round(x[:, 0]-x[:, 1], 8))


def quartet(key, w, start, stress):
    ix = sites(w, 4, start, start+8, stress)
    f, tv = w.f[ix], w.tv[ix]
    # True third and fourth participants have different possible roles.
    rng = stream(key, "roles", stress)
    size = 2*N, len(ix)
    t, u, m, v, x = rng.random((5, *size)) < f
    fourth = np.vstack((t[:N], m[N:]))
    calls = np.stack([sampled(rng, p, q, stress)
                      for p, q in [(t, u), (t, m), (t, v), (fourth, x)]], axis=1)
    results = []
    for label, sel in [("ts", ~tv), ("tv", tv)]:
        codes = pattern(calls[:, :, sel])
        swap = pattern(calls[:, SWAP, :][:, :, sel])
        values = table(FAMILY, f[sel])
        idx = np.arange(int(sel.sum()))
        def fit(code):
            return np.column_stack([values[code, i, idx].sum(axis=1) for i in range(len(FAMILY))])
        a = margin(fit(codes), FAMILY)
        b = margin(fit(swap), FAMILY)
        union = np.maximum(a, b)
        # Evaluate the complete union with original calls to check column remapping.
        alt = table(OTHER, f[sel])
        aligned = margin(np.column_stack([alt[codes, i, idx].sum(axis=1)
                                          for i in range(len(OTHER))]), OTHER)
        np.testing.assert_allclose(b, aligned, atol=1e-8, rtol=0)
        np.testing.assert_allclose(union, np.maximum(aligned, a), atol=1e-8, rtol=0)
        for truth, sl, sign in (("shared", slice(0, N), 1), ("other", slice(N, 2*N), -1)):
            first, second, combined = [direction(r[sl]) for r in (a, b, union)]
            delta = np.abs((a[sl, 0]-a[sl, 1])-(b[sl, 0]-b[sl, 1]))
            results.append(dict(key=key, stress=stress, markers=label, truth=truth, trials=N,
                                observed=int(sel.sum()), margin_changed=int((delta > 1e-8).sum()),
                                sign_changed=int((first != second).sum()),
                                reversed=int((first*second < 0).sum()),
                                a_correct=int((first == sign).sum()),
                                b_correct=int((second == sign).sum()),
                                union_correct=int((combined == sign).sum()),
                                union_tied=int((combined == 0).sum())))
    return results
