"""Independent numerical checks on the study-local adapters."""
from itertools import combinations, permutations, product
import unittest
import numpy as np

from boundary import BINS, CUTS, optimum, choose
from carriers import trace, classify
from markers33 import by_bin, stream, subset_states, table
from roles import audit
from spacing import check_integral, choices


class Checks(unittest.TestCase):
    def test_probabilities_and_api(self):
        self.assertEqual(audit(), dict(assignments=45, distinct=41, shared=26, union=56,
                                       unphased_equivalent=1, overlap_distinct=1, api_rows=186))

    def test_exhaustive_boundaries(self):
        rng = stream("exhaustive")
        for pair in (False, True):
            k = 2 if pair else 9
            ts, tv = rng.normal(size=(2, 3, k, BINS))
            fit = optimum(ts, tv, pair)
            paths = ([(1, 0), (0, 1), (1, 0, 1)] if pair else
                     [(2, 3), (3, 2), (2, 0, 3), (2, 1, 3), (2, 5, 3)])
            for row in range(3):
                for col, path in enumerate(paths, 1):
                    def total(x, a, b):
                        return (x[row, path[0], :a].sum() + x[row, path[1], a:b].sum()
                                + x[row, path[-1], b:].sum())
                    cuts = ((a, b) for a, b in combinations(CUTS, 2) if b-a >= 2)
                    if len(path) == 2:
                        cuts = ((a, a) for a in CUTS)
                    best, l, r = max((total(ts, a, b), a, b) for a, b in cuts)
                    self.assertAlmostEqual(best, fit["ts"][row, col])
                    self.assertAlmostEqual(total(tv, l, r), fit["tv"][row, col])
                    self.assertEqual((fit["left"][row, col], fit["right"][row, col]), (l, r))

    def test_known_changes(self):
        x = np.zeros((5, 9, BINS))
        for i, state in enumerate([2, None, 0, 1, 5]):
            x[i, 2, :35] = 10
            x[i, 3, 35 if state is None else 53:] = 10
            if state is not None:
                x[i, state, 35:53] = 10
        x[0] = 0
        x[0, 2] = 10
        fit = optimum(x, x)
        label, clear, l, r, *_ = choose(fit, True)
        self.assertEqual(list(label), ["constant", "switch", "gap", "common", "opposite"])
        self.assertTrue(clear.all())
        self.assertTrue((l[1:] == 8.75).all() and (r[2:] == 13.25).all())
        self.assertFalse(choose(fit, False)[1].any())

    def test_all_small_paths(self):
        rng = stream("brute paths")
        for k in (3, 4):
            sets, _ = subset_states(k)
            codes = [sum(2**i for i in s) for s in sets]
            values = rng.integers(-4, 6, (6, len(sets), 3)).astype(float)
            labels, lengths, best = trace(values, sets)
            paths = [p for p in product(range(len(sets)), repeat=3)
                     if all(set(sets[b]) <= set(sets[a]) for a, b in zip(p, p[1:]))]
            for row, scores in enumerate(values):
                totals = [sum(scores[s, j]-4*(s != prev) for j, (prev, s) in
                              enumerate(zip((len(sets)-1,)+p, p))) for p in paths]
                self.assertEqual(max(totals), best[row])
                valid = [p for p, v in zip(paths, totals) if v == best[row]]
                length = 0
                for j in range(3):
                    group = {p[j] for p in valid}
                    label = codes[next(iter(group))] if len(group) == 1 else -1
                    self.assertEqual(label, labels[row, j])
                    fractions = [len(sets[z])*(len(sets[z])-1)/(k*(k-1)) for z in group]
                    length += .25*(max(fractions)+min(fractions))
                self.assertAlmostEqual(length, lengths[row])

    def test_order_and_known_subset(self):
        sets, states = subset_states(4)
        # Data on all patterns, including a tied gap and multiple simultaneous exits.
        rng = stream("permutations")
        freq = rng.uniform(.1, .9, 100)
        bits = rng.integers(2, size=(10, 4, len(freq)))
        bins = np.arange(len(freq))//10
        scores = table(states, freq)
        for order in permutations(range(4)):
            code = sum(bits[:, old] << i for i, old in enumerate(order))
            raw = by_bin(scores, code, bins, 10)
            labels, length, best = trace(raw, sets)
            mapped = sum(((labels >> i) & 1) << j for i, j in enumerate(order))
            mapped[labels < 0] = -1
            if order == (0, 1, 2, 3):
                expected = mapped, length, best
            np.testing.assert_array_equal(expected[0], mapped)
            np.testing.assert_allclose(expected[1:], (length, best), rtol=0, atol=1e-8)
        x = np.full((1, len(sets), 5), -10.)
        for i, group in enumerate([(0, 1, 2, 3), (0, 1, 2), (0, 2), (), ()]):
            x[0, sets.index(group), i] = 10
        self.assertEqual(trace(x, sets)[0].tolist(), [[15, 7, 5, 0, 0]])

    def test_spacing_and_ties(self):
        check_integral()
        d = np.array([0., .01, .02, .02, .03, .04, .08])
        self.assertEqual(choices(d, 0)[1].tolist(), [0, 2, 5, 6])
        self.assertEqual(choices(d, 1)[1].tolist(), [0, 5])
        self.assertEqual(classify(np.ones(200), None), (1., 0, 100, 0, 100))


if __name__ == "__main__":
    unittest.main()
