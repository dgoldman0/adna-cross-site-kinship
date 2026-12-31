"""Synthetic checks for Study 89. No external datasets required."""
import unittest

import numpy as np

from evaluate import decision, exchange, rank
from profiles import (AppendRidge, affinity, assign_roles, comparisons, concordance,
                      fit_ridge, pairs, rank_weights, regularize, weights)


class Tests(unittest.TestCase):
    def test_disjoint(self):
        # First and second have no common states but all their histories agree.
        hits = np.array([[1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0], [0, 0, 0, 0, 1, 1]])
        v = weights(hits, np.arange(6))
        geo = np.array([[1., 0.]]*4 + [[0., 1.]]*2)
        def score(x):
            m = v @ x
            return affinity(m[:1], m[1:])
        np.testing.assert_allclose(score(geo), [1, 0])
        np.testing.assert_allclose(score(geo[[0, 1, 4, 5, 2, 3]]), [0, 1])

    def test_empty_and_multiple(self):
        np.testing.assert_allclose(weights(np.array([[1, 1, 1], [0, 0, 0]]), np.array([1, 1, 2])),
                                   [[.25, .25, .5], [0, 0, 0]])
        m = regularize(np.array([[0., .1]]), np.array([[0, 40]]), np.array([.1]), np.array([20, 20]))
        np.testing.assert_allclose(m, [[.5, .5]])

    def test_sites(self):
        sites = np.array(["a", "a", "b", "c", "c", ""])
        train = np.array([True, False, True, True, True, True])
        roles = assign_roles(sites, train)
        self.assertEqual(list(roles[:2]), ["excluded", "evaluation"])
        self.assertEqual(roles[3], roles[4])
        self.assertEqual(roles[5], "excluded")

    def test_eligible(self):
        hits = np.array([[1, 1, 0, 0], [0, 0, 1, 1], [1, 0, 0, 1], [0, 0, 1, 1]], bool)
        d = dict(hit=hits, role=np.array(["test"]*4), breadth=np.repeat(2, 4),
                 first=np.array([500, -100, -200, 0.]), last=np.array([600, 0, 0, 1.]),
                 site=np.array(["a", "b", "c", "d"]), local=np.arange(4),
                 overlap=np.full((2, 4, 4), 2000))
        i, j, flow = pairs(d, "test", 2)
        self.assertEqual((i.tolist(), j.tolist()), ([0], [1]))
        self.assertEqual(flow["separated"], 2)
        d["overlap"][1, 0, 1] = 1999
        self.assertEqual(pairs(d, "test", 2)[2]["assessable"], 0)
        d["last"][1] = np.nan
        self.assertEqual(pairs(d, "test", 2)[2]["disjoint"], 0)

    def test_comparisons(self):
        s = np.array(list("abbcdd"))
        i, j = np.zeros(5, int), np.arange(1, 6)
        y = np.arange(5)
        l, r, ids = comparisons(i, j, s, y)
        self.assertEqual(len(ids), 8)
        self.assertTrue(np.all(s[j[l]] != s[j[r]]))
        self.assertTrue(np.all(concordance(y*0, y, l, r) == .5))
        self.assertTrue(np.all(concordance(y, y, l, r) == 1))
        self.assertTrue(np.all(concordance(-y, y, l, r) == 0))
        self.assertFalse(len(comparisons(i, j, s, y*0)[0]))
        np.testing.assert_allclose(rank_weights(np.array([1, 1, 2, 3]), s), [.125, .125, .25, .5])

    def test_peak_and_decision(self):
        peak = np.array(list("aaabbbc"))
        order = exchange(peak, np.random.default_rng(21))
        self.assertEqual(sorted(order), list(range(len(peak))))
        self.assertTrue(np.all(peak[order] == peak))
        p = dict(queries=14, later_sites=8, earlier_sites=10, ancestry=.65, gain=.02)
        controls = [dict(gain=0.)]*999
        self.assertEqual(decision(p, 100, [dict(gain=.01)], controls)["status"], "advantage")
        self.assertEqual(decision(p, 100, [dict(gain=-.01)], controls)["status"], "advantage_not_demonstrated")
        self.assertEqual(decision(p, 99, [dict(gain=.01)], controls)["status"], "insufficient_support")

    def test_country_and_missing(self):
        d = dict(site=np.arange(6), country=np.array(list("aabcde")))
        i, j = np.zeros(5, int), np.arange(1, 6)
        pred = {name:-j for name in ("ancestry","truth","variants","baseline","place","history","raw_profile")}
        main = rank(d, i, j, pred, i == 0, True)[0]
        self.assertEqual(main["comparisons"], 4)
        self.assertEqual(main["baseline"], 1.)
        empty = rank(d, i, j, pred, i == 1, True)[0]
        self.assertTrue(np.isnan(empty["gain"]))

    def test_adjustment(self):
        rng = np.random.default_rng(9)
        x = np.c_[rng.normal(size=(200, 4)), np.ones(200)]
        z = rng.normal(size=(200, 2))
        y = x[:, 0]*3 + x[:, 1] + z[:, 0]*.5
        model = AppendRidge(x[:100], y[:100], x[100:])
        full = model.predict(z[:100], z[100:])
        X = np.c_[x, z]
        np.testing.assert_allclose(full, fit_ridge(X[:100], y[:100], X[100:]), atol=1e-11)
        self.assertLess(np.mean((y[100:]-full)**2), .001)
        self.assertGreater(np.mean((y[100:]-model.original)**2), .1)
        np.testing.assert_allclose(model.original,
                                   model.predict(np.ones((100, 1)), np.ones((100, 1))))


if __name__ == "__main__":
    unittest.main()
