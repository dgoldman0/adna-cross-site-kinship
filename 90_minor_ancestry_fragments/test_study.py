"""Study 90 mechanical controls, with no external archive."""
import unittest

import numpy as np
from fragments import (balance, bootstrap, circular_sums, combine, complete, extent,
                       select, site_table, starts, weak, win)


class Tests(unittest.TestCase):
    def test_weak(self):
        np.testing.assert_array_equal(weak(np.array([np.nan, 0., .04, -.11, .90, 1.15])),
                                      [False, False, False, True, True, False])
        self.assertTrue(weak(-np.log(1.1)))
        self.assertFalse(weak(np.log(3.)))

    def test_sign_and_two(self):
        rng = np.random.default_rng(20)
        x = rng.normal(size=(500, 2))
        n, pooled, best, single = combine(x)
        np.testing.assert_array_equal(n, 2)
        np.testing.assert_array_equal(pooled, best)
        np.testing.assert_allclose(combine(-x)[1], 1-pooled)
        np.testing.assert_allclose(combine(-x)[3], 1-single)
        self.assertEqual(win(0.), .5)
        self.assertEqual(combine(np.zeros(4))[0], 0)

    def test_reversal(self):
        x = np.array([[-.8, .6, .5], [.8, -.6, -.5], [.2, .3, .4]])
        _, pooled, best, _ = combine(x)
        np.testing.assert_array_equal(pooled, [1., 0., 1.])
        np.testing.assert_array_equal(best, [0., 1., 1.])
        _, p, b, _ = combine(np.array([[.4, -.4, 0.]]))
        self.assertEqual((p[0], b[0]), (.5, 1.))

    def test_planted(self):
        # Each weak observation points to the true source with probability 0.7.
        rng = np.random.default_rng(90)
        x = np.where(rng.random((10000, 5)) < .7, .6, -.6)
        _, pooled, best, _ = combine(x)
        self.assertGreater(pooled.mean()-best.mean(), .1)
        self.assertGreater(pooled.mean(), .80)

    def test_reuse(self):
        ev = [dict(chrom=c, state=k, raw=v) for c, k, v in (
            (1, "b", .6), (1, "a", -.6), (1, "c", .2), (2, "d", np.nan),
            (3, "e", -1.25), (4, "f", .8))]
        self.assertEqual([e["state"] for e in select(ev, "raw")], ["a", "f"])
        self.assertEqual(select([], "raw"), [])

    def test_wrap_and_ends(self):
        self.assertAlmostEqual(extent(.92, .01, .04), .12)
        self.assertGreater(extent(.03, .02, .04), 1)
        coords = np.array([0., .125, .25, .375, .5, .75, .875])
        x = np.arange(7)[None, :]
        s = np.array([[.875, .125, .75, 0.]])
        observed = circular_sums(x, coords, s, .25)
        np.testing.assert_equal(observed, [[6, 3, 11, 1]])
        a = starts(1, 4)
        np.testing.assert_equal(a, starts(1, 4))
        self.assertFalse(np.array_equal(a, starts(2, 4)))

    def test_sites(self):
        rows = [dict(pair="DE_CZ", side=i, site=s, pooled=v)
                for i, s, v in [(1, "a", 0), (1, "a", 0), (1, "b", 1), (-1, "c", 1)]]
        data = site_table(rows, ["pooled"])
        self.assertEqual(complete(data), ["DE_CZ"])
        self.assertFalse(complete(data, 2))
        self.assertAlmostEqual(balance(data, ["DE_CZ"])[0], .75)
        sample = bootstrap(data, ["DE_CZ"], np.random.default_rng(5))
        self.assertAlmostEqual(sample.mean(), .75, delta=.01)


if __name__ == "__main__":
    unittest.main()
