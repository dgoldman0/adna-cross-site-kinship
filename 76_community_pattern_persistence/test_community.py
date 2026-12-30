"""Numerical and design controls for the two simulations."""
import unittest

import numpy as np

import communities as c
import observe as o
from prepare import pack


class Inheritance(unittest.TestCase):
    def test_rates(self):
        rates = c.switch_rates(np.array([1, 1, 1, 2]), np.array([0., 0., 10., 0.]))
        x = np.zeros((1, 2, 4), np.int8)
        x[0, 1] = 3
        z = c.gametes(x, np.zeros(100000, int), rates, c.stream(10001, 1))
        self.assertTrue(np.array_equal(z[:, 0], z[:, 1]))
        self.assertTrue(np.isin(z, [0, 3]).all())
        self.assertAlmostEqual((z[:, 1] != z[:, 2]).mean(), (1-np.exp(-.2))/2, delta=.005)
        self.assertAlmostEqual((z[:, 2] != z[:, 3]).mean(), .5, delta=.006)

    def test_independent_assortment(self):
        x = np.zeros((2, 2, 4), np.int8)
        x[0, 1, :2] = 1
        x[1, 1, 2:] = 1
        n = 100000
        z = c.gametes(x, np.tile([0, 1], n), np.full(4, .5), c.stream(10002, 1))
        one = (z[::2].sum(axis=1) >= 2).mean()
        both = (z.reshape(n, 8).sum(axis=1) >= 2).mean()
        self.assertAlmostEqual(one, .25, delta=.006)
        self.assertAlmostEqual(both, .6875, delta=.006)

    def test_assembly(self):
        f = np.zeros((2, 3, 4), bool)
        f[:, :, 0] = True
        m = np.roll(f, 1, axis=-1)
        child = f | m
        f[1] = child[1]
        child[1] = False
        np.testing.assert_array_equal(c.transmission(child, f, m), [[1, 0, 1, 1, 1, 1]]*3)

    def test_rules(self):
        fam = c.families_of_children(c.stream(10000, 0))
        self.assertEqual(np.bincount(fam).tolist().count(4), 4)
        for r in c.STABLE:
            mate = c.pair(r, fam, np.zeros(80), c.stream(10000, 1))
            self.assertEqual(len(set(mate)), 40)
            self.assertTrue(np.all(fam[:40] != fam[mate]))
            site, target = c.SITES[:40], c.SITES[mate]
            if r == "isolated":
                np.testing.assert_array_equal(site, target)
            if r == "exogamy":
                np.testing.assert_array_equal(site ^ 1, target)
            if r == "neighbours":
                self.assertEqual((site == target).sum(), 32)
                self.assertTrue(np.all((site-target) % 4 != 2))

    def test_branches(self):
        rng = c.stream(10003, 0)
        d = dict(founders0=np.arange(40), founders1=np.arange(40, 80),
                 migrants0=np.arange(80, 100), migrants1=np.arange(100, 120),
                 gt=rng.integers(2, size=(120, 2, 104), dtype=np.int8),
                 rates=np.full(104, .5), bg=np.arange(96, 104),
                 focal=np.arange(96).reshape(12, 8), target=np.ones((12, 8)))
        sims = dict(c.histories(d, 10003))
        for before, after in c.SWITCHES:
            a, b = sims[before], sims[f"{before}_to_{after}"]
            for j in range(10):
                self.assertIs(a[j], b[j])
            self.assertFalse(np.array_equal(a[10].genotypes, b[10].genotypes))
        with self.assertRaises(ValueError):
            c.founders(dict(d, migrants0=np.arange(20)), 10003)


class Observation(unittest.TestCase):
    def test_coverage(self):
        d = dict(focal=np.arange(96).reshape(12, 8), target=np.ones((12, 8)),
                 lookup=np.tile(np.arange(6561, dtype=float), (12, 1)))
        d["lookup"][:, 0] = np.nan
        obs = np.full((2, 96), -1, dtype=np.int8)
        obs[0, :8] = 1
        p, x = o.member_scores(obs, d)
        self.assertEqual(p[0, 0], 6560)
        self.assertEqual(x[0, 0], 1.)
        self.assertTrue(np.isnan(p[1]).all() and np.isnan(x[1]).all())
        self.assertTrue(np.isnan(o.excess(np.ones((7, 12)))).all())
        np.testing.assert_array_equal(pack(np.array([[0, 1, 2, 3, 0]], np.uint8)), [[27, 63]])

    def test_covariance(self):
        x = c.stream(10004, 1).normal(size=(48, 12))
        x[0, ::2] = np.nan
        for i, measured in enumerate(o.excess(x)):
            expected = []
            for j, k in zip(c.PA, c.PB):
                a, b = x[:, 4*i+j], x[:, 4*i+k]
                ok = np.isfinite(a+b)
                expected.append(np.cov(a[ok], b[ok])[0, 1])
            self.assertAlmostEqual(measured, np.mean(expected))

    def test_no_future_births(self):
        rng = c.stream(10005, 2)
        t = np.repeat(np.arange(1, 21), 20)
        x = rng.random((len(t), 12))
        pc = rng.random(len(t))
        assign = t.copy()
        assign[t > 11] = 11
        a = o.contrasts(t, assign, x, x, pc, pc, pc)
        x[t > 11] *= 10
        b = o.contrasts(t, assign, x, x, pc, pc, pc)
        np.testing.assert_allclose(a[0], b[0])
        self.assertNotEqual(a[1, 2], b[1, 2])


class Detection(unittest.TestCase):
    def test_stopping_and_isolation(self):
        from summarize import calibrate, crossing, first
        x = c.stream(10007, 0).normal(size=(640, 6))
        ref = calibrate(x)
        x[384:] += 1e5
        for a, b in zip(ref, calibrate(x)):
            np.testing.assert_equal(a, b)
        y = np.full((3, 6), np.nan)
        y[1, 2] = 100
        y[2, 5] = 100
        np.testing.assert_equal(first(crossing(y, ref)), [0, 4, 10])
        self.assertLessEqual(crossing(x[128:384], ref)[:, -1].mean(), .025)

    def test_template_assignment(self):
        d = dict(site=np.repeat(np.arange(4), [52, 102, 318, 304]),
                 intervals=np.zeros((776, 1, 2)))
        slots, true, dates, priority = o.template_draw(d, 10000)
        self.assertEqual(len(np.unique(slots)), 776)
        np.testing.assert_equal(true, dates)
        np.testing.assert_equal(np.sort(priority), np.arange(776))


if __name__ == "__main__":
    unittest.main()
