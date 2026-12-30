"""Unit tests for Study 84 statistical, thinning, PL, shuffle, and phase-curve helpers."""

import unittest

import numpy as np
from common import binomial_pl_arrays, thin_reads
from evaluate import (
    compute_moments,
    fit_switch_curve,
    hap4_windows,
    score_hap4_communities,
)
from prepare import shuffle_single_within_community, shuffle_within_community


class GateUnitTests(unittest.TestCase):
    def test_binomial_pl(self):
        p0, p1, p2 = binomial_pl_arrays([0, 1, 0, 10, 5], [0, 0, 1, 0, 5], eps=0.005)
        self.assertEqual((p0[0], p1[0], p2[0]), (0, 0, 0))
        self.assertEqual((p0[1], p1[1], p2[1]), (0, 3, 23))
        self.assertEqual((p0[2], p1[2], p2[2]), (23, 3, 0))
        self.assertEqual(p0[3], 0)
        self.assertGreater(p1[3], 25)
        self.assertEqual(p1[4], 0)
        self.assertGreater(p0[4], 50)
        self.assertGreater(p2[4], 50)

    def test_nested_thinning(self):
        rng = np.random.default_rng(123)
        rc = rng.poisson(4.0, size=20000).astype(np.int16)
        ac = rng.poisson(2.0, size=20000).astype(np.int16)
        r2, a2 = thin_reads(rc, ac, 0.5, rng)
        r1, a1 = thin_reads(r2, a2, 0.5, rng)
        self.assertTrue(np.all((r1 <= r2) & (r2 <= rc)))
        self.assertTrue(np.all((a1 <= a2) & (a2 <= ac)))
        self.assertAlmostEqual(float(r2.mean()), 2.0, delta=0.05)
        self.assertAlmostEqual(float(a1.mean()), 0.5, delta=0.03)

    def test_within_community_shuffle_invariance(self):
        rng = np.random.default_rng(77)
        rc = rng.poisson(2.0, size=(32, 200)).astype(np.int16)
        ac = rng.poisson(1.0, size=(32, 200)).astype(np.int16)
        rs, as_ = shuffle_within_community(rc, ac, rng)
        self.assertFalse(np.array_equal(rc, rs))
        self.assertTrue(np.array_equal(rc.reshape(4, 8, -1).sum(1), rs.reshape(4, 8, -1).sum(1)))
        self.assertTrue(np.array_equal(ac.reshape(4, 8, -1).sum(1), as_.reshape(4, 8, -1).sum(1)))

        x1 = rng.integers(-1, 2, size=(32, 200), dtype=np.int8)
        xs = shuffle_single_within_community(x1, rng)
        self.assertFalse(np.array_equal(x1, xs))
        self.assertTrue(np.array_equal((x1 == 1).reshape(4, 8, -1).sum(1), (xs == 1).reshape(4, 8, -1).sum(1)))
        self.assertTrue(np.array_equal((x1 >= 0).reshape(4, 8, -1).sum(1), (xs >= 0).reshape(4, 8, -1).sum(1)))

    def test_exact_moments_and_independent_null(self):
        # Verify exact phased covariance identity on true phased haplotypes
        rng = np.random.default_rng(42)
        n_comm, n_p, n_s = 16, 8, 40
        gt = rng.integers(0, 2, size=(n_comm, n_p, 2, n_s)).astype(np.int8)
        # Plant perfect cis coupling on pair (0, 1) in community 0
        gt[0, :, :, 1] = gt[0, :, :, 0]
        dose = gt.mean(2)  # (16, 8, 40)
        orient = (gt[:, :, 0, :] - gt[:, :, 1, :]).astype(float)
        l = np.array([0, 2, 4])
        r = np.array([1, 3, 5])
        unph, ph = compute_moments(dose, orient, l, r)
        # Direct algebraic check on community 0, pair (0, 1)
        a0, a1 = gt[0, :, 0, 0], gt[0, :, 1, 0]
        b0, b1 = gt[0, :, 0, 1], gt[0, :, 1, 1]
        same_hap = 0.5 * np.mean(a0 * b0 + a1 * b1)
        d_s, d_t = dose[0, :, 0], dose[0, :, 1]
        cross = (d_s.sum() * d_t.sum() - (d_s * d_t).sum()) / (n_p * (n_p - 1))
        self.assertAlmostEqual(float(ph[0, 0]), float(same_hap - cross), places=12)
        # Independent pairs should average near 0 across many communities
        self.assertLess(abs(float(ph[:, 1:].mean())), 0.05)

    def test_switch_curve_recovery(self):
        d = np.array([0.03, 0.07, 0.15, 0.27, 0.42, 0.62, 0.87, 1.25, 1.75, 2.25])
        eps_true, rho_true = 0.04, 0.85
        c_obs = 0.5 + 0.5 * (1.0 - 2.0 * eps_true) ** 2 * np.exp(-2.0 * rho_true * d)
        weights = np.full_like(d, 1000.0)
        eps_hat, rho_hat, rmse = fit_switch_curve(d, c_obs, weights)
        self.assertAlmostEqual(eps_hat, eps_true, places=4)
        self.assertAlmostEqual(rho_hat, rho_true, places=4)
        self.assertLess(rmse, 1e-6)

    def test_hap4_null_zero_residual(self):
        rng = np.random.default_rng(999)
        cm = np.linspace(0.0, 2.0, 40)
        wins = hap4_windows(cm, 0.06, 0.44)
        self.assertGreater(len(wins), 3)
        for w in wins:
            span = cm[w[3]] - cm[w[0]]
            self.assertGreaterEqual(span, 0.06 - 1e-9)
            self.assertLessEqual(span, 0.44 + 1e-9)
        # Large sample with independent alleles -> mean residual near 0
        gt = rng.integers(0, 2, size=(1, 500, 2, 40)).astype(np.int8)
        f_full, f_res = score_hap4_communities(gt, wins)
        self.assertLess(float(np.abs(f_res).mean()), 0.015)


if __name__ == "__main__":
    unittest.main()
