"""Synthetic unit tests for Study 85 mosaic tracts, trace-mixture LLR, noise injection, and locus FDR."""

import math
import unittest

import numpy as np
from run_study85 import (
    apply_noise_to_draws,
    compute_locus_metrics,
    profile_grid_snp,
    simulate_mosaic_tracts,
    single_snp_het_llr_tables,
    single_snp_hom_llr_tables,
    sites_in_tracts,
    trace_mixture_sum_snp,
)


class Study85UnitTests(unittest.TestCase):
    def test_mosaic_tract_coverage(self):
        rng = np.random.default_rng(1234)
        cm = np.linspace(0.0, 200.0, 2001)
        covs = []
        for _ in range(400):
            tr = simulate_mosaic_tracts(0.0, 200.0, 0.10, rng, gen_rate=0.10)
            covs.append(sites_in_tracts(cm, tr).mean())
        # 1-copy het tracts cover expected fraction 2*alpha = 0.20
        self.assertAlmostEqual(float(np.mean(covs)), 0.20, delta=0.02)

    def test_trace_mixture_exact_identity(self):
        rng = np.random.default_rng(77)
        p_bg = rng.uniform(0.002, 0.02, size=50)
        p_src = rng.uniform(0.002, 0.25, size=(50, 4))
        l1, l0 = single_snp_het_llr_tables(p_src, p_bg, 0.005)
        draws = rng.choice([-1, 0, 1], size=(10, 50), p=[0.2, 0.7, 0.1]).astype(np.int8)
        fast = trace_mixture_sum_snp(draws, l1, l0)
        # Direct element-by-element verification
        w = 0.10
        direct = np.zeros((10, 4))
        for i in range(10):
            for j in range(50):
                if draws[i, j] == -1:
                    continue
                for r in range(4):
                    val = l1[j, r] if draws[i, j] == 1 else l0[j, r]
                    direct[i, r] += math.log((1.0 - w) + w * math.exp(val))
        np.testing.assert_allclose(fast, direct, atol=1e-12)

    def test_noise_and_batch_injection(self):
        rng = np.random.default_rng(55)
        draws = np.zeros((100, 1000), dtype=np.int8)
        draws[:, :100] = -1
        minor = np.ones(1000, dtype=np.int8)
        # Symmetric 1% error must preserve missingness and flip ~1% of valid draws
        n1 = apply_noise_to_draws(draws, minor, 0.01, None, rng)
        self.assertTrue(np.array_equal(n1 < 0, draws < 0))
        self.assertAlmostEqual(float((n1[draws >= 0] == 1).mean()), 0.01, delta=0.002)
        # Batch artifact on 10 sites flips ~25% only on those sites
        bmask = np.zeros(1000, dtype=bool)
        bmask[500:510] = True
        nb = apply_noise_to_draws(draws, minor, 0.0, bmask, rng)
        self.assertEqual(int((nb[:, 100:500] == 1).sum()), 0)
        self.assertAlmostEqual(float((nb[:, 500:510] == 1).mean()), 0.25, delta=0.04)

    def test_locus_fdr_and_fw05(self):
        # 20 admixed burials (0..19) + 20 pure locals (20..39)
        # Plant 15 true loci at scores 8.0..9.4 and 100 false loci at scores 1.0..4.0
        scores = np.r_[np.linspace(8.0, 9.4, 15), np.linspace(1.0, 4.0, 100)]
        is_tp = np.r_[np.ones(15, dtype=bool), np.zeros(100, dtype=bool)]
        tids = np.r_[np.arange(15, dtype=np.int32), np.arange(20, 40, dtype=np.int32).repeat(5)]
        met = compute_locus_metrics(scores, is_tp, tids, n_admix=20, n_local=20)
        self.assertAlmostEqual(met["auprc"], 1.0, places=6)
        self.assertAlmostEqual(met["fdr05_burial_recall"], 15.0 / 20.0, places=6)
        self.assertAlmostEqual(met["fw05_burial_recall"], 15.0 / 20.0, places=6)


    def test_profile_grid_gibbs_recovery(self):
        rng = np.random.default_rng(999)
        M = 2000
        p_bg = rng.uniform(0.10, 0.40, size=M)
        # Partially correlated sources (shared + population-specific drift, like real human regions)
        shared = rng.normal(0.0, 0.06, size=M)
        p_src = np.column_stack([
            np.clip(p_bg + shared + rng.normal(0.0, 0.05, size=M), 0.02, 0.98),
            np.clip(p_bg + 2.0 * shared + rng.normal(0.0, 0.05, size=M), 0.02, 0.98),
            np.clip(p_bg - shared + rng.normal(0.0, 0.05, size=M), 0.02, 0.98),
        ])
        l1, l0 = single_snp_het_llr_tables(p_src, p_bg, 0.005)
        h1, h0 = single_snp_hom_llr_tables(p_src, p_bg, 0.005)
        # 100% migrant from intermediate source 0 must be recovered cleanly by profile grid
        draws = (rng.random((20, M)) < p_src[:, 0][None, :]).astype(np.int8)
        grid = profile_grid_snp(draws, l1, l0, h1, h0)
        best = np.argmax(grid.max(axis=1), axis=1)
        self.assertGreaterEqual(float((best == 0).mean()), 0.95)


if __name__ == "__main__":
    unittest.main()
