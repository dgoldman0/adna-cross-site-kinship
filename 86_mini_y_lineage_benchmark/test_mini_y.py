"""Synthetic unit tests for Study 86 Mendelian counts, flanking IBS, regional SNP matching, and noise."""

import unittest

import numpy as np
from run_study86 import (
    _match_reg_snps,
    apply_noise_to_draws,
    compute_flanking_ibs_for_pair,
    compute_trio_mendelian_counts,
    local_recomb_desert_mask,
)


class Study86UnitTests(unittest.TestCase):
    def test_mendelian_counts_exact(self):
        # 6 individuals: 0=F, 1=M, 2=child1, 3=child2, 4=gp, 5=unrel
        # 3 markers:
        #   m0: F=1, M=0, c1=1, c2=0, gp=1, unrel=0 -> T1 hit for c1, miss for c2; 3gen gp=1->F=1->c1=1
        #   m1: F=0, M=0, c1=1, c2=0, gp=0, unrel=0 -> T0 FP for c1, dropout=1
        #   m2: F=1, M=1, c1=1, c2=1, gp=1, unrel=1 -> T2 hits=2
        st = np.array([
            [1, 0, 1],
            [0, 0, 1],
            [1, 1, 1],
            [0, 0, 1],
            [1, 0, 1],
            [0, 0, 1],
        ], dtype=np.int8)
        trios = np.array([[0, 1, 2], [0, 1, 3]], dtype=np.int32)
        pc = np.array([[0, 2], [0, 3], [4, 0]], dtype=np.int32)
        sib = np.array([[2, 3]], dtype=np.int32)
        unrel = np.array([[0, 5]], dtype=np.int32)
        c3 = np.array([[4, 0, 2], [4, 0, 3]], dtype=np.int32)
        c4 = np.empty((0, 4), dtype=np.int32)
        um = np.array([True, False], dtype=bool)
        res = compute_trio_mendelian_counts(st, trios, pc, sib, unrel, c3, c4, um)
        self.assertEqual((res["t0_num"], res["t0_den"]), (1, 2))
        self.assertEqual((res["t1_num"], res["t1_den"]), (1, 2))
        self.assertEqual((res["t2_num"], res["t2_den"]), (2, 2))
        self.assertEqual((res["drop_num"], res["drop_den"]), (1, 4))
        self.assertEqual((res["c3_mid_num"], res["c3_mid_den"]), (3, 3))
        self.assertEqual((res["t0_udg_num"], res["t0_udg_den"]), (1, 1))
        self.assertEqual((res["t0_tr_num"], res["t0_tr_den"]), (0, 1))

    def test_flanking_ibs_exact(self):
        com_a = np.array([0, 1, 0, 1, 0, 1, -1, 0], dtype=np.int8)
        com_b = np.array([0, 1, 0, 0, 0, 1, 1, -1], dtype=np.int8)
        # Jointly called: indices 0..5 (6 sites); matches at 0,1,2,4,5 -> 5/6
        rare_a = np.array([1, 0, 0, 1, 0, 0], dtype=np.int8)
        rare_b = np.array([1, 0, 0, 0, 0, 0], dtype=np.int8)
        ibs, nc, rsh, nr = compute_flanking_ibs_for_pair(com_a, com_b, rare_a, rare_b)
        self.assertEqual(nc, 6)
        self.assertAlmostEqual(ibs, 5.0 / 6.0, places=6)
        self.assertEqual(nr, 6)
        self.assertAlmostEqual(rsh, 1.0 / 6.0, places=6)

    def test_regional_snp_matching_exact(self):
        my_regs = np.array([2, 2, 5], dtype=np.int32)
        my_pis = np.array([0.010, 0.025, 0.015], dtype=np.float64)
        c_idx = np.array([10, 20, 30, 40, 50], dtype=np.int64)
        c_regs = np.array([2, 2, 2, 5, 5], dtype=np.int32)
        c_pis = np.array([0.009, 0.024, 0.050, 0.014, 0.080], dtype=np.float64)
        idx, regs = _match_reg_snps(my_regs, my_pis, c_idx, c_regs, c_pis, chrom=1)
        self.assertEqual(set(idx.tolist()), {10, 20, 40})
        self.assertEqual(sorted(regs.tolist()), [2, 2, 5])

    def test_recomb_desert_and_noise(self):
        bps = np.linspace(1_000_000, 3_000_000, 201, dtype=np.int64)
        cms = np.linspace(1.0, 1.1, 201)  # 0.05 cM/Mb desert!
        mask = local_recomb_desert_mask(bps, cms, chrom=1)
        self.assertTrue(mask.all())
        rng = np.random.default_rng(42)
        draws = np.zeros((50, 500), dtype=np.int8)
        draws[:, :50] = -1
        minor = np.ones(500, dtype=np.int8)
        nz = apply_noise_to_draws(draws, minor, 0.01, None, rng)
        self.assertTrue(np.array_equal(nz < 0, draws < 0))
        self.assertAlmostEqual(float((nz[draws >= 0] == 1).mean()), 0.01, delta=0.003)


if __name__ == "__main__":
    unittest.main()
