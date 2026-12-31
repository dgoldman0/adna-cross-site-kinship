#!/usr/bin/env python3
"""Unit tests for Study 92 helper primitives (locus merging, analytical laws, POO, cold-spot null)."""
from __future__ import annotations

import unittest
import numpy as np

from run_probes import (
    analytical_mixed_given_any_minor,
    analytical_pseudohaploid_t1,
    classify_trio_parent_of_origin,
    merge_loci,
    run_coldspot_matched_null,
)


class TestStudy92Helpers(unittest.TestCase):
    def test_merge_loci(self) -> None:
        items = [
            {"id": "a", "chrom": 2, "bp_start": 1000, "bp_end": 5000, "span_bp": 4000, "n_markers": 3},
            {"id": "b", "chrom": 2, "bp_start": 50000, "bp_end": 80000, "span_bp": 30000, "n_markers": 5},
            {"id": "c", "chrom": 2, "bp_start": 500000, "bp_end": 510000, "span_bp": 10000, "n_markers": 3},
        ]
        m = merge_loci(items, gap_bp=100_000)
        self.assertEqual(m["a"][0], m["b"][0])
        self.assertNotEqual(m["a"][0], m["c"][0])
        self.assertFalse(m["a"][1])
        self.assertTrue(m["b"][1])
        self.assertTrue(m["c"][1])

    def test_analytical_pseudohaploid_laws(self) -> None:
        self.assertAlmostEqual(analytical_pseudohaploid_t1(2), 0.125, places=6)
        self.assertAlmostEqual(analytical_pseudohaploid_t1(3), 0.25, places=6)
        self.assertAlmostEqual(analytical_pseudohaploid_t1(4), 0.34375, places=6)
        self.assertAlmostEqual(analytical_mixed_given_any_minor(2), 2.0 / 3.0, places=6)
        self.assertAlmostEqual(analytical_mixed_given_any_minor(3), 6.0 / 7.0, places=6)
        self.assertAlmostEqual(analytical_mixed_given_any_minor(4), 14.0 / 15.0, places=6)

    def test_classify_trio_parent_of_origin(self) -> None:
        self.assertEqual(classify_trio_parent_of_origin(False, True, False, 3, 0, False, True), "child_not_carrier")
        self.assertEqual(classify_trio_parent_of_origin(True, True, False, 3, 0, False, True), "paternal_only")
        self.assertEqual(classify_trio_parent_of_origin(True, False, True, 0, 3, True, False), "maternal_only")
        self.assertEqual(classify_trio_parent_of_origin(True, True, True, 3, 3, False, False), "both_parents")
        self.assertEqual(classify_trio_parent_of_origin(True, False, False, 0, 0, True, True), "parent_dropout")
        self.assertEqual(classify_trio_parent_of_origin(True, False, False, 1, 0, False, True), "ambiguous_parent")

    def test_coldspot_matched_null_detects_planted_coldspots(self) -> None:
        # Synthetic chromosome: 2000 markers spaced 10 kb apart, rate 1.5 cM/Mb everywhere except cold pockets
        bps = np.arange(0, 20_000_000, 10_000, dtype=np.int64)
        cms = bps * 1.5e-6
        lr = np.full(len(bps), 1.5, dtype=np.float64)
        tv_by_chr = {1: (bps, cms, lr)}
        # Plant 10 cold loci with internal rate 0.10 cM/Mb vs 1.5 cM/Mb background
        cold_loci = [{"chrom": 1, "span_bp": 30_000, "local_cm_per_mb": 1.5, "cluster_cm_per_mb": 0.10, "span_cm": 0.003} for _ in range(10)]
        res = run_coldspot_matched_null(cold_loci, tv_by_chr, n_perm=200, seed=42)
        self.assertLess(res["p_median_coldspot"], 0.02)
        self.assertEqual(res["obs_frac_lt05"], 1.0)
        self.assertEqual(res["null_frac_lt05"], 0.0)


if __name__ == "__main__":
    unittest.main()
