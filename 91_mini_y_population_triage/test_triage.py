#!/usr/bin/env python3
"""Unit tests for Study 91 helper logic (polarity, branch orientation, match classes, Poisson depth)."""
from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from run_triage import (
    classify_core_match,
    classify_udg,
    open_packed_memmap,
    orient_branch_pair,
    poisson_ge,
)


class TestStudy91Helpers(unittest.TestCase):
    def test_orient_branch_pair_phased_same1_and_same0(self) -> None:
        # route == "phased" uses first_allele draws (0/1), ignoring minor bit
        self.assertEqual(orient_branch_pair(0, 0, 1, 0, same=1, route="phased"), "conc_00")
        self.assertEqual(orient_branch_pair(1, 1, 0, 1, same=1, route="phased"), "conc_11")
        self.assertEqual(orient_branch_pair(1, 0, 1, 1, same=1, route="phased"), "discordant")
        # same == 0 flips right tag orientation: (0, 1) -> 00, (1, 0) -> 11
        self.assertEqual(orient_branch_pair(0, 1, 0, 0, same=0, route="phased"), "conc_00")
        self.assertEqual(orient_branch_pair(1, 0, 0, 0, same=0, route="phased"), "conc_11")
        self.assertEqual(orient_branch_pair(1, 1, 0, 0, same=0, route="phased"), "discordant")
        self.assertEqual(orient_branch_pair(-1, 1, -1, 1, same=1, route="phased"), "tag_missing_resolvable")

    def test_orient_branch_pair_ancient(self) -> None:
        # route == "ancient" uses polarized minor indicators
        self.assertEqual(orient_branch_pair(0, 1, 1, 1, same=1, route="ancient"), "conc_11")
        self.assertEqual(orient_branch_pair(1, 0, 0, 0, same=1, route="ancient"), "conc_00")
        self.assertEqual(orient_branch_pair(1, 1, 1, 0, same=0, route="ancient"), "conc_11")
        self.assertEqual(orient_branch_pair(0, 0, 0, 1, same=0, route="ancient"), "conc_00")
        self.assertEqual(orient_branch_pair(1, -1, 1, -1, same=0, route="ancient"), "tag_missing_resolvable")

    def test_classify_core_match(self) -> None:
        self.assertEqual(classify_core_match(3, 0, 0, 3, 0.99), "exact_all_minor")
        self.assertEqual(classify_core_match(2, 0, 1, 3, 0.95), "compatible_partial_m2")
        self.assertEqual(classify_core_match(1, 0, 2, 3, 0.85), "confident_em_only")
        self.assertEqual(classify_core_match(1, 0, 2, 3, 0.40), "single_minor_only")
        self.assertEqual(classify_core_match(2, 1, 0, 3, 0.10), "excluded_major_seen")
        self.assertEqual(classify_core_match(0, 0, 3, 3, 0.01), "unmeasured")

    def test_poisson_ge(self) -> None:
        self.assertAlmostEqual(poisson_ge(1, 1.0), 1.0 - math.exp(-1.0), places=10)
        self.assertAlmostEqual(poisson_ge(6, 0.0), 0.0, places=10)
        self.assertGreater(poisson_ge(6, 8.0), 0.80)
        self.assertLess(poisson_ge(6, 2.0), 0.02)

    def test_classify_udg(self) -> None:
        self.assertEqual(classify_udg("ds.half"), "repaired")
        self.assertEqual(classify_udg("ss.USER"), "repaired")
        self.assertEqual(classify_udg("ds.minus"), "minus")
        self.assertEqual(classify_udg("ds.half,ds.minus"), "mixed")
        self.assertEqual(classify_udg(".."), "unknown")

    def test_open_packed_memmap_roundtrip(self) -> None:
        arr = np.arange(24, dtype=np.uint8).reshape(4, 6)
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "test.npz"
            np.savez(p, packed_mat=arr)
            mm = open_packed_memmap(p)
            self.assertEqual(mm.shape, arr.shape)
            self.assertTrue(np.array_equal(mm, arr))


if __name__ == "__main__":
    unittest.main()
