"""Regression tests for the Pacific time and coverage comparisons."""
import unittest
import numpy as np

import toolkit
from adaptive import passes
from period_influence import exclude
from period_overlap import compare
from test_adaptive import sample


class PeriodTests(unittest.TestCase):
    def test_direct_pair_exclusion_retains_scoring_counts(self):
        data = sample(relatives=True)
        backup = data.copy()
        ratio, score, ok = exclude(data, 0, 1)
        self.assertTrue(ok)
        np.testing.assert_array_equal(backup, data)
        self.assertTrue(passes(score, ratio))
        self.assertTrue((ratio > .65).all())
        self.assertTrue((ratio < .8).all())

    def test_site_overlap_and_singleton(self):
        rows = [dict(period="early" if i == 0 else "late", genetic_id=i,
                     locality="A", country="X") for i in range(4)]
        data = [dict(genetic_id=i, path="R0" if i == 0 else "R1", weight=1) for i in range(4)]
        summary, _ = compare("test", rows, data)
        site, = (r for r in summary if r["scope"] == "locality")
        self.assertEqual((site["overlap"], site["distance_rank"], site["tied"]), (0, 1, 1))
        data[0]["path"] = "R1"
        summary, _ = compare("test", rows, data)
        self.assertEqual(summary[-1]["overlap"], 1.)
        self.assertEqual(summary[-1]["tied"], 4)
