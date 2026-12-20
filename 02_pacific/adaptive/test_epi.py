"""Synthetic checks independent of the Epi genotypes."""
import ctypes
import tempfile
import unittest

import numpy as np

import toolkit
from adaptive import PILOT_FILE, PILOT_HASH, segment_support
from epi_case import FromRight, common, length, mismatch, routes, spans, summarize
from panels import PACIFIC, digest
from regional_segments import engine


class EpiCase(unittest.TestCase):
    def test_intersections_require_coincidence(self):
        tracts = [dict(chrom=c, mode=mode, start_cm=a, end_cm=b) for c, mode, a, b in
                  [(1, "all", 2, 12), (2, "tv", 2, 12), (1, "tv", 0, 5), (1, "tv", 9, 15)]]
        self.assertEqual(spans(tracts[:2]), [])
        self.assertEqual(spans(tracts), [(1, 2, 5), (1, 9, 12)])
        self.assertEqual(length(common([spans(tracts), [(1, 4, 11)]])), 3)
        self.assertEqual(common([spans(tracts), [(1, 5, 9)]]), [])

    def test_opposite_thinning_returns_original_order(self):
        pilot = next((f for f in (PILOT_FILE, PACIFIC/"work/pilot.py")
                      if f.exists() and digest(f) == PILOT_HASH), None)
        if pilot is None:
            self.skipTest("The pinned pilot is unavailable")
        with tempfile.TemporaryDirectory() as folder:
            lib, _ = engine(pilot, folder)
            pos = np.array([0., .01, .0355, .051, .09, .1])
            out = np.empty(len(pos), np.int32)
            for obj, wanted in [(lib, [0, 2, 4]), (FromRight(lib), [1, 3, 5])]:
                n = obj.greedy_thin_cm(len(pos), pos.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                       .035, out.ctypes.data_as(ctypes.POINTER(ctypes.c_int)))
                self.assertEqual(list(out[:n]), wanted)

    def test_segment_routes(self):
        h = dict(ibd_cm_all=80, ibd_cm_tv=25, llr_all=10, llr_tv=3.5, max_tract_all=19, max_tract_tv=15,
                 tract_k1_ref_all=.15, tract_k1_alt_all=.15)
        self.assertEqual(routes(h), "A")
        h.update(ibd_cm_all=50, max_tract_all=20)
        self.assertEqual(routes(h), "B")
        h.update(llr_all=5.5, llr_tv=8, ibd_cm_tv=50)
        self.assertEqual(routes(h), "C")
        h["tract_k1_alt_all"] = .1
        self.assertFalse(segment_support(h))

    def test_comparison_denominators(self):
        self.assertEqual(list(mismatch(np.array([0, 1, 2]), np.array([2, 2, 2]))), [1, .5, 0])
        rows = [dict(region="x", group="neither", included=i, half_span=h, as_similar=s)
                for i, h, s in [(1, 0, 1), (1, 1, "NA"), (0, 1, 1)]]
        self.assertEqual(list(summarize(rows)), [dict(region="x", group="neither", pairs=2,
                                                     half_span=1, comparable=1, as_similar=1)])


if __name__ == "__main__":
    unittest.main()
