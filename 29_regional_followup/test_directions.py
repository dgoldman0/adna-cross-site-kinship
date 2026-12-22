"""Exercise actual marker selection and the joint full-window requirement."""
import ctypes as ct
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from adaptive_kinship import segment, stability

from directions import RightSelection, common_window, supported_starts


class Directions(unittest.TestCase):
    def test_reverse_map(self):
        cm = np.array([0, .01, .025, .04, .06, .08, .105], dtype=np.float64)
        with TemporaryDirectory() as tmp:
            hmm, select = segment.compile_hmm(tmp), stability.compile_priority(tmp)
            def sample(cls, positions):
                picker = cls(hmm, select)
                sets = []
                for arm, draw in (("forward", 0), ("priority", 1), ("density", 1)):
                    idx = np.empty(len(cm), dtype=np.int32)
                    picker.begin(arm, draw)
                    n = picker.thin("all", 1, len(cm), positions.ctypes.data_as(ct.POINTER(ct.c_double)),
                                    .035, stability.pointer(idx))
                    self.assertTrue((np.diff(idx[:n]) > 0).all())
                    sets.append(idx[:n].tolist())
                return sets
            left = sample(stability.Selection, cm)
            right = sample(RightSelection, cm)
            self.assertNotEqual(left[0], right[0])
            self.assertEqual(right[0][-1], len(cm)-1)
            mirrored = sample(stability.Selection, -cm[::-1])
            for r, m in zip(right, mirrored):
                self.assertEqual(r, [len(cm)-1-i for i in reversed(m)])

    def test_full_interval(self):
        anchor = [(1, 0, 2500)]
        def supported(start, count):
            return supported_starts(anchor, [[(1,start,start+1200)]]*count + [[]]*(20-count))
        self.assertEqual(common_window(supported(0,11), supported(0,11)), "1:0.00:12.00")
        self.assertEqual(common_window(supported(0,20), supported(1,20)), "-")
        self.assertEqual(common_window(supported(0,20), supported(0,10)), "-")
        self.assertEqual(common_window(supported(0,20), [(2,0,1)]), "-")


if __name__ == "__main__":
    unittest.main()
