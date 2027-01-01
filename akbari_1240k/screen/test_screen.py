"""Check the pair denominators, threshold edges, comparison sets and review exclusions."""
import unittest
import numpy as np
from nominate import enumerate_pools, targets, classify
from validation import interval_ok, shared_chromosomes, stable_tv


class Selection(unittest.TestCase):
    def test_validation(self):
        r = dict(source="4way_phmm", length_cm="12", sub_both_6="5", tv_ratio="0.71",
                 null_n_all="135", null_le_pair_all="0", null_n_tv="135", null_le_pair_tv="0")
        self.assertTrue(interval_ok(r))
        for k, v in (("length_cm", "11.99"), ("null_n_tv", "134"), ("null_le_pair_all", "1"),
                     ("tv_ratio", "NA"), ("sub_both_6", "4"), ("source", "manual_window")):
            self.assertFalse(interval_ok({**r, k: v}))
        r = dict(loco_tv="22/22", gk_best_tv="onlyAB_2", gk_llr_tv="9")
        self.assertTrue(stable_tv(r))
        self.assertFalse(stable_tv(dict(r, gk_best_tv="unrelated")))
        self.assertFalse(stable_tv(dict(r, loco_tv="21/22")))

    def test_interval_intersection(self):
        a = dict(chrom="2", start_bp="10", end_bp="30")
        b = dict(a, start_bp="20", end_bp="40")
        self.assertEqual(shared_chromosomes([[a], [b], [dict(a, end_bp="25")]]), "2")
        self.assertEqual(shared_chromosomes([[a], [b], [dict(b, start_bp="31")]]), "NA")
        self.assertEqual(shared_chromosomes([[a], [dict(b, chrom="1")]]), "NA")
        self.assertEqual(shared_chromosomes([[a], []]), "NA")

    def test_boundaries(self):
        scores = np.array([[20000, 4000, .975, .98, 4.5, 2.5],
                           [19999, 4000, .85, .85, 4.5, 4.5],
                           [20000, 3999, .75, .75, 8, 9],
                           [30000, 6000, .65, .85, 8, 9],
                           [50000, 9000, .99, .83, 6, 6]], dtype=np.float32)
        result = np.array(classify(*scores.T)).T
        np.testing.assert_array_equal(result, [[1, 1, 0, 0, 0], [0, 0, 0, 1, 0],
                                               [0, 0, 0, 0, 0], [1, 1, 1, 1, 1],
                                               [1, 0, 0, 1, 0]])

    def test_pairs(self):
        ids = ["z", "x", "y", "b", "a"]
        rows = [dict(genetic_id=g, focus=str(int(i < 2)), review_counterpart=str(int(i == 2)))
                for i, g in enumerate(ids)]
        arrays = [np.full((5, 5), value, np.float32) for value in [40000, 8000, .78, .79, 6, 6]]
        arrays[0][1, 3] = 17000
        arrays[2][0, 4] = .6
        counts, leads, focus = enumerate_pools(rows, ids, arrays, 3)
        stats = {r["pool"]: r for r in counts}
        self.assertEqual((stats["internal"]["tested"], stats["historical"]["tested"]), (3, 6))
        self.assertEqual(stats["historical"]["assessable"], 5)
        self.assertEqual(stats["historical"]["tv_extra"], 1)
        self.assertEqual(stats["focus_historical"]["tested"], 4)
        self.assertEqual(stats["focus_other"]["tested"], 2)
        self.assertEqual(stats["overlap_involved"]["tested"], 2)
        self.assertEqual(len(focus), 1)
        self.assertEqual(len(leads), 9)
        selected = targets(leads, [], rows)
        self.assertEqual(len(selected), 7)
        self.assertNotIn(("a", "z"), {(r["a"], r["b"]) for r in selected})
        self.assertEqual(targets([r for r in leads if r["pool"] == "internal"],
                                 [], rows, set()), [dict(a="x", b="z", reason="internal_added")])
        self.assertFalse(targets([r for r in leads if r["pool"] == "internal"],
                                 [], rows, {("x", "z")}))


if __name__ == "__main__":
    unittest.main()
