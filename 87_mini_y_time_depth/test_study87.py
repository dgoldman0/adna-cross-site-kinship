"""Synthetic checks with no genotype archive."""
import unittest
import numpy as np

from measure import bands, costs, deletions, holm, jack_stats, score, strict, swap_test, units, windows


class StudyTests(unittest.TestCase):
    def test_dating(self):
        early = np.array([0, 500, 600, 2100, 5100])
        late = np.array([100, 600, 650, 2200, 6000])
        g, fixed = bands(early, late, np.zeros(4, int), np.arange(1, 5))
        self.assertEqual(g.tolist(), [0, 1, 2, 3])
        self.assertEqual(fixed.tolist(), [False, True, True, True])

    def test_calls(self):
        draw = np.array([[1,1,-1], [1,0,0], [0,0,0], [0,-1,-1], [1,1,1]])
        p = np.array([.8, .99, .05, .001, .79])
        self.assertEqual(strict(draw, p).tolist(), [1, -1, 0, -1, -1])

    def test_no_reuse_or_undated(self):
        pc = np.arange(6.)[:, None]
        block = np.eye(6, dtype=bool)
        block[0, 2] = block[2, 0] = True
        match = costs(pc, np.ones(6), np.zeros(6), np.array([0,0,0,0,np.nan,0]), block)
        actual = units(np.array([1,1,0,0,1,-1]), match)
        self.assertEqual(actual.tolist(), [[0,3],[1,2]])

    def test_known_signal_placebo_and_swaps(self):
        cm = np.r_[np.linspace(10.1,10.4,6), np.linspace(30.1,30.4,5), 30.0, 30.01,
                   np.linspace(50.1,50.4,6)]
        ix = windows(cm, 30., 30.)
        data = np.zeros((4,len(cm)), np.int8)
        data[[0,2], 6:11] = 1
        dates = np.array([0,0,5000,5000])
        flags = np.eye(4, dtype=bool)
        def get():
            return list(score(data, np.arange(4).reshape(2,2), ix, dates, dates, flags))[-1][2]
        self.assertEqual(get().effect.tolist(), [1])
        self.assertEqual(get().placebo.tolist(), [0])
        data[[0,1]] = data[[1,0]]
        self.assertEqual(get().effect.tolist(), [-1])
        data[:, 6:11] = 1
        data[[0,2], 11:13] = 1
        self.assertEqual(get().effect.tolist(), [0])
        data[3,6] = -1
        self.assertEqual(get().effect.size, 0)
        data[3,6] = 1
        flags[3,0] = flags[0,3] = True
        self.assertEqual(get().effect.size, 0)

    def test_repeated_units(self):
        ix = np.array([[0,1],[1,2],[0,2]])
        eff = np.array([.1,.2,.3])
        who, val = deletions(ix, eff)
        np.testing.assert_allclose(val, [.2,.3,.1])
        # The two labels for each unit can flip, not three independent edge labels.
        self.assertAlmostEqual(swap_test("tri", *ix.T, eff, 16383), .25, delta=.02)
        jk = jack_stats([(1, [(ix, eff)]), (2, [(ix, -eff)])])
        self.assertAlmostEqual(jk["se_person"], 0)
        self.assertAlmostEqual(jk["se_chr"], .2)

    def test_holm(self):
        tests = [dict(p=p) for p in [.02, .01, .03, np.nan]]
        holm(tests)
        np.testing.assert_allclose([v["adjusted"] for v in tests[:3]], [.04, .03, .04])
        self.assertNotIn("adjusted", tests[3])


if __name__ == "__main__":
    unittest.main()
