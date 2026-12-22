"""Check review boundaries and numerical mechanisms on small synthetic arrays."""
from ctypes import c_double, c_int
from itertools import combinations
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np
from adaptive_kinship import adaptive
from genetic_kinship import model

from distant import degree_ladder, nominate, reverse_thin


class Routes(unittest.TestCase):
    def setUp(self):
        self.panel = SimpleNamespace(rows=[
            dict(master_id=x, site="one", lat=0., lon=0., early=0, late=20) for x in "ABCD"])
        self.fit = SimpleNamespace(reason=np.zeros((4, 4)), overlap=np.full((2, 4, 4), 100000))
        i, j = zip(*combinations(range(4), 2))
        self.data = dict(i=i, j=j, z=np.array([[2.5]*6, [2.]*6]), ratio=np.ones((2, 6))*.97,
                         trigger=[True, False, False, True, False, True])

    def test_open_triangle_is_nonrecursive_and_never_duplicates_local(self):
        self.data["z"][:, 4] = -3
        rows = nominate(self.panel, self.fit, self.data)
        self.assertEqual([r["via"] for r in rows.values()], ["-", "B", "-", "-", "C", "-"])
        self.assertEqual([k for k, r in rows.items() if r["selected"]], [1, 2, 4])
        self.assertEqual([k for k, r in rows.items() if r["local"]], [1, 2])
        self.assertEqual(rows[2]["triangle"], 0)

    def test_low_local_overlap_and_distant_triangle(self):
        self.fit.overlap[0, 0, 3] -= 1
        self.panel.rows[2].update(lon=.1, early=200, late=300)
        rows = nominate(self.panel, self.fit, self.data)
        self.assertEqual(rows[1]["gap_years"], 180)
        self.assertEqual((rows[1]["local"], rows[1]["triangle"]), (0, 1))
        self.assertFalse(rows[2]["selected"])
        self.fit.reason[0, 2] = 6
        with self.assertRaisesRegex(ValueError, "Unscorable"):
            nominate(self.panel, self.fit, self.data)

    def test_exact_screen_and_review_boundaries(self):
        ratio = np.array([[.95, .950001, .95, .95], [.94]*4])
        z = np.array([[4.43, 5., 4.429, 5.], [2., 2., 2., 1.999]])
        self.assertEqual(adaptive.passes(z, ratio).tolist(), [True, False, False, False])
        for field, val in ((0, 2.49999999), (1, 1.99999999)):
            self.data["z"][:, 2] = [2.5, 2.]
            self.data["z"][field, 2] = val
            self.assertFalse(nominate(self.panel, self.fit, self.data)[2]["local"])
        self.data["z"][:, 2] = 5.
        self.panel.rows[3]["site"] = "two"
        self.assertFalse(nominate(self.panel, self.fit, self.data)[2]["local"])


class Diagnostics(unittest.TestCase):
    def test_right_to_left_restores_ascending_indices(self):
        coords = (c_double*5)(0., .01, .05, .06, .10)
        out = (c_int*5)()
        n = reverse_thin("tv", 1, 5, coords, .035, out)
        self.assertEqual(list(out[:n]), [1, 3, 4])

    def test_omissions_are_separate_chromosome_fits(self):
        data = dict(chrom=np.repeat([1, 2], 6), cm=np.tile(np.arange(6, dtype=float), 2),
                    tv=np.tile([False, True], 6), calls=np.array([[1, 1, 2]]*6+[[1, 0, 2]]*6),
                    ones=np.full(12, 10), zeros=np.full(12, 10))
        tables = {"omissions": []}
        with TemporaryDirectory() as tmp:
            fn = model.engine(tmp)
            degree_ladder({}, data, fn, tables)
            one = {"omissions": []}
            degree_ladder({}, {k: v[:6] for k, v in data.items()}, fn, one)
        for mode in ("all", "tv"):
            first = next(r for r in one["omissions"] if r["markers"] == mode)
            row = next(r for r in tables["omissions"] if r["markers"] == mode and r["omit"] == 2)
            for field in ["sites", "best", "within_two", *(f"d{i}" for i in range(7))]:
                self.assertEqual(row[field], first[field])


if __name__ == "__main__":
    unittest.main()
