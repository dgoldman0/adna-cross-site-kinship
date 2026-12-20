"""Small controls for same-position support, local matching and identity review."""
import tempfile
import unittest
from dataclasses import dataclass
from pathlib import Path

from calibration import calibrate_anchor, comparable, empirical
from network import best, compare, intersect
from public import builder, supplement
from study import identity


@dataclass(frozen=True, order=True)
class Span:
    chrom: int
    start: float
    end: float
    x: int = 10
    y: int = 80

    @property
    def length(self):
        return self.end-self.start

    def intersect(self, other, minimum):
        shared = Span(self.chrom, max(self.start, other.start), min(self.end, other.end),
                      max(self.x, other.x), min(self.y, other.y))
        if self.chrom == other.chrom and shared.length >= minimum and shared.x < shared.y:
            return shared


class NetworkTests(unittest.TestCase):
    def test_exact_boundary(self):
        a = [Span(1, 0, 14)]
        self.assertEqual(best(intersect(a, [Span(1, 10, 30)])), 4)
        self.assertFalse(intersect(a, [Span(1, 10.5, 30)]))
        self.assertFalse(intersect(a, [Span(2, 0, 14)]))
        self.assertFalse(intersect(a, [Span(1, 0, 14, 80, 120)]))
        self.assertFalse(intersect(a, []))

    def test_different_segments_do_not_bridge(self):
        a = [Span(1, 0, 12), Span(1, 40, 52)]
        b, c = [Span(1, 0, 25)], [Span(1, 12, 48)]
        self.assertTrue(intersect(a, b) and intersect(b, c) and intersect(a, c))
        self.assertFalse(intersect(a, b, c))

    def test_disjoint_subsets_can_agree_elsewhere(self):
        layers = {"all": [[Span(1, 0, 18)]]*3, "ts": [[Span(1, 25, 50)]]*3,
                  "tv": [[Span(1, 27, 36)]]*3}
        checks = compare(layers)
        self.assertEqual(best(checks["split"]), 9)
        self.assertFalse(checks["all_split"])
        self.assertFalse(compare(layers, minimum=12)["split"])

    def test_family_and_marker_exclusions(self):
        people = {k: dict(family=f, representative=int(k != "f"))
                  for k, f in zip("abcdefg", [1, 1, 2, 3, 4, 5, 6])}
        rows = [dict(person=k, family="inside" if k == "g" else "outside",
                     island="Saipan" if k == "e" else "Guam", markers_a=100,
                     markers_b=79 if k == "d" else 100, all_cm=10) for k in people]
        calibrate_anchor(people, rows)
        self.assertEqual((rows[0]["peers"], rows[0]["equal"]), (1, 1))
        self.assertEqual(rows[-1]["resolution"], "inside_family")
        self.assertTrue(comparable(80, 100) and comparable(100, 80))
        self.assertFalse(comparable(100, 79))

    def test_ties_and_resolution(self):
        self.assertEqual(empirical(20, [0]*19)["upper"], .05)
        self.assertEqual(empirical(20, [0]*18)["resolution"], "limited")
        self.assertEqual(empirical(20, [0]*17+[20, 21])["upper"], .15)
        self.assertEqual(empirical(20, [])["upper"], "NA")

    def test_identity_hold(self):
        people = {a: dict(island="Guam", family=a) for a in "abcde"}
        counts = {("a", who): [(n, 100)]*22 for who, n in zip("bcde", (5, 10, 10, 10))}
        counts["a", "e"][-1] = (0, 0)
        self.assertEqual([r["status"] for r in identity(people, counts)],
                         ["review", "usable", "usable", "incomplete"])

    def test_input_pins(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)
            with self.assertRaisesRegex(ValueError, "pinned"):
                builder(path)
            (path/"table.zip").write_bytes(b"not the archive")
            with self.assertRaisesRegex(ValueError, "supplement"):
                supplement(path/"table.zip")


if __name__ == "__main__":
    unittest.main()
