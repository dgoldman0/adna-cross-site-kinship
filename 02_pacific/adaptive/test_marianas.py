"""Small controls for interval arithmetic, family exclusions and reference sizes."""
from types import SimpleNamespace
import unittest

import numpy as np

from marianas_context import PAIR, identities, targets
from marianas_scan import overlap, ranks, relationship
from pedigree_model import probabilities
from saipan_stats import target_sites


class MarianasTests(unittest.TestCase):
    def test_regions(self):
        def entry(baseline, votes, window):
            return dict(baseline=baseline, priority_votes=str(votes), trigger="0",
                        joint="1", evidence="unstable", priority_window=window)
        raw = dict(pooled=entry("15:47.66:89.61,22:45.94:69.13", 3, "15:57.86:69.86"),
                   late=entry("15:47.66:88.65,22:44.08:69.74", 5, "15:57.87:69.87"))
        forward, spans = targets(raw)
        p = SimpleNamespace(chrom=np.array([15]*7+[22]*5), bp=np.arange(12),
                            cm=np.array([47., 47.66, 60., 88.65, 88.66, 89.61, 90.,
                                         44.08, 45.94, 69.13, 69.74, 70.]))
        regions, inside, outside, _ = target_sites(p, forward, spans, {"both": set()})
        np.testing.assert_array_equal(inside["both"], [1, 2, 3, 8, 9])
        np.testing.assert_array_equal(outside["both"], [0, 6, 11])
        shared = overlap([(15, 60., 90., 0, 1), (22, 30., 48., 1, 2)], regions[:2])
        self.assertEqual(shared, dict(chr15=28.65, chr22=2.06, both=30.71))
        raw["pooled"]["joint"] = "0"
        with self.assertRaises(ValueError):
            targets(raw)

    def test_ties(self):
        def row(group, n):
            return dict(group=group, id1=PAIR[0], id2=PAIR[1] if group == "focal" else "other",
                        total8=n, total12=n, n12=n//12, longest=n, chr15=0, chr22=0, both=0)
        result = ranks([row("focal", 12), row("linked", 48),
                        *(row("background", n) for n in (12, 24, 0))])
        self.assertEqual((result[0]["first"], result[0]["last"]), (2, 3))
        self.assertEqual((result[-1]["first"], result[-1]["last"]), (1, 4))

    def test_family_groups(self):
        self.assertEqual(relationship("1.0d"), "degree1")
        self.assertEqual(relationship("1.0d daughter-mother"), "parent")
        self.assertEqual(relationship("1.0d sisters"), "siblings")
        self.assertEqual(relationship("2.0d"), "degree2")
        self.assertEqual(relationship("2.5d"), "degree2or3")
        with self.assertRaises(KeyError):
            relationship("3.0d")

    def test_identity_checks_keep_original_failure(self):
        chrom = np.repeat(np.arange(1, 23), 5000)
        p = SimpleNamespace(chrom=chrom)
        a, b = np.zeros_like(chrom, dtype=np.int8), np.full(len(chrom), 2, np.int8)
        a[::5] = -1
        samples = [SimpleNamespace(g=k) for k in (a, b)]
        data = {PAIR[0]: np.zeros_like(a), PAIR[1]: np.ones_like(a)}
        for i in range(118):
            data[str(i)] = (np.arange(len(a)) % 2).astype(np.uint8)
        quality = [dict(archive_homo_sites=n, concordant=n) for n in (88000, 110000)]
        self.assertEqual(len(identities(p, samples, data, quality)), 44)
        self.assertEqual([r["passes"] for r in quality], [0, 1])
        data["1"][chrom == 3] = 0
        with self.assertRaisesRegex(ValueError, "chromosome 3"):
            identities(p, samples, data, quality)

    def test_reference_size(self):
        small = probabilities()
        large = probabilities(121)
        for x, y in zip(small, large, strict=True):
            np.testing.assert_array_equal(x, y[..., :46, :46])
        np.testing.assert_allclose(large[0].sum(axis=(1, 2)), 1.)
        self.assertTrue(np.all(np.isfinite(large[1])))


if __name__ == "__main__":
    unittest.main()
