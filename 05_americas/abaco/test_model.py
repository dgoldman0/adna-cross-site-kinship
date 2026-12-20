"""Enumerate founder alleles directly to check every likelihood formula."""
from itertools import product
from math import log, prod
import unittest

import numpy as np

from model import emissions, inherited, pair, trio


def enumerate_site(calls, p, pattern):
    total = 0
    for alleles in product((0, 1), repeat=max(pattern)+1):
        v = prod(p if allele else 1-p for allele in alleles)
        for i, (a, b) in enumerate(calls):
            copies = alleles[pattern[2*i]]+alleles[pattern[2*i+1]]
            rate = (.01, .5, .99)[copies]
            v *= rate**a*(1-rate)**b
        total += v
    return total


class LikelihoodTest(unittest.TestCase):
    def test_allele_configuration(self):
        patterns = ((0, 1, 2, 3, 4, 5), (0, 1, 0, 2, 3, 4), (0, 1, 2, 3, 2, 4),
                    (0, 1, 2, 3, 0, 4), (0, 1, 0, 2, 0, 3), (0, 1, 0, 2, 2, 3))
        for calls in (((1, 0), (1, 1), (0, 1)), ((4, 2), (0, 3), (1, 6)),
                      ((12, 8), (4, 0), (2, 0)), ((0, 20), (20, 0), (0, 9))):
            for f in (.03, .21, .5, .98):
                obs = [emissions(np.array([[x], [y]], np.int16)) for x, y in calls]
                freq = np.array([f])
                ll = [enumerate_site(calls, f, pattern) for pattern in patterns]
                expected = [log(x/ll[0]) for x in ll]
                np.testing.assert_allclose(trio(*obs, freq)[:, 0], expected, atol=1e-11)
                a, b = [inherited(x, freq) for x in obs[:2]]
                self.assertAlmostEqual(pair(a, b, freq)[0], expected[1])


if __name__ == '__main__':
    unittest.main()
