"""Independent checks of reconstruction, emissions and Mendelian simulation."""
from itertools import product
from types import SimpleNamespace
import tempfile
import unittest

import numpy as np

from pedigree import distances, tail, vector
from pedigree_checks import second_copy
from scipy.spatial import cKDTree
from pedigree_model import (SIZE, engine, grid, infer, models, observation, probabilities,
                             profiles, segments, simulate, theoretical)


class TestPedigree(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.lib = engine(cls.temp.name)
        cls.p = SimpleNamespace(cm=np.tile(np.arange(500)*.05, 22),
                                chrom=np.repeat(np.arange(1, 23, dtype=np.int32), 500),
                                tv=np.tile(np.arange(500)%2 == 0, 22))
        cls.g = grid(cls.p)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def test_marginals(self):
        joint, sampled = probabilities()
        np.testing.assert_allclose(joint.sum(axis=(1, 2)), 1.)
        np.testing.assert_allclose(joint[0].sum(axis=1), joint[1].sum(axis=1))
        # In two independent sampled alleles the chance to sample the same shared
        # copy once each is 1/4. All other combinations draw different copies.
        self.assertAlmostEqual(np.exp(sampled[0, 1, 9, 20]), .75)
        self.assertGreater(sampled[1, 1, 9, 20], 0)
        self.assertAlmostEqual(sampled[1, 1, 9, 20], sampled[0, 0, 20, 9])
        self.assertEqual(joint[1, 0, 2, 1, 1], 0)

    def test_paths_boundaries(self):
        score = np.full(self.g.size, -2.)
        score[34:74] = 1
        score[102:117] = 2
        score[150:200] = 2
        score[175] = -1e6
        path, values = infer(self.lib, self.g, score)
        self.assertEqual(values, dict(total8=44.5, total12=36.5, n12=3, longest=12.5))
        self.assertEqual([(c, a, b) for c, a, b, *_ in segments(self.g, path)],
                         [(1, 17., 25.), (2, 0., 12.), (4, 0., 12.5), (4, 13., 25.)])

    def test_maximum_path(self):
        # Enumerate all assignments of ten constant-score 8 cM blocks.
        rng = np.random.default_rng(31)
        blocks = np.array(list(product([0, 1], repeat=10)))
        starts = np.sum(np.diff(blocks, prepend=0, axis=1) == 1, axis=1)
        g = SimpleNamespace(size=22*160, edges=np.arange(23, dtype=np.int32)*160)
        for _ in range(25):
            values = rng.normal(size=10)
            best = np.argmax(16*blocks@(values-.025)-10*starts)
            scores = np.tile(np.repeat(values, 16), 22)
            path, _ = infer(self.lib, g, scores)
            np.testing.assert_array_equal(path, np.tile(np.repeat(blocks[best], 16), 22))

    def test_coverage(self):
        n = len(self.p.cm)
        equal = np.full(n, 10, np.int32)
        a = SimpleNamespace(depth=equal, a=equal)
        b = SimpleNamespace(depth=equal, a=0*equal)
        refs = equal, equal
        good = observation(self.lib, self.p, self.g, refs, a, a)
        bad = observation(self.lib, self.p, self.g, refs, a, b)
        self.assertTrue(np.all(good.loglr > 0))
        self.assertTrue(np.all(bad.loglr == -3))
        self.assertEqual(infer(self.lib, self.g, good.score)[1]["n12"], 22)
        self.assertEqual(infer(self.lib, self.g, bad.score)[1]["total8"], 0)
        values = [profiles(good, state, .01, 32, 4).mean() for state in range(3)]
        self.assertLess(values[0], 0)
        self.assertLess(0, values[1])
        self.assertLess(values[1], values[2])
        sample = np.ones(n, np.uint8)
        tv = observation(self.lib, self.p, self.g, refs, sample, 1-sample, tv=True)
        self.assertEqual(len(tv.idx), n//2)
        np.testing.assert_allclose(tv.loglr, np.log(.75))

    def test_two_copies(self):
        depth = np.full(len(self.p.cm), 16, np.int32)
        het = SimpleNamespace(depth=depth, a=depth//2)
        hom = SimpleNamespace(depth=depth, a=depth)
        refs = (depth, depth)
        for a, b, agrees in ((het, het, True), (hom, hom, True), (het, hom, False)):
            original = observation(self.lib, self.p, self.g, refs, a, b)
            copy = second_copy(original, [a, b])
            self.assertTrue(((copy.loglr > 0) == agrees).all())
            self.assertFalse(np.shares_memory(original.matrix, copy.matrix))
            np.testing.assert_allclose(copy.matrix[0].sum(axis=1), copy.matrix[1].sum(axis=1))
            self.assertEqual(copy.matrix[1, 0, 1, 0], 0.)

    def test_calibration(self):
        ref = vector([[200, 200, 6, 40]]*64)
        np.testing.assert_array_equal(ref, np.ones_like(ref))
        d = distances(cKDTree(ref), np.array([[1, 1, 1, 1], [0, 0, 0, 0]]))
        np.testing.assert_allclose(d, [0., 2.])
        np.testing.assert_allclose(tail(np.array([0., 0., 1., 2.]), np.r_[d, 3.]), [1., 2/5, 1/5])

    def test_single_allele_replay(self):
        rng = np.random.default_rng(1)
        banks = rng.choice(np.array([-1., 2.], np.float32), (4, 3, SIZE, self.g.size))
        base = np.zeros((2, self.g.size), np.float32)
        extra = rng.integers(2, size=base.shape, dtype=np.uint8)
        model = next(m for m in models() if m[0] == "full_3")
        inputs = (base, extra, model, 57, 256)
        broad, t1 = simulate(self.lib, self.g, banks, *inputs)
        restricted, t2 = simulate(self.lib, self.g, banks[3:], *inputs, single_only=True)
        np.testing.assert_array_equal(t1, t2)
        np.testing.assert_array_equal(broad[:, -1], restricted[:, 0])

    def test_transmission(self):
        banks = np.full((4, 3, SIZE, self.g.size), -2, np.float32)
        banks[:, 1:] = 2.
        blank = np.zeros((2, self.g.size), np.uint8)
        base = np.full(blank.shape, -2, np.float32)
        for i, model in enumerate(models()):
            data, truth = simulate(self.lib, self.g, banks, base, blank, model, 31+i, 512)
            frac = truth/self.g.size
            mean = frac.mean(axis=0)
            self.assertTrue(np.all(np.abs(mean-theoretical(model)) < .001+6*frac.std(axis=0)/np.sqrt(512)))
            self.assertTrue((data[:, 0] == data[:, 1]).all())
            if model[0] == "direct_1":
                self.assertTrue((data[:, :, 2] == 22).all())
            if model[0] == "background":
                self.assertFalse(data.any())
