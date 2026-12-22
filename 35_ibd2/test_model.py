"""Enumerate parental paths on a tiny map as an independent numerical check."""
from itertools import product
import math
import tempfile
import unittest
import numpy as np

from model import Map, Sites, compile_kernel
from simulate import Family


class Kernel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        cls.lib = compile_kernel(cls.folder.name)

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def test_paths(self):
        pos = np.array([2., 8., 24.])
        b = np.array([.21, .34, .42])
        sites = Sites(np.ones(3, int), pos, np.ones(3, bool), np.array([b,b]), None)
        # One untyped site between observations, one coincident with a marker,
        # and a second chromosome without data.
        m = Map(sites, np.arange(3), 'all', (np.array([1,1,2]), np.array([4.,8.,1.])))
        for pattern in product((0, 1), repeat=3):
            for error in (0., .02):
                y = np.array(pattern)
                ll, post, _ = m.fit(self.lib, y, error=error)
                floor = 2*error*(1-error)
                def emit(k, i):
                    p = floor + (1-2*floor)*b[i]*(1-k/4)
                    return p if y[i] else 1-p
                mass = np.zeros((2, 3))
                for path in product(range(4), repeat=4):
                    prob = .25
                    for a, z, d in zip(path, path[1:], (.02,.04,.16)):
                        r = (1-math.exp(-2*d))/2
                        q = 2*r*(1-r)
                        flips = (a^z).bit_count()
                        prob *= q**flips * (1-q)**(2-flips)
                    for i, j in enumerate((0, 2, 3)):
                        prob *= emit(path[j].bit_count(), i)
                    for i, j in enumerate((1, 2)):
                        mass[i, path[j].bit_count()] += prob
                two = 0.
                for path in product(range(2), repeat=3):
                    p = (.96, .04)[path[0]]
                    for a, z, d in zip(path, path[1:], (.06, .16)):
                        stay = math.exp(-(.35, 3.5)[a]*d)
                        p *= stay if a == z else 1-stay
                    two += p*math.prod(emit(k, i) for i,k in enumerate(path))
                fixed = [math.prod(emit(k, i) for i in range(3)) for k in (0, 1)]
                np.testing.assert_allclose(np.exp(ll[0]), [fixed[1], mass[0].sum(), two, fixed[0]], rtol=1e-12)
                np.testing.assert_allclose(post[:2], mass / mass.sum(axis=1)[:,None], rtol=1e-12)
                np.testing.assert_allclose(post[2], [.25,.50,.25], atol=1e-14)
                self.assertFalse(ll[1:].any())

    def test_chromosome_reset(self):
        sites = Sites(np.array([1,2]), np.array([0.,0.]), np.ones(2, bool),
                      np.full((2,2), .4), np.array([0,1]))
        cells = (sites.chrom,sites.cm)
        ll, prob, _ = Map(sites, np.arange(2), 'all', cells).fit(self.lib, sites.obs)
        np.testing.assert_allclose(ll[:,0], ll[:,1], atol=1e-14)
        np.testing.assert_allclose(prob[:,2], [.25*.8/.7,.25*.2/.3])

    def test_emissions_by_transmitted_state(self):
        # Extremely long distances produce effectively independent draws.
        # Every position lies in the affected region in the ROH condition.
        n = 150000
        sites = Sites(np.ones(n,int), np.arange(n)*1000., np.ones(n,bool),
                      np.full((2,n),.4),np.zeros(n,np.int8))
        cells = sites.chrom,sites.cm
        maps = {mode:Map(sites,np.arange(n),mode,cells) for mode in ('all','tv')}
        f = Family(sites,maps,cells)
        rng = np.random.default_rng(4740)
        obs,truth = f.sample(rng,'sib','rumin')
        np.testing.assert_allclose(np.bincount(truth)/n,[.25,.5,.25],atol=.006)
        np.testing.assert_allclose([obs[truth==k].mean() for k in range(3)],
                                   [.4,.3,.2],atol=.008)
        for scenario,expected in [('rumin',.30),('roh',.20),('error',.30+.4*.0198)]:
            obs,truth = f.sample(rng,'pc',scenario)
            self.assertTrue((truth==1).all())
            self.assertAlmostEqual(obs.mean(),expected,delta=.005)


if __name__ == '__main__':
    unittest.main()
