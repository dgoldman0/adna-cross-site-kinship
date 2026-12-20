"""Numerical controls independent of the real family outcomes."""
from itertools import product
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

from study import BASE, setup

BUILDER = BASE.parent/"genetic-network-discovery"


class Numerical(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        setup(BUILDER)
        from genetic_network.pedigrees.families import families
        from joint import model
        cls.m = model
        cls.families = {f.name:f for f in families()}
        cls.tmp = tempfile.TemporaryDirectory()
        cls.fn = model.engine(cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_expected_sharing(self):
        # A random allele from each relative halves the coefficient of relationship.
        for f in self.families.values():
            index, weights = self.m.states(f)
            probs = weights[index].mean(axis=0)
            self.assertAlmostEqual(probs.sum(),1.)
            for j,d in enumerate(f.degrees(),1):
                expected = .5**(d+1) if d else 0
                self.assertAlmostEqual(probs[j]+probs[4],expected,msg=f.name)

    def test_predictive(self):
        p = self.m.probabilities([8],[4],error=0)
        np.testing.assert_allclose(p.sum(axis=1),1.)
        self.assertAlmostEqual(p[0,7,0],(8.5*9.5*10.5)/(13*14*15))
        self.assertAlmostEqual(p[0,7,4],8.5/13)
        self.assertEqual(p[0,3,4],0)
        self.assertAlmostEqual(p[0,6,1],(8.5*4.5)/(13*14))
        p = self.m.probabilities([8],[4])
        for j in range(3):
            calls = np.array([[1,0,1]])
            idx = 5 & ~(4>>j)
            calls[0,j] = 2
            v = p[0,idx]+p[0,idx+(4>>j)]
            np.testing.assert_allclose(self.m.emissions(p,calls)[0],v/v[0])

    def test_forward_by_enumeration(self):
        f = self.families["descent_2_1"]
        index, weights = self.m.states(f)
        n = len(index)
        q = self.m.transitions([1,1,2],[2,9,2])
        emissions = np.array([[1,.9,1.2,.7,1.5],[1,1.2,1.4,1.,.8],[1,.7,.85,1.4,.91]])
        terms = emissions @ weights[index].T
        total = 0
        for x,y,z in product(range(n),repeat=3):
            diff = (x^y).bit_count()
            pr = q[1]**diff * (1-q[1])**(int(math.log2(n))-diff)
            total += terms[0,x]*terms[1,y]*terms[2,z]*pr/(n*n)
        self.assertAlmostEqual(self.m.fit(self.fn,emissions,q,[f])[f.name],math.log(total),6)
        with self.assertRaises(ValueError):
            self.m.transitions([1,1],[1,0])

    def test_blind_arms_and_degraded_data(self):
        from joint.inference import Observations,scores
        data = np.array([[1,0,1],[0,0,0],[2,1,1],[0,0,2],[1,2,0]],np.uint8)
        obs = Observations(np.ones(5),np.arange(5),np.full(5,12),np.full(5,10),
                           data,np.zeros(5,bool))
        rows = list(scores(self.fn,obs,self.families.values()))
        arm = {r["model"]:r for r in rows if r["view"]=="arms" and r["markers"]=="all"}
        for d in (1,2,3,4):
            a,b = (arm[f"{name}_{d}_{d}"] for name in ("descent","separate"))
            self.assertEqual(a["ac"],0)
            self.assertEqual(a["sites"],4)
            self.assertAlmostEqual(a["log_ratio"],b["log_ratio"])
        self.assertTrue(all(r["log_ratio"]=="NA" for r in rows if r["markers"]=="tv"))
        with self.assertRaises(ValueError):
            self.m.emissions(obs.matrix(),np.full((5,3),2))

    def test_genedrop(self):
        n = 120
        chrom = np.ones(n)
        cm = np.arange(n)
        calls = np.ones((n,3),bool)
        calls[20:30,0] = False
        def draw():
            return self.m.simulate(self.families["branches_2_2"],chrom,cm,cm+2,cm+2,
                                   calls,np.random.default_rng(17))
        np.testing.assert_array_equal(draw(),draw())
        np.testing.assert_array_equal(draw()==2,~calls)


if __name__=="__main__":
    if len(sys.argv)>1:
        BUILDER = Path(sys.argv[1])
    unittest.main(argv=[sys.argv[0]])
