"""Small numerical checks with synthetic diploid genotypes and birth ranges."""
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np

import diploid
from dates import bounds, compatible
from hypotheses import histories


class Tests(unittest.TestCase):
    def test_observation(self):
        # Integrate the four parental alleles explicitly. A and C are the
        # parents of B, so the child has one copy from each. Withhold each
        # person in turn as well as checking the complete trio.
        pattern = diploid.canonical(((0,1),(0,2),(2,3)))
        counts = np.array([[[3,0],[1,3],[0,6]],[[0,0],[1,3],[0,6]],
                           [[3,0],[0,0],[0,6]],[[3,0],[1,3],[0,0]]])
        x = np.array([10,12,8,7])
        y = np.array([14,4,6,11])
        ratios = diploid.likelihoods(x,y,counts,[pattern],.01)
        for i,obs in enumerate(counts):
            def sum_over_copies(labels):
                t = 0.
                for genotype in product((0,1),repeat=max(labels)+1):
                    a,b = x[i]+.5,y[i]+.5
                    w = 1.
                    for u in genotype:
                        w *= (a if u else b)/(a+b)
                        a,b = a+u,b+1-u
                    for j,(f,s) in enumerate(obs):
                        dosage = sum(genotype[l] for l in labels[2*j:2*j+2])
                        p = [.01,.5,.99][dosage]
                        w *= p**f*(1-p)**s
                    t += w
                return t
            expected = sum_over_copies([0,1,0,2,2,3])/sum_over_copies(range(6))
            self.assertAlmostEqual(ratios[pattern][i],expected,places=11)

    def test_degrees(self):
        for _,m in histories():
            patterns,index = diploid.states(m)
            states = np.array(patterns)[index].reshape(-1,3,2)
            for (i,j),d in zip([(0,1),(1,2),(0,2)],m.degrees(),strict=True):
                count = (states[:,i,:,None] == states[:,j,None,:]).sum(axis=(1,2))
                self.assertEqual(count.mean(),2**(1-d) if d else 0.)

    def test_calendar(self):
        from genetic_network.chronology import Birth
        for _,m in histories():
            for x,y,z in [(-1220,-1199,-1210),(-1270,-1258,-1310),(-1280,-1250,-1200)]:
                times = [Birth.observed(k,k+1,0,2) for k in (x,y,z)]
                expected = 0
                for a,b,c in product(*(range(t.first,t.last+1) for t in times)):
                    if m.feasible({k:(v,v) for k,v in zip("ABC",(a,b,c),strict=True)}):
                        expected += (times[0].weights[a-times[0].first]*times[1].weights[b-times[1].first]*
                                     times[2].weights[c-times[2].first])
                self.assertEqual(compatible(bounds(m.edges),times),expected,m.name)


if __name__ == "__main__":
    sys.path.insert(0,str(Path(sys.argv.pop(1)).resolve()))
    unittest.main()
