"""Small exhaustive checks independent of the founder lookup implementation."""
import itertools
import unittest
import numpy as np

from likelihood import Scores, channels, signature, posterior, score, thin
from simulate import windows, PATTERNS, POS, calibration, METHODS


class Test(unittest.TestCase):
    def test_assignments_and_controls(self):
        for n,size in [(3,16),(4,139)]:
            m = Scores(n,n-2)
            self.assertEqual(len(set(map(signature,m.states))),size)
            self.assertEqual(int(m.paired.sum()),n*(n-1)//2)
            for label,states in PATTERNS[n].items():
                for i,s in enumerate(states.split("|")):
                    rows = s.split()
                    code = [signature(r) for r in m.states].index(signature(rows))
                    self.assertEqual(m.common[code],label in POS or (label=="partial" and i==0))
                    if label=="five":
                        self.assertEqual(sum(bool(set(a)&set(b)) for a,b in itertools.combinations(rows,2)),5)
                    if label in ("bridge0","bridge1","bridge2"):
                        self.assertEqual(m.limited[code],label!="bridge0")

    def test_exact_alleles_and_dosage(self):
        f = .25
        m = Scores(3,1)
        for g in itertools.product(range(3),range(2),range(2)):
            def joint(shared):
                result = 0.
                for bits in itertools.product([0,1],repeat=3):
                    prior = np.prod([f if a else 1-f for a in bits])
                    prob = channels(True,.01)[shared+bits[0],g[0]]
                    for j in (1,2):
                        prob *= .01+.49*((shared==g[j])+(bits[j]==g[j]))
                    result += prior*prob
                return result*(f if shared else (1-f))
            mass = [joint(s) for s in (0,1)]
            expected = mass[1]/sum(mass)
            self.assertAlmostEqual(posterior(np.array([g]),1,np.array([f]))[0],expected)
            p = .01+.98*f
            null = [(1-p)**2,2*p*(1-p),p**2][g[0]]*np.prod([p if a else 1-p for a in g[1:]])
            self.assertAlmostEqual(m.log[24*m.size+g@m.strides,m.labels.index("AB/AC/AD")],
                                   np.log(sum(mass)/null))

    def test_coverage_and_missing(self):
        y = np.zeros((100,3),int)
        q = np.arange(100)%4
        tv = np.arange(100)>=50
        rng = np.random.default_rng(13)
        y[:50,1] = -1
        result = score(y,1,np.full(100,.5),tv,q,rng)
        self.assertEqual(result["mixed"],"NA")
        self.assertEqual((result["ts"],result["tv"]),(0,50))
        self.assertTrue(np.array_equal(thin(np.array([[2,0,1]]),1,rng,1)[0],[[1,0,1]]))

    def test_sites_and_splits(self):
        p = dict(pos=np.arange(501),cm=np.linspace(0,10,501),tv=np.arange(501)%2==1)
        _,idx,q,anchors,held = windows(p)[10][0]
        self.assertFalse(set(idx)&(set(held)|set(anchors)))
        self.assertFalse(set(anchors)&set(held))
        self.assertEqual(set(q),set(range(4)))
        model = Scores(3,1)
        scores = np.zeros((1,4,len(model.states)))
        scores[0,:2,model.labels.index("AB/AC/AD")] = 10
        scores[0,2:,-1] = 10
        self.assertEqual(model.compare(scores)[2],"left2")

    def test_false_discovery_rule(self):
        rows = [dict(n=3,length=5,case="common",**dict.fromkeys(METHODS,1.))]*20
        rows += [dict(n=3,length=5,case="background",**dict.fromkeys(METHODS,.5))]
        t = calibration(rows)
        self.assertEqual(t[0]["threshold"],.5)
        self.assertEqual(t[-1]["threshold"],"abstain")


if __name__=="__main__":
    unittest.main()
