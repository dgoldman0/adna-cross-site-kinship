"""Independent enumeration of founder alleles and sampling directions."""
import itertools
import unittest

import numpy as np

from model import prediction, ratios, passes, scores


class Transmission(unittest.TestCase):
    def test_conditional(self):
        for f in (.04,.22,.5,.83,.96):
            tab = np.zeros((2,2,5))
            for t,u,m,w in itertools.product((0,1), repeat=4):
                k = t+u+m+w
                prob = f**k*(1-f)**(4-k)
                for a,b in itertools.product((t,u),(t,m)):
                    tab[a,b] += prob/4 * np.array([(t+w)/2,(u+w)/2,(m+w)/2,(u+m)/2,1])
            for a,b in itertools.product((0,1),repeat=2):
                p = np.array([f])
                expect = tab[a,b,:4]/tab[a,b,4]
                q = prediction(p,a,b)[0]
                np.testing.assert_allclose(q[:4],expect)
                np.testing.assert_allclose(prediction(1-p,1-a,1-b)[0],1-q)
                for x in (0,1):
                    value = ratios(p,a,b,x)
                    np.testing.assert_allclose(value,ratios(p,a,b,np.array([x])))
                    np.testing.assert_allclose(np.exp(value[0,:4])*(f if x else 1-f),
                                               expect if x else 1-expect)

    def test_strict(self):
        rows = np.array([[1,0,0,1,1,2],[0,-1,-1,-1,2,-2],[1,1,0,0,-2,0],[1,.9,0,.9,2,2]])
        np.testing.assert_equal(passes(rows),[True,False,False,True])
        np.testing.assert_equal(passes(rows,True),[False,False,False,True])
        np.testing.assert_equal(scores(rows)[0],[1,2,1,3])


if __name__=="__main__":
    unittest.main()
