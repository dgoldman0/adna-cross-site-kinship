"""Small exact, symmetry, breakpoint and masking checks."""
from itertools import product
import unittest
import numpy as np

from panel import LAYOUTS
from model import model,orient,allele_loss
from likelihood import signature,Scores
from supplement import combined,masses
from likelihood import posterior,channels
from trials import patterns,POS,observe


class Checks(unittest.TestCase):
    def test_states(self):
        for l in LAYOUTS:
            m=model(l)
            self.assertEqual(len(m.states),26 if len(l)==3 else 249)
            np.testing.assert_array_equal(m.rev[m.rev],np.arange(len(m.states)))
            for case,patterns_ in patterns(len(l)).items():
                for j,row in enumerate(patterns_):
                    states=[i for i,u in enumerate(m.states) if signature(row)==signature(u)]
                    self.assertTrue(states)
                    for i in states:
                        self.assertEqual(i in m.yes,case in POS or (case=="partial" and j==0))
                        if case.startswith("drop"):
                            self.assertIn(i,m.absent[int(case[-1])])
                        if case=="cycle" and len(l)==4:
                            self.assertEqual(sum(bool(set(x)&set(y)) for a,x in enumerate(row)
                                                 for y in row[a+1:]),5)

    def test_unordered_matches_previous(self):
        for l in LAYOUTS:
            now=model(l)
            d=l.count("D")+1
            old=Scores(len(l),d)
            columns=[list(map(signature,old.states)).index(signature(s)) for s in now.states]
            for k in range(now.size):
                a,b=divmod(k,now.strides[0])
                u=((a//2)+(a%2))*now.strides[0]+b
                np.testing.assert_allclose(now.blind[k::now.size],old.log[u::old.size][:,columns],
                                           atol=1e-10,rtol=0)
                j=(2*(a%2)+a//2)*now.strides[0]+b
                np.testing.assert_allclose(now.log[k::now.size],now.log[j::now.size][:,now.rev],
                                           atol=1e-10,rtol=0)

    def test_phased_emission(self):
        m=model("PSS")
        j=m.names.index("AB/AC/AD")
        f=.24
        for a,b,c,d in product(range(2),repeat=4):
            joint=0.
            for shared,private in product(range(2),repeat=2):
                def emit(z,x):
                    return .99 if z==x else .01
                def pr(x):
                    return f if x else 1-f
                def sampled(x):
                    return (emit(x,shared)+.01+.98*pr(x))/2
                joint+=pr(shared)*pr(private)*emit(a,shared)*emit(b,private)*sampled(c)*sampled(d)
            independent=np.prod([.01+.98*pr(x) for x in (a,b,c,d)])
            code=np.array([2*a+b,c,d])@m.strides
            self.assertAlmostEqual(np.log(joint/independent),m.log[23*m.size+code,j])

    def test_change_kinds(self):
        m=model("PDS")
        a=m.names.index("AB/AC/AD")
        b=m.rev[a]
        z=m.absent[2][0]
        bins=np.zeros((8,len(m.states)))
        bins[:3,a]=10
        bins[3:,b]=10
        r=m.fit(bins)
        self.assertEqual((r["side"],r["cut"]),(0,3))
        self.assertGreater(r["phase"],r["fixed"])
        np.testing.assert_array_equal(orient(r,np.array([.2,.8])),[0,1])
        bins[3:,b]=0
        bins[3:,z]=10
        r=m.fit(bins)
        self.assertEqual((r["alt"],r["altcut"]),("left",3))
        self.assertLess(r["phase"],0)

    def test_complete_sites(self):
        y=np.ones((40,3),int)
        v=np.arange(40)%2==1
        x=np.arange(40)/40
        m=model("PDS")
        self.assertTrue(m.compare(y,x,v,x)[0]["eligible"])
        y[:12,1]=-1
        r=m.compare(y,x,v,x)[0]
        self.assertEqual((r["ts"],r["tv"],r["phase"]),(14,14,"NA"))

    def test_held_person_hidden(self):
        y=np.array([[1,0,1],[2,1,0],[1,1,0],[2,2,1]])
        f=np.full(4,.3)
        k=np.ones(4,bool)
        r=dict(side=0,cut=0,fixed_side=0)
        def losses():
            return next(allele_loss(y,"PDS",f,k,f,np.array([1,0,1,0]),k,r,True))
        a=losses()
        y[:,0]=3-y[:,0]
        y[:,2]=1-y[:,2]
        b=losses()
        self.assertEqual(a["joint"],b["joint"])
        self.assertNotEqual(a["correct"],b["correct"])

    def test_secondary_sharing(self):
        for l in ("DS","SS","DDS"):
            y=np.array(list(product(*(range(3 if k=="D" else 2) for k in l))))
            f=np.full(len(y),.34)
            a,b=masses(y,l,f)
            self.assertAlmostEqual(a.sum(),1.)
            self.assertAlmostEqual(b.sum(),1.)
            np.testing.assert_allclose(combined(y,l,f,0.),posterior(y,l.count("D"),f))
            joint=np.zeros_like(b)
            for pattern in product([0,1],repeat=len(l)):
                target=pattern[0]
                mass=np.full(len(y),np.prod([.34 if x else .66 for x in pattern]))
                for j,kind in enumerate(l):
                    other=pattern[min(j+1,len(l)-1)]
                    mass*=channels(kind=="D",.01)[target+other,y[:,j]]
                joint[:,target]+=mass
            np.testing.assert_allclose(b,joint)

    def test_exchange_preserves_dosage(self):
        h=np.array([[[0,1],[1,1],[0,1]],[[1,0],[0,1],[1,1]]])
        def obs(x):
            return observe(h,"PDS",np.zeros((2,3)),np.zeros((2,3)),np.ones(h.shape),x)
        old=obs([False,False])
        new=obs([False,True])
        np.testing.assert_array_equal(old[:,1:],new[:,1:])
        np.testing.assert_array_equal(new[:,0],[1,1])


if __name__=="__main__":
    unittest.main()
