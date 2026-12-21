"""Small boundary examples independent of the historical outcomes."""
from dataclasses import replace
import unittest
from unittest.mock import patch

from proposals import ARMS, Candidate, blind_routes, controls, intersect, select
from report import evaluate, portion, status


def sample(seed="A", target="x", high=6.):
    return Candidate("p","o",target,seed,seed,"o>"+target,(1,10,0.,high),0,1,None,"unavailable",0.,"-")


class Ranking(unittest.TestCase):
    def test_count_mask(self):
        source = dict(seed="A", origin="o", target="x", a="p", b="q", window="w", older="0", retained="1",
                      path="o>x", start_bp="1", end_bp="10", start_cm="0", end_cm="6", feasible="3",
                      destination="1", destination_retained="0", ordered="0")
        with patch("proposals.old", return_value=[source, dict(source, feasible="0", ordered="1")]):
            first, = blind_routes()
            source.update(destination="0", destination_retained="1", ordered="2")
            self.assertEqual(blind_routes(),[first])
        self.assertFalse({"destination","destination_retained","ordered","feasible"} & set(first))

    def test_physical_and_genetic_overlap(self):
        a = (1,10,.1,6.1)
        self.assertEqual(intersect(a, (3,11,2.1,10)), (3,10,2.1,6.1))
        self.assertIsNone(intersect(a, (10,15,.1,6.1)))
        self.assertIsNone(intersect(a, (3,11,2.100001,10)))

    def test_separate_rules(self):
        a = sample()
        b = replace(sample("B","y",5),coefficient=0.)
        candidates = [a,b]
        def best(arm):
            return min(candidates,key=lambda r:r.rank(arm)).seed
        self.assertEqual(best("roles"),"B")
        self.assertEqual(best("joint"),"A")
        candidates.append(replace(sample("C","z",4),coefficient=.25))
        candidates.append(replace(sample("D","z",4),score=2.,side="father"))
        candidates.append(replace(a,witness="E",overlap_score=2.))
        self.assertEqual([best(k) for k in ARMS],["A","B","C","D","A"])

    def test_review_cost_and_deduplication(self):
        a = sample()
        b = replace(a,person="q")
        c = replace(a,seed="C",witness="A",overlap_score=3.)
        pool = [a,b,c,replace(c,source="B")]
        chosen,opps = select(pool)
        self.assertEqual((chosen,opps),select(pool[::-1]))
        self.assertTrue(all(r["slots"]==1 for r in opps))
        self.assertEqual(len(chosen), 2*3*len(ARMS))
        for (_,budget,_,p),arm,_,r in chosen:
            self.assertEqual(r.seed,"C" if arm=="expanded" and p!="q" else "A")

    def test_control_strength_and_exclusion(self):
        def item(a,b,left,grid="AA",w="W"):
            return dict(window=w,grid=grid,a=a,b=b,left_lr=left,right_lr=11.)
        match = controls(dict(k=item("p","q",10.), z=item("a","b",9.), b=item("d","e",12.),
                              a=item("p","s",10.), c=item("v","q",10.), d=item("v","w",10.,"AB"),
                              f=item("f","g",10.,w="Y")))
        self.assertEqual(match("k"), ["b","z"])
        self.assertEqual(match("f"), [])


class Recovery(unittest.TestCase):
    def test_local_evidence_and_positive_portion(self):
        t = dict(direct="pass",local="insufficient",portion_n=20,portion_tv=5,portion_z=1.,portion_ztv=.1)
        self.assertEqual(status(t,"full"),"pass")
        self.assertEqual(status(t,"restricted"),"insufficient")
        self.assertEqual(status(dict(t,local="NA"),"restricted"),"pass")
        self.assertTrue(portion(t))
        for name,value in (("portion_tv",4),("portion_n",19),("portion_ztv",0),("portion_z",0)):
            self.assertFalse(portion(dict(t,**{name:value})))

    def test_unit_earlier_and_duplicate_origins(self):
        t = dict(origin="o",target="x",a="p",b="q",seed="A",earlier="0",direct="pass",local="NA",
                 historical="pass",portion_n=20,portion_tv=5,portion_z=1.,portion_ztv=.5,
                 background_n=2,background_full=1)
        r = dict(origin="o",person="p",source="A",start="p")
        rows = [(r,t),(dict(r,origin="v"),dict(t,origin="v",earlier="1")),
                (dict(r,origin="w"),dict(t,origin="w",earlier="1",historical="insufficient"))]
        stats,_ = evaluate(("full","one","baseline"),rows,{"x":{"component":"C"}},{("A","o")})
        self.assertEqual([stats[k] for k in ("reviews","tasks","both_reviews","both","earlier")],
                         [3,1,2,1,1])
        self.assertEqual(stats["after_direct_insufficient"],1)
        self.assertEqual(stats["background_direct"],"0.5000000000")


if __name__ == "__main__":
    unittest.main()
