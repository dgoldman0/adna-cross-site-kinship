"""Exercise bookkeeping, incomplete controls and locking with artificial records only."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from assess import METHODS, check_locks, dates, evaluate, interval
from references import freeze
from run import digest, read, write


class RecoveryTest(unittest.TestCase):
    def setUp(self):
        area = tempfile.TemporaryDirectory()
        self.addCleanup(area.cleanup)
        self.work = Path(area.name)
        self.vault = self.work/"restricted"
        self.people = [dict(code=f"S{i:04}", pop="S", master=f"case{i}", published=f"id{i}",
                            site="Frälsegården" if i < 2 else "Rössberga", lat=58+i, lon=13,
                            date="2900-2800 calBCE", date_method="Direct: IntCal20") for i in range(5)]
        for f in ("key", "inventory","assays"):
            write(self.vault/(f+".tsv"),self.people)

    def test_references(self):
        links = [("S","AADR","1","case0","case1","1"),
                 ("S","AADR","2","case1","case0","1"),
                 ("S","ngsRelate","3","id1","id0","1"),
                 ("S","AADR","4","case1","case2","2"),
                 ("S","ngsRelate","5","id2","id1","3"),
                 ("S","AADR","6","case3","case2","fractional"),
                 ("S","ngsRelate","7","id3","id4","1"),
                 ("S","ngsRelate","8","id0","id9","2"),
                 ("S","ngsRelate","9","id3","id3","1")]
        with patch("references.citations",return_value=links), patch("references.read",side_effect=lambda p:
                [] if p.name=="inputs.tsv" else read(p)):
            freeze(self.work,self.work)
        control = read(self.vault/"controls.tsv")
        self.assertEqual([(r["status"],r["degree"]) for r in control],
                         [("shared","1"),("disagreement","NA"),("fractional","NA"),("paper_only","1")])
        self.assertEqual(len(read(self.vault/"evidence.tsv")),len(links))

    def test_missing_and_changed_lock(self):
        a = self.work/"coded"
        for f in ("checks.tsv","fits.tsv"):
            write(a/f,[dict(panel="S0",status="fit")])
        write(a/"prediction_lock.tsv",[dict(file=f,sha256=digest(a/f)) for f in ("checks.tsv","fits.tsv")])
        with self.assertRaises(FileNotFoundError):
            check_locks(self.work)
        write(self.vault/"label_lock.tsv",[dict(file="key.tsv",sha256=digest(self.vault/"key.tsv"))])
        check_locks(self.work)
        (a/"checks.tsv").write_text("invalid")
        with self.assertRaisesRegex(ValueError,"Broken seal"):
            check_locks(self.work)

    def test_recovery(self):
        key = {r["code"]:r for r in self.people}
        checks = {}
        for name, ids in [("S0",list(key)),("S1",list(key)[:2])]:
            obs = []
            for k,(a,b) in enumerate(combinations(ids,2)):
                r = dict(a=a,b=b,status="scored" if k!=1 else "low_overlap",read_degree="0",
                         markers="10000",tv="2000",disposition="genome",joint="0",votes="0",matched="NA",
                         adaptive_rank="NA",mismatch_rank="NA",**dict.fromkeys(METHODS,"0"))
                if k == 0:
                    r.update(ordinary="1",adaptive_flag="1",adaptive_top="1",adaptive_rank="1",
                             plink_top="1",read_top="1",mismatch_rank="1")
                    if name == "S1":
                        r.update(direct="1",wide_stable="1",ordinary_stable="1")
                if k == 1:
                    r.update(read_native="1",read_degree="2")
                obs.append(r)
            file = self.work/"coded"/name/"predictions.tsv"
            write(file,obs)
            checks[name] = dict(possible=len(obs),scored=len(obs)-int(name=="S0"),
                                read_pairs=len(obs),slots=1,predictions_sha256=digest(file))
        controls = {pair:dict(status="archive_only",degree="2",archive="2")
                    for pair in list(combinations(key,2))[:2]}
        tables = defaultdict(list)
        evaluate("S", self.work, key, controls, checks, tables)
        summary = {(r["panel"],r["method"]):r for r in tables["recovery"]}
        self.assertEqual(summary["S0","read_native"]["hits"],1)
        self.assertEqual(summary["S0","read_native"]["scorable_hits"],0)
        self.assertEqual(summary["SU","adaptive_flag"]["hits"],1)
        self.assertEqual(summary["SU","direct"]["hits"],1)
        self.assertEqual(summary["S0","direct"]["hits"],0)

    def test_date_bins(self):
        target = dates(self.people[0])
        for t, basis, gap in (("2750-2700 BCE","Direct:", "direct_gap_1_100"),
                              ("2600-2500 BCE","Context:", "context_gap_over_100"),
                              ("2850-2710 BCE","Method: Tethering", "family_overlap")):
            self.assertEqual(interval(target,dates(dict(date=t,date_method=basis))),gap)
        self.assertEqual(interval(None,target),"unknown")


if __name__ == "__main__":
    unittest.main()
