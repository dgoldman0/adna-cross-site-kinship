"""Run from this folder with Genetic Network Discovery on PYTHONPATH."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import unittest

from study import HERE, ROOT, PAC, SCREENS, read

TOOL = ROOT/"03_adaptive_kinship"


class Interfaces(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from genetic_network import model
        cls.builder = Path(model.__file__).resolve().parents[1]
        cls.panel = model.Panel.read(PAC/"panel.jsonl")

    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.tmp = Path(folder.name)

    def command(self,*args):
        return subprocess.run([sys.executable,"-B",*args],cwd=TOOL,check=True,capture_output=True)

    def save(self,name,rows):
        path = self.tmp/name
        with path.open("w",encoding="utf8",newline="") as f:
            for i,row in enumerate(rows):
                if not i:
                    writer = csv.DictWriter(f,list(row),delimiter="\t")
                    writer.writeheader()
                writer.writerow(row)
        return path

    def test_pair_files(self):
        roster = ROOT/"02_pacific/outputs/pooled/roster.tsv"
        for kind,path in (("screen",SCREENS/"periods/late/screen.tsv"),
                          ("stability",TOOL/"outputs/stability/pairs.tsv")):
            args = [] if kind=="screen" else ["--study","pooled"]
            self.command("temporal.py","--builder",self.builder,"--roster",roster,"--pairs",path,
                         "--out",self.tmp/kind,*args)
            old = [r for r in read(path) if r.get("study","pooled")=="pooled"]
            new = read(self.tmp/kind/"pairs.tsv")
            self.assertEqual(old,[{k:r[k] for k in old[0]} for r in new])
            for r in new:
                if r.get("trigger")=="0" or r.get("call")=="asymmetric":
                    self.assertEqual(r["dated_rank"],"NA")
            if kind=="screen":
                self.assertEqual((len(new),sum(r["genetic_rank"]!="NA" for r in new)),(101,100))

    def test_ranks_and_missing(self):
        sys.path.insert(0,str(TOOL))
        from temporal import annotate
        from genetic_network.chronology import Birth
        profiles = {"A":Birth(0,1),"B":Birth(10,1),"C":Birth(20,1),
                    "D":Birth(200,1),"E":None,"F":Birth(60,1)}
        cases = [dict(id1="A",id2=x,z=z,call=status) for x,z,status in
                 (("B",5,"genome"),("C",4,"segment"),("D",9,"segment"),
                  ("E",7,"genome"),("F",10,"check_identity"))]
        rs = annotate(cases,profiles)
        self.assertEqual([r["dated_rank"] for r in rs],[1,2,4,3,"NA"])
        self.assertEqual([r["genetic_rank"] for r in rs],[3,4,1,2,"NA"])
        self.assertEqual(rs[3]["time_kin"],"NA")
        self.assertEqual(rs[2]["time_kin"],0)
        self.assertEqual(rs[4]["calendar_status"],"hold")
        with self.assertRaises(ValueError):
            annotate(cases+cases,profiles)

    def test_groups(self):
        from prepare_groups import prepare
        prepare(self.tmp/"inputs")
        measures = self.tmp/"inputs/measurements.tsv"
        cov = self.tmp/"inputs/covariates.tsv"
        for a,b in (("I24255.AG","I24613.AG"),("I24517.AG","I24614.AG")):
            self.command("-m","genetic_network.pedigrees",PAC/"panel.jsonl","--groups",a,b,
                         "--hide",a,b,"--measurements",measures,"--covariates",cov,"--out",self.tmp/b)
            expected = [r for r in read(HERE/"outputs/groups.tsv") if (r["hidden_a"],r["hidden_b"])==(a,b)]
            got = read(self.tmp/b/"groups.tsv")
            self.assertEqual(got,[{k:r[k] for k in got[0]} for r in expected])

    def test_dated_joint(self):
        import numpy as np
        ids = ["I24576.AG","I24517.AG","I24596.AG"]
        dates = self.save("dates.tsv",
            (dict(release=self.panel.digest,person=x,kind="birth",early=y,late=y,
                  age_min=0,age_max=0,source="synthetic dates")
             for x,y in zip(ids,[1100,1140,1190])))
        obs = self.tmp/"synthetic.npz"
        np.savez(obs,release=self.panel.digest,people=ids,assays=ids,chrom=[1,1,2,2],cm=[1,2,1,2],
                 ones=[10]*4,zeros=[10]*4,tv=[True,False,True,False],
                 calls=[[1,0,1],[0,1,0],[1,1,1],[0,0,1]])
        original = self.tmp/"original"
        self.command("-m","joint",PAC/"panel.jsonl","--builder",self.builder,"--trio",*ids,
                     "--observations",obs,"--out",original)
        saved = {p:p.read_bytes() for p in original.iterdir()}
        self.command("temporal.py","--builder",self.builder,"--panel",PAC/"panel.jsonl",
                     "--joint",original,"--dates",dates,"--out",self.tmp/"dated")
        self.assertEqual(saved,{p:p.read_bytes() for p in original.iterdir()})
        rows = {r["model"]:r for r in read(self.tmp/"dated/chronology.tsv")}
        self.assertEqual(len(rows),70)
        self.assertEqual(rows["descent_1_1"]["joint_mass"],"1.0")
        self.assertEqual(rows["separate_1_1"]["joint_mass"],"0.0")
        self.assertEqual(len(read(self.tmp/"dated/dated_assessment.tsv")),3)


if __name__=="__main__":
    unittest.main()
