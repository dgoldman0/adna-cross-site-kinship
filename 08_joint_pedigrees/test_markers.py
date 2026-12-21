"""Checks for the current marker selection and command, separate from Study 8 replay."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

from study import BASE, read

TOOL = BASE/"03_adaptive_kinship"
BUILDER = BASE.parent/"genetic-network-discovery"
if __name__ == "__main__" and len(sys.argv) > 1:
    BUILDER = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(BUILDER))
sys.path.insert(0, str(TOOL))
from joint import markers, model
from joint.inference import Observations, scores
from genetic_kinship import diagnostic, model as current


def example(n=3):
    return dict(chrom=np.repeat([1, 2], 6), bp=np.tile(np.arange(1, 7), 2),
                cm=np.tile([0., .02, .06, .08, .14, .20], 2),
                calls=np.random.default_rng(41).integers(0, 2, (12, n)),
                tv=np.tile([False, True, True, True, True, False], 2),
                ones=np.full(12, 8), zeros=np.full(12, 9))


class Selection(unittest.TestCase):
    def test_separate_spacing_and_holdout(self):
        data = example()
        maps = markers.select(data)
        self.assertEqual(maps["all"].tolist(), [0, 2, 4, 5, 6, 8, 10, 11])
        self.assertEqual(maps["tv"].tolist(), [1, 3, 4, 7, 9, 10])
        audit = markers.audit(data, maps)
        self.assertEqual((audit["tv_in_all"], audit["tv_shared"]), (4, 2))
        held = markers.select(data, exclude=(1,))
        self.assertEqual(held["tv"].tolist(), [7, 9, 10])
        self.assertEqual(held["all"].tolist(), [6, 8, 10, 11])

    def test_filter_before_spacing(self):
        data = example()
        data["calls"][0, :2] = 2
        data["ones"][1] = 4
        data["zeros"][2] = 1
        data["ones"][2] = 14
        data["calls"][3, 2] = 2
        data["cm"][4:6] = [.13, .13]
        maps = markers.select(data)
        for idx in maps.values():
            self.assertEqual(idx[idx < 6].tolist(), [3, 4])
        with self.assertRaises(ValueError):
            markers.select(data, exclude=(1, 2))

    def test_bad_inputs(self):
        for field, value in (("chrom", 0), ("calls", 3), ("cm", np.nan), ("bp", 1), ("cm", -.1)):
            data = example()
            data[field][1] = value
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                markers.select(data)
        data = example()
        with self.assertRaises(ValueError):
            markers.select(dict(data, tv=data["tv"].astype(int)))

    def test_reference_excludes_whole_families_once(self):
        ids = list("ABCD")
        calls = {k:np.full(22, int(k in "ACX")) for k in ids + ["X", "Y"]}
        archive = SimpleNamespace(people={x:{"family":g} for x, g in zip(ids, "1122")},
                                  refs={"1":"X", "2":"Y"}, data=calls, ones=np.full(22, 9),
                                  zeros=np.full(22, 7), chrom=np.arange(1, 23), bp=np.ones(22, int),
                                  cm=np.zeros(22), tv=np.ones(22, bool))
        data = markers.from_archive(archive, ids)
        self.assertTrue((data["ones"] == 8).all() and (data["zeros"] == 6).all())
        self.assertEqual(data["calls"].shape, (22, 4))
        self.assertTrue((archive.ones == 9).all())
        archive.data["Y"][3] = 1
        archive.ones[3] = 8
        with self.assertRaisesRegex(ValueError, "Missing chromosome"):
            markers.from_archive(archive, ids)


class Commands(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from genetic_network.pedigrees.families import families
        cls.models = tuple(families())

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.tmp = Path(directory.name)

    def test_all_trio_views_against_individually_selected_maps(self):
        fn = model.engine(self.tmp)
        extracted = current.engine(self.tmp)
        data = example()
        data["calls"][[1, 4, 6], [1, 0, 2]] = 2
        actual, _ = markers.trio_scores(extracted, data, self.models)
        self.assertEqual(len(actual), 420)
        for name, indices in (("all", [0, 2, 4, 5, 6, 8, 10, 11]), ("tv", [1, 3, 4, 7, 9, 10])):
            obs = Observations(*(data[k][indices] for k in markers.FIELDS))
            expected = [r for r in scores(fn, obs, self.models) if r["markers"] == name]
            self.assertEqual([r for r in actual if r["markers"] == name], expected)
        data["tv"][:] = False
        actual, _ = markers.trio_scores(extracted, data, self.models)
        self.assertTrue(all(r["log_ratio"] == "NA" and r["sites"] == 0
                            for r in actual if r["markers"] == "tv"))

    def test_batched_lookup_preserves_marker_order_across_batches(self):
        self.addCleanup(setattr, sys, "path", sys.path.copy())
        sys.path.insert(0, str(BASE/"18_joint_families"/"extension"))
        import pathmodel as archived
        rng = np.random.default_rng(3107)
        fn = archived.pilot.engine(self.tmp)
        extracted = diagnostic.model.engine(self.tmp)
        data = dict(chrom=np.repeat([4, 7], 36), cm=np.tile(np.arange(36)*.2, 2),
                    ones=rng.permutation(np.tile(np.arange(8, 44), 2)), zeros=np.full(72, 10))
        idx = np.arange(72)
        for n in range(3, 7):
            calls = rng.integers(0, 3, (72, n))
            expected = archived.kernel(n).fit(fn, data, calls, idx)
            observed = diagnostic.likelihoods(extracted, data, calls, idx)
            np.testing.assert_allclose(observed, expected, rtol=0., atol=1e-10)
        data["calls"] = calls
        data["calls"][:, 5] = 2
        result, rows = diagnostic.fit_view(extracted, data, idx, 1, 6, 0)
        self.assertEqual((result["status"], rows), ("insufficient_data", []))

    def test_family_command_and_evidence_guards(self):
        from genetic_network.model import Panel, encode
        ids = list("ABCDEF")
        records = [dict(kind="panel", schema=1, build="synthetic", name="test", min_cm=4)]
        records.extend(dict(kind="person", id=x, assay=x, date="unknown", mean_ce=1000,
                            review="test", root=False, reserved=False) for x in ids)
        panel = self.tmp/"panel.jsonl"
        panel.write_text("".join(encode(r)+"\n" for r in records))
        release = Panel.read(panel).digest
        evidence = self.tmp/"evidence.jsonl"
        arms = [dict(kind="arm", release=release, a=a, b=b, evidence="parent_child",
                     markers=None, detection=None, copy="unknown", parent="unknown", source="test")
                for a, b in zip(ids, ids[1:])]
        archive = self.tmp/"family.npz"
        data = example(6)
        data["calls"][0, 1:4] = 2
        out = self.tmp/"results"

        def run(links, stage="unspaced", assays=ids):
            evidence.write_text("".join(encode(a)+"\n" for a in links))
            np.savez(archive, people=ids, assays=assays, marker_stage=stage, release=release, **data)
            return subprocess.run([sys.executable, "-B", "-m", "joint", panel, "--builder", BUILDER,
                                   "--trio", *ids[1:4], "--path", *ids, "--observations", archive,
                                   "--evidence", evidence, "--out", out],
                                  cwd=TOOL, capture_output=True, text=True)
        for result, reason in [(run(arms[:-1]), "parent_child"),
                               (run(arms + [dict(arms[0], b="F", evidence="hold")]), "Identity hold"),
                               (run(arms, stage="spaced"), "unspaced"),
                               (run(arms, assays=ids[::-1]), "assays")]:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(reason, result.stderr)
            self.assertFalse(out.exists())
        result = run(arms)
        self.assertEqual(result.returncode, 0, result.stderr)
        summary, = read(out/"summary.tsv")
        self.assertEqual((summary["marker_stage"], summary["tv_sites"]), ("unspaced", "6"))
        path, = read(out/"path_markers.tsv")
        self.assertNotEqual(summary["all_indices_sha256"], path["all_indices_sha256"])
        summaries = read(out/"path_assessment.tsv")
        self.assertEqual(len(summaries), 12)
        self.assertTrue(all(r["status"] == "review_only" for r in summaries))
        self.assertEqual({r["sites"] for r in summaries if r["markers"] == "tv"}, {"6"})
        detail = read(out/"path_histories.tsv")
        self.assertEqual(len(detail), 2*(5 + 2*12 + 2*28 + 64))
        self.assertTrue(all(r["chr3"] == "NA" for r in detail))
        self.assertTrue(all(r["decision"] == "review_only" for r in read(out/"assessment.tsv")))


if __name__ == "__main__":
    unittest.main(argv=[sys.argv[0]])
