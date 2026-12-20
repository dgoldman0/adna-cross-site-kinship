"""Synthetic read, genomic-interval and calibration checks for the Saipan test."""
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import toolkit
from adaptive import PILOT_FILE, PILOT_HASH, pinned_model
from panels import PACIFIC, digest
import epi_download
from saipan_selection import masks
from stability import Selection, compile_priority
from epi_reads import contrast, matched
from saipan import groups
from saipan_regions import CHROMS, bins, decode, intersection
from saipan_stats import analyze, footprints, profile, statistics
from verify_saipan import check_comparisons


def counts(a, b, other=0):
    v = np.zeros((len(a), 3, 3), int)
    v[:, 0, 0], v[:, 0, 1], v[:, 0, 2] = a, b, other
    return v


class Saipan(unittest.TestCase):
    def test_exact_boundaries(self):
        pooled = decode("1:1.00:31.00,2:20.00:81.00")
        late = decode("1:2.00:34.00,2:19.00:74.00")
        self.assertEqual(intersection(pooled, late), [(1, 200, 3100), (2, 2000, 7400)])
        with self.assertRaises(ValueError):
            decode("1:0.00:11.99")
        p = SimpleNamespace(chrom=np.repeat([1, 2], 90), cm=np.tile(np.arange(90), 2),
                            bp=np.tile(np.arange(1, 91), 2))
        _, inside, outside, ticks = footprints(p, dict(pooled=pooled, late=late), (2, 4300, 6000))
        self.assertEqual(ticks[inside["core"]].tolist(), list(range(4300, 6001, 100)))
        self.assertEqual(inside["six"].size, 31+62)
        self.assertEqual(inside["other_five"].size, 31)
        np.testing.assert_equal(outside["core"], outside["chr2"])
        self.assertTrue((p.chrom[outside["core"]] == 2).all())
        self.assertEqual(len(outside["six"]), (90-34)+(90-63))
        self.assertFalse(np.intersect1d(inside["six"], outside["six"]).size)
        for end in (6000, 6300):
            sites = [q for lo, hi, last in bins(4300, end) for q in range(lo, hi+int(last))]
            self.assertEqual(sites, list(range(4300, end+1)))

    def test_single_library(self):
        v = counts([10, 10, 6, 5, 3, 2, 0], [0, 0, 0, 0, 3, 5, 10], [0, 1, 0, 0, 0, 0, 0])
        a = profile(v, np.array([True]*6+[False]))
        self.assertEqual(a.g.tolist(), [2, 2, 2, -1, 1, 1, 0])
        self.assertEqual(a.carrier.tolist(), [True, True, True, False, True, True, True])
        self.assertEqual(a.unanimous.tolist(), [True, False, False, False, False, False, True])
        self.assertFalse((np.abs(a.g-a.g) == 2).any())
        b = profile(counts([0]*7, [10]*7), np.ones(7, bool))
        conflicts = (a.g >= 0) & (np.abs(a.g-b.g) == 2)
        self.assertEqual(np.flatnonzero(conflicts).tolist(), [0, 1, 2])
        self.assertEqual(np.flatnonzero(conflicts & a.unanimous & b.unanimous).tolist(), [0])

    def test_library_identity(self):
        row = dict(ID="run_half_S24591.Y1.E2.L1_lane", SM="I24591", LB="S24591.Y1.E2.L1")
        bam = SimpleNamespace(header=SimpleNamespace(to_dict=lambda: dict(RG=[row])))
        with patch("saipan.check_build"):
            self.assertEqual(groups(bam, "I24591"), {row["ID"]: 0})
            with self.assertRaises(ValueError):
                groups(bam, "I24592")
            row["LB"] = "S24591.Y1.E2.L2"
            with self.assertRaises(ValueError):
                groups(bam, "I24591")

    def test_spike_in(self):
        # Draw four independent chromosomal copies. In the first half only,
        # share one, at the same frequencies and depths as the controls.
        rng = np.random.default_rng(2459124592)
        n = 24000
        frequency = np.tile(rng.choice([.08, .21, .39], n), 2)
        depth = np.tile(rng.choice([7, 10, 15], n), 2)
        u, v, w, z = rng.binomial(1, frequency, (4, 2*n))
        w[:n] = u[:n]

        def reads(copies):
            a = rng.binomial(depth, .01+.49*copies)
            return profile(counts(a, depth-a), np.ones(2*n, bool))

        a, b = reads(u+v), reads(w+z)
        ok = (a.g >= 0) & (b.g >= 0)
        x = np.arange(2*n)
        f, c = x[ok & (x < n)], x[ok & (x >= n)]
        opposite = np.abs(a.g-b.g) == 2
        group = np.rint(frequency*100).astype(int)*20+depth
        r = matched(f, c, group, opposite)
        self.assertEqual(r["matched"], len(f))
        self.assertGreater(r["expected"], 500)
        self.assertLess(r["seen"], .1*r["expected"])
        m = statistics(f, c, group, dict(conflict=opposite))
        self.assertEqual((m["conflict"], m["conflict_expected"]), (r["seen"], r["expected"]))
        split = len(c)//2
        baseline = matched(c[:split], c[split:], group, opposite)
        self.assertAlmostEqual(baseline["focal_rate"], baseline["matched_rate"], delta=.015)

    def test_selection_masks(self):
        k = np.tile(np.arange(120), 22)
        p = SimpleNamespace(chrom=np.repeat(np.arange(1, 23), 120),
                            cm=k*.02, tv=k%3 == 1)
        use = np.ones(len(k), bool)
        pilot = next((f for f in (PILOT_FILE, PACIFIC/"work/pilot.py")
                      if f.exists() and digest(f) == PILOT_HASH), None)
        if pilot is None:
            self.skipTest("The pinned pilot is unavailable")
        with tempfile.TemporaryDirectory() as tmp:
            api = pinned_model(pilot, Path(tmp))
            sampler = Selection(api["compile_hmm"](), compile_priority(tmp))
            runs = list(masks(p, use, api, sampler))
            self.assertEqual(len(runs), 21)
            np.testing.assert_array_equal(runs[0][1], (k%2 == 0) | p.tv)
            self.assertEqual(runs[0][2], dict(all_n=22*60, tv_n=22*40))
            for _, selected, counts in runs[1:]:
                self.assertTrue(selected[p.tv].all())
                self.assertEqual(counts["tv_n"], 22*40)
            self.assertTrue((runs[0][1] != runs[1][1]).any())
            p.cm[3] = -1.
            with self.assertRaises(ValueError):
                next(masks(p, use, api, sampler))

    def test_missing_controls(self):
        focal = np.arange(3)
        outside = np.arange(3, 5)
        groups = np.array([2, 4, 2, 2, 2])
        event = np.array([True, True, False, False, True])
        r = contrast(focal, outside, groups, event)
        self.assertEqual((r["sites"], r["observed"]), (3, 2))
        self.assertEqual((r["matched"], r["seen"], r["expected"]), (2, 1, 1))
        r = contrast(focal[1:2], outside, groups, event)
        self.assertEqual((r["matched"], r["focal_rate"], r["matched_rate"]), (0, "NA", "NA"))

    def test_all_tables(self):
        # Verify complete matched summaries with zero-depth positions, a
        # deliberately withheld category and a known discordant genotype.
        k = np.tile(np.arange(600), len(CHROMS))
        p = SimpleNamespace(chrom=np.repeat(CHROMS, 600), cm=k/10., bp=1000+k, tv=k%4 == 1,
                            joint=k%3 != 1, retained=k%3 == 0, retained_late=k%3 == 2,
                            called=np.full(len(k), 101), maf=np.choose(k%3, [.3, .01, .04]),
                            minor_first=np.ones(len(k), bool), local_calls=k%30, local_minor=k%2)
        forward = dict(pooled=[(c, 1000, 4000) for c in CHROMS], late=[(c, 900, 4020) for c in CHROMS])
        spans, inside, outside, ticks = footprints(p, forward, (2, 1050, 2250))
        depth = np.where(k%5, 11, 0)
        second = np.where(k%7, depth, 0)
        people = [SimpleNamespace(counts=counts(a, depth-a), raw=depth) for a in (depth, second)]
        a, b = [profile(s.counts, p.minor_first) for s in people]
        tables = dict(intervals=spans)
        analyze(p, people, a, b, inside, outside, ticks, tables)
        for name, rows in tables.items():
            tables[name] = [{z: str(v) for z, v in r.items()} for r in rows]
        totals = {(r["region"], r["markers"]): r for r in tables["coverage"]}
        check_comparisons(tables.get, totals)
        self.assertGreater(int(totals["core", "all"]["strict"]), 0)
        self.assertTrue(all(v["seen"] == v["observed"] for v in tables["contrasts"]))

    def test_reassembly(self):
        from hashlib import md5
        from io import BytesIO
        data = b"123456789abcd"
        records = (("ERR000000", "test.bam", len(data), md5(data).hexdigest()),)

        def reply(req, timeout):
            start, end = map(int, req.get_header("Range").split("=")[1].split("-"))
            handle = BytesIO(data[start:end+1])
            handle.status = 206
            handle.headers = {"Content-Range": f"bytes {start}-{end}/{len(data)}"}
            return handle

        with tempfile.TemporaryDirectory() as tmp, patch("epi_download.CHUNK", 4), patch(
                "epi_download.urlopen", side_effect=reply) as fetch:
            target = Path(tmp)/"test.bam"
            target.write_bytes(data[:5])
            part = Path(tmp)/"test.bam.8.part"
            part.write_bytes(data[8:10])
            epi_download.download(Path(tmp), records)
            self.assertEqual(target.read_bytes(), data)
            self.assertEqual(part.read_bytes(), data[8:12])
            fetch.reset_mock()
            epi_download.download(Path(tmp), records)
            fetch.assert_not_called()
