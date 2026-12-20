"""Synthetic checks for the Epi read analysis. No archive download is needed."""
from importlib.util import find_spec
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from epi_alignments import compile_counter, stream
from epi_download import resume
from epi_reads import calls, components, genotype, matched, mismatch, strata


class Reads(unittest.TestCase):
    def test_likelihood(self):
        # Six reads all the same clear the likelihood margin. Five do not.
        a = np.array([5, 6, 3, 0, 1, 2, 0, 19])
        b = np.array([0, 0, 3, 6, 5, 4, 0, 1])
        self.assertEqual(genotype(a, b).tolist(), [-1, 2, 1, 0, -1, 1, -1, 2])

    def test_library_conditions(self):
        reads = np.zeros((6, 3, 3), np.int32)
        reads[:, :, 0] = [[5, 5, 0], [9, 1, 0], [10, 0, 0], [2, 4, 4], [4, 4, 0], [0, 0, 0]]
        reads[3, 0, 2] = 1
        reads[5, :, 1] = [4, 3, 3]
        x = calls(reads, np.array([True, True, True, True, False, False]))
        self.assertEqual(x.carrier.tolist(), [True, True, False, True, False, True])
        self.assertEqual(x.unanimous.tolist(), [True, False, False, False, False, True])

    def test_mismatch(self):
        x = np.array([[2, 0, 0], [0, 3, 2], [1, 1, 0]])
        y = np.array([[1, 0, 0], [3, 0, 0], [0, 2, 0]])
        np.testing.assert_equal(mismatch(x, y), [0., 1., .5])

    def test_components(self):
        x = np.array([[6, 0, 0], [0, 6, 0], [3, 3, 0], [3, 3, 0]])
        y = np.array([[6, 0, 0], [6, 0, 0], [0, 6, 0], [3, 3, 0]])
        a, b = [calls(c[:, None, :], np.ones(4, bool)) for c in (x, y)]
        d = components(a, b, mismatch(x, y))
        np.testing.assert_allclose(d["within_left"], [0, 0, .6, .6])
        np.testing.assert_allclose(d["residual"], [0, 1, .2, -.1])
        np.testing.assert_allclose(d["between"], d["opposite"]+.5*(d["one_het"] | d["both_het"]))

    def test_matching(self):
        v = matched(np.array([0, 1, 2, 3]), np.array([4, 5, 6]),
                    np.array([1, 1, 2, 20, 1, 2, 2]), np.array([1, 0, 1, 1, 0, 1, 0]))
        self.assertEqual((v["matched"], v["seen"], v["expected"]), (3, 2, .5))
        p = SimpleNamespace(chrom=np.array([1, 1, 2, 1, 1, 1, 1]), maf=np.array([.1]*5+[.05, .1]),
                            tv=np.arange(7) == 3, retained=np.arange(7) == 4)
        groups = strata(p, np.array([6, 8, 6, 6, 6, 6, 10]), np.full(7, 6))
        self.assertEqual(groups[0], groups[1])
        self.assertEqual(len(set(groups)), 6)

    def test_resume(self):
        from io import BytesIO
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"chunk"
            path.write_bytes(b"ab")
            reply = BytesIO(b"cd")
            reply.status, reply.headers = 206, {"Content-Range": "bytes 6-7/10"}
            with patch("epi_download.urlopen", return_value=reply) as request:
                resume((path, "https://example.org/unused", 4, 8, 10))
            self.assertEqual(path.read_bytes(), b"abcd")
            self.assertEqual(request.call_args.args[0].get_header("Range"), "bytes=6-7")
            with patch("epi_download.urlopen", return_value=reply):
                with self.assertRaises(ValueError):
                    resume((path, "https://example.org/unused", 4, 9, 10))
            self.assertEqual(path.read_bytes(), b"abcd")

    @unittest.skipUnless(find_spec("pysam"), "requires pysam with HTSlib headers")
    def test_stream(self):
        import pysam
        header = dict(HD={"SO": "coordinate"},
                      SQ=[dict(SN=str(i+1), LN=length) for i, length in enumerate(
                          [249250621, 243199373, 198022430]+[200000000]*19)],
                      RG=[dict(ID=f"src__S4096.E1.L{k}__"+("half" if k == 3 else "minus"))
                          for k in (1, 2, 3)])
        sites = []
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"sample.bam"
            with pysam.AlignmentFile(str(path), "wb", header=header) as f:
                for c, start in ((4, 35000000), (9, 28000000), (11, 106000000), (13, 21000000)):
                    sites.extend((c, start+j) for j in range(1, 23))
                    for i, flag in enumerate((0, 16, 0, 0, 256, 512, 1024, 2048)):
                        r = pysam.AlignedSegment()
                        r.query_name = f"r{c}_{i}"
                        r.flag, r.reference_id, r.reference_start = flag, c-1, start
                        r.query_sequence = "ACG"[i % 3]*20
                        r.query_qualities = [35]*10+[29]+[30]*9
                        r.mapping_quality = 29 if i == 3 else 30
                        r.cigarstring = ["20M", "6M1I13M", "7M2D13M"][i % 3]
                        r.set_tag("RG", header["RG"][i % 3]["ID"])
                        f.write(r)
            pysam.index(str(path))
            p = SimpleNamespace(chrom=np.array([c for c, _ in sites], np.int32),
                                bp=np.array([bp for _, bp in sites], np.int32),
                                first=np.full(len(sites), ord("A"), np.uint8),
                                second=np.full(len(sites), ord("C"), np.uint8))
            out = stream("I4096", path, compile_counter(tmp), p)
            self.assertEqual(out.stats.tolist(), [24, 12])
            self.assertEqual(out.counts[:, 0, 0].sum(), 4*9)
            self.assertEqual(out.counts[:, 1, 1].sum(), 4*8)
            self.assertEqual(out.counts[:, 2, 2].sum(), 4*9)
