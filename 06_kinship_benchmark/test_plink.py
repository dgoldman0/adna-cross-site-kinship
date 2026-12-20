"""Fast checks on constructed calls only. No study data or timing runs."""
from contextlib import chdir
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from audit_calibration import direct_counts
from audit_plink import check_ranking
from calibrate import HERE, convert, digest, ranked_route, read, roundtrip
from plink_screen import distances, shortlist


class ScreenTest(unittest.TestCase):
    def test_capacity_and_ties(self):
        for n, k in ((0, 0), (1, 1), (100, 1), (101, 2), (2401, 25), (3000, 25)):
            i, j = np.triu_indices(80, 1)
            i, j = i[:n][::-1], j[:n][::-1]
            indices = shortlist(i, j, np.zeros(n), lower=True)
            self.assertEqual(indices.tolist(), list(range(n-1, n-1-k, -1)))
        with self.assertRaises(ValueError):
            shortlist(np.array([0]), np.array([1]), np.array([np.nan]), lower=True)

    def test_plink_roundtrip_and_routes(self):
        program = os.environ.get("PLINK_BIN") or shutil.which("plink1.9")
        self.assertTrue(program, "Set PLINK_BIN to the registered PLINK 1.9 executable")
        pin, = (r for r in read(HERE/"outputs/inputs.tsv") if r["input_id"] == "plink1.9")
        self.assertEqual(digest(program), pin["sha256"])
        n, m = 16, 513
        g = np.random.default_rng(6).choice([0, 2, 3], (n, m)).astype(np.uint8)
        g[0, :m//2] = g[1, m//2:] = 3   # no shared calls
        g[2] = g[0]                      # identical, including missingness
        p = SimpleNamespace(rows=list(range(n)), g=g, chrom=np.ones(m), cm=np.zeros(m),
                            bp=np.arange(1, m+1), tv=np.ones(m, bool))
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            snp = base/"test.snp"
            snp.write_text("".join(f"M{k} 1 0 {k} A C\n" for k in p.bp))
            plink = base/"plink"
            plink.mkdir()
            args = SimpleNamespace(size=n, base=base, snp=snp, stage="roundtrip")
            with chdir(plink), patch("calibrate.panel", return_value=p):
                convert(args)
                roundtrip(args)
                subprocess.run([program, "--script", HERE/"plink.args"],
                               stdout=subprocess.DEVNULL, check=True)
            ov, diff = direct_counts(p)
            x = distances(plink, ov)
            self.assertTrue(np.isnan(x[0, 1]))
            self.assertEqual(x[0, 2], 0)
            for a, b in zip(*np.triu_indices(n, 1)):
                observed = (g[a] != 3) & (g[b] != 3)
                if observed.any():
                    self.assertEqual(x[a, b], np.mean(g[a, observed] != g[b, observed]))

            # Withhold a perfect match and make the regional ranking different.
            eligible = ov > 0
            eligible[0, 2] = False
            i, j = np.where(np.triu(eligible, 1))
            z = np.arange(len(i), dtype=float)
            data = dict(i=i, j=j, z=[z])
            result = SimpleNamespace(overlap=[ov])
            for method, scores in (("adaptive", z), ("plink", diff[i, j]/ov[i, j])):
                order = sorted(range(len(i)), key=lambda t: (scores[t], i[t], j[t]),
                               reverse=method == "adaptive")[:2]
                for suffix in ("_top", "_top_stable"):
                    args.stage = method + suffix
                    path = base/args.stage
                    path.mkdir()
                    with chdir(path):
                        self.assertEqual(ranked_route(args, result, data), sorted(order))
                    check_ranking(path, i, j, scores, order)
                    with self.assertRaises(ValueError):
                        check_ranking(path, i, j, scores, order[::-1])

            ids = plink/"pairs.mdist.id"
            original = ids.read_bytes()
            ids.write_bytes(original.replace(b"P0000", b"P0001"))
            with self.assertRaisesRegex(ValueError, "sample order"):
                distances(plink, ov)
            ids.write_bytes(original)
            matrix = plink/"pairs.mdist.bin"
            x[0, 2] = x[2, 0] = 0.0001
            x.tofile(matrix)
            with self.assertRaisesRegex(ValueError, "joint marker counts"):
                distances(plink, ov)
            matrix.write_bytes(b"")
            with self.assertRaisesRegex(ValueError, "square"):
                distances(plink, ov)


if __name__ == "__main__":
    unittest.main()
