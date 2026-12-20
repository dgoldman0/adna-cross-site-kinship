"""Check shared and study-specific paths independently of the current directory."""
import subprocess
import sys
import tempfile
import unittest

from study_paths import OUT, PACIFIC_OUT, ROOT, panel_dir, regional_dir, result_path


class StudyPaths(unittest.TestCase):
    def test_producer_and_manifest_paths(self):
        for name in ("pacific", "medieval", "viking"):
            self.assertEqual(result_path(f"{name}/sources.tsv"), panel_dir(name)/"sources.tsv")
        self.assertEqual(panel_dir("pacific"), PACIFIC_OUT/"pacific")
        for name in ("early", "late", "pooled", "viking", "medieval"):
            folder = OUT if name in ("viking", "medieval") else PACIFIC_OUT
            self.assertEqual(regional_dir(name), folder/"regional"/name)
            self.assertEqual(result_path(f"regional/{name}/checks.tsv"), regional_dir(name)/"checks.tsv")
        for name in ("location/epi.tsv", "marianas/scans.tsv", "periods/late/sources.tsv",
                     "epi_reads/coverage.tsv", "saipan/inputs.tsv", "pedigree/fits.tsv"):
            self.assertEqual(result_path(name), PACIFIC_OUT/name)
        for name in ("regional/calls.tsv", "stability/pairs.tsv", "background/families.tsv",
                     "location/summary.tsv", "comparison.tsv"):
            self.assertEqual(result_path(name), OUT/name)

    def test_public_commands_do_not_import_pacific_scripts(self):
        program = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import adaptive, background, stability, pedigree_model
cases = Path(sys.argv[2])
for module in tuple(sys.modules.values()):
    path = getattr(module, '__file__', None)
    if path and Path(path).resolve().is_relative_to(cases):
        raise AssertionError(path)
"""
        with tempfile.TemporaryDirectory() as temp:
            subprocess.run([sys.executable, "-IB", "-c", program, str(ROOT), str(PACIFIC_OUT.parent)],
                           cwd=temp, check=True)
