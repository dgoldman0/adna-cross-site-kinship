"""Locate the sibling toolkit when running Pacific scripts from any directory."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
TOOLKIT = ROOT.parents[1] / "03_adaptive_kinship"
if str(TOOLKIT) not in sys.path:
    sys.path.insert(0, str(TOOLKIT))

from study_paths import PACIFIC_OUT as OUT, result_path
