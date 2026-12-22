"""Stage a standalone candidate from one frozen study revision. No live scripts change."""

import argparse
import ast
from hashlib import sha256
from pathlib import Path
import re
import subprocess

REPO = Path(__file__).resolve().parents[2]
REVISION = "4a68a9e15f4f22676a75760375e699677a86081b"
STUDY = "03_adaptive_kinship/"
PILOT = "01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py"
PIN = "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
PACKAGE = "adaptive_kinship"
TESTS = ("adaptive", "regional", "location", "stability", "background")
NATIVE = ("marker_priority.c", "regional_peers.c", "background_peers.cpp", "pedigree.cpp")


def read(path):
    return subprocess.check_output(["git", "-C", REPO, "show", REVISION + ":" + path])


def source(name):
    return read(STUDY + name + ".py").decode()


def edit(text, *changes):
    """One-time edits to the frozen source. Fail on an ambiguous or missing splice."""
    for old, new in changes:
        if text.count(old) != 1:
            raise ValueError(f"Expected one occurrence of {old!r}")
        text = text.replace(old, new)
    return text


def between(text, start, end):
    a = text.index(start)
    b = text.index(end, a)
    return text[a:b]


def definitions(text, names):
    """Select complete definitions by name, including decorators and original bodies."""
    lines = text.splitlines(keepends=True)
    blocks = {}
    for node in ast.parse(text).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            start = min([node.lineno] + [d.lineno for d in node.decorator_list])
            blocks[node.name] = "".join(lines[start - 1:node.end_lineno])
    return "\n\n".join(blocks[k] for k in names.split())


def pair_engine(package):
    raw = read(PILOT)
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("Stage 2 source differs from the study pin")
    text = raw.decode()
    native, = [ast.literal_eval(n.value) for n in ast.parse(text).body
               if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", None) == "C_HMM_SRC"]
    (package / "phmm_chr_v6.c").write_bytes(native.encode())
    code = definitions(text, "compile_hmm alt_ref_k1 extract_stitched_tracts run_pair_hmm")
    # Resolve both extension points once, while preparing ordinary source files.
    # The standalone code never reads a study script or rewrites functions.
    code = edit(code,
        ('def compile_hmm()', 'def compile_hmm(folder)'),
        (between(code, '    c_path = WORK', '    subprocess.run('),
         '    c_path = Path(__file__).with_name("phmm_chr_v6.c")\n'
         '    so_path = Path(folder) / "libphmm_chr_v6.so"\n'),
        ('    hs_arr: np.ndarray,', '    hs_arr: np.ndarray | Callable,'),
        ('    pi1: float = 0.04,', '    pi1: float = 0.04,\n    *,\n    thin: Callable | None = None,'),
        ('            n = int(\n                lib.greedy_thin_cm(',
         '            choose = lib.greedy_thin_cm if thin is None else partial(thin, mode, c)\n'
         '            n = int(\n                choose('),
        ('            hs_c = np.ascontiguousarray(hs_arr[s:e][kidx], dtype=np.float32)',
         '            expected = hs_arr(mode, c, s, e, kidx) if callable(hs_arr) else hs_arr[s:e][kidx]\n'
         '            hs_c = np.ascontiguousarray(expected, dtype=np.float32)\n'
         '            if hs_c.shape != (n,):\n'
         '                raise ValueError("Expected one value per selected marker")'),
        ('            if n < 15:', '            if not 0 <= n <= n0:\n'
         '                raise ValueError("Invalid thinning count")\n            if n < 15:'))
    return '''"""Two-state pair model. Source and native kernel are fixed at extraction time."""
from __future__ import annotations

from collections.abc import Callable
import ctypes
from functools import partial
from pathlib import Path
import subprocess

import numpy as np

''' + between(text, "LD_THIN_CM_ALL =", "C_HMM_SRC =") + "\n" + code


def core():
    panels = source("panels")
    yield "panels", edit(panels,
        (between(panels, "from study_paths", "def digest"), 'ROOT = Path(__file__).resolve().parent\n\n\n'),
        ('allow_pickle=sources[1]["sha256"] == PILOT_NPZ', 'allow_pickle=False'))
    for name in ("hierarchy", "consensus", "stability_rules", "background_peers",
                 "background_reads", "read_stats", "pedigree_model"):
        yield name, source(name)
    adaptive = source("adaptive").split('if __name__ == "__main__"')[0]
    yield "adaptive", edit(adaptive,
        ("import argparse\n", ""), ("import os\n", ""), ("import runpy\n", ""),
        ("from pathlib import Path\n", ""),
        ("from panels import VIKING, Panel, digest, load_panel, moments, write",
         "from panels import Panel, moments, write\nfrom .segment import compile_hmm, run_pair_hmm"),
        (between(adaptive, "PILOT_FILE =", "Z_MIN,"), ""),
        (between(adaptive, "def pinned_model(", "def pair_metrics("), ""),
        ("cache=None, pilot=PILOT_FILE, pairs=None", "cache=None, pairs=None"),
        ("def segments(panel, result, pilot, work)", "def segments(panel, result, work)"),
        ("return inspect_pairs(panel, result, pilot, work, selected)",
         "return inspect_pairs(panel, result, work, selected)"),
        ("def inspect_pairs(panel, result, pilot, work, selected)",
         "def inspect_pairs(panel, result, work, selected)"),
        ("segments(panel, result, pilot, out)", "segments(panel, result, out)"),
        ('        api = pinned_model(pilot, folder)\n        lib = api["compile_hmm"]()',
         '        lib = compile_hmm(folder)'),
        ('api["run_pair_hmm"](', "run_pair_hmm("))
    regional = source("regional")
    yield "regional", '''"""Regional correction using a supplied panel and its held-out predictions."""
import ctypes
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist

from adaptive import passes, screen_mask
from panels import ROOT

''' + between(regional, "WIDTH =", "def load_study") + between(regional, "def intervals(", "def fit(")
    yield "regional_segments", '''"""Direct segment overlap and physical coordinates."""
from collections import defaultdict

import numpy as np

''' + definitions(source("regional_segments"), "intersection overlap physical")
    location = source("location")
    yield "location", '''"""Check whether both marker sets support the same genomic interval."""
from collections import defaultdict

from adaptive import segment_support

''' + between(location, "MINIMUM =", "def compare(")


def stability():
    text = source("stability")
    body = between(text, "PAIR =", "def benchmark(") + definitions(text, "public export")
    body = edit(body,
        ("lib, hmm = engine(pilot, tmp, thinning=True)", "lib, hmm = compile_hmm(tmp), run_pair_hmm"),
        ("float(scales[1]), tv)", "float(scales[1]), tv, thin=sampler.thin)"),
        ("def worker_pool(name, panel, result, data, pilot, workers)",
         "def worker_pool(name, panel, result, data, workers)"),
        ("selected, pilot, workers, reverse=False", "selected, workers, reverse=False"),
        ("with worker_pool(name, panel, result, data, pilot, workers)",
         "with worker_pool(name, panel, result, data, workers)"),
        ("selected, args.pilot, args.workers", "selected, args.workers"))
    return '''"""Stable overlap on repeat marker selections and matched-density controls."""
from collections import defaultdict
from contextlib import contextmanager
import ctypes as ct
import multiprocessing as mp
from pathlib import Path
import tempfile
import subprocess

import numpy as np

from adaptive import apply_quality, cross_fit, profile, segment_disposition
from location import MINIMUM, audit, coincident
from panels import ROOT, digest, load_panel, moments, write
from regional import compiler, regional_fit
from .segment import compile_hmm, run_pair_hmm
from stability_rules import ARMS, DRAWS, MAJORITY, WIDTH, encode, frequencies, outcomes
from . import PILOT_HASH

''' + between(text, "BASE_SEED =", "DEST =") + body + '''

def run(args):
    folder = args.out
    if not args.replay and folder.exists() and any(folder.iterdir()):
        raise ValueError("Use a fresh output folder")
    batch, summary, sources = public(args)
    inputs = [dict(study="panel", **r) for r in sources]
    if not args.replay:
        return export(folder, batch, summary, inputs)
    with tempfile.TemporaryDirectory() as tmp:
        export(Path(tmp), batch, summary, inputs)
        for path in sorted(Path(tmp).glob("*.tsv")):
            if digest(folder / path.name) != digest(path):
                raise ValueError(f"Replay mismatch in {path.name}")
'''


def background():
    measures = source("background_measures")
    body = between(measures, "NUMERIC =", "def benchmark_data(")
    body = edit(body,
        ("def fingerprint(p, result, data, pilot):", "def fingerprint(p, result, data):"),
        (between(body, "    if digest(pilot)", "    for arr in (result.overlap"),
         '    h = hashlib.sha256((p.fingerprint() + IMPLEMENTATION).encode())\n'),
        ("masks, pilot, workers, cache", "masks, workers, cache"),
        ("fingerprint(panel, result, data, pilot)", "fingerprint(panel, result, data)"),
        ("data, pilot, workers", "data, workers"))
    yield "background_measures", '''"""Checkpoint the measured comparisons under the package implementation digest."""
from functools import partial
import hashlib
import os
import time

import numpy as np

from panels import digest, read, write
from stability import inspect, worker_pool
from . import IMPLEMENTATION

''' + between(measures, "CAP =", "CACHE =") + body
    bg = source("background")
    body = (between(bg, "BASE =", "def labels(") + definitions(bg, "summary compare_backgrounds public_data analyze run"))
    body = edit(body,
        ("masks, args.pilot, args.workers", "masks, args.workers"),
        (between(body, '    if name == "panel":', '    p, result, data, masks, records, checks = context'),
         '    context, sums = public_data(args)\n'),
        ('([regional_dir(name)/"checks.tsv"] if args.benchmark else [args.exclude] if args.exclude else [])',
         '([args.exclude] if args.exclude else [])'),
        ("    labels(name, rows, checks)", ""),
        ('        del r["intervals"]', '        r["groups"] = "all"\n        del r["intervals"]'),
        ("    results = summaries(name, rows, possible, len(sample))",
         '    results = [summary(name, "all", rows, possible, len(sample), len(rows) == len(sample))]'),
        ('folder = args.out or DEST', 'folder = args.out'),
        ('[args.pilot] + ([args.counts] if args.counts else [])',
         '[ROOT/"implementation.tsv"] + ([args.counts] if args.counts else [])'),
        ('PILOT_FILE.name if path == args.pilot else path.name', 'path.name'),
        ('    for name in (STUDIES if args.benchmark else ["panel"]):\n'
         '        analyze(name, args, counts, func, tables)',
         '    analyze("panel", args, counts, func, tables)'))
    yield "background", '''"""Matched background comparisons on supplied data."""
from collections import defaultdict
import hashlib
from pathlib import Path
import tempfile

import numpy as np

from adaptive import apply_quality, cross_fit
from background_measures import CAP, SEED, measure, plan
from background_peers import LIMIT, compile_peers, select
from background_reads import FIELDS, describe, load_counts
from panels import ROOT, digest, load_panel, moments, read, write
from regional import compiler, regional_fit
from stability_rules import DRAWS, MAJORITY

''' + definitions(source("benchmark"), "pair key") + "\n\n" + body


def prepare(out):
    package = out / PACKAGE
    package.mkdir(parents=True)
    (out / "LICENSE").write_bytes(read("LICENSE"))
    (out / "pyproject.toml").write_text('''[build-system]
requires = ["setuptools>=68"]
build-backend = "setuptools.build_meta"

[project]
name = "adaptive-kinship"
version = "0.0.0+rehearsal"
requires-python = ">=3.10"
dependencies = ["numpy", "scipy"]
license = {file = "LICENSE"}

[tool.setuptools]
packages = ["adaptive_kinship"]

[tool.setuptools.package-data]
adaptive_kinship = ["*.c", "*.cpp", "implementation.tsv"]
''')
    for name in NATIVE:
        (package / name).write_bytes(read(STUDY + name))
    modules = dict(core(), segment=pair_engine(package), stability=stability(), **dict(background()))
    for name, code in modules.items():
        code = re.sub(r"^from (\w+) import ", lambda m: f"from .{m[1]} import " if m[1] in modules
                      else m[0], code, flags=re.M)
        ast.parse(code)
        (package / (name + ".py")).write_text(code.rstrip() + "\n")
    init = '''"""Isolation experiment for the adaptive screen. Verify the extracted files before use."""
from hashlib import sha256
from pathlib import Path

PILOT_HASH = "@PILOT@"
SOURCE_REVISION = "@REVISION@"
_folder = Path(__file__).parent
_content = (_folder / "implementation.tsv").read_bytes()
IMPLEMENTATION = sha256(_content).hexdigest()
for _line in _content.decode().splitlines()[1:]:
    _file, _digest = _line.split("\\t")
    if sha256((_folder / _file).read_bytes()).hexdigest() != _digest:
        raise ValueError(f"Changed implementation file {_file}")
'''
    (package / "__init__.py").write_text(init.replace("@PILOT@", PIN).replace("@REVISION@", REVISION))
    files = sorted(package.iterdir())
    (package / "implementation.tsv").write_text("file\tsha256\n" + "".join(
        f"{f.name}\t{sha256(f.read_bytes()).hexdigest()}\n" for f in files))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    prepare(p.parse_args().out)
