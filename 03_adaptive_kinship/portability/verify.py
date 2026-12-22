"""Build and test an isolated wheel against the original public screening code."""

import argparse
import ast
import csv
from hashlib import sha256
import os
from pathlib import Path
import re
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory

from prepare import NATIVE, PACKAGE, PILOT, PIN, REPO, REVISION, STUDY, TESTS
from prepare import definitions, prepare, read, source

MANIFEST = "e66ffe18cad52c0242b25107adf3e90186f2857201105bf7abd3d40cb8889766"


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def reference(folder):
    """Reconstruct the study code and the original pilot without any study data."""
    names = subprocess.check_output(
        ["git", "-C", REPO, "ls-tree", "--name-only", REVISION + ":" + STUDY.rstrip("/")]
    ).decode().splitlines()
    for file in [PILOT] + [STUDY + n for n in names if n.endswith((".py", ".c", ".cpp"))]:
        dest = folder / file
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(read(file))
    check(digest(folder / PILOT) == PIN, PILOT)
    return folder / STUDY


def install(work, run, wheel=None):
    rehearsal = wheel is None
    pip = ("-m", "pip", "--isolated", "--disable-pip-version-check", "--no-cache-dir")
    if rehearsal:
        candidate = work / "candidate"
        prepare(candidate)
        run(*pip, "wheel", "--no-deps", "--no-index", "--no-build-isolation",
            "--wheel-dir", work / "wheels", candidate)
        wheel, = (work / "wheels").glob("*.whl")
    else:
        wheel = wheel.resolve(strict=True)
        print("Toolkit wheel", wheel.name, digest(wheel))
    site = work / "installed"
    run(*pip, "install", "--no-index", "--no-deps", "--no-compile", "--target", site, wheel)
    package = site / PACKAGE
    implementation = digest(package / "implementation.tsv")
    if rehearsal:
        check(implementation == MANIFEST, "Changed implementation manifest")
    print("Implementation", implementation)
    check(not (site / STUDY).exists() and not (site / "01_viking_age_pilot").exists(),
          "Study directory in installation")
    files = {r["file"]: r["sha256"] for r in tsv(package / "implementation.tsv")}
    check(set(files) == {p.name for p in package.iterdir() if p.name != "implementation.tsv"},
          "Unexpected installed files")
    for name, pin in files.items():
        path = package / name
        check(digest(path) == pin, name)
        if name in NATIVE:
            check(path.read_bytes() == read(STUDY + name), name)
        if path.suffix == ".py":
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node, ast.ImportFrom):
                    check(node.module not in ("benchmark", "benchmark_panels", "study_paths"), name)
                if isinstance(node, ast.Import):
                    check(all(alias.name not in ("runpy", "inspect") for alias in node.names), name)
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                    check(node.func.id not in ("exec", "eval", "compile"), name)
    print(f"Installed and verified {len(files)} implementation files.")
    return site


def unit_tests(work, site, run):
    tests = work / "tests"
    tests.mkdir()
    # Keep the one reporting helper on the test side of the boundary.
    (tests / "regional_report.py").write_text(definitions(source("regional_report"), "outcome"))
    modules = {p.stem for p in (site / PACKAGE).glob("*.py")}
    for name in TESTS:
        test = "test_" + name
        code = re.sub(r"^from (\w+) import ", lambda m: f"from {PACKAGE}.{m[1]} import "
                      if m[1] in modules else m[0], source(test), flags=re.M)
        code = code.replace('patch("background.public_data"', 'patch("adaptive_kinship.background.public_data"')
        (tests / (test + ".py")).write_text(code)
    run("-c", """
import sys, unittest
sys.path.insert(0, sys.argv[1])
suite = unittest.defaultTestLoader.discover(sys.argv[2])
result = unittest.TextTestRunner().run(suite)
if not result.wasSuccessful() or result.skipped or not result.testsRun:
    raise SystemExit(1)
""", site, tests)


def compare(left, right, site):
    def output(folder):
        return {p.relative_to(folder) for p in folder.rglob("*")
                if p.is_file() and p.relative_to(folder).parts[0] != "cache"}

    files = output(left)
    check(files == output(right), "Output inventory")
    name = Path("background/inputs.tsv")
    original, installed = tsv(left / name), tsv(right / name)
    manifest = site / PACKAGE / "implementation.tsv"
    check(original[1:] == installed[1:] and original[0]["sha256"] == PIN
          and installed[0] == dict(study="shared", input_id=manifest.name,
                                   size_bytes=str(manifest.stat().st_size), sha256=digest(manifest)),
          "Source provenance")
    for path in sorted(files - {name}):
        check(digest(left / path) == digest(right / path), path)
    a, = (left / "cache").rglob("part-*.tsv")
    b, = (right / "cache").rglob("part-*.tsv")
    check(a.parent.parent.name != b.parent.parent.name and digest(a) == digest(b)
          and len(tsv(a)) == 435, "Independent checkpoint and identical measurements")
    summary, = tsv(right / "screen/summary.tsv")
    check([int(summary[k]) for k in ("pairs", "scored", "low_overlap", "damage", "triggers")]
          == [496, 435, 31, 30, 3], "Synthetic quality and coverage controls")
    rows = tsv(right / "stability/pairs.tsv")
    check({(r["id1"], r["id2"]): r["evidence"] for r in rows} == {
        ("S00", "S01"): "stable", ("S02", "S03"): "genome", ("S04", "S05"): "check_identity"
    }, "Synthetic controls")
    check(len(tsv(right / "stability/draws.tsv")) == 40, "Priority and density controls")
    check(any(float(r["abs_change"]) > 0 for r in tsv(right / "regions.tsv")),
          "Synthetic fixture never exercised the regional correction")
    print(f"{len(files)-1} files byte-identical plus 435 identical checkpoint rows.")
    print("Verified provenance change, separate cache, all three dispositions and both quality holds.")


def verify(work, wheel=None):
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("PYTHON", "AADR_", "VIKING_", "PIP_"))}
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    clean = work / "empty"
    clean.mkdir()

    def run(*args, show=False):
        result = subprocess.run([sys.executable, "-IB", *args], cwd=clean, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if result.returncode:
            print(result.stdout, file=sys.stderr)
            result.check_returncode()
        if show or args[0] == "-c":
            print(result.stdout.strip())

    baseline = reference(work / "reference")
    site = install(work, run, wheel)
    unit_tests(work, site, run)
    run(Path(__file__).resolve().with_name("saved.py"), site, show=True)
    probe = work / "probe.py"
    copyfile(Path(__file__).with_name("probe.py"), probe)
    run(probe, baseline, work / "fixture", work / "original", "--legacy")
    run(probe, site, work / "fixture", work / "packaged")
    check(not list(clean.iterdir()), "Unexpected writes to current directory")
    compare(work / "original", work / "packaged", site)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wheel", type=Path, help="Test an Adaptive Kinship wheel built by the toolkit")
    p.add_argument("--out", type=Path, help="Keep the unpacked experiment in a new directory")
    a = p.parse_args()
    if a.out:
        a.out.mkdir(parents=True)
        verify(a.out.resolve(), a.wheel)
    else:
        with TemporaryDirectory() as tmp:
            verify(Path(tmp).resolve(), a.wheel)
