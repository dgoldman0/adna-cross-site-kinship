"""Check or reconstruct the frozen Mediterranean evidence from its public Git revision."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import subprocess
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE / "baseline"
INPUTS = HERE / "outputs/inputs.tsv"
SOURCE = "dgoldman0/jewish-genetics"
REVISION = "c6c98e61573c994ef32a46864ffa9e2212659e7d"
STUDY = "eastern_mediterranean/14_independent_search"
EXTRA = {
    "eastern_mediterranean/02_historical_search/README.md",
    "eastern_mediterranean/07_erfurt_zeytinliada/README.md",
    "eastern_mediterranean/07_erfurt_zeytinliada/DESIGN.md",
    "eastern_mediterranean/07_erfurt_zeytinliada/REPRODUCTION.md",
    "modern_placement/05_discovery/DESIGN.md",
    "modern_placement/08_single_seed/README.md",
    "modern_placement/10_network_update/README.md",
    "diaspora_survey/README.md",
    "modern_placement/05_discovery/outputs/audits.tsv",
    "modern_placement/08_single_seed/outputs/anchor_paths.tsv",
    "modern_placement/08_single_seed/outputs/review.tsv",
    "eastern_mediterranean/04_erfurt_connections/outputs/direct/pairs.tsv",
    "eastern_mediterranean/04_erfurt_connections/outputs/short.tsv",
    "eastern_mediterranean/04_erfurt_connections/outputs/intervals.tsv",
    "diaspora_survey/outputs/controls.tsv",
}
SUFFIXES = {".md", ".sha256", ".tsv", ".py", ".cpp", ".sh", ".svg"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def tsv(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def extract(repo, dest):
    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args])

    files = set(git("ls-tree", "-r", "--name-only", REVISION).decode().splitlines())
    chosen = set(EXTRA)
    for n in range(8, 15):
        prefix = f"eastern_mediterranean/{n:02d}_"
        study = {f for f in files if f.startswith(prefix)}
        chosen.update(study)
        [manifest] = [f for f in study if f.endswith("/outputs/inputs.tsv")]
        data = git("show", f"{REVISION}:{manifest}").decode()
        for r in csv.DictReader(io.StringIO(data), delimiter="\t"):
            name = r.get("file", r["source"])
            if name in files:
                chosen.add(name)
    require(chosen <= files, "Missing public input")
    for f in chosen:
        require(Path(f).suffix in SUFFIXES and "work" not in Path(f).parts, f)
    data = git("archive", "--format=tar", REVISION, "--", *sorted(chosen))
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for name in sorted(chosen):
            entry = archive.getmember(name)
            require(entry.isfile() and entry.size < 5_000_000, name)
            target = dest / name
            target.parent.mkdir(parents=True, exist_ok=True)
            data = archive.extractfile(entry).read()
            if target.exists():
                require(target.read_bytes() == data, target)
            else:
                with target.open("xb") as f:
                    f.write(data)


def manifest(root):
    rows = []
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root)
        if {"__pycache__", "work"} & set(rel.parts) or not path.is_file():
            continue
        require(not path.is_symlink() and rel.suffix in SUFFIXES, path)
        data = path.read_bytes()
        rows.append(dict(source=SOURCE, revision=REVISION, file=rel.as_posix(),
                         size_bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
    return tsv(rows)


def check(root=ROOT):
    require(manifest(root) == INPUTS.read_bytes(), "Frozen public inputs differ from manifest")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="compare with the original public Git repository")
    args = parser.parse_args()
    check()
    if args.source:
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as temp:
            extract(args.source, Path(temp))
            check(Path(temp))
    print("Verified", len(read(INPUTS)), "public records and files at", REVISION)
