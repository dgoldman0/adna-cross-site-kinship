"""Fixed inputs and portable I/O for the five-panel lineage comparison."""

import argparse
import csv
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
REGISTRY = "b970de5902028237a0135a63d09680db84fdc80a"
RELEASE = "b30199f7855ca4cdda4246c3731288a3fae1fa90d899cdf9750c876c32cced62"
TOOL = "6fea267d29e0b5ea4ea3dc898b70abed4b64f191"
NETWORKS = ("pacific", "mediterranean", "lake_sevan", "middle_east", "jewish")
YREF = "eaf7b30fd50ec015360f2e0d64b23be7e0929d2f"
MREF = "0e79ddf1b78f7a1b81fb5d607bc31a6ddea7b18b"
TAGS = {"Y": ("Yleaf YFull", "14"), "mt": ("PhyloTree RSRS", "17.2")}
REFS = {
    "y.json": (
        "genid/Yleaf",
        YREF,
        "yleaf/data/hg_prediction_tables/tree.json",
        "b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86",
    ),
    "mt.xml": (
        "genepi/phylotree-rsrs-17",
        MREF,
        "src/tree.xml",
        "6f517e79d3148abee3cb670017caa919f507d531d0493b6bd7f3f83140294de8",
    ),
    "markers.txt": (
        "genid/Yleaf",
        YREF,
        "yleaf/data/hg19/new_positions.txt",
        "1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0",
    ),
}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def write(path, rows):
    rows = list(rows)
    with path.open("x", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def sha(path):
    h = sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1024 * 1024), b""):
            h.update(buf)
    return h.hexdigest()


def url(file):
    repo, rev, path, _ = REFS[file]
    return f"https://raw.githubusercontent.com/{repo}/{rev}/{path}"


def parser():
    p = argparse.ArgumentParser()
    p.add_argument("--registry", type=Path, required=True)
    p.add_argument("--tool", type=Path, required=True)
    return p


def load(registry, tool):
    def git(repo, *args):
        return subprocess.check_output(["git", "-C", repo, *args])

    # Later checkouts are fine only if the relevant tracked code and inputs agree.
    for repo, rev, sub in (
        (tool, TOOL, "genetic_network"),
        (registry, REGISTRY, "releases/" + RELEASE),
    ):
        require(
            not git(repo, "diff", "--name-only", rev, "--", sub)
            and not git(repo, "ls-files", "--others", "--exclude-standard", "--", sub),
            sub,
        )
    sys.path.insert(0, str(tool.resolve()))
    from genetic_network.lineages import read
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.model import Panel

    folder = registry / "releases" / RELEASE
    require(sha(folder / "checksums.tsv") == RELEASE, "Unexpected registry release")
    for row in table(folder / "checksums.tsv"):
        require(sha(folder / row["file"]) == row["sha256"], row["file"])
    merged = Panel.read(folder / "merged.jsonl")
    mappings = read(folder / "context/merged/lineages.jsonl")
    sources = {
        n: (Panel.read(folder / (n + ".jsonl")), read(folder / f"context/{n}/lineages.jsonl"))
        for n in NETWORKS
    }
    records = read(folder / "context/merged/pedigrees.jsonl")
    evidence = Evidence(merged, mappings, sources)
    require(
        len(merged.people) == len({r["master_id"] for r in merged.people.values()}) == 763
        and not any(p["reserved"] for p in merged.people.values())
        and not merged.people.keys() & merged.modern
        and len(evidence.observations) == len(evidence.calls) == 1158
        and sum(len(v) for v in evidence.origins.values()) == 1165
        and sum(len(v) == 2 for v in evidence.origins.values()) == 7
        and all(len(v) == 1 for v in evidence.calls.values())
        and {w for w, s in evidence.calls} == merged.people.keys()
        and evidence.holds == {("IRN23.TW", "IRN25.TW")},
        "Identity or observation change",
    )
    return merged, mappings, sources, records, evidence
