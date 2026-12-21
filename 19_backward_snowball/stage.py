"""Extract frozen public scoring code and the transmission inventory from Git."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess

from registry import ENGINE, FAMILY, PRODUCTS, SOURCE, STAGED, check, digest, old


def stage(tool, public):
    def get(root, revision, source, name, expected=None):
        data = subprocess.check_output(["git", "-C", root, "show", revision+":"+source])
        path = STAGED / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            check(path.read_bytes() == data, "Different staged source "+name)
        else:
            path.write_bytes(data)
        check(expected is None or digest(path) == expected, name)
    package = subprocess.check_output(["git", "-C", tool, "ls-tree", "-r", "--name-only",
                                       ENGINE, "genetic_kinship"], text=True).splitlines()
    for name in package:
        if name.endswith((".py", ".cpp")) and "/tests/" not in name:
            get(tool, ENGINE, name, name)
    for row in old("inputs"):
        base, name = row["input_id"].split("/", 1)
        if base == "placement" and name.endswith(".py"):
            get(public, SOURCE, "modern_placement/"+name, name, row["sha256"])
    get(public, FAMILY, "modern_placement/15_erfurt_transmissions/outputs/products.tsv",
        "products.tsv", PRODUCTS)
    print("Staged the public pedigree and modern scoring code and the 44-file transmission inventory.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("tool", type=Path)
    p.add_argument("public", type=Path)
    a = p.parse_args()
    stage(a.tool, a.public)
