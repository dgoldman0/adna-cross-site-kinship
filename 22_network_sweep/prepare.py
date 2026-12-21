"""Extract committed trees only. The compute directory needs no Git repositories."""

import argparse
import subprocess
from pathlib import Path

from shared import HERE, REGISTRY, RELEASE, STUDY, TOOL, Network, check, save, sha


def assemble(out, registry, tool, *, revision=REGISTRY, release=RELEASE,
             projection_in_release=False, verify_network=Network):
    out.mkdir(parents=True, exist_ok=False)
    rows = []

    def git(repo, *args):
        return subprocess.check_output(["git", "-C", repo, *args])

    def take(repo, revision, src, dst):
        dest = out / dst
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(git(repo, "show", revision + ":" + src))
        rows.append(
            dict(
                input=dst,
                revision=revision,
                source=src,
                bytes=dest.stat().st_size,
                sha256=sha(dest),
            )
        )

    for repo, rev, folder, target in [
        (registry, revision, "releases/" + release, "release"),
        (tool, TOOL, "genetic_network", "genetic_network"),
    ]:
        for name in git(repo, "ls-tree", "-r", "--name-only", rev, folder).decode().splitlines():
            take(repo, rev, name, target + "/" + str(Path(name).relative_to(folder)))
    for name in ("blocks.tsv", "main.tsv"):
        take(tool, TOOL, "applications/jewish/measurement/outputs/" + name, name)
    for name in ("projection.jsonl", "summary.tsv", "candidates.tsv"):
        if name == "projection.jsonl" and projection_in_release:
            take(registry, revision, f"releases/{release}/context/merged/{name}", name)
        else:
            take(HERE.parent, STUDY, "21_lineage_branches/outputs/" + name, name)
    check(sha(out / "release/checksums.tsv") == release, "Registry file list")
    save(out, "inputs", rows)
    verify_network(out)
    print("Checked", len(rows), "committed files.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for arg in ("out", "registry", "tool"):
        p.add_argument("--" + arg, type=Path, required=True)
    a = p.parse_args()
    assemble(a.out, a.registry, a.tool)
