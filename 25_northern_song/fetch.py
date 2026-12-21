"""Fetch only the small, publicly accessible inputs used by this comparison."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import re
from shutil import copyfile
import subprocess

HERE = Path(__file__).resolve().parent


def check(path, record):
    if (path.stat().st_size != int(record["size_bytes"]) or
            sha256(path.read_bytes()).hexdigest() != record["sha256"]):
        raise ValueError("Review source " + path.name)


def fetch(folder, check_only):
    if not check_only:
        folder.mkdir(parents=True, exist_ok=True)
    with (HERE / "outputs/inputs.tsv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            source = row["public_source_accession"]
            if not source.startswith("https://"):
                continue
            name = row["input_id"]
            path = folder / name
            if name != Path(name).name:
                raise ValueError(name)
            if path.exists() or check_only:
                check(path, row)
                continue
            if name == "ash.tsv":
                copyfile(HERE.parent / "04_eastern_mediterranean/levant/iron_age/outputs/source/ash.tsv",
                         path)
                check(path, row)
                continue
            url, _, interval = source.partition(" bytes=")
            partial = folder / (name + ".partial")
            headers = folder / (name + ".headers")
            if partial.exists():
                raise FileExistsError(f"Keep partial transfer {partial} and use a fresh directory")
            cmd = ["curl", "-fsSL", "--max-time", "180", "--connect-timeout", "40",
                   "--max-filesize", row["size_bytes"], "-o", str(partial), "-D", str(headers)]
            if interval:
                cmd += ["--range", interval]
            try:
                subprocess.run([*cmd, url], check=True)
            except subprocess.CalledProcessError as ex:
                if ex.returncode not in (6, 7, 28, 52, 56) or partial.exists():
                    raise
                subprocess.run([*cmd, url], check=True)
            if interval and not re.search(rf"^Content-Range: bytes {interval}/479981662\s*$",
                                          headers.read_text(), re.I | re.M):
                raise ValueError("Byte range " + name)
            check(partial, row)
            partial.rename(path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--check-only", action="store_true")
    fetch(**vars(p.parse_args()))
