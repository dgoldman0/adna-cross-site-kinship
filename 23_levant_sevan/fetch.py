"""Reacquire exactly the public alignment bytes used in Study 23."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from design import DEST, digest, read, require
from specimens import files


def requests():
    entries = {}
    allowed = {r["url"]: r for r in files().values()}
    for report in ("autosomal_inputs", "y_inputs"):
        for r in read(DEST / (report + ".tsv")):
            name = r["file"]
            require(
                name == Path(name).name and entries.get(name, r) == r, "Conflicting byte manifest"
            )
            info = allowed[r["url"]]
            require(
                name.startswith(info["run"] + ".")
                and r["total"] == info["bytes"]
                and r["url"].startswith("https://ftp.sra.ebi.ac.uk/vol1/run/")
                and 0 <= int(r["first"]) <= int(r["last"]) < int(r["total"]),
                "Public byte range",
            )
            entries[name] = r
    return list(entries.values())


def obtain(folder, r):
    path = folder / r["file"]
    if path.exists():
        require(digest(path) == r["sha256"], path.name)
        return
    n = int(r["last"]) - int(r["first"]) + 1
    span = r["first"] + "-" + r["last"]
    partial = n != int(r["total"])
    with TemporaryDirectory(dir=folder) as tmp:
        data, meta = (Path(tmp) / f for f in ("data", "headers"))
        args = ["--range", span] if partial else []
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "--retry-all-errors",
                "--max-time",
                "160",
                "--connect-timeout",
                "18",
                "--max-filesize",
                str(n),
                *args,
                "-D",
                str(meta),
                "-o",
                str(data),
                r["url"],
            ],
            check=True,
        )
        require(data.stat().st_size == n and digest(data) == r["sha256"], path.name)
        if partial:
            require(
                re.search(
                    rf"^Content-Range: bytes {span}/{r['total']}\s*$", meta.read_text(), re.M | re.I
                ),
                path.name,
            )
            meta.rename(str(path) + ".meta")
        data.rename(path)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--data", type=Path, required=True)
    folder = cli.parse_args().data
    folder.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(lambda r: obtain(folder, r), requests()))
