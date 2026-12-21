"""Obtain the public files used in the maternal comparison, checking all byte ranges."""

import argparse
from pathlib import Path
import re
from shutil import copyfile
import subprocess

from iron import OUT, read, digest, require
from capture import PIECES, TOTAL
from results_iron import REPORTS


def fetch(folder, check_only=False):
    manifest = {r["input_id"]: r for r in read(OUT / "inputs.tsv")}
    requests = {Path(r["url"]).name: r["url"] for r in read(OUT / "alignments.tsv")}
    for name in ("rcrs.fa", "mt.xml"):
        requests[name] = manifest[name]["public_source_accession"]
    requests.update({k: v[0] for k, v in PIECES.items()})
    if not check_only:
        folder.mkdir(exist_ok=True, parents=True)
    for name in [*REPORTS, *requests]:
        path = folder / name
        expected = manifest[name]
        n = int(expected["size_bytes"])
        if not path.exists() and not check_only:
            if name in REPORTS:
                copyfile(OUT / "source" / name, path)
            else:
                meta = folder / (name + ".headers")
                part = folder / (name + ".partial")
                args = []
                if name.endswith(".dat"):
                    _, a, b, _ = PIECES[name]
                    args = ["--range", f"{a}-{b}"]
                elif part.exists() and part.stat().st_size < n:
                    args = ["--continue-at", "-"]
                require(requests[name].startswith("https://"), "Expected HTTPS")
                if not part.exists() or part.stat().st_size < n:
                    subprocess.run(
                        [
                            "curl",
                            "-fsSL",
                            "--connect-timeout",
                            "20",
                            "--max-time",
                            "180",
                            "--retry",
                            "3",
                            "--retry-all-errors",
                            "--max-filesize",
                            str(n),
                            *args,
                            "-D",
                            str(meta),
                            "-o",
                            str(part),
                            requests[name],
                        ],
                        check=True,
                    )
                if name.endswith(".dat"):
                    require(
                        re.search(
                            rf"^Content-Range: bytes {a}-{b}/{TOTAL}\s*$",
                            meta.read_text(),
                            re.I | re.M,
                        ),
                        "Partial source " + name,
                    )
                require(digest(part) == expected["sha256"], "Review partial " + name)
                part.rename(path)
        require(path.stat().st_size == n and digest(path) == expected["sha256"], name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--check-only", action="store_true")
    fetch(**vars(p.parse_args()))
