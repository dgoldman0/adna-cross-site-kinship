"""Build Globus batch input or verify whole ENA BAMs and indexes, offline."""
import argparse
import csv
import hashlib
from pathlib import Path
import re

# ENA links this collection from its file download guide.
COLLECTION = "47772002-3e5b-4fd3-b97c-18cee38d6df2"
HOST = "https://ftp.sra.ebi.ac.uk"
COLUMNS = "project run input_id size_bytes md5 sha256 url".split()


def read(path):
    """Accept the whole-file manifest format used by the Pacific studies."""
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != COLUMNS:
            raise ValueError("Expected a whole-file ENA manifest")
        rows = list(reader)
    if not rows:
        raise ValueError("Empty manifest")
    seen = set()
    for row in rows:
        if None in row or not all(row.values()):
            raise ValueError("Incomplete or malformed manifest row")
        run, name = row["run"], row["input_id"]
        if (not re.fullmatch(r"(?:ERR|SRR|DRR)[0-9]{6,}", run)
                or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*\.bam(?:\.bai)?", name)
                or row["url"] != f"{HOST}/vol1/run/{run[:6]}/{run}/{name}"
                or not re.fullmatch("[0-9a-f]{32}", row["md5"])
                or not re.fullmatch("[0-9a-f]{64}", row["sha256"])
                or not re.fullmatch("[1-9][0-9]*", row["size_bytes"])
                or name in seen):
            raise ValueError(f"Invalid or duplicate ENA file {name!r}")
        seen.add(name)
    return rows


def batch(rows):
    # The caller supplies the destination directory as a Globus path prefix.
    for row in rows:
        yield f"--external-checksum {row['md5']} {row['url'][len(HOST):]} {row['input_id']}"


def verify(rows, folder):
    for row in rows:
        target = folder/row["input_id"]
        if target.is_symlink() or not target.is_file() or target.stat().st_size != int(row["size_bytes"]):
            raise ValueError(f"Missing or wrong size for {target.name}")
        md5, sha = hashlib.md5(usedforsecurity=False), hashlib.sha256()
        with target.open("rb") as stream:
            for block in iter(lambda: stream.read(4 << 20), b""):
                md5.update(block)
                sha.update(block)
        if md5.hexdigest() != row["md5"] or sha.hexdigest() != row["sha256"]:
            raise ValueError(f"Checksum mismatch for {target.name}")
    return sum(int(row["size_bytes"]) for row in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    modes.add_parser("collection", help="Print the EMBL-EBI Public Data collection ID")
    modes.add_parser("batch", help="Print four-field Globus batch lines").add_argument("manifest", type=Path)
    check = modes.add_parser("verify", help="Check the byte count and both hashes of every file")
    check.add_argument("manifest", type=Path)
    check.add_argument("folder", type=Path)
    args = parser.parse_args()
    if args.mode == "collection":
        print(COLLECTION)
    elif args.mode == "batch":
        print(*batch(read(args.manifest)), sep="\n")
    else:
        rows = read(args.manifest)
        size = verify(rows, args.folder)
        print(f"Verified size, MD5 and SHA-256 for {len(rows)} files ({size:,} bytes).")
