"""Study paths, public input records and deterministic tab-separated output."""

import csv
import hashlib
import os
from pathlib import Path

W = Path("work")
RESULT = W / "results"
SRC = W / "source"
MP = SRC / "modern_placement"
CAP = W / "inputs" / "akbari_1240k"
MODERN = Path(os.environ.get("SEEDS", W / "prepared"))
PUBLIC = Path(os.environ.get("PUBLIC", W / "public"))
PROTOCOL = W / "discovery/tools/experimental/backward-snowball-v1.json"


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    it = iter(rows)
    first = next(it, None)
    with path.open("w", encoding="utf8", newline="") as f:
        wr = csv.DictWriter(
            f, fieldnames=fields or list(first), delimiter="\t", lineterminator="\n"
        )
        wr.writeheader()
        if first is not None:
            wr.writerow(first)
        wr.writerows(it)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def versions():
    import adaptive_kinship
    import genetic_kinship
    import genetic_network
    import numpy

    v = [m.__version__ for m in (adaptive_kinship, genetic_kinship, genetic_network, numpy)]
    print("Adaptive Kinship, Genetic Kinship, Discovery, NumPy:", *v, flush=True)
    assert v[:3] == ["0.6.0", "0.2.7", "0.10.0"]


def protected(ch, bp):
    return ((ch == 6) & (bp >= 25000000) & (bp <= 35000000)) | (
        (ch == 8) & (bp >= 7000000) & (bp <= 13000000)
    )
