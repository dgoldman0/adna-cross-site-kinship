"""Shared file conventions for the public regional imputation experiment."""

import csv
import hashlib
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
W = Path(os.environ["W"])
OUT = W / "out"
PUB = Path(os.environ["PUB"])
MODERN = Path(os.environ["ROOT"]) / "work/community76/prepared/modern.npz"
HAP = PUB / "haproh_ref/1000g1240khdf5/all1240"
MAP = PUB / "refs/1000g_phase3_b37/gmaps"
GL = Path(os.environ["GL"])
BCF = Path(os.environ["MAMBA"]) / "bcftools"
CHROMS = (19, 20, 21, 22)
REGIONS = [
    "france",
    "germany",
    "hungary",
    "italy",
    "poland",
    "ukraine",
    "united_kingdom",
    "georgia",
    "turkey",
]
SIZE = 16
ARMS = ("include", "omit", "shuffle", "omit_shuffle", "tv")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, header, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / (name + ".tsv")).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def donors():
    with np.load(MODERN) as z:
        names, lab = z["names"], z["labels"]
    mask = np.isin(lab, ["TSI", "GBR", "FIN", "CEU", "IBS"])
    eur = np.flatnonzero(mask)
    other = np.random.default_rng(831).permutation(np.flatnonzero(~mask))
    assert len(set(names)) == 1399 and len(eur) == 312
    return names, lab, np.r_[other[:488], eur], other[:800]
