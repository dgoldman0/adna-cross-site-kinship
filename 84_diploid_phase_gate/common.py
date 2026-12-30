"""Shared configuration, donor splits, PL math, and file helpers for Study 84."""

import csv
import hashlib
import math
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
W = Path(os.environ.get("W", "/tmp/gate84"))
OUT = W / "out"
ROOT = Path(os.environ.get("ROOT", str(BASE)))
PUB = Path(os.environ["PUB"]) if "PUB" in os.environ else Path("/nonexistent/pub")
PREP = Path(os.environ.get("PREP", str(ROOT / "work/pathways/prep")))
MODERN = ROOT / "work/community76/prepared/modern.npz"
HAP = PUB / "haproh_ref/1000g1240khdf5/all1240"
MAP = PUB / "refs/1000g_phase3_b37/gmaps"
GL = Path(os.environ["GL"]) if "GL" in os.environ else Path("GLIMPSE2_phase_static")
BCF = (Path(os.environ["MAMBA"]) / "bcftools") if "MAMBA" in os.environ else Path("bcftools")

CHROMS = (19, 20, 21, 22)
SEED = 84001
BASE_ERR = 0.005

M1_PROVINCES = 4
M1_REGIONS = 8  # 4 provinces x 2 sister regions
M1_COMM_SIZE = 8
M1_N = 2 * M1_REGIONS * M1_COMM_SIZE  # 128 individuals (8 early + 8 late communities)
M1_DEPTHS = ("1allele", "0.5x", "1.0x", "2.0x", "4.0x")
M1_PANELS = ("include", "omit")
M1_ARMS = [
    (d, p, False) for d in M1_DEPTHS for p in M1_PANELS
] + [
    ("1allele", "include", True),
    ("2.0x", "include", True),
    ("2.0x", "omit", True),
]

M2_DEPTHS = ("1allele", "0.5x", "1.0x", "2.0x", "full")
M2_PANELS = ("include", "omit")
M2_ARMS = [(d, p) for d in M2_DEPTHS for p in M2_PANELS]

# Pre-registered 15 retained independent >= 2.0x (chr19-22) ancient genomes from Study 83 archive.tsv
M2_STRATA = {
    "CGG_2_018927": "late_europe",
    "CGG_2_106718": "late_europe",
    "CGG_2_106749": "late_europe",
    "KK1": "prehistoric_we",
    "I1565": "prehistoric_we",
    "OST002": "prehistoric_we",
    "RISE497": "non_eur_steppe",
    "I23448": "non_eur_steppe",
    "syr013": "non_eur_steppe",
    "AKB001": "non_eur_steppe",
    "I20705": "non_eur_steppe",
    "gun011": "non_eur_steppe",
    "I20549": "non_eur_steppe",
    "I11095": "non_eur_steppe",
    "I20309": "non_eur_steppe",
}

BANDS = {"short": (0.06, 0.44), "long": (1.77, 2.15)}
DIST_EDGES = np.array([0.01, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.00, 1.50, 2.00, 2.50])
TV_PAIRS = ("AC", "CA", "GT", "TG")


def arm_tag(depth, panel, shuffled=False):
    return f"{depth}_{panel}_shuf" if shuffled else f"{depth}_{panel}"


def read_tsv(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save_tsv(name, header, rows, out_dir=None):
    target = OUT if out_dir is None else Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    with (target / f"{name}.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split() if isinstance(header, str) else list(header))
        w.writerows(rows)


def sha256_file(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def donor_splits():
    """Return strictly disjoint Module 1 founders/donors and exact Study 83 Module 2 donors."""
    with np.load(MODERN) as z:
        names = z["names"].astype(str)
        labels = z["labels"].astype(str)
    eur_mask = np.isin(labels, ["TSI", "GBR", "FIN", "CEU", "IBS"])
    eur = np.flatnonzero(eur_mask)
    other = np.random.default_rng(831).permutation(np.flatnonzero(~eur_mask))
    assert len(set(names)) == 1399 and len(eur) == 312

    rows = read_tsv(BASE / "81_mesoscale_pattern_affinity/outputs/donors.tsv")
    eval_south = eval_north = None
    for row in rows:
        if row["role"] == "evaluation" and row["source"] == "south":
            eval_south = np.array([int(x) for x in row["donor_indices_in_preparation"].split(",")], dtype=int)
        elif row["role"] == "evaluation" and row["source"] == "north":
            eval_north = np.array([int(x) for x in row["donor_indices_in_preparation"].split(",")], dtype=int)
    assert eval_south is not None and eval_north is not None
    assert len(eval_south) == 34 and len(eval_north) == 57
    eval_all = np.union1d(eval_south, eval_north)
    assert len(eval_all) == 91 and eur_mask[eval_all].all()

    non_eval_eur = np.setdiff1d(eur, eval_all)
    assert len(non_eval_eur) == 221
    m1_include = np.r_[other[:579], non_eval_eur]
    m1_omit = other[:800]
    m2_include = np.r_[other[:488], eur]
    m2_omit = other[:800]

    assert len(m1_include) == 800 and len(m1_omit) == 800
    assert len(m2_include) == 800 and len(m2_omit) == 800
    assert len(np.intersect1d(eval_all, m1_include)) == 0
    assert len(np.intersect1d(eval_all, m1_omit)) == 0
    return {
        "names": names,
        "labels": labels,
        "eval_south": eval_south,
        "eval_north": eval_north,
        "m1_include": m1_include,
        "m1_omit": m1_omit,
        "m2_include": m2_include,
        "m2_omit": m2_omit,
    }


def binomial_pl_arrays(rc, ac, eps=BASE_ERR):
    """Vectorized Phred-scaled genotype likelihoods (0..255) from ref/alt read counts."""
    r = np.asarray(rc, dtype=np.float64)
    a = np.asarray(ac, dtype=np.float64)
    d = r + a
    l1m = math.log10(1.0 - eps)
    le = math.log10(eps)
    l5 = math.log10(0.5)
    ll0 = r * l1m + a * le
    ll1 = d * l5
    ll2 = r * le + a * l1m
    mx = np.maximum(np.maximum(ll0, ll1), ll2)
    pl0 = np.clip(np.rint(-10.0 * (ll0 - mx)), 0, 255).astype(np.uint8)
    pl1 = np.clip(np.rint(-10.0 * (ll1 - mx)), 0, 255).astype(np.uint8)
    pl2 = np.clip(np.rint(-10.0 * (ll2 - mx)), 0, 255).astype(np.uint8)
    zero = d == 0
    pl0[zero] = 0
    pl1[zero] = 0
    pl2[zero] = 0
    return pl0, pl1, pl2


def thin_reads(rc, ac, keep_prob, rng):
    """Exact Bernoulli read subsampling (preserves 0 <= new <= old and Poisson marginal)."""
    q = float(keep_prob)
    assert 0.0 <= q <= 1.0
    if q >= 1.0:
        return rc.copy(), ac.copy()
    r_new = rng.binomial(rc.astype(np.int64), q).astype(rc.dtype)
    a_new = rng.binomial(ac.astype(np.int64), q).astype(ac.dtype)
    return r_new, a_new
