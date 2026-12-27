"""Common checks for the two follow-ups. Only aggregated counts leave the compute host."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
K3 = ROOT / "63_karasuk3_consensus_snowball"
OLD = K3 / "paternal_chr2"
sys.path.insert(0, str(OLD))
from cohort import read, write, record, RELEASE, TOOLKIT
from extract import versions, SNP
from compare import contrast, FLOORS

AADR = "Public AADR v66.p1 doi:10.7910/DVN/FFIDCW"


def archive(path, name, source, pins, expected=None):
    row = record(path, name, source)
    if expected is not None:
        assert row["sha256"] == expected, name
    pins.append(row)


def local(path, pins, expected=None):
    archive(path, path.relative_to(ROOT).as_posix(), "Study archive", pins, expected)


def registry(release, pins, files):
    archive(release/"checksums.tsv", "registry/checksums.tsv",
            "genetic-networks "+RELEASE, pins, RELEASE)
    hashes = {r["file"]: r["sha256"] for r in read(release/"checksums.tsv")}
    for name in files:
        archive(release/name, "registry/"+name, "genetic-networks "+RELEASE, pins, hashes[name])
    base = release/"context/merged"
    with (base/"pedigrees.jsonl").open() as f:
        arms = [r for r in map(json.loads, f) if r["kind"] == "arm"]
    return arms, read(base/"relationships.tsv")


def setup(folder, args):
    assert __debug__
    v = versions()
    args.out.mkdir(parents=True, exist_ok=False)
    write(args.out/"versions.tsv", v)
    pins = []
    for path in [folder/"DESIGN.md", *sorted(folder.glob("*.py")), HERE/"interval_review.py",
                 *(OLD/name for name in ("cohort.py", "compare.py", "extract.py", "inheritance.py"))]:
        if path.name not in ("figure.py", "verify.py"):
            local(path, pins)
    arms, relations = registry(args.release, pins,
                               ("context/merged/pedigrees.jsonl", "context/merged/relationships.tsv"))
    linked = {r[k] for r in arms for k in ("a", "b")}
    held = {r[k] for r in arms if r["evidence"] == "hold" for k in ("a", "b")}
    sys.path.insert(0, str(args.toolkit))
    saved = {r["input_id"]: r["sha256"] for r in read(OLD/"outputs/inputs.tsv")}
    local(OLD/"outputs/inputs.tsv", pins)
    for name in ("scan_consensus.py", "prescreen_global.py"):
        archive(args.toolkit/name, name, "genetic-network-discovery "+TOOLKIT, pins, saved[name])
    import scan_consensus as sc
    import prescreen_global as pg
    assert all(Path(mod.__file__).resolve().parent == args.toolkit.resolve() for mod in (sc, pg))
    archive(args.snp, SNP, AADR, pins, saved[SNP])
    return pins, linked, held, relations, sc, pg


def cli(*keys):
    parser = argparse.ArgumentParser(description=__doc__)
    for k in (*keys, "out"):
        parser.add_argument("--"+k, type=Path, required=True)
    return parser.parse_args()


def audit(pg, smap, ids, raw, out):
    assert len(ids) == len(set(ids)) and not (raw == 1).any()
    g = np.array([0, 2, 1, 2], dtype="u1")[raw]
    centers, flagged, n = pg.run_identity_audit(g, smap, ids)
    assert len(centers) == 22 and all(r["median"] != "NA" for r in centers)
    assert n == len(smap.idx)
    if flagged:
        write(out/"flags.tsv", flagged)
        raise ValueError("Resolve identity flags before scoring")
    write(out/"identity.tsv", centers)
    print("Identity check", len(ids), n, "no flags", flush=True)


def controls(family, tv, region):
    """0/1/2 dosage, missing outside that range. Predict the mother's allele."""
    f, m, a, b = family
    valid = region & np.isin(f, [0, 2]) & np.isin(m, [0, 2])
    rows = []
    for label, child in (("first", a == 1), ("second", b == 1), ("union", (a == 1) | (b == 1))):
        x = valid & child
        correct = x & (f != m)
        n, k, nt, kt = (int(y.sum()) for y in (x, correct, x & tv, correct & tv))
        passed = n >= 100 and nt >= 20 and 100*k >= 98*n and 100*kt >= 95*nt
        rows.append(dict(child=label, checks=n, correct=k, tv_checks=nt, tv_correct=kt,
                         passed=int(passed)))
    return rows


class Review:
    def __init__(self, out, controls):
        self.out = out
        self.passed = all(r["passed"] for r in controls)
        write(out/"controls.tsv", controls)
        self.rows, self.pairs, self.recovery = [], [], []

    def test(self, label, pool, observed, tv, peers, seed=None):
        """observed maps each ID to -1 missing, 0 mismatch, 1 match, target first."""
        target = next(iter(observed))
        assert target not in peers and len(peers) == len(set(peers))
        names = sorted(peers)
        x = observed[target]
        y = np.asarray([observed[g] for g in names], dtype="i1").reshape(len(names), len(x))
        key = dict(comparison=label, pool=pool)
        summary, pairs, _ = contrast(x, y, tv, FLOORS["primary"])
        self.rows.append(dict(**key, target=target, **summary))
        for j, g in enumerate(names):
            self.pairs.append(dict(**key, peer=g, **{k: int(v[j]) for k, v in pairs.items()}))
        if seed is not None:
            rng = np.random.default_rng(seed)
            for j, g in enumerate(names):
                row, _, recovered = contrast(y[j], np.delete(y, j, axis=0), tv, FLOORS["primary"], rng)
                self.recovery.append(dict(**key, peer=g, seed=seed, **row,
                                          draws=1000 if recovered != "." else 0, recovered=recovered))
        return summary

    def finish(self, pins, primary, direction=True):
        for name, rows in (("comparisons", self.rows), ("pairs", self.pairs), ("recovery", self.recovery)):
            write(self.out/(name+".tsv"), rows)
        status = ("diagnostic_only" if not self.passed else
                  "sparse" if any(r["criterion"] == "sparse" for r in primary) else
                  "met" if direction and all(r["criterion"] == "met" for r in primary) else "unmet")
        write(self.out/"decision.tsv", [dict(family_pass=int(self.passed), comparisons=len(primary),
              peer_rules_met=sum(r["criterion"] == "met" for r in primary), result=status)])
        assert len(pins) == len({r["input_id"] for r in pins})
        write(self.out/"inputs.tsv", pins)
        print("Primary", status, primary, flush=True)
