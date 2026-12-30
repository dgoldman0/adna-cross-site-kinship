"""Verify the archived confident homozygotes against the canonical primary calls."""

import json
import os
from pathlib import Path

import adaptive_kinship
import genetic_kinship
import genetic_network
import h5py
import numpy as np
from common import HAP, OUT, read, save, sha
from pattern_atlas.adapters.discovery import unpack_dosage
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import load_catalog


def main():
    versions = (
        adaptive_kinship.__version__,
        genetic_kinship.__version__,
        genetic_network.__version__,
    )
    print("adaptive_kinship, genetic_kinship, genetic_network", versions, flush=True)
    assert versions == ("0.5.0", "0.2.6", "0.9.0")
    panel = Path(os.environ["PANEL"])
    release = Path(os.environ["REGISTRY"]) / "releases" / os.environ["COLLECTION"]
    obs = load_catalog(Path(os.environ["STORE"]), panel, release)
    roster_path = Path(os.environ["PREP"]) / "roster.json"
    assert sha(roster_path) == next(
        r["sha256"] for r in read(OUT / "inputs.tsv") if r["input"] == "roster.json"
    )
    roster = json.loads(roster_path.read_text())
    tested = [r for r in read(OUT / "archive.tsv") if r["status"] == "retained"]
    ix = [int(r["roster_index"]) for r in tested]
    assert all(
        roster[i]["mid"] == obs.cohort.members[i].master_id and not roster[i]["hold"]
        for i in ix
    )
    indices = np.asarray(obs.cohort.panel_rows)[ix]
    blocks = {str(c): [] for c in range(1, 23)}
    with (panel / "markers.snp").open() as f:
        for i, line in enumerate(f):
            _, c, _, p, a, b = line.split()
            if c in blocks:
                blocks[c].append((int(p), i, a + b))
    stats = np.zeros((len(tested), 2), dtype=int)
    for ch, sites in blocks.items():
        x = np.array(sites, dtype=[("pos", "i8"), ("col", "i8"), ("alleles", "U2")])
        pos, n = np.unique(x["pos"], return_counts=True)
        mask = np.isin(x["pos"], pos[n == 1]) & np.isin(
            x["alleles"], ["AC", "CA", "GT", "TG"]
        )
        with h5py.File(HAP / f"chr{ch}.hdf5") as g:
            p = g["variants/POS"][:]
            a = g["variants/ALT"][:, 0].astype(str)
            b = g["variants/REF"][:].astype(str).ravel()
        assert len(np.unique(p)) == len(p)
        x = x[mask]
        _, u, j = np.intersect1d(x["pos"], p, return_indices=True)
        direct = x["alleles"][u] == np.char.add(a[j], b[j])
        flip = x["alleles"][u] == np.char.add(b[j], a[j])
        ok = direct | flip
        calls = single_draws(unpack_dosage(obs.packed, indices, x["col"][u[ok]]))
        for i, r in enumerate(tested):
            path = (
                Path(os.environ["ROOT"])
                / r["source"]
                / "checkpoints"
                / (r["sample"] + ".npz")
            )
            with np.load(path) as z:
                gp = z[f"gp_{ch}"][j[ok]]
            valid = (calls[i] >= 0) & ((gp[:, 0] >= 0.99) | (gp[:, 2] >= 0.99))
            alt = np.where(flip[ok], 1 - calls[i], calls[i])
            stats[i, 0] += valid.sum()
            stats[i, 1] += np.sum(alt[valid] != (gp[valid, 2] >= 0.99))
    save(
        "archive_panel",
        "sample tested discordant agreement",
        [
            (r["sample"], n, d, 1 - d / n if n else "NA")
            for r, (n, d) in zip(tested, stats)
        ],
    )
    print("direct primary overlaps", stats.sum(0), "minimum", stats[:, 0].min())


if __name__ == "__main__":
    main()
