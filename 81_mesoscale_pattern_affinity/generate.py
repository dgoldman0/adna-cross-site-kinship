"""Study 81. Verify the Study 78 preparation and generate the neutral histories."""

import ctypes as ct
import hashlib
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from observations import Bank
from sources import digest, read, save, study, versions

HERE = Path(__file__).resolve().parent
SEED = 81001
GAPS = [20, 50, 100]
FIRST = 32
CAL = 416
TEST = 800
STOP = 1568


def array_digest(path):
    h = hashlib.sha256()
    with np.load(path) as z:
        for k in sorted(z.files):
            v = z[k]
            h.update(k.encode())
            h.update(str((v.dtype, v.shape)).encode())
            h.update(v.tobytes())
    return h.hexdigest()


def source_digest(root, packages):
    h = hashlib.sha256()
    for sub in sorted(packages):
        for f in sorted((root / sub).rglob("*.py")):
            h.update(str(f.relative_to(root)).encode())
            h.update(f.read_bytes())
    return h.hexdigest()


def setup(prep, out=None):
    global bank, pools, lib, chunks
    import adaptive_kinship
    import pattern_atlas

    versions()
    archive = study(78) / "outputs"
    ledger = archive / "inputs.tsv"
    assert digest(ledger) == "528888d478c9ea8f975c1ed273ed65d7b4b2aa27c8b6ae99abdf4fd90a303d35"
    discovery = Path(adaptive_kinship.__file__).resolve().parents[1]
    atlas = Path(pattern_atlas.__file__).resolve().parents[1]
    d = source_digest(discovery, ["adaptive_kinship", "genetic_network", "genetic_kinship"])
    a = source_digest(atlas / "pattern_atlas", ["."])
    assert a == "01410871770a60c5759dde6f318741a7d993762a521da5bda99f821dc5e7caa9", a
    assert d == "8560697d966a46a0358918176ed3e5e288754dda7d7ef0bba6bde398ee9aee39", d
    pins = {r["input"]: r["sha256"] for r in read(ledger)}
    assert digest(prep / "terms.json") == pins["terms.json"]
    assert array_digest(prep / "europe.npz") == pins["europe.npz"]
    assert digest(archive / "markers.tsv") == pins["markers.tsv"]
    grid = archive / "europe_grid.tsv"
    assert digest(grid) == "578f217238aca4ffb4596cd90e67369f13e309e62bfcf9195d6e618827203de2"
    bank = b = Bank(prep, "europe")
    assert b.length == 2801 and len(b.bg) == 1710 and len(b.route) == 25
    assert b.d["mask"].shape == (776, b.length)
    assert all(
        np.array_equal(v, b.d[k])
        for k, v in [
            ("cols", [int(r["column"]) for r in read(grid)]),
            ("chrom", [int(r["chr"]) for r in read(grid)]),
        ]
    )
    assert len(b.triples) == 24
    regions = read(archive / "markers.tsv")
    assert set(b.route) == {r["state"] for r in regions if int(r["routes"])}
    assert len(np.unique(b.d["gt"].sum(1), axis=0)) == len(b.d["gt"])
    chunks = [slice(ix[0], ix[-1] + 1) for ix in [np.flatnonzero(b.d["chrom"] == k) for k in range(1, 23)]]
    assert all(np.unique(b.d["chrom"][ix]).size == 1 for ix in chunks)
    rng = np.random.default_rng(SEED)
    pools = [np.split(rng.permutation(b.d[f"pool{i}"]), 2) for i in range(2)]
    ids = [b.d["training"]] + [p for g in pools for p in g]
    assert [len(v) for v in ids] == [122, 34, 34, 57, 57]
    assert len(set(np.concatenate(ids))) == 304
    lib = ct.CDLL(str(HERE / "regions.so")).regions
    lib.argtypes = [ct.c_uint64, ct.c_int] + [ct.c_void_p] * 4
    lib.restype = ct.c_int
    if out is None:
        return b
    out.mkdir(exist_ok=True, parents=True)
    rows = [
        [r["input"], r["source"], r["sha256"]]
        for r in read(ledger)
        if r["input"]
        in (
            "europe.npz",
            "terms.json",
            "markers.tsv",
            "modern.npz",
            "graph.json",
            "checksums.tsv",
            "merge_manifest.tsv",
            "manifest.json",
            "markers.snp",
            "panel.npz",
            "phase3_manifest",
            "population.tsv",
            "pedigree.txt",
        )
        or r["input"].startswith("ref/")
    ]
    rows += [
        ["inputs.tsv", "Study 78 full public provenance", digest(ledger)],
        [grid.name, "Study 78 retained transversions", digest(grid)],
        ["pattern_atlas", "Python tree at 662a5f9368008a9f330651ac6815609f97a5ce1f", a],
        ["Discovery", "Python packages at ffe1594e551a1f5f306ce1114f6decdd2987febe", d],
    ]
    for f in sorted(study(78) / k for k in ("sources.py", "observations.py", "simulate.py")):
        rows.append([f.name, "Study 78", digest(f)])
    save(out / "inputs.tsv", "input source sha256", rows)
    save(
        out / "donors.tsv",
        "role source count donor_indices_in_preparation",
        [
            (label, source, len(ix), ",".join(map(str, sorted(ix))))
            for label, source, ix in zip(
                ["reference", "training", "evaluation", "training", "evaluation"],
                ["both", "south", "south", "north", "north"],
                ids,
            )
        ],
    )
    return b


def one(job):
    index, drift = job
    rng = np.random.default_rng([SEED, index, drift, 1])
    b = bank
    init = np.zeros((4, 80, 2, 2816), np.uint8)
    for part in chunks:
        # Distinct donors within each provincial chromosome. Keep both phases together.
        ix = np.concatenate(
            [
                rng.random((4, len(g[int(index >= TEST)]))).argsort(1)[:, :n]
                for g, n in zip(pools, (30, 50))
            ],
            1,
        )
        for p in range(2):
            mask = slice(0, 30) if p == 0 else slice(30, 80)
            ix[:, mask] = pools[p][int(index >= TEST)][ix[:, mask]]
        ix = rng.permuted(ix, axis=1)
        assert (np.diff(np.sort(ix, axis=1), axis=1) > 0).all()
        init[:, :, :, part] = b.d["gt"][ix, :, part]
    founders = np.packbits(init, axis=-1, bitorder="little")
    assert founders.flags.c_contiguous and founders.shape[-1] == 352
    assert len(np.unique(founders.reshape(320, 704), axis=0)) == 320
    dest = np.full((3, 28, 16, 2, 352), 255, np.uint8)
    count = lib(
        int(rng.bit_generator.random_raw()),
        drift,
        b.ends.ctypes.data,
        b.positions.ctypes.data,
        founders.ctypes.data,
        dest.ctypes.data,
    )
    assert not dest[..., -1].any()
    assert np.array_equal(dest[1, 24:], dest[2, 4:8])
    assert np.array_equal(dest[0, :4], dest[2, :4])
    assert np.array_equal(dest[0, 12:20], dest[1, 12:20])
    for x in dest:
        assert np.unique(x.reshape(-1, 704), axis=0).shape[0] == 448
    return (dest if drift == 12 else dest[1:2]), count


def batches(start, stop, drift):
    for i in range(start, stop, 16):
        yield i, [(j, drift) for j in range(i, min(i + 16, stop))]


def main(prep, run, workers, mode):
    start = time.monotonic()
    run.mkdir(parents=True, exist_ok=True)
    setup(prep, run / "out")
    plans = {"pilot": [(0, FIRST, 12)], "main": [(FIRST, STOP, 12)], "weak": [(TEST, STOP, 2)]}
    with mp.get_context("fork").Pool(workers) as pool:
        for low, high, drift in plans[mode]:
            t = time.monotonic()
            for i, jobs in batches(low, high, drift):
                data, redraws = zip(*pool.map(one, jobs))
                np.savez(run / f"genomes_{drift}_{i}.npz", data=data, redraws=redraws)
                if (i + 16 - low) % 128 == 0:
                    print("simulated", i + 16 - low, round(time.monotonic() - t, 2), flush=True)
            print("transmission", mode, high - low, workers, round(time.monotonic() - t, 3), flush=True)
    print("elapsed", time.monotonic() - start, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
