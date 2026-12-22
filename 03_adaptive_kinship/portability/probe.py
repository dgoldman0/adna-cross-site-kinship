"""Run the same small, synthetic panel in a clean process with either implementation."""

import argparse
from hashlib import sha256
import importlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np


def fixture(folder):
    """Exercise linked, scattered, damage-restricted, low-overlap and ordinary comparisons."""
    folder.mkdir()
    rng = np.random.default_rng(2305)
    n, size = 32, 512
    total = 22 * size
    people = [f"S{i:02d}" for i in range(n)]
    with (folder / "panel.tsv").open("w") as f:
        f.write("genetic_id\tmaster_id\tdamage\n")
        for i, person in enumerate(people):
            f.write(f"{person}\t{person}\t{int(i == n-1)}\n")
    sites = folder / "markers.snp"
    with sites.open("w") as f:
        for i in range(total):
            chrom, j = divmod(i, size)
            cm = (j // 2) * .16 + (j % 2) * .01
            allele = "C" if j % 3 else "G"
            f.write(f"s{i} {chrom+1} {cm/100:.6f} {10000+1000*j} A {allele}\n")
    alleles = rng.random((n, total)) < rng.uniform(.2, .8, total)
    g = 2 * alleles.astype(np.uint8)
    g[1, :5*size] = g[0, :5*size]
    scattered = rng.random(total) < .11
    g[3, scattered] = g[2, scattered]
    g[4] = g[5]
    g[-2, 1000:] = 3
    g[-1, :6*size] = g[6, :6*size]
    packed = np.bitwise_or.reduce(g.reshape(n, -1, 4) << np.array([6, 4, 2, 0], np.uint8), axis=2)
    np.savez(folder / "panel.npz", genetic_id=people, packed_mat=packed,
             snp_sha256=sha256(sites.read_bytes()).hexdigest())


def probe(root, folder, out, legacy):
    sys.path.insert(0, str(root))
    prefix = "" if legacy else "adaptive_kinship."

    def load(name):
        module = importlib.import_module(prefix + name)
        if not Path(module.__file__).resolve().is_relative_to(root):
            raise RuntimeError("Imported an unexpected implementation")
        return module

    adaptive, panels, regional, stability, background = map(
        load, ("adaptive", "panels", "regional", "stability", "background")
    )
    args = SimpleNamespace(
        roster=folder / "panel.tsv", archive=folder / "panel.npz", snp=folder / "markers.snp",
        cache=out / "moments.npz", out=out / "stability", workers=1, replay=False,
        exclude=None, counts=None,
    )
    if legacy:
        args.pilot = adaptive.PILOT_FILE
        args.benchmark = False
    out.mkdir()
    panel = panels.load_panel(args.roster, args.archive, args.snp)
    result, _ = adaptive.run(panel, out / "screen", args.cache, pairs=out / "all_pairs.tsv")
    with TemporaryDirectory() as tmp:
        data, report = regional.regional_fit(
            panel, panels.moments(panel, args.cache), result, regional.compiler(tmp)
        )
    panels.write(out / "regions.tsv", report)
    for key, arr in data.items():
        np.save(out / f"{key}.npy", arr, allow_pickle=False)
    stability.run(args)
    args.replay = True
    stability.run(args)
    args.out, args.cache, args.replay = out / "background", out / "cache", False
    background.run(args)
    args.replay = True
    background.run(args)

    # Exercise the separate pairwise model list and native path calculation.
    pedigree = load("pedigree_model")
    with TemporaryDirectory() as tmp:
        lib = pedigree.engine(tmp)
        models = list(pedigree.models())
        if len(models) != 31:
            raise RuntimeError("Unexpected pairwise pedigree menu")
        (out / "models.txt").write_text(repr(models) + "\n")
        grid = pedigree.grid(panel)
        scores = np.full(grid.size, -1, np.float32)
        scores[9:64] = 2
        path, stats = pedigree.infer(lib, grid, scores)
        if not stats["n12"]:
            raise RuntimeError("No test interval in synthetic pedigree path")
        np.save(out / "pedigree_path.npy", path, allow_pickle=False)
    if not legacy:
        for mod in tuple(sys.modules.values()):
            if getattr(mod, "__file__", None) and "03_adaptive_kinship" in Path(mod.__file__).parts:
                if mod.__name__ != "__main__" and not Path(mod.__file__).resolve().is_relative_to(root):
                    raise RuntimeError(f"Study dependency in isolated process {mod.__name__}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("fixture", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--legacy", action="store_true")
    a = p.parse_args()
    if a.legacy:
        fixture(a.fixture)
    probe(a.root.resolve(), a.fixture.resolve(), a.out.resolve(), a.legacy)
