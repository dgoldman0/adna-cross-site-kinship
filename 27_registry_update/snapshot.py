"""Prepare the extended registry and repeat the three Discovery searches at every start."""

import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
from multiprocessing import get_context
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = ROOT / "22_network_sweep"
sys.path.insert(0, str(BASE))
import lineages
from prepare import assemble
from shared import Network, check, save, sha, table

REGISTRY = "42a9c09a82e9f21ec484ea743789d1ffede9c077"
RELEASE = "d59993f6d77ef741a91fb700c0747d34860d5278f9ede1f77550eba7f4d290c5"
PANEL = "ad555fa5c8f48680ff6e0684265502a3000ea39e2357590ec0ef651e7b369f54"
PROJECTION = "d7ddf815651dcb7506ebbb387dd08d87f2e1a5ac1872b1b861c28da351b3e780"
HOLDS = frozenset({
    ("I18467.AG", "R11536.SG"), ("I18470.AG", "R11675.SG"), ("IRN23.TW", "IRN25.TW"),
})
IRON = "04_eastern_mediterranean/levant/iron_age/outputs"


def network(root):
    return Network(
        root, release=RELEASE, panel=PANEL, projection=PROJECTION,
        counts=(837, 247, 212, 2781, 1278, 1285, 921), holds=HOLDS,
    )


def initialize(root):
    lineages.net = network(root)


def reference_check(net, refs, out):
    # Use the original whole-tree traversal independently of the compact registry paths.
    source = ROOT / "21_lineage_branches"
    sys.path.insert(0, str(source))
    spec = spec_from_file_location("reference", source / "prepare.py")
    reference = module_from_spec(spec)
    spec.loader.exec_module(reference)
    for name in ("y.json", "mt.xml"):
        check(sha(refs / name) == reference.REFS[name][-1], name)
    rows, review = reference.projection(net.p, net.ev, dict(reference.parents(refs)))
    check(rows == net.projection, "Registry branch mapping differs from complete trees")
    save(out, "coverage", review)

    def records(path):
        return sorted(json.dumps(json.loads(r), sort_keys=True) for r in path.read_text().splitlines())

    check(records(ROOT / IRON / "lineages.jsonl") ==
          records(net.root / "release/context/mediterranean/lineages.jsonl"), "Levant observations")
    print("Checked both complete trees and the Mediterranean observations.", flush=True)


def search(root, out, refs, workers):
    check(1 <= workers <= 16, "Worker limit")
    t = monotonic()
    out.mkdir(parents=True, exist_ok=False)
    initialize(root)
    reference_check(lineages.net, refs, out)
    previous = {r["person"] for r in table(BASE / "outputs/historical.tsv")}
    check(len(previous) == 763 and previous < lineages.net.p.people.keys(), "Historical roster")
    with get_context("spawn").Pool(workers, initializer=initialize, initargs=(root,)) as pool:
        results = dict(pool.map(lineages.direct, sorted(lineages.net.p.people), chunksize=4))
        lineages.collect(root, out, results, previous_people=previous)
        check([r for r in table(out / "matches.tsv") if {r["a"], r["b"]} <= previous]
              == table(BASE / "outputs/matches.tsv"), "Previous pairs")
        rows = pool.map(lineages.trio, list(lineages.trios()), chunksize=4)
        lineages.check_sample(rows)
        save(out, "trios", rows)
    print("Tested", len(rows), "trios. Elapsed seconds", round(monotonic() - t, 1))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_subparsers(dest="action", required=True)
    prep = modes.add_parser("prepare")
    for name in ("registry", "tool", "out"):
        prep.add_argument("--" + name, type=Path, required=True)
    run = modes.add_parser("search")
    for name in ("input", "out", "refs"):
        run.add_argument("--" + name, type=Path, required=True)
    run.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    if a.action == "prepare":
        assemble(a.out, a.registry, a.tool, revision=REGISTRY, release=RELEASE,
                 projection_in_release=True, verify_network=network)
    else:
        search(a.input, a.out, a.refs, a.workers)
