"""Reproduce the review-only supplement from the public archive and gene drops."""
import argparse
from collections import defaultdict
from hashlib import sha256
from importlib import import_module
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from adaptive_kinship import regional, segment
from adaptive_kinship.panels import digest, read, write
from genetic_kinship import model

from archive import (HERE, PANELS, ROOT, STUDY, XJ, extract, full_map, public_panel,
                     require, roster, single_calls)
from distant import nominate, regional_screen, review
from simulate import SEEDS, generate
from trios import replay

TOOLKIT = "9d142de045a9fb4df8bef35cddfc1eeae3bd425b"
TOOLKIT_FILES = "d59ca976ae8cc8f82e292c8e42077fe6fd11f7e11fd7530a2d444bd7915cbc8a"


def manifest(files):
    records = files.copy()
    toolkit = sha256()
    for folder in ("genetic_kinship", "genetic_network", "adaptive_kinship"):
        package = Path(import_module(folder).__file__).resolve().parent
        for path in sorted(package.rglob("*")):
            if "tests" in path.relative_to(package).parts or path.suffix not in (".py", ".cpp", ".c", ".tsv"):
                continue
            relative = str(path.relative_to(package.parent))
            checksum = digest(path)
            toolkit.update(f"{relative}\t{checksum}\n".encode())
            records.append(dict(input_id=relative,
                                public_source_accession="genetic-network-discovery@" + TOOLKIT,
                                size_bytes=path.stat().st_size, sha256=checksum))
    require(toolkit.hexdigest() == TOOLKIT_FILES, "Use the recorded toolkit source " + TOOLKIT)
    paths = [ROOT/"02_pacific"/"prepare.py", HERE/"DESIGN.md", XJ/"inputs.tsv", XJ/"trios.tsv",
             XJ/"clusters.tsv", XJ/"main_leads.tsv", STUDY/"hetian"/"outputs"/"main_pairs.tsv"]
    paths.extend(HERE/n for n in ("run.py", "archive.py", "trios.py", "distant.py", "simulate.py"))
    paths.extend(STUDY/name/"outputs"/file for name in PANELS
                 for file in ("people.tsv", "identity.tsv", "relationships.tsv"))
    for path in sorted(paths):
        records.append(dict(input_id=str(path.relative_to(ROOT)),
                            public_source_accession="adna-cross-site-kinship",
                            size_bytes=path.stat().st_size, sha256=digest(path)))
    return records


def validate_original(name, results):
    saved = STUDY/name/"outputs"
    expected = read(saved/("main_pairs.tsv" if name == "hetian" else "main_leads.tsv"))
    lookup = {frozenset([r["a"], r["b"]]): r for r in results.values()}
    for r in expected:
        pair = frozenset([r["a"], r["b"]])
        current = lookup.get(pair)
        if r["status"] != "scored":
            require(current is None, "Changed disposition " + str(pair))
            continue
        require(current and int(r["total_scored_pairs"]) == len(lookup), "Changed denominator")
        for field, tolerance in (("trigger", 0), ("overlap", 0), ("tv", 0), ("ratio", .000002),
                                 ("ratio_tv", .000002), ("z", .0002), ("z_tv", .0002)):
            require(abs(float(r[field])-current[field]) <= tolerance,
                    f"{name} {pair} {field} changed from {r[field]} to {current[field]}")
    if name == "xinjiang":
        require(sum(r["trigger"] for r in results.values()) == 19, "Unexpected flag count")
    labels = {}
    for row in read(saved/"relationships.tsv"):
        key = frozenset([row["a"], row["b"]])
        if key in lookup:
            labels[key] = row["archive_relation"]
            require(lookup[key]["trigger"], "Lost positive control")
    return labels


def benchmark(name, panel, smap, sc, truth, tools, tables):
    simulated = truth is not None
    holds = [] if simulated else [(r["a"], r["b"]) for r in read(STUDY/name/"outputs"/"identity.tsv")
                                  if r["status"] == "hold"]
    peers, lib, engine = tools
    fit, data = regional_screen(panel, holds, peers)
    results = nominate(panel, fit, data)
    labels = {} if simulated else validate_original(name, results)
    print(name, len(results), "scorable", sum(r["trigger"] for r in results.values()), "flags",
          sum(r["selected"] for r in results.values()), "reviews", flush=True)
    review(name, panel, fit, data, results, smap, sc, lib, engine, tables)
    groups = defaultdict(list)
    actual = {(r["a"], r["b"]): r for r in results.values()}
    for pair in combinations([r["master_id"] for r in panel.rows], 2):
        r = actual.get(pair)
        history = truth.get(pair, "unrelated") if simulated else "public"
        groups[history].append(r)
        if r and (r["selected"] or r["trigger"] or (simulated and pair in truth)):
            tables["pairs"].append(dict(
                panel=name, history=history, archive=labels.get(frozenset(pair), "-"),
                **{k: v for k, v in r.items() if k != "common_12"},
                common_12=r.get("common_12", "NA")))
    for history, members in sorted(groups.items()):
        kept = [r for r in members if r]
        stats = {key: sum(r.get(key, 0) for r in kept)
                 for key in ("trigger", "nearby", "local", "triangle", "selected", "common_12")}
        tables["counts"].append(dict(panel=name, history=history, total=len(members),
                                     scorable=len(kept), **stats,
                                     both=sum(r["local"]*r["triangle"] for r in kept)))


def run(archive, out, tmp):
    inputs = manifest(read(XJ/"inputs.tsv")[:4])
    raw, snp, files = extract(archive)
    tools = regional.compiler(tmp), segment.compile_hmm(tmp), model.engine(tmp)
    tables = defaultdict(list)
    smap = full_map(snp)
    for name in PANELS:
        rows = roster(name)
        sc = single_calls(rows, raw, smap)
        if name == "xinjiang":
            replay(rows, sc, smap, out)
        panel = public_panel(name, raw, snp, tmp)
        benchmark(name, panel, smap, sc, None, tools, tables)
        del panel, sc
    del raw, smap
    for seed in SEEDS:
        benchmark(f"sim{seed}", *generate(seed), tools, tables)
    require(inputs == manifest(files), "Inputs changed during scoring")
    write(out/"inputs.tsv", inputs)
    for name, rows in tables.items():
        write(out/(name+".tsv"), rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="Fresh results directory")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        run(args.archive, args.out, Path(tmp))
