"""Fit three-person histories to the saved study panel using Genetic Kinship."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from cases import PRIMARY, PRIOR, TRIOS, catalogue, read, require, write
from families import exclusions, file_pins
from score_dates import extract


def equivalents(trees, hidden):
    """Group exactly equivalent forward recursions by state and bit-flip symmetries."""
    from genetic_kinship import model

    labels = []
    neighbours = []
    blocks = []
    for f, r in trees:
        index, w = model.states(f)
        require(
            len(index) == 2 ** r["bits"] and int(max(w[:, 4]) > 0) == r["common"],
            "Family structure",
        )
        if hidden:
            # With AC never co-observed, AB and BC copy-sharing suffice.
            w = w[:, 1:3] + w[:, 4:5]
        pos = len(labels)
        labels.extend(map(tuple, np.rint(8 * w[index]).astype(int).tolist()))
        neighbours.extend(
            tuple(pos + (j ^ (1 << b)) for b in range(r["bits"])) for j in range(len(index))
        )
        blocks.append((f, pos, len(index)))

    def encode(values):
        ids = {}
        return [ids.setdefault(x, len(ids)) for x in values], len(ids)

    colour, n = encode(labels)
    while True:
        colour, size = encode(
            (col, tuple(sorted(colour[i] for i in nxt)))
            for col, nxt in zip(colour, neighbours, strict=True)
        )
        if size == n:
            break
        n = size
    groups = defaultdict(list)
    for f, offset, num in blocks:
        groups[tuple(sorted(colour[offset : offset + num]))].append(f)
    return list(groups.values())


def check_equivalence(fn, trees, groups, hidden):
    """Compare every history to its representative on deterministic synthetic observations."""
    from genetic_kinship import model

    rng = np.random.default_rng(2255)
    a = rng.integers(3, 25, size=64)
    calls = rng.integers(0, 2, size=(64, 3))
    if hidden:
        calls[::2, 2] = 2
        calls[1::2, 0] = 2
    prob = model.probabilities(a, 31 - a)
    fit = model.fit(
        fn,
        model.emissions(prob, calls),
        model.transitions(np.repeat([1, 2], 32), np.arange(64) * 3.0),
        [f for f, r in trees],
    )
    for group in groups:
        vals = [fit[f.name] for f in group]
        require(max(vals) - min(vals) < 1e-5, "Synthetic group equivalence")


def prepare(p, trio, reference):
    from genetic_kinship import markers

    calls = np.column_stack([p.data[k] for k in trio])
    keep = np.flatnonzero((calls < 2).sum(axis=1) >= 2)
    d = {k: getattr(p, k)[keep].copy() for k in ("chrom", "cm", "bp", "tv", "ones", "zeros")}
    d["calls"] = calls[keep]
    omitted = exclusions(trio, p.people, reference) & p.refs.keys()
    for fam in sorted(omitted):
        x = p.data[p.refs[fam]][keep]
        d["ones"] -= x == 1
        d["zeros"] -= x == 0
    maps = markers.select(d)
    sizes = dict(refs=len(p.refs) - len(omitted), **markers.audit(d, maps))
    return d, maps, sizes


def observations(data, idx, view):
    from genetic_kinship import model

    calls = data["calls"][idx]
    if view != "joint":
        keep, split = model.mask_ends(calls)
        if view == "reverse":
            split = calls[keep].copy()
            triple = np.flatnonzero((split < 2).all(axis=1))
            split[triple[::2], 0] = 2
            split[triple[1::2], 2] = 2
        idx = idx[keep]
        calls = split
        require(not ((calls[:, 0] < 2) & (calls[:, 2] < 2)).any(), "AC visible")
    chrom, cm = data["chrom"][idx], data["cm"][idx]
    require(len(set(chrom)) == 22, "Autosome census")
    matrix = model.probabilities(data["ones"][idx], data["zeros"][idx])
    obs = calls < 2
    stats = dict(
        sites=len(idx),
        ab=int((obs[:, 0] & obs[:, 1]).sum()),
        bc=int((obs[:, 1] & obs[:, 2]).sum()),
        ac=int((obs[:, 0] & obs[:, 2]).sum()),
        abc=int(obs.all(axis=1).sum()),
        index_sha256=sha256(idx.astype("<i8").tobytes()).hexdigest(),
    )
    return chrom, cm, model.emissions(matrix, calls), stats


def run(archive, builder, out, workers, reverse):
    t = monotonic()
    require(1 <= workers <= 16 and __debug__, "Worker count or assertions")
    require(
        list(file_pins(builder)) == read(PRIOR / "kinship_code.tsv"),
        "Toolkit or study code changed",
    )
    sys.path.insert(0, str(builder.resolve()))
    from genetic_kinship import model

    require(Path(model.__file__).resolve().is_relative_to(builder.resolve()), "Toolkit import")
    out.mkdir(parents=True, exist_ok=False)
    trees = catalogue()

    def show(*args):
        print(round(monotonic() - t, 1), "seconds", *args, flush=True)

    with TemporaryDirectory(dir=out.parent) as d, ThreadPoolExecutor(max_workers=workers) as pool:
        tmp = Path(d)
        fn = model.engine(tmp)
        groups = {h: equivalents(trees, h) for h in [False, True]}
        for h in groups:
            check_equivalence(fn, trees, groups[h], h)
        show(
            len(trees),
            "trees",
            len(groups[False]),
            "joint classes",
            len(groups[True]),
            "masked classes",
        )
        ids = {(h, f.name): g[0].name for h in groups for g in groups[h] for f in g}
        write(
            out,
            "trees",
            [dict(**r, joint=ids[False, f.name], hidden=ids[True, f.name]) for f, r in trees],
        )
        p = extract(archive, tmp)
        show("reference and all identity comparisons reproduced")
        tasks = [(k, "primary") for k in TRIOS] + [(k, "omit_sites") for k in PRIMARY]
        tables = defaultdict(list)

        def order(xs):
            return list(reversed(xs)) if reverse else xs

        for case, ref in order(tasks):
            trio = TRIOS[case]
            data, maps, audit = prepare(p, trio, ref)
            base = dict(case=case, reference=ref)
            tables["maps"].append(dict(**base, a=trio[0], b=trio[1], c=trio[2], **audit))
            views = (
                ["joint", "hidden", "reverse"]
                if case in PRIMARY and ref == "primary"
                else ["joint", "hidden"]
            )
            for mode in order(list(maps)):
                for view in order(views):
                    label = dict(**base, markers=mode, view=view)
                    chrom, cm, odds, sizes = observations(data, maps[mode], view)
                    tables["counts"].append(dict(**label, **sizes))
                    pieces = case in PRIMARY and ref == "primary" and view == "joint"
                    blocks = []
                    for c in range(1, 23) if pieces else [0]:
                        take = (chrom == c) if c else slice(None)
                        blocks.append((odds[take], model.transitions(chrom[take], cm[take])))

                    def fit(g):
                        f = g[0]
                        values = [model.fit(fn, o, q, [f])[f.name] for o, q in blocks]
                        return dict(**label, model=f.name, score=round(sum(values), 7)), values

                    for row, values in pool.map(fit, order(groups[view != "joint"])):
                        tables["scores"].append(row)
                        if pieces:
                            tables["parts"].append(
                                dict(
                                    case=case,
                                    markers=mode,
                                    model=row["model"],
                                    **{f"chr{i}": v for i, v in enumerate(values, 1)},
                                )
                            )
            show(case, ref, len(tables["scores"]), "distinct scores")
        for name, rows in tables.items():
            write(out, name, sorted(rows, key=lambda r: tuple(r.values())))
    show("complete")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "builder", "out"):
        cli.add_argument("--" + name, type=Path, required=True)
    cli.add_argument("--workers", type=int, required=True)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
