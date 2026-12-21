"""Sensitivity check for extra branches of the Tomb 19 aunt and nephew family."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

from cases import PRIOR, TRIOS, attach, describe, edges, read, require, templates, write
from families import file_pins

CASE = "tomb19"


def branches():
    pair = (("U", "A"), ("V", "A"), ("U", "D"), ("V", "D"), ("D", "C"))
    for name, degree, link in templates():
        if degree in (1, 2):
            yield name, degree + 1, pair + attach(link, "U", "B", "k")


def run(archive, builder, base, out, workers, reverse):
    start = monotonic()
    require(1 <= workers <= 16 and __debug__, "Workers or assertions")
    require(list(file_pins(builder)) == read(PRIOR / "kinship_code.tsv"), "Code")
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.pedigrees.families import Family
    from genetic_kinship import model
    from fit_trios import prepare, extract, observations

    require(Path(model.__file__).resolve().is_relative_to(builder.resolve()), "Toolkit import")
    out.mkdir(parents=True, exist_ok=False)
    trees = {describe(edges(t))[0]: t["model"] for t in read(base / "trees.tsv")}
    catalogue, all_models = [], []
    for name, ab, es in branches():
        f = Family(name, es)
        index, _ = model.states(f)
        details = describe(es)
        match = trees[details[0]] if details else ".."
        require(f.degrees() == (ab, ab + 1, 2), "Expected degrees")
        catalogue.append(
            dict(
                model=name,
                ab=ab,
                bc=ab + 1,
                ac=2,
                bits=len(index).bit_length() - 1,
                original=match,
                edges=",".join(a + ">" + b for a, b in es),
            )
        )
        all_models.append(f)
    require(sum(t["original"] == ".." for t in catalogue) == 3, "Branch count")
    write(out, "aunt_trees", catalogue)

    def order(items):
        return list(reversed(items)) if reverse else items

    rows = []
    sets = [r for r in read(base / "counts.tsv") if r["case"] == CASE]
    with TemporaryDirectory(dir=out.parent) as d, ThreadPoolExecutor(max_workers=workers) as pool:
        tmp = Path(d)
        fn = model.engine(tmp)
        p = extract(archive, tmp)
        for ref in order(["primary", "omit_sites"]):
            trio = TRIOS[CASE]
            data, maps, audit = prepare(p, trio, ref)
            m = dict(case=CASE, reference=ref, a=trio[0], b=trio[1], c=trio[2], **audit)
            require({k: str(v) for k, v in m.items()} in read(base / "maps.tsv"), "Map mismatch")
            for r in order([x for x in sets if x["reference"] == ref]):
                head = {k: r[k] for k in ("case", "reference", "markers", "view")}
                chrom, cm, odds, stats = observations(data, maps[r["markers"]], r["view"])
                require(
                    {**head, **{k: str(v) for k, v in stats.items()}} == r, "Site count or order"
                )
                q = model.transitions(chrom, cm)

                def score(f):
                    return dict(**head, model=f.name, score=model.fit(fn, odds, q, [f])[f.name])

                rows.extend(pool.map(score, order(all_models)))
    write(out, "aunt_scores", sorted(rows, key=lambda r: tuple(r.values())))
    print(len(rows), "scores in", round(monotonic() - start, 1), "seconds")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "builder", "base", "out"):
        cli.add_argument("--" + name, type=Path, required=True)
    cli.add_argument("--workers", type=int, required=True)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
