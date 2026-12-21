"""Fit date-blind pedigrees to two observed copies using the toolkit's trio recursion."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from families import (
    BASE,
    COMPLEX,
    OLD,
    contrasts,
    exclusions,
    roster,
    templates,
    stress,
    file_pins,
    digest,
    read,
    write,
    require,
)
from armenia import IND, check, pins, select
from cohort_east import GENO, SNP, components
from score import Archive, identity, pack, stream_aadr


def extract(archive, tmp):
    for r in pins():
        check(archive / r["input_id"], r)
    people = roster()
    draw, _, omitted = select(archive)
    components(draw, read(BASE / "relationships.tsv"))
    require(
        {k: {f: str(v) for f, v in r.items()} for k, r in draw.items()} == people
        and omitted == read(BASE / "excluded.tsv"),
        "Roster or specimen mismatch",
    )
    with (archive / IND).open() as f:
        n = sum(1 for _ in f)
    with (archive / SNP).open() as f:
        m = sum(1 for _ in f)
    rows = [
        dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in people.values()
    ]
    raw = stream_aadr(archive / GENO, n, m, rows)
    p = Archive.__new__(Archive)
    p.decode(
        pack(tmp, people, raw, archive / SNP),
        archive / SNP,
        people,
        {"panel": list(people)},
        {p["genetic_id"]: k for k, p in people.items()},
        107,
    )
    require(not identity(p, people, tmp, expected_alerts=set()), "Identity hold")
    for filename in ("centers.tsv", "identity.tsv"):
        require(digest(tmp / filename) == digest(BASE / "measurements" / filename), filename)
    return p


def marker_data(p, q, kind):
    left, right = (p.data[k] for k in q)
    both = np.flatnonzero((left < 2) & (right < 2))
    obs = {f: getattr(p, f)[both].copy() for f in ("chrom", "bp", "cm", "tv", "ones", "zeros")}
    omitted = exclusions(q, p.people, kind) & p.refs.keys()
    for family in omitted:
        x = p.data[p.refs[family]][both]
        obs["ones"] -= x == 1
        obs["zeros"] -= x == 0
    obs["calls"] = np.column_stack([left[both], np.full(len(both), 2, np.uint8), right[both]])
    return obs, len(p.refs) - len(omitted)


def measure(p, fn, models, row):
    from genetic_kinship import markers, model

    q, role, kind = row
    data, nref = marker_data(p, q, kind)
    maps = markers.select(data)
    if kind == "sparse":
        keep = markers.eligible(data["ones"], data["zeros"], data["calls"])
        for mode in maps:
            selected = []
            last = None
            for j in np.flatnonzero(keep if mode == "all" else keep & data["tv"]):
                if (
                    last is None
                    or data["chrom"][j] != data["chrom"][last]
                    or data["cm"][j] - data["cm"][last] >= 0.10
                ):
                    selected.append(j)
                    last = j
            maps[mode] = np.array(selected)
    info = dict(a=q[0], b=q[1], role=role, reference=kind)
    audit = dict(**info, refs=nref, **markers.audit(data, maps))
    audit["spacing_cm"] = 0.10 if kind == "sparse" else 0.05
    totals, terms = [], []
    for mode, idx in maps.items():
        chrom, cm = data["chrom"][idx], data["cm"][idx]
        require(
            len(np.unique(chrom)) == 22 and (mode == "all" or data["tv"][idx].all()), "Map coverage"
        )
        matrix = model.probabilities(data["ones"][idx], data["zeros"][idx])
        odds = model.emissions(matrix, data["calls"][idx])
        fitted = model.fit(fn, odds, model.transitions(chrom, cm), models)
        require(abs(fitted["background"]) < 0.00001, "Null reference")
        if q == COMPLEX and kind == "primary":
            from genetic_network.pedigrees.families import Family

            extra = [Family(name, edges) for name, edges in stress()]
            fitted.update(model.fit(fn, odds, model.transitions(chrom, cm), extra))
            require(abs(fitted["loop_unrelated"]) < 0.00001, "Loop null")
        totals.extend(
            dict(**info, markers=mode, sites=len(idx), model=k, score=v) for k, v in fitted.items()
        )
        if kind != "primary" or (role not in ("target", "control") and q != OLD):
            continue
        pieces = []
        for c in range(1, 23):
            group = chrom == c
            s = model.fit(fn, odds[group], model.transitions(chrom[group], cm[group]), models)
            terms.append(dict(a=q[0], b=q[1], markers=mode, chrom=c, sites=int(group.sum()), **s))
            pieces.append(s)
        require(
            all(abs(fitted[f.name] - sum(s[f.name] for s in pieces)) < 0.000002 for f in models),
            "Chromosome sums",
        )
    return audit, totals, terms


def run(archive, builder, out, workers, reverse):
    start = monotonic()
    require(__debug__, "Enable assertions")
    deps = list(file_pins(builder))
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network.pedigrees.families import Family
    from genetic_kinship import model

    require(Path(model.__file__).resolve().is_relative_to(builder.resolve()), "Toolkit import")
    models = [Family(k, e) for k, _, e in templates()]
    require(
        all(f.degrees() == (0, 0, d) for f, (_, d, _) in zip(models, templates(), strict=True)),
        "Family degree",
    )
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=out.parent) as d:
        tmp = Path(d)
        p = extract(archive, tmp)
        fn = model.engine(tmp)
        for f in models:
            model.states(f)
        print(
            round(monotonic() - start, 1),
            "seconds. Archive, panel, 7875 identities verified",
            flush=True,
        )
        jobs = list(contrasts())
        groups = {}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for job, result in zip(
                jobs[::-1] if reverse else jobs,
                pool.map(lambda arg: measure(p, fn, models, arg), jobs[::-1] if reverse else jobs),
                strict=True,
            ):
                groups[job] = result
                if len(groups) % 20 == 0:
                    print(round(monotonic() - start, 1), len(groups), "finished", flush=True)
        write(out, "maps", [groups[j][0] for j in jobs])
        write(out, "likelihoods", (r for j in jobs for r in groups[j][1]))
        write(out, "chromosomes", (r for j in jobs for r in groups[j][2]))
        write(out, "kinship_code", deps)
    print(
        round(monotonic() - start, 1), "seconds", len(jobs), "comparisons and settings", flush=True
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for s in ("archive", "builder", "out"):
        cli.add_argument("--" + s, type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1, 9), default=5)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
