"""Extract the committed public people and replay the regional scanner."""

import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from design import DEST, FITS, OUT, digest, fit, prepare, read, require, roster


def run(archive, out, workers, reverse):
    from cohort_east import ANNO, GENO, IND, SNP, check, components, select, write
    from score import (
        PILOT_FILE,
        PILOT_HASH,
        Archive,
        identity,
        log,
        pack,
        screen,
        stream_aadr,
    )

    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Pilot")
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        prepare(tmp)
        for f in tmp.iterdir():
            require(digest(f) == digest(DEST / f.name), f.name)
    for r in read(DEST / "inputs.tsv")[:4]:
        check(archive / r["input_id"], r)
    chosen, _, _ = select(archive / ANNO, archive / IND)
    components(chosen, read(OUT / "relationships.tsv"))
    people = roster()
    require(
        {k: {f: str(v) for f, v in r.items()} for k, r in chosen.items() if r["group"] != "lower"}
        == people,
        "Archive and roster differ",
    )
    with (archive / IND).open() as f:
        ids = [line.split()[0] for line in f]
    indexes = [
        dict(source_row=int(r["source_row"]), genetic_id=r["genetic_id"]) for r in people.values()
    ]
    require(all(ids[r["source_row"]] == r["genetic_id"] for r in indexes), "Source index")
    snp = archive / SNP
    with snp.open() as f:
        counts = Counter(int(line.split()[1]) for line in f)
    out.mkdir(parents=True, exist_ok=False)
    write(out, "marker_map", [dict(chrom=c, positions=n) for c, n in sorted(counts.items())])
    raw = stream_aadr(archive / GENO, len(ids), sum(counts.values()), indexes)
    log("Verified inputs and extracted", len(people), "public assays")
    with TemporaryDirectory(dir=out.parent) as temp:
        tmp = Path(temp)
        source = Archive.__new__(Archive)
        labels = {r["genetic_id"]: k for k, r in people.items()}
        source.decode(
            pack(tmp, people, raw, snp), snp, people, {"study": list(people)}, labels, 241
        )
        expected = {("IRN23", "IRN25")}
        held = identity(source, people, out, expected_alerts=expected)
        require(held == expected, "Review identity holds")
        log("Identity holds", sorted(held))
        del source
        targets = read(DEST / "plan.tsv")
        for name in FITS:
            subset, pairs = fit(people, targets, name)
            require(held.isdisjoint(pairs), "Unexpected target identity")
            screen(
                name,
                subset,
                pairs,
                held,
                raw,
                snp,
                tmp,
                out,
                workers,
                reverse,
                omit18=name != "local",
            )
        require(
            read(out / "regional_fit.tsv") == read(OUT / "neighbors_fit.tsv"),
            "Changed Study 20 fit",
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("archive", "out"):
        cli.add_argument("--" + flag, type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1, 13), default=12)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
