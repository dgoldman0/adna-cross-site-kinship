"""Measure public autosomal pairs and reapply the original Sevan segment model."""

import argparse
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
from tempfile import TemporaryDirectory

from armenia import (
    IND,
    OUT,
    ROOT,
    SEVAN,
    FITS,
    check,
    digest,
    fit,
    pair,
    pins,
    read,
    require,
    select,
)


def run(archive, out, workers, reverse):
    from cohort_east import GENO, SNP, components
    from score import Archive, PILOT_FILE, PILOT_HASH, identity, screen, pack, stream_aadr, log
    from report import decision

    spec = spec_from_file_location("sevan_measure", SEVAN.parent / "measure.py")
    sevan = module_from_spec(spec)
    spec.loader.exec_module(sevan)
    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Pilot")
    for r in read(OUT / "dependencies.tsv"):
        if r["source"] == "study":
            require(digest(ROOT / r["path"]) == r["sha256"], r["path"])
    for rec in pins():
        check(archive / rec["input_id"], rec)
    people = {r["master_id"]: r for r in read(OUT / "people.tsv")}
    records = read(OUT / "relationships.tsv")
    roster, _, omitted = select(archive)
    components(roster, records)
    require(
        people == {k: {f: str(v) for f, v in p.items()} for k, p in roster.items()}
        and omitted == read(OUT / "excluded.tsv")
        and list(people) == list(roster),
        "Archive selection",
    )
    plans = read(OUT / "plan.tsv")
    with (archive / IND).open() as f:
        n = sum(1 for _ in f)
    snp = archive / SNP
    with snp.open() as f:
        m = sum(1 for _ in f)
    order = [
        dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in people.values()
    ]
    out.mkdir(exist_ok=False, parents=True)
    raw = stream_aadr(archive / GENO, n, m, order)
    log("Verified archive and extracted", len(people), "assays")
    with TemporaryDirectory(dir=out.parent) as directory:
        tmp = Path(directory)
        source = Archive.__new__(Archive)
        labels = {p["genetic_id"]: k for k, p in people.items()}
        source.decode(
            pack(tmp, people, raw, snp),
            snp,
            people,
            {"study": list(people)},
            labels,
            sum(int(p["representative"]) for p in people.values()),
        )
        held = identity(source, people, out, expected_alerts=set())
        log("Identity holds", len(held))
        main, _ = fit(people, plans, "main")
        require(not any(a in main and b in main for a, b in held), "Review primary holds")
        # Use the same original screen on all three predeclared populations.
        for name in FITS:
            selected, targets = fit(people, plans, name)
            screen(name, selected, targets, held, raw, snp, tmp, out, workers, reverse)
            require(
                not any(r["original"] == "check_identity" for r in read(out / (name + ".tsv"))),
                "Review identity flag",
            )
        # Study 14 automatically adds its previously measured Tomb 4 endpoints.
        selected = {
            pair(r)
            for r in plans
            if r["group"] != "lower" and (r["focus"] == "1" or r["recorded"] != "..")
        }
        selected.update(pair(r) for r in read(out / "main.tsv") if decision(r)["lead"])
        selected.discard((sevan.TRIO[0], sevan.TRIO[2]))
        require(set(source.refs.values()) <= set(main), "Reference coverage")
        sevan.intervals(source, [dict(a=a, b=b) for a, b in sorted(selected)], tmp, out)
        require(digest(out / "map.tsv") == digest(SEVAN / "map.tsv"), "Map offsets changed")
        log("Measured", len(selected) + 1, "pairs on the Sevan map")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "out"):
        cli.add_argument("--" + key, required=True, type=Path)
    cli.add_argument("--workers", type=int, choices=range(1, 13), default=10)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
