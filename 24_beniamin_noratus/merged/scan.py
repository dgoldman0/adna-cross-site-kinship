"""Measure public cross-panel pairs on the pinned regional scanner."""

import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort_merged import (
    BASE,
    FITS,
    GENO,
    IND,
    SNP,
    ROOT,
    TARREGA,
    check,
    digest,
    panel,
    pins,
    read,
    require,
    write,
)
from score import Archive, PILOT_FILE, PILOT_HASH, identity, log, pack, screen, stream_aadr


def run(archive, prepared, out, workers, reverse):
    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Pilot")
    require(
        digest(BASE / "dependencies.tsv")
        == "72cebf2e2eb1ec2e2e8048b95cd75e1b854772f8fd2418c29e0781b769013677",
        "Source inventory",
    )
    for row in read(BASE / "dependencies.tsv"):
        if row["source"] == "study":
            require(digest(ROOT / row["path"]) == row["sha256"], row["path"])
    require(pins() == read(prepared / "inputs.tsv")[:4], "Input manifest")
    for r in pins():
        check(archive / r["input_id"], r)
    people = {p["master_id"]: p for p in read(prepared / "people.tsv")}
    rows = {k: p for k, p in people.items() if k not in TARREGA}
    with (archive / IND).open() as f:
        ids = [s.split()[0] for s in f]
    order = [
        dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in rows.values()
    ]
    require(
        len(rows) == 826 and all(ids[r["source_row"]] == r["genetic_id"] for r in order),
        "Source order",
    )
    snp = archive / SNP
    with snp.open() as f:
        total = sum(1 for line in f)
    out.mkdir(parents=True, exist_ok=False)
    raw = stream_aadr(archive / GENO, len(ids), total, order)
    log("Verified public inputs and extracted", len(raw), "assays")
    names = list(FITS)
    if reverse:
        names.reverse()
    with TemporaryDirectory(dir=out.parent) as d:
        tmp = Path(d)
        p = Archive.__new__(Archive)
        aliases = {r["genetic_id"]: k for k, r in rows.items()}
        p.decode(
            pack(tmp, rows, raw, snp),
            snp,
            rows,
            {"all": list(rows)},
            aliases,
            sum(int(r["representative"]) for r in rows.values()),
        )
        holds = {}
        prior = Path(__file__).with_name("identity_review.tsv")
        require(
            digest(prior) == "f58b3fc814ccad6b8b1171e9cf8f3e2578ceb020519d5b5d0aff32e6698ea359",
            "Pacific review",
        )
        reviewed = {(r["a"], r["b"]): r["pooled_max"] for r in read(prior)}
        for name in names:
            sample, targets = panel(people, name)
            folder = tmp / name
            folder.mkdir()
            alerts = {("IRN23", "IRN25")} if name == "middle_east" else set()
            if name == "pacific":
                alerts = set(reviewed)
            held = identity(p, sample, folder, expected_alerts=alerts)
            require(held.isdisjoint(targets), "Review held target")
            if name == "pacific":
                require(
                    {
                        (r["a"], r["b"]): r["maximum"]
                        for r in read(folder / "identity.tsv")
                        if r["status"] == "hold"
                    }
                    == reviewed,
                    "Changed Pacific alerts",
                )
            holds[name] = held
            keep = set(targets) | held
            audit = read(folder / "identity.tsv")
            write(out, name + "_identity", [r for r in audit if (r["a"], r["b"]) in keep])
            write(out, name + "_centers", read(folder / "centers.tsv"))
            write(
                out,
                name + "_audit",
                [
                    dict(
                        people=len(sample),
                        pairs=len(audit),
                        targets=len(targets),
                        held=len(held),
                        sha256=digest(folder / "identity.tsv"),
                    )
                ],
            )
            log(name, "identity pairs", len(audit), "holds", len(held))
        del p
        for name in names:
            sample, targets = panel(people, name)
            screen(
                name,
                sample,
                targets,
                holds[name],
                raw,
                snp,
                tmp,
                out,
                workers,
                reverse,
                omit18=True,
            )
            results = read(out / (name + ".tsv"))
            require(
                all(r["original"] != "check_identity" for r in results),
                "Inspect identity before proceeding",
            )
            log(name, "dispositions", dict(Counter(r["status"] for r in results)))
    log("Finished")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for field in ("archive", "prepared", "out"):
        cli.add_argument("--" + field, type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1, 13), required=True)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
