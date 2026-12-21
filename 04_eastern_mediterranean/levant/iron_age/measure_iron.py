"""Reapply the regional identity checks and chromosome-masked measurements."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from iron import (
    NAMES,
    BASE,
    ROOT,
    PREV,
    SNP,
    IND,
    GENO,
    TARREGA,
    read,
    write,
    require,
    check,
    digest,
    pins,
    panel,
    check_people,
)
from score import Archive, PILOT_FILE, PILOT_HASH, identity, log, pack, screen, stream_aadr


def measure(archive, people, out, workers, reverse):
    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Pilot")
    require(
        digest(BASE / "dependencies.tsv")
        == "72cebf2e2eb1ec2e2e8048b95cd75e1b854772f8fd2418c29e0781b769013677",
        "Regional dependencies",
    )
    for r in read(BASE / "dependencies.tsv"):
        if r["source"] == "study":
            require(digest(ROOT / r["path"]) == r["sha256"], r["path"])
    for row in pins():
        check(archive / row["input_id"], row)
    full = {r["master_id"]: r for r in read(people)}
    check_people(full)
    rows = {k: r for k, r in full.items() if k not in TARREGA}
    with (archive / IND).open() as f:
        ids = [s.split()[0] for s in f]
    order = [
        dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in rows.values()
    ]
    require(
        len(rows) == 831 and all(ids[r["source_row"]] == r["genetic_id"] for r in order),
        "Sample index",
    )
    snp = archive / SNP
    with snp.open() as f:
        total = sum(1 for _ in f)
    out.mkdir(exist_ok=False, parents=True)
    raw = stream_aadr(archive / GENO, len(ids), total, order)
    log("Verified public archive, extracted", len(raw))
    names = list(NAMES)
    if reverse:
        names.reverse()
    with TemporaryDirectory(dir=out.parent) as d:
        tmp = Path(d)
        matrix = Archive.__new__(Archive)
        matrix.decode(
            pack(tmp, rows, raw, snp),
            snp,
            rows,
            {"all": list(rows)},
            {r["genetic_id"]: k for k, r in rows.items()},
            sum(int(r["representative"]) for r in rows.values()),
        )
        previous = PREV / "identity_review.tsv"
        require(
            digest(previous) == "f58b3fc814ccad6b8b1171e9cf8f3e2578ceb020519d5b5d0aff32e6698ea359",
            "Reviewed families",
        )
        reviewed = {
            "pacific": {(r["a"], r["b"]) for r in read(previous)},
            "middle_east": {("IRN23", "IRN25")},
        }
        holds = {}
        for name in names:
            sample, targets = panel(rows, name)
            folder = tmp / name
            folder.mkdir()
            try:
                held = identity(matrix, sample, folder, expected_alerts=reviewed.get(name, set()))
            finally:
                if (folder / "identity.tsv").exists():
                    audit = read(folder / "identity.tsv")
                    alerts = [r for r in audit if r["status"] == "hold"]
                    log(
                        name,
                        "identity checks",
                        len(audit),
                        "holds",
                        [(r["a"], r["b"], r["maximum"]) for r in alerts],
                    )
            require(held.isdisjoint(targets), "Review requested target before genetic scoring")
            holds[name] = held
            keep = set(targets) | held
            write(out, name + "_identity", [r for r in audit if (r["a"], r["b"]) in keep])
            write(out, name + "_centers", read(folder / "centers.tsv"))
            write(
                out,
                name + "_audit",
                [
                    dict(
                        people=len(sample),
                        pairs=len(audit),
                        held=len(held),
                        targets=len(targets),
                        sha256=digest(folder / "identity.tsv"),
                        roster_sha256=digest(people),
                    )
                ],
            )
        del matrix
        for name in names:
            sample, targets = panel(rows, name)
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
            require(
                all(r["original"] != "check_identity" for r in read(out / (name + ".tsv"))),
                "Review identity",
            )
    log("Complete")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("archive", "people", "out"):
        p.add_argument("--" + n, type=Path, required=True)
    p.add_argument("--workers", type=int, choices=range(1, 13), required=True)
    p.add_argument("--reverse", action="store_true")
    measure(**vars(p.parse_args()))
