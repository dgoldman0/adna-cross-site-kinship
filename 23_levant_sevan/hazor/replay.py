"""Recount public reads with frozen catalogue coordinates or fully rederive annotations."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from panel import OUT, HERE, REF, check_inputs, digest, read, require
import direction
import explore
import fragments
import measure


def replay(args):
    expected = {r["table"]: r["sha256"] for r in read(OUT / "replay.tsv")}
    if args.frozen:
        # YBrowse changes daily. Preserve the exact measurement test even
        # when the original annotation database is no longer available.
        for r in read(OUT / "inputs.tsv"):
            if r["input_id"] == "chrY.fa.gz":
                require(digest(args.refs / r["input_id"]) == r["sha256"], "Reference")
        for name in ("annotations.tsv", "substitutions.tsv"):
            require(digest(OUT / name) == expected.pop(name), name)
    else:
        check_inputs(args.refs, args.yleaf)
    with TemporaryDirectory() as temp:
        args.out = Path(temp)
        measure.profile(args)
        fragments.inspect(args)
        explore.scan(args, frozen=args.frozen)
        direction.run(args, frozen=args.frozen)
        require({p.name: digest(p) for p in args.out.iterdir()} == expected, "Read replay")
    print(
        "Reproduced",
        len(expected),
        "measurement tables",
        "with frozen annotations." if args.frozen else "including catalogue annotations.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("data", "controls"):
        cli.add_argument("--" + key, type=Path, required=True)
    cli.add_argument("--reverse", action="store_true")
    cli.add_argument("--refs", type=Path, default=HERE / "work/refs")
    cli.add_argument("--yleaf", type=Path, default=REF)
    cli.add_argument("--frozen", action="store_true")
    replay(cli.parse_args())
