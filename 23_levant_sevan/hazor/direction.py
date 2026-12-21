"""Examine the separate Lake Sevan contrasts and catalogue alternative substitutions."""

from panel import (
    OUT,
    PEOPLE,
    context,
    conversion,
    duplications,
    lift,
    read,
    require,
    sequence,
    write,
    ybrowse,
)
from measure import cli, classify, recount, replicated

# GRCh38 coordinates in the YBrowse snapshot. Only FTD268 was absent from
# the first contrast set. Keep this supplement outside the original panel.
LAKE_SITES = {19107752: "FTD267", 16814753: "FTD268", 11042895: "FTD269", 18983563: "FTD270"}


def catalogue(refs):
    seq = sequence(refs)
    dups = duplications(refs)
    down, up = conversion(refs)
    keys = {int(r["pos38"]): r["marker"] for r in read(OUT / "named.tsv")} | LAKE_SITES
    result = []
    for y, names, a, b in ybrowse(refs, keys):
        pos = lift(down, y)
        require(pos and lift(up, pos) == y, keys[y])
        result.append(
            dict(
                pos38=y,
                pos=pos,
                target=keys[y],
                aliases=names,
                test=int(keys[y] in names.split(",")),
                ancestral=a,
                derived=b,
                tv=int((a in "AG") != (b in "AG")),
                **context(seq, dups, pos),
            )
        )
    require(sum(r["test"] for r in result) == len(keys) == 15, "Substitutions")
    return result


def run(args, *, frozen=False):
    if frozen:
        records = read(OUT / "substitutions.tsv")
        for r in records:
            for k in ("pos", "pos38", "test"):
                r[k] = int(r[k])
    else:
        records = catalogue(args.refs)
        write(args.out, "substitutions", records)
    positions = {r["pos"]: r for r in records if r["pos38"] in LAKE_SITES and r["test"]}
    rows = []
    for k in PEOPLE[::-1] if args.reverse else PEOPLE:
        for r in recount(args, k, positions):
            site = positions[r["pos"]]
            rows.append(
                dict(
                    **r,
                    marker=site["target"],
                    state=classify(r, site),
                    replicated=int(replicated(r)),
                )
            )
    write(args.out, "comparison_markers", sorted(rows, key=lambda r: (r["marker"], r["person"])))


if __name__ == "__main__":
    run(cli(__doc__))
