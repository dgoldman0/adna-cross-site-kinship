"""Check a single historical marker set across all partner grids."""

import neighbors
import opportunity
from records_io import RESULT, read


def main():
    neighbors.main(exclude_all=True)
    original = read(RESULT / "fine_exchange.tsv")
    current = read(RESULT / "union_exchange.tsv")
    assert len(original) == len(current)
    for a, b in zip(original, current):
        assert all(a[k] == b[k] for k in ("grid", "region_pair", "draw", "tested"))
        if "G" in a["grid"]:
            assert a == b
    opportunity.main(exclude_all=True)
    ids = {row["intermediate"]: row for row in read(RESULT / "intermediates.tsv")}
    for r in read(RESULT / "union_intermediates.tsv"):
        assert all(
            r[k] == ids[r["intermediate"]][k]
            for k in (
                "direct",
                "regional",
                "substitutes",
                "opportunities",
                "disjoint_opportunities",
            )
        )

    def keys(name):
        return {(r["intermediate"], r["target"], r["window"]) for r in read(RESULT / name)}

    initial = keys("repeat_controls.tsv")
    uniform = keys("union_repeat_controls.tsv")
    print(
        "Repeated leads with original, common and both masks",
        len(initial),
        len(uniform),
        len(initial & uniform),
    )


if __name__ == "__main__":
    main()
