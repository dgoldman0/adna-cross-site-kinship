"""Verify the frozen export and its measured window references without genotype data."""

import json
import sys
from collections import Counter
from pathlib import Path

from export import AFRICA, JOINT, OUT, SOURCE, build, pair, read, sha


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    paths = {r["file"]: r["sha256"] for r in read(OUT.parent / "checksums.tsv")}
    files = {p.name: p.read_bytes() for p in OUT.iterdir()}
    assert {k: sha(data) for k, data in files.items()} == paths
    for row in read(OUT / "inputs.tsv"):
        if row["input_id"].startswith(("outputs/", "north_africa/", "screen/")):
            assert sha((SOURCE.parent / row["input_id"]).read_bytes()) == row["sha256"]
    if len(sys.argv) == 2:
        assert build((Path(sys.argv[1]) / "membership.tsv").read_bytes()) == files

    def items(file):
        return list(map(json.loads, files[file + ".jsonl"].splitlines()))

    profiles = {r["id"]: r for r in items("panel") if r["kind"] == "person"}
    excluded = {r["capture"] for r in read(SOURCE / "identity_review.tsv")}
    assert (
        len(profiles) == 9371 and len(excluded) == 55 and not profiles.keys() & excluded
    )
    assert len({r["master_id"] for r in profiles.values()}) == 9371
    family = items("pedigrees")
    assert all(
        r["release"] == sha(files["panel.jsonl"]) and r["parent"] == "unknown"
        for r in family
    )
    assert Counter(r["evidence"] for r in family) == {
        "hold": 8,
        "lead": 1394,
        "screen_segment": 22,
    }
    blocked = {x for r in family if r["evidence"] == "hold" for x in pair(r)}
    measured = read(OUT / "measurements.tsv")
    assert Counter(r["action"] for r in measured) == {
        "panel": 237,
        "bridge": 361,
        "map_review": 29,
    }
    raw = {
        "tracts.tsv": read(JOINT / "tracts.tsv"),
        "local_tracts.tsv": read(AFRICA / "tracts.tsv"),
    }
    links = {
        r["ref"]: r
        for r in items("panel") + items("evidence_layer")
        if r["kind"] == "link"
    }
    assert len(links) == 598 and len({pair(r) for r in links.values()}) == 49
    for r in measured:
        source, n = r["ref"].split("/")
        t = raw[source][int(n) - 2]
        assert (
            t["interval_pass"] == "1"
            and pair(t) == pair(r)
            and not blocked.intersection(pair(r))
        )
        span = [int(t[k]) for k in ("chrom", "start_bp", "end_bp")] + [
            t["start_cm"],
            t["end_cm"],
        ]
        if r["action"] == "map_review":
            assert "akbari4:I23941.AG" in pair(r) and r["ref"] not in links
        else:
            link = links.pop(r["ref"])
            assert (
                pair(link) == pair(r)
                and link["span"] == span
                and float(span[4]) - float(span[3]) >= 12
            )
    assert not links
    print(
        "Verified 9,371 people, eight holds, 598 intervals on 49 pairs and two separate map reviews."
    )


if __name__ == "__main__":
    main()
