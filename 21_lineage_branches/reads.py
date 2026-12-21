"""Recount the registered Y sites in a verified alignment or indexed Y slice."""

import argparse
import hashlib
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from study import OUT, require, sha, table, write


def check_file(path, record):
    require(path.stat().st_size == int(record["bytes"]), path.name)
    with path.open("rb") as file:
        require(hashlib.file_digest(file, "md5").hexdigest() == record["md5"], path.name)


def state(values, site):
    bases = {b for b in "ACGT" if int(values[b])}
    if len(bases) > 1 or int(values["disagree"]):
        return "mixed"
    if not bases:
        return "missing"
    if site["derived"] in bases:
        return "derived"
    return "ancestral" if site["ancestral"] in bases else "other"


def observe(bam, info, indexed=False):
    sites = table(OUT / "y_sites.tsv")
    positions = [int(r["pos"]) - 1 for r in sites]
    require(positions == sorted(set(positions)), "Marker order")
    fragments = {x: defaultdict(set) for x in positions}
    require(bam.get_reference_length("Y") == 59373566, "GRCh37 length")
    groups = bam.header.to_dict()["RG"]
    if info["person"] == "I7003":
        require(
            [(r["SM"], r["ID"]) for r in groups] == [("SM", "SRC-0-yat1__S7003.E1.L1__half")],
            "Yehud library",
        )
    else:
        require(
            {(r["SM"], r["LB"]) for r in groups}
            == {(info["person"], "S" + info["person"][1:] + ".Y1.E1.L1")},
            "Soqotra sample or library",
        )
    total = kept = 0
    detail = []
    for r in bam.fetch("Y") if indexed else bam.fetch(until_eof=True):
        if r.reference_name != "Y":
            continue
        total += 1
        if r.flag & (4 | 256 | 512 | 1024 | 2048) or not 30 <= r.mapping_quality < 255:
            continue
        kept += 1
        i = bisect_left(positions, r.reference_start)
        if i == len(positions) or positions[i] >= r.reference_end:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        if seq is None or quals is None:
            continue
        for q, x in r.get_aligned_pairs(matches_only=True):
            if x in fragments and 3 <= q < len(seq) - 3 and quals[q] >= 30 and seq[q] in "ACGT":
                fragments[x][r.query_name].add(seq[q])
                detail.append(
                    dict(
                        person=info["person"],
                        pos=x + 1,
                        base=seq[q],
                        start=r.reference_start + 1,
                        end=r.reference_end,
                        strand="-" if r.is_reverse else "+",
                        from_end=min(q, len(seq) - 1 - q),
                        mapq=r.mapping_quality,
                        baseq=quals[q],
                    )
                )
    profile = dict(person=info["person"], run=info["run"], y_records=total, kept=kept)
    rows = []
    for x, site in zip(positions, sites):
        counts = Counter(
            next(iter(v)) if len(v) == 1 else "disagree" for v in fragments[x].values()
        )
        rows.append(
            dict(
                person=info["person"],
                run=info["run"],
                **site,
                **{b: counts[b] for b in ["A", "C", "G", "T", "disagree"]},
                state=state(counts, site),
            )
        )
    return profile, rows, sorted(detail, key=lambda r: (r["pos"], r["start"], r["end"]))


def summary(rows):
    for who, group in groupby(rows, key=lambda r: r["person"]):
        data = list(group)
        nodes = sorted({(int(r["depth"]), r["branch"]) for r in data})
        for test in ("all", "transversions"):
            for _, node in [(-1, "whole_path")] + nodes:
                states = Counter(
                    r["state"]
                    for r in data
                    if (node == "whole_path" or r["branch"] == node)
                    and (test == "all" or int(r["tv"]))
                )
                yield dict(
                    person=who,
                    markers=test,
                    branch=node,
                    sites=sum(states.values()),
                    **{k: states[k] for k in ("derived", "ancestral", "mixed", "other", "missing")},
                )


def complete(info, work):
    import pysam

    path = work / (info["run"] + ".bam")
    check_file(path, info)
    with pysam.AlignmentFile(str(path), "rb") as bam:
        profile, calls, detail = observe(bam, info)
    return dict(**profile, sha256=sha(path)), calls, detail


def audit(work, out, fetch=False, whole=None):
    from ranges import indexed

    indexes = {r["run"]: r for r in table(OUT / "indexes.tsv")}
    profiles, inputs, results, bases = [], [], [], []
    for info in table(OUT / "alignments.tsv"):
        run = info["run"]
        if run in indexes:
            profile, calls, detail, files = indexed(info, indexes[run], work, fetch)
            inputs += files
            profiles.append(dict(**profile, mode="indexed"))
            if run == "ERR12657891" and whole:
                extra, check, audit_bases = complete(info, whole)
                require(
                    calls == check
                    and detail == audit_bases
                    and profile == {k: extra[k] for k in profile},
                    "Full read replay",
                )
                inputs.append(
                    dict(
                        input_id=run + ".bam",
                        public_source_accession=info["url"],
                        size_bytes=int(info["bytes"]),
                        sha256=extra["sha256"],
                    )
                )
        else:
            profile, calls, detail = complete(info, whole or work)
            inputs.append(
                dict(
                    input_id=run + ".bam",
                    public_source_accession=info["url"],
                    size_bytes=int(info["bytes"]),
                    sha256=profile.pop("sha256"),
                )
            )
            profiles.append(dict(**profile, mode="complete"))
        results += calls
        bases += detail
    write(out / "read_inputs.tsv", inputs)
    write(out / "alignments_checked.tsv", profiles)
    write(out / "y_calls.tsv", results)
    write(out / "bases.tsv", bases)
    write(out / "marker_summary.tsv", summary(results))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--whole", type=Path, help="Directory of complete Yehud and I20695 alignments")
    p.add_argument("--fetch-ranges", action="store_true")
    args = p.parse_args()
    audit(args.work, args.out, args.fetch_ranges, args.whole)
