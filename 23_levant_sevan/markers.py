"""Count unique fragments across the six reported E-M84 paths."""

import argparse
import csv
import json
import struct
import sys
import zlib
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from design import DEST, E_GROUP, NERKIN, ROOT, digest, read, require, roster, write
from specimens import bases, files, usable, validate, verified

BRANCHES = ROOT / "21_lineage_branches"
sys.path.insert(0, str(BRANCHES))
from ranges import BGZF_EOF, y_interval  # noqa: E402
from reads import state, summary  # noqa: E402

TAIL = {"I10769": 24000000, "I10770": 24000000, "I3966": 15000000, "RISE423": 6000000}


def markers(people, refs):
    for r in read(BRANCHES / "outputs/inputs.tsv"):
        if r["input_id"] in ("y.json", "markers.txt"):
            require(digest(refs / r["input_id"]) == r["sha256"], "Reference digest")
    children = json.loads((refs / "y.json").read_text())
    parent = {k: node for node, kids in children.items() for k in kids}
    paths = defaultdict(list)
    for who in sorted(E_GROUP | NERKIN):
        node = people[who]["y"]
        while True:
            require(node not in paths[who], "Cycle")
            paths[who].append(node)
            if node == "E-M84":
                break
            node = parent[node]
    nodes = set().union(*paths.values())
    by_pos = defaultdict(lambda: defaultdict(set))
    with (refs / "markers.txt").open() as f:
        for chrom, marker, branch, pos, change, a, b in csv.reader(f, delimiter="\t"):
            if chrom.lower() == "chry" and pos.isdigit() and 2649521 <= int(pos) <= 59034049:
                by_pos[int(pos)][branch, a, b].add(marker)
    sites = []
    for pos, group in sorted(by_pos.items()):
        if len(group) != 1:
            continue
        (node, a, b), names = next(iter(group.items()))
        if node not in nodes or {a, b} - set("ACGT") or a == b:
            continue
        path = next(p for p in paths.values() if node in p)
        sites.append(
            dict(
                branch=node,
                depth=path[::-1].index(node),
                pos=pos,
                marker=",".join(sorted(names)),
                ancestral=a,
                derived=b,
                tv=int((a in "AG") != (b in "AG")),
            )
        )
    return sites, [dict(person=k, reported=p[0], path=",".join(p[::-1])) for k, p in paths.items()]


def suffix_start(raw):
    # The first full compressed block may begin part way through a BAM record.
    first = raw.index(b"\x1f\x8b\x08\x04")
    require(raw[first + 12 : first + 14] == b"BC", "Unknown BGZF block")
    block = zlib.decompress(raw[first : first + 65536], 31)
    for offset in range(len(block) - 36):
        j = offset
        for _ in range(4):
            if j + 36 > len(block):
                break
            size, rid, pos, bin_mq_nl, flag_nc, length = struct.unpack_from("<iiiIIi", block, j)
            name = bin_mq_nl & 255
            cigar = flag_nc & 65535
            if not (
                32 < size <= 65535
                and 0 <= rid <= 24
                and pos >= 0
                and name > 1
                and cigar
                and length > 0
                and j + 4 + size <= len(block)
                and size >= 32 + name + 4 * cigar + length + (length + 1) // 2
                and block[j + 35 + name] == 0
            ):
                break
            j += size + 4
        else:
            return first, offset
    raise ValueError("No confirmed record boundary")


def chunks(data, record, log, a, b):
    result = []
    for start in range(a, b + 1, 3000000):
        end = min(b, start + 2999999)
        result.append(verified(data, record, log, f".{start}-{end}", start, end).read_bytes())
    return b"".join(result)


def coverage(bam, groups, indexed):
    prior = (-1, -1)
    before = False
    seen = set()
    for r in bam.fetch("Y") if indexed else bam.fetch(until_eof=True):
        if r.reference_id < 0:
            prior = (10**9, 0)
            continue
        order = r.reference_id, r.reference_start
        require(order >= prior, "Reference order")
        prior = order
        if r.reference_id < 23 and not r.is_unmapped:
            before = True
        if r.reference_name == "Y":
            require(indexed or before, "Unbounded Y start")
            if r.has_tag("RG"):
                seen.add(r.get_tag("RG"))
            else:
                raise ValueError("Unspecified Y read group")
            yield r
    require(seen and seen <= groups, "Unrecognized read group")


def count(bam, groups, info, sites, indexed):
    pos = [s["pos"] - 1 for s in sites]
    hits = {x: defaultdict(set) for x in pos}
    interior = defaultdict(dict)
    bounds = defaultdict(set)
    total = kept = 0
    for r in coverage(bam, groups, indexed):
        total += 1
        if not usable(r):
            continue
        kept += 1
        i = bisect_left(pos, r.reference_start)
        if i == len(pos) or pos[i] >= r.reference_end:
            continue
        for x, base, distance in bases(r, hits):
            hits[x][r.query_name].add(base)
            bounds[x].add((r.reference_start, r.reference_end))
            # Supplemental sensitivity check after inspecting the primary counts.
            interior[x][r.query_name] = max(distance, interior[x].get(r.query_name, 0))
    rows = []
    for x, s in zip(pos, sites, strict=True):
        counts = Counter(next(iter(v)) if len(v) == 1 else "disagree" for v in hits[x].values())
        rows.append(
            dict(
                person=info["person"],
                run=info["run"],
                **s,
                **{key: counts[key] for key in ["A", "C", "G", "T", "disagree"]},
                state=state(counts, s),
                distinct_bounds=len(bounds[x]),
                at_least_ten_from_ends=sum(d >= 10 for d in interior[x].values()),
            )
        )
    return total, kept, rows


def extract(people, record, data, log, sites):
    import pysam

    run, person = record["run"], record["person"]
    size = int(record["bytes"])
    index = files().get((run, True))
    if index:
        bai = verified(data, index, log, ".bam.bai").read_bytes()
        head = verified(data, record, log, ".header", 0, 131071).read_bytes()
        start, end, expected = y_interval(head, bai)
        raw = chunks(data, record, log, start, min(size - 1, end + 65535))
        first = offset = 0
    else:
        end = 131071 if person == "RISE423" else 2999999
        head = verified(data, record, log, f".0-{end}", 0, end).read_bytes()
        start = size - TAIL[person]
        raw = chunks(data, record, log, start, size - 1)
        require(raw.endswith(BGZF_EOF), "Incomplete suffix")
        first, offset = suffix_start(raw)
    require(start > len(head), "Unexpected range")
    with TemporaryDirectory(dir=data) as tmp:
        path = Path(tmp) / "slice.bam"
        with path.open("wb") as f:
            f.write(head)
            f.seek(start)
            f.write(raw)
            if index and not raw.endswith(BGZF_EOF):
                f.write(BGZF_EOF)
        if index:
            Path(str(path) + ".bai").write_bytes(bai)
        with pysam.AlignmentFile(str(path), "rb") as bam:
            groups = validate(bam, person, people)
            if not index:
                bam.seek(((start + first) << 16) | offset)
            total, kept, rows = count(bam, groups, record, sites, bool(index))
        if index:
            require(total == expected, "Y index record count")
    profile = dict(
        person=person,
        run=run,
        mode="BAI" if index else "suffix",
        first_block=start + first,
        offset=offset,
        y_records=total,
        kept=kept,
    )
    return profile, rows


def comparisons(rows):
    calls = defaultdict(dict)
    for r in rows:
        if r["state"] in ("ancestral", "derived"):
            calls[r["person"]][r["pos"]] = r
    targets = [
        (r["west_or_first"], r["lake_or_second"])
        for r in read(DEST / "plan.tsv")
        if r["E_comparison"] == "1"
    ] + [("I10769", "I10770")]
    for a, b in targets:
        for test in ("all", "transversions"):
            states = Counter()
            for x in sorted(calls[a].keys() & calls[b].keys(), key=int):
                u, v = calls[a][x], calls[b][x]
                if test == "all" or int(u["tv"]):
                    states[u["state"] if u["state"] == v["state"] else "different"] += 1
            yield dict(
                a=a,
                b=b,
                markers=test,
                joint=sum(states.values()),
                both_derived=states["derived"],
                both_ancestral=states["ancestral"],
                different=states["different"],
            )


def run(data, identity, out, refs):
    people = roster()
    sites, paths = markers(people, refs)
    info = files()
    admitted = {r["run"] for r in read(identity / "identity_check.tsv") if r["use_Y"] == "1"}
    targets = {
        r["person"]: r
        for (run, idx), r in info.items()
        if not idx and (run in admitted or r["person"] in NERKIN)
    }
    require(set(targets) == E_GROUP | NERKIN, "Incomplete sample set")
    log, profiles, rows = [], [], []
    for person in sorted(targets):
        profile, detail = extract(people, targets[person], data, log, sites)
        print(profile, flush=True)
        profiles.append(profile)
        rows.extend(detail)
    out.mkdir(parents=True, exist_ok=False)
    for name, items in (
        ("inputs", log),
        ("profiles", profiles),
        ("sites", sites),
        ("paths", paths),
        ("calls", rows),
        ("branches", summary(rows)),
        ("pairs", comparisons(rows)),
    ):
        write(out, "y_" + name, list(items))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("data", "identity", "out", "refs"):
        cli.add_argument("--" + key, type=Path, required=True)
    run(**vars(cli.parse_args()))
