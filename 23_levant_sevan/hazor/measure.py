"""Independently inspect the public Y intervals and count fragments at selected positions."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from panel import (
    DEST,
    HERE,
    J,
    OLD,
    OUT,
    PEOPLE,
    REF,
    check_inputs,
    digest,
    read,
    require,
    write,
)
from markers import (
    BGZF_EOF,
    TAIL,
    chunks,
    coverage,
    files,
    suffix_start,
    validate,
    verified,
    y_interval,
)
from specimens import usable

BASES = "ACGT"
FILTERS = ("flags", "mapping", "no_sequence", "ends", "quality", "nonbase", "accepted")


def subset(data, rec, folder):
    """Restore the original offsets in a throwaway sparse view."""
    k, run = rec["person"], rec["run"]
    src = files()
    item = src[run, False]
    index = src.get((run, True))
    log = []
    size = int(item["bytes"])
    if index:
        bai = verified(data, index, log, ".bam.bai").read_bytes()
        head = verified(data, item, log, ".header", 0, 131071).read_bytes()
        first, last, n = y_interval(head, bai)
        require(n == int(rec["y_records"]), run)
        span = chunks(data, item, log, first, last + 65535)
        address = None
    else:
        end = 131071 if k == "RISE423" else 2999999
        head = verified(data, item, log, f".0-{end}", 0, end).read_bytes()
        first = size - TAIL[k]
        span = chunks(data, item, log, first, size - 1)
        require(span.endswith(BGZF_EOF), run)
        offset, inside = suffix_start(span)
        address = ((first + offset) << 16) | inside
    expected = {
        r["file"]: r["sha256"]
        for r in read(DEST / "y_inputs.tsv")
        if r["file"].startswith(run + ".")
    }
    require(expected == {r["file"]: r["sha256"] for r in log}, run)
    path = folder / "slice.bam"
    with path.open("wb") as f:
        f.write(head)
        f.seek(first)
        f.write(span)
        if index and not span.endswith(BGZF_EOF):
            f.write(BGZF_EOF)
    if index:
        Path(str(path) + ".bai").write_bytes(bai)
    return path, address


def stream(args, k):
    import pysam

    people = {r["master_id"]: r for r in read(DEST / "people.tsv")}
    rec = next(r for r in read(OUT / "people.tsv") if r["person"] == k)
    with TemporaryDirectory(dir=args.out) as tmp:
        if k in J:
            name = rec["run"] + ".bam"
            fn = args.controls / name
            expected = next(r for r in read(OLD / "read_inputs.tsv") if r["input_id"] == name)
            require(digest(fn) == expected["sha256"], k)
            address = None
        else:
            fn, address = subset(args.data, rec, Path(tmp))
        with pysam.AlignmentFile(str(fn), "rb") as bam:
            if k in J:
                require(bam.get_reference_length("Y") == 59373566, k)
                groups = bam.header.to_dict()["RG"]
                if k == "I7003":
                    require(
                        [(g["SM"], g["ID"]) for g in groups]
                        == [("SM", "SRC-0-yat1__S7003.E1.L1__half")],
                        k,
                    )
                else:
                    require({(g["SM"], g["LB"]) for g in groups} == {(k, "S20695.Y1.E1.L1")}, k)
                reads = (r for r in bam.fetch(until_eof=True) if r.reference_name == "Y")
            else:
                groups = validate(bam, k, people)
                if address is not None:
                    bam.seek(address)
                reads = coverage(bam, groups, address is None)
            total = good = 0
            for r in reads:
                total += 1
                good += usable(r)
                yield r
            require((total, good) == (int(rec["y_records"]), int(rec["kept"])), (k, total, good))


def reason(record, seq, qual, i):
    if record.flag & (4 | 256 | 512 | 1024 | 2048):
        return "flags"
    if not 30 <= record.mapping_quality < 255:
        return "mapping"
    if seq is None or qual is None:
        return "no_sequence"
    if not 3 <= i < len(seq) - 3:
        return "ends"
    if qual[i] < 30:
        return "quality"
    return "accepted" if seq[i] in BASES else "nonbase"


def recount(args, k, positions):
    order = sorted(x - 1 for x in positions)
    index = set(order)
    obs = defaultdict(lambda: defaultdict(list))
    filt = defaultdict(Counter)
    for r in stream(args, k):
        if r.is_unmapped or r.reference_end is None:
            continue
        j = bisect_left(order, r.reference_start)
        if j >= len(order) or order[j] >= r.reference_end:
            continue
        seq, q = r.query_sequence, r.query_qualities
        for i, x in r.get_aligned_pairs(matches_only=True):
            if x not in index:
                continue
            code = reason(r, seq, q, i)
            filt[x + 1][code] += 1
            if code != "accepted":
                continue
            obs[x + 1][r.query_name].append(
                (
                    seq[i],
                    min(i, len(seq) - 1 - i),
                    r.reference_start,
                    r.reference_end,
                    int(r.is_reverse),
                    r.mapping_quality,
                    q[i],
                )
            )
    for pos in sorted(positions):
        groups = obs[pos]
        cnt = Counter()
        bounds = set()
        interior = 0
        best = []
        for fragments in groups.values():
            calls = {v[0] for v in fragments}
            cnt[next(iter(calls)) if len(calls) == 1 else "disagree"] += 1
            v = max(fragments, key=lambda t: (t[1], t[6], t[5], t[2], t[3], t[4], t[0]))
            bounds.add(v[2:4])
            interior += v[1] >= 10
            best.append(v)
        calls = [b for b in BASES if cnt[b]]
        allele = (
            "." if not cnt else calls[0] if len(calls) == 1 and not cnt["disagree"] else "mixed"
        )
        yield dict(
            person=k,
            pos=pos,
            allele=allele,
            fragments=len(groups),
            distinct=len(bounds),
            interior=interior,
            reverse=sum(v[4] for v in best),
            min_mq=min((v[5] for v in best), default=".."),
            min_bq=min((v[6] for v in best), default=".."),
            **{b: cnt[b] for b in [*BASES, "disagree"]},
            **{f: filt[pos][f] for f in FILTERS},
        )


def replicated(row):
    return row["allele"] in list(BASES) and int(row["distinct"]) >= 2 and int(row["interior"]) >= 1


def classify(row, site):
    allele = row["allele"]
    if allele == ".":
        return "missing"
    if allele == "mixed":
        return allele
    if allele == site["derived"]:
        return "derived"
    if allele == site["ancestral"]:
        return "ancestral"
    return "other"


def check_old(k, rows):
    data = read((OLD if k in J else DEST) / "y_calls.tsv")
    required = [r for r in data if r["person"] == k]
    for r in required:
        row = rows[int(r["pos"])]
        require(all(int(r[b]) == int(row[b]) for b in [*BASES, "disagree"]), (k, r["pos"]))
        if k not in J:
            require(int(r["at_least_ten_from_ends"]) == int(row["interior"]), r["pos"])
    return len(required)


def profile(args):
    sites = {int(s["pos"]): s for s in read(OUT / "panel.tsv")}
    detail = []
    qc = []
    for k in PEOPLE[::-1] if args.reverse else PEOPLE:
        positions = set(sites)
        if k in J:
            positions.update(int(r["pos"]) for r in read(OLD / "y_calls.tsv") if r["person"] == k)
        records = {r["pos"]: r for r in recount(args, k, positions)}
        controls = check_old(k, records)
        stats = Counter()
        for p, s in sites.items():
            r = records[p]
            state = classify(r, s)
            stats[state] += 1
            if state != "missing" or s["target"] != "..":
                detail.append(
                    dict(
                        **r,
                        markers=s["markers"],
                        target=s["target"],
                        branch=s["branch"],
                        tv=s["tv"],
                        state=state,
                        replicated=int(replicated(r)),
                        ambiguous=s["ambiguous"],
                        repeat=s["repeat"],
                        dup=s["dup"],
                    )
                )
        qc.append(
            dict(
                person=k,
                earlier_sites=controls,
                panel=len(sites),
                **{q: stats[q] for q in ("derived", "ancestral", "mixed", "other", "missing")},
            )
        )
        print(k, stats, flush=True)
    write(args.out, "observations", sorted(detail, key=lambda r: (r["person"], r["pos"])))
    write(args.out, "checks", sorted(qc, key=lambda r: r["person"]))


def cli(description):
    parser = argparse.ArgumentParser(description=description)
    for flag in ("data", "controls", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--refs", type=Path, default=HERE / "work/refs")
    parser.add_argument("--yleaf", type=Path, default=REF)
    parser.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    check_inputs(args.refs, args.yleaf)
    args.out.mkdir(exist_ok=False, parents=True)
    return args


if __name__ == "__main__":
    profile(cli(__doc__))
