"""Check the five Levantine submissions against the archived autosomal calls."""

import argparse
import hashlib
import re
import warnings
from collections import defaultdict
from pathlib import Path

from design import DEST, digest, read, require, roster, write

QUARANTINE = {"ERR4174116": "I10270", "ERR4174114": "I10359"}


def files():
    return {
        (r["run"], r["url"].endswith(".bai")): r
        for name in ("alignments", "extra")
        for r in read(DEST / (name + ".tsv"))
    }


def verified(data, record, log, suffix, start=0, end=None):
    path = data / (record["run"] + suffix)
    size = int(record["bytes"])
    if end is None:
        end = size - 1
        with path.open("rb") as fh:
            require(hashlib.file_digest(fh, "md5").hexdigest() == record["md5"], path.name)
    else:
        headers = Path(str(path) + ".meta").read_text()
        require(
            re.search(rf"^Content-Range: bytes {start}-{end}/{size}\s*$", headers, re.M | re.I),
            path.name,
        )
    require(path.stat().st_size == end - start + 1, path.name)
    log.append(
        dict(
            file=path.name,
            url=record["url"],
            first=start,
            last=end,
            total=size,
            sha256=digest(path),
        )
    )
    return path


def prefix(data, record, log):
    if record["run"] in QUARANTINE:
        return verified(data, record, log, ".bam")
    return verified(data, record, log, ".0-2999999", 0, 2999999)


def validate(bam, person, people):
    h = bam.header.to_dict()
    require(
        h["HD"]["SO"] == "coordinate"
        and bam.references[:24] == tuple(map(str, range(1, 23))) + ("X", "Y")
        and bam.lengths[0] == 249250621
        and bam.lengths[23] == 59373566,
        "Reference or sorting",
    )
    groups = h["RG"]
    libs = set()
    if person == "RISE423":
        expected = {("RISE423_" + str(i), "lib") for i in range(3)}
        expected.update((x, "lib_RISE423_MA667_L2") for x in ("RS125", "RS154", "RS96"))
        require({(g["ID"], g["LB"]) for g in groups} == expected, "RISE423 libraries")
    for g in groups:
        if person == "RISE423":
            require(g["SM"] == person, person)
            libs.add(person)
        elif g["SM"] == "SM" and g["LB"] == "LB":
            libs.add(g["ID"].split("__")[1])
        else:
            require(g["SM"] == person, person)
            libs.add(g["LB"])
    require(libs == set(people[person]["libraries"].split(",")), (person, libs))
    return {g["ID"] for g in groups}


def usable(r):
    return not r.flag & (4 | 256 | 512 | 1024 | 2048) and 30 <= r.mapping_quality < 255


def bases(record, lookup):
    seq, quals = record.query_sequence, record.query_qualities
    if seq is None or quals is None:
        return
    for q, x in record.get_aligned_pairs(matches_only=True):
        if x in lookup and 3 <= q < len(seq) - 3 and quals[q] >= 30 and seq[q] in "ACGT":
            yield x, seq[q], min(q, len(seq) - 1 - q)


def observe_prefix(path, person, people, positions):
    import pysam

    observed = defaultdict(set)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="no BGZF EOF marker")
        with pysam.AlignmentFile(str(path), "rb", ignore_truncation=True) as bam:
            groups = validate(bam, person, people)
            while bam.tell() >> 16 < 2500000:
                r = next(bam)
                require(r.get_tag("RG") in groups, "Unknown read group")
                c = r.reference_id + 1
                if c <= 22 and usable(r):
                    for pos, base, _ in bases(r, positions[c]):
                        observed[c, pos].add(base)
    for (c, pos), calls in sorted(observed.items()):
        m = positions[c][pos]
        if not m or len(calls) != 1:
            continue
        idx, a, b = m
        if calls <= {a, b}:
            yield idx, 2 * int(a in calls), int((a in "AG") != (b in "AG"))


def compare(archive, data, out):
    import numpy as np
    from cohort_east import GENO, IND, SNP, check
    from score import stream_aadr

    for r in read(DEST / "inputs.tsv")[:4]:
        check(archive / r["input_id"], r)
    people = {k: p for k, p in roster().items() if p["group"] == "early_Levant"}
    indexes = [
        dict(source_row=int(p["source_row"]), genetic_id=p["genetic_id"]) for p in people.values()
    ]
    with (archive / IND).open() as f:
        ids = [line.split()[0] for line in f]
    require(all(ids[r["source_row"]] == r["genetic_id"] for r in indexes), "Archive rows")
    positions = defaultdict(dict)
    with (archive / SNP).open() as f:
        for i, line in enumerate(f):
            _, c, _, pos, a, b = line.split()
            chrom, x = int(c), int(pos) - 1
            if 1 <= chrom <= 22:
                ok = x not in positions[chrom] and {a, b} <= set("ACGT") and a != b
                positions[chrom][x] = (i, a, b) if ok else None
    raw = stream_aadr(archive / GENO, len(ids), i + 1, indexes)
    log, results = [], []
    for (run, _), r in sorted(files().items()):
        if r["project"] != "PRJEB37057":
            continue
        person = QUARANTINE.get(run, r["person"])
        path = prefix(data, r, log)
        ix, call, tv = np.asarray(list(observe_prefix(path, person, people, positions))).T
        for k, p in people.items():
            gt = (raw[p["genetic_id"]][ix // 4] >> (6 - 2 * (ix % 4))) & 3
            keep = (gt == 0) | (gt == 2)
            different = keep & (gt != call)
            results.append(
                dict(
                    run=run,
                    filename=Path(r["url"]).name,
                    library_person=person,
                    assay=k,
                    positions=len(ix),
                    both=int(keep.sum()),
                    mismatches=int(different.sum()),
                    tv=int(keep @ tv),
                    tv_mismatches=int(different @ tv),
                )
            )
        print("Compared", run, "with", len(people), "assays", flush=True)
    rows = identities(results, people)
    out.mkdir(parents=True, exist_ok=False)
    write(out, "autosomal_inputs", log)
    write(out, "file_comparisons", results)
    write(out, "identity_check", rows)


def identities(rows, people):
    summary = []
    groups = defaultdict(list)
    for r in rows:
        groups[r["run"]].append(r)
    info = files()
    for run, rr in sorted(groups.items()):
        r = info[run, False]
        person = QUARANTINE.get(run, r["person"])
        require(
            len(rr) == 68
            and {v["assay"] for v in rr}
            == {k for k, p in people.items() if p["group"] == "early_Levant"}
            and all(
                v["library_person"] == person and v["filename"] == Path(r["url"]).name for v in rr
            ),
            run,
        )
        candidates = [v for v in rr if int(v["both"]) >= 1000 and int(v["tv"]) >= 100]
        d = dict(
            run=run,
            filename=rr[0]["filename"],
            library_person=person,
            library=people[person]["libraries"],
            eligible=len(candidates),
        )
        for key, n, e in (("all", "both", "mismatches"), ("tv", "tv", "tv_mismatches")):
            scores = sorted((int(v[e]) / int(v[n]), v["assay"], int(v[n])) for v in candidates)
            top, second = scores[:2]
            d.update(
                {
                    key + "_best": top[1],
                    key + "_n": top[2],
                    key + "_rate": top[0],
                    key + "_next": second[1],
                    key + "_next_rate": second[0],
                }
            )
        passes = (
            person == d["all_best"] == d["tv_best"]
            and d["all_rate"] < d["all_next_rate"]
            and d["tv_next_rate"] - d["tv_rate"] >= 0.03
        )
        d.update(passes=int(passes), use_Y=int(passes and run not in QUARANTINE))
        summary.append(d)
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("archive", "data", "out"):
        cli.add_argument("--" + k, required=True, type=Path)
    compare(**vars(cli.parse_args()))
