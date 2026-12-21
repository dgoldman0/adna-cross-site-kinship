"""Count the four prespecified Y substitutions from indexed public alignments."""

import argparse
from collections import defaultdict
import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from armenia import ADDITIONAL, OUT, ROOT, read, require, write

sys.path.insert(0, str(ROOT / "21_lineage_branches"))
from ranges import BGZF_EOF, retrieve, y_interval  # noqa: E402

MALES = ("R11536", "R11668", "R11675")


def targets():
    t = {
        int(row["pos"]): row
        for row in read(ADDITIONAL / "substitutions.tsv")
        if row["test"] == "1" and row["target"].startswith("FTD")
    }
    require(
        len(t) == 4 and all(x["tv"] == "1" and "1" in (x["repeat"], x["dup"]) for x in t.values()),
        "Target set",
    )
    return t


def slice_y(folder, row, fetch, log):
    url, index = ["https://" + u for u in row["submitted_ftp"].split(";")]
    size, n = map(int, row["submitted_bytes"].split(";"))
    run = row["run_accession"]
    require(
        url.startswith("https://ftp.sra.ebi.ac.uk/vol1/run/ERR985/" + run + "/")
        and index == url + ".bai"
        and run.isalnum()
        and url.endswith("/" + row["sample_alias"][1:] + ".bam"),
        run,
    )

    def block(name, lo=0, hi=None):
        is_index = hi is None
        source = index if is_index else url
        data = retrieve(folder / name, source, n if is_index else size, fetch, lo, hi)
        log.append(
            dict(
                file=name,
                url=source,
                first=lo,
                last=n - 1 if is_index else hi,
                total=n if is_index else size,
                sha256=hashlib.sha256(data).hexdigest(),
            )
        )
        return data

    bai = block(run + ".bai")
    require(hashlib.md5(bai).hexdigest() == row["submitted_md5"].split(";")[1], run)
    header = block(run + ".header", 0, 131071)
    first, last, count = y_interval(header, bai)
    require(len(header) < first <= last < size and last - first < 30000000, "Y range")
    stop = min(size, last + 65536)
    span = b"".join(
        block(f"{run}.{p}-{min(stop, p + 1500000) - 1}", p, min(stop, p + 1500000) - 1)
        for p in range(first, stop, 1500000)
    )
    return header, bai, first, span, count


def observations(bam, person, groups, count):
    t = targets()
    total = 0
    for r in bam.fetch("Y"):
        total += 1
        require(r.get_tag("RG") in groups, person)
        if r.reference_end is None:
            continue
        if not any(r.reference_start < pos <= r.reference_end for pos in t):
            continue
        for i, j in r.get_aligned_pairs(matches_only=True):
            if j + 1 not in t:
                continue
            base = r.query_sequence[i] if r.query_sequence else "."
            quality = r.query_qualities[i] if r.query_qualities is not None else -1
            margin = min(i, r.query_length - i - 1)
            state = (
                "flags"
                if r.flag & (4 | 256 | 512 | 1024 | 2048)
                else "mapping"
                if not 30 <= r.mapping_quality < 255
                else "ends"
                if margin < 3
                else "quality"
                if quality < 30
                else "nonbase"
                if base not in "ACGT"
                else "accepted"
            )
            yield dict(
                person=person,
                pos=j + 1,
                marker=t[j + 1]["target"],
                base=base,
                margin=margin,
                quality=quality,
                mapping=r.mapping_quality,
                start=r.reference_start + 1,
                end=r.reference_end,
                reverse=int(r.is_reverse),
                group=r.get_tag("RG"),
                status=state,
                name=r.query_name,
            )
    require(total == count, (person, total, count))


def summarize(rows):
    calls = defaultdict(lambda: defaultdict(list))
    for f in rows:
        if f["status"] == "accepted":
            calls[f["person"], int(f["pos"])][f["fragment"]].append(f)
    for k in MALES:
        for pos, t in sorted(targets().items()):
            g = calls[k, pos]
            alleles = {r["base"] for entries in g.values() for r in entries}
            allele = next(iter(alleles)) if len(alleles) == 1 else "mixed" if alleles else "."
            best = [
                max(
                    entries,
                    key=lambda f: (
                        int(f["margin"]),
                        int(f["quality"]),
                        int(f["mapping"]),
                        int(f["start"]),
                        int(f["end"]),
                    ),
                )
                for entries in g.values()
            ]
            distinct = len({(r["start"], r["end"]) for r in best})
            interior = sum(int(r["margin"]) >= 10 for r in best)
            state = (
                "missing"
                if allele == "."
                else "derived"
                if allele == t["derived"]
                else "ancestral"
                if allele == t["ancestral"]
                else "mixed"
                if allele == "mixed"
                else "other"
            )
            yield dict(
                person=k,
                pos=pos,
                marker=t["target"],
                ancestral=t["ancestral"],
                derived=t["derived"],
                allele=allele,
                fragments=len(g),
                distinct=distinct,
                interior=interior,
                state=state,
                replicated=int(len(alleles) == 1 and distinct >= 2 and interior >= 1),
                repeat=t["repeat"],
                dup=t["dup"],
            )


def run(data, out, fetch, reverse):
    import pysam

    data.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=False)
    log, profiles, detail = [], [], []
    samples = {r["sample_alias"]: r for r in read(OUT / "alignments.tsv")}
    for k in MALES[::-1] if reverse else MALES:
        header, bai, first, span, count = slice_y(data, samples[k], fetch, log)
        with TemporaryDirectory(dir=data) as d:
            fn = Path(d) / "slice.bam"
            with fn.open("wb") as f:
                f.write(header)
                f.seek(first)
                f.write(span)
                if not span.endswith(BGZF_EOF):
                    f.write(BGZF_EOF)
            Path(str(fn) + ".bai").write_bytes(bai)
            with pysam.AlignmentFile(str(fn), "rb") as bam:
                rg = bam.header.to_dict()["RG"]
                require(
                    bam.get_reference_length("Y") == 59373566 and {r["SM"] for r in rg} == {k[1:]},
                    k,
                )
                groups = {r["ID"] for r in rg}
                require(len(groups) == len(rg) and all(r["LB"].startswith(k[1:]) for r in rg), k)
                rows = list(observations(bam, k, groups, count))
                names = {v: i + 1 for i, v in enumerate(sorted({r["name"] for r in rows}))}
                for r in rows:
                    r["fragment"] = names[r.pop("name")]
                detail.extend(rows)
                profiles.append(
                    dict(
                        person=k,
                        run=samples[k]["run_accession"],
                        y_count=count,
                        read_groups=",".join(sorted(groups)),
                        libraries=",".join(sorted(set(r["LB"] for r in rg))),
                    )
                )
                print(k, count, "Y records checked", flush=True)
    write(out, "y_inputs", sorted(log, key=lambda r: r["file"]))
    write(out, "y_profiles", sorted(profiles, key=lambda r: r["person"]))
    write(out, "y_fragments", sorted(detail, key=lambda r: tuple(r.values())))
    write(out, "y_calls", summarize(detail))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--data", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
