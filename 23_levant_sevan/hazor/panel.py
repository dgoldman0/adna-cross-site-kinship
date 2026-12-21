"""Define the public sources and Y marker panel without accessing sequence reads."""

import csv
import gzip
import json
import re
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
sys.path.insert(0, str(HERE.parent))
from design import DEST, ROOT, digest, read, require, write  # noqa: E402

OLD = ROOT / "21_lineage_branches" / "outputs"
REF = OLD.parent / "work/refs"
L, R = 2649521, 59034049
FOCAL = ("I3966", "I10769", "I10770")
LAKE = ("I15732", "I15733", "RISE423")
J = ("I7003", "I20695")
PEOPLE = FOCAL + LAKE + J
PIN = "1ce0b2079d5065b3c414bbd6981c85b1d9b033b0"
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/"
URLS = {
    "chrY.fa.gz": UCSC + "hg19/chromosomes/",
    "genomicSuperDups.txt.gz": UCSC + "hg19/database/",
    "hg38ToHg19.over.chain.gz": UCSC + "hg38/liftOver/",
    "hg19ToHg38.over.chain.gz": UCSC + "hg19/liftOver/",
    "snps_hg38.vcf.gz": "https://ybrowse.org/gbrowse2/gff/",
}
# Order along the external path. Y37831 is the alternative below PF6748.
NODES = {
    "Y154256": "PF6748",
    "YP4759": "PF6748",
    "PF6748": "PF6748",
    "Y37831": "Y37831",
    "S21355": "S21355",
    "FGC55451": "S21355",
    "Y6720": "S21355",
    "Z20966": "Z20966",
    "Z20967": "Z20966",
    "S1896": "S1896",
    "FT178874": "FT178874",
}
DNA = set("ACGT")


def sources(refs, base):
    rows = []

    def add(asset, name, url):
        rows.append(
            dict(
                input_id=name,
                public_source_accession=url,
                size_bytes=asset.stat().st_size,
                sha256=digest(asset),
            )
        )

    for name, url in URLS.items():
        add(refs / name, name, url + name)
    for r in read(OLD / "inputs.tsv"):
        if r["input_id"] in ("y.json", "markers.txt"):
            require(digest(base / r["input_id"]) == r["sha256"], "Yleaf reference")
            rows.append(r)
    for root, paths in (
        (OLD, ["alignments.tsv", "read_inputs.tsv", "alignments_checked.tsv", "y_calls.tsv"]),
        (OLD.parent, ["reads.py", "ranges.py", "study.py"]),
        (
            DEST,
            [
                "people.tsv",
                "plan.tsv",
                "identity.tsv",
                "identity_check.tsv",
                "file_comparisons.tsv",
                "y_inputs.tsv",
                "y_calls.tsv",
                "y_profiles.tsv",
                "alignments.tsv",
                "extra.tsv",
                "hazor.tsv",
            ],
        ),
        (DEST.parent, ["design.py", "markers.py", "specimens.py"]),
    ):
        for fname in paths:
            path = root / fname
            add(path, str(path.relative_to(ROOT)), "adna-cross-site-kinship " + PIN)
    return rows


def check_inputs(refs, base):
    rows = read(OUT / "inputs.tsv")
    for r in rows:
        p = r["input_id"]
        path = refs / p if p in URLS else base / p if p in ("y.json", "markers.txt") else ROOT / p
        require(digest(path) == r["sha256"], p)


def cohort():
    calls = read(DEST / "identity_check.tsv")
    use = {r["library_person"]: r["run"] for r in calls if r["use_Y"] == "1" and r["passes"] == "1"}
    require(
        use == {"I3966": "ERR4174102", "I10769": "ERR4174034", "I10770": "ERR4174112"},
        "Identity check",
    )
    audited = [r for r in read(DEST / "identity.tsv") if {r["a"], r["b"]} <= set(FOCAL + LAKE)]
    require(
        len(audited) == 15
        and all(r["autosomes"] == "22" and r["status"] == "usable" for r in audited),
        "Duplicate",
    )
    rows = read(DEST / "y_profiles.tsv") + read(OLD / "alignments_checked.tsv")
    prior = {r["person"]: r for r in rows}
    info = {
        r["run"]: r
        for folder, files in ((DEST, ["alignments", "extra"]), (OLD, ["alignments"]))
        for name in files
        for r in read(folder / (name + ".tsv"))
        if r["url"].endswith(".bam")
    }
    result = []
    for k in PEOPLE:
        r = prior[k]
        run = r["run"]
        require(info[run]["person"] == k and use.get(k, run) == run, k)
        result.append(
            dict(
                person=k,
                role="focal" if k in FOCAL else "lake" if k in LAKE else "J",
                run=run,
                sample=info[run]["sample"],
                filename=Path(info[run]["url"]).name,
                y_records=r["y_records"],
                kept=r["kept"],
            )
        )
    require(len({r["run"] for r in result}) == len(PEOPLE), "Runs")
    return result


def blocks(path):
    # The UCSC chain target is the source of the conversion. Keep forward and
    # reverse blocks to detect nonunique coordinates on the Y chromosome.
    result = []
    take = False
    with gzip.open(path, "rt") as f:
        for line in f:
            a = line.split()
            if not a:
                continue
            if a[0] == "chain":
                take = a[2] == a[7] == "chrY"
                if take:
                    require(a[4] == "+", "Target strand")
                    start, q, size, sign = int(a[5]), int(a[10]), int(a[8]), a[9]
            elif take:
                n = int(a[0])
                result.append((start, start + n, q, sign, size))
                if len(a) == 3:
                    start += n + int(a[1])
                    q += n + int(a[2])
    return sorted(result)


def lift(chain, pos):
    x = pos - 1
    hits = []
    for lo, hi, q, sign, size in chain:
        if lo > x:
            break
        if x < hi:
            v = q + x - lo
            hits.append((v + 1 if sign == "+" else size - v, sign))
    return hits[0][0] if len(hits) == 1 and hits[0][1] == "+" else None


def conversion(refs):
    return (blocks(refs / "hg38ToHg19.over.chain.gz"), blocks(refs / "hg19ToHg38.over.chain.gz"))


def sequence(refs):
    with gzip.open(refs / "chrY.fa.gz", "rb") as f:
        require(f.readline().strip() == b">chrY", "Y sequence")
        seq = b"".join(f.read().split())
    require(len(seq) == 59373566, "Build")
    return seq


def duplications(refs):
    spans = []
    with gzip.open(refs / "genomicSuperDups.txt.gz", "rt") as f:
        for line in f:
            _, c, x, y, _ = line.split("\t", 4)
            if c == "chrY":
                spans.append((int(x), int(y)))
    ends = []
    for lo, hi in sorted(spans):
        if ends and lo <= ends[-1]:
            ends[-1] = max(ends[-1], hi)
        else:
            ends.extend((lo, hi))
    return ends


def context(seq, dups, pos):
    nt = chr(seq[pos - 1])
    return dict(
        reference=nt.upper(), repeat=int(nt.islower()), dup=int(bisect_right(dups, pos - 1) % 2)
    )


def ybrowse(refs, positions=None):
    with gzip.open(refs / "snps_hg38.vcf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, p, ids, a, b, _, _, tags, _ = line.split("\t", 8)
            if c != "chrY":
                continue
            if positions is not None and int(p) not in positions:
                continue
            if positions is None and not (NODES.keys() & set(ids.split(","))):
                continue
            aa = re.search(r"(?:^|;)AA=([^;]+)", tags)[1]
            yield int(p), ids, aa, b if aa == a else a if aa == b else "?"


def targets(refs, base):
    seq, dups = sequence(refs), duplications(refs)
    down, up = conversion(refs)
    details = []
    for pos, ids, a, b in ybrowse(refs):
        (key,) = NODES.keys() & set(ids.split(","))
        q = lift(down, pos)
        require(
            q
            and lift(up, q) == pos
            and a != b
            and {a, b} <= DNA
            and chr(seq[q - 1]).upper() in (a, b),
            key,
        )
        details.append(
            dict(
                marker=key,
                aliases=ids,
                external=NODES[key],
                pos38=pos,
                pos=q,
                ancestral=a,
                derived=b,
            )
        )
    special = {r["pos"]: r for r in details}
    require(
        len(special) == len(NODES) == len(details) and {r["marker"] for r in details} == set(NODES),
        "Named targets",
    )
    children = json.loads((base / "y.json").read_text())
    paths = {"E-M84": ["E-M84"]}
    todo = list(paths)
    for node in todo:
        for child in children[node]:
            require(child not in paths, child)
            paths[child] = paths[node] + [child]
            todo.append(child)
    paths["E-M34"] = ["E-M34"]
    sites = defaultdict(lambda: defaultdict(set))
    with (base / "markers.txt").open() as f:
        for chrom, name, branch, p, _, a, b in csv.reader(f, delimiter="\t"):
            if chrom.lower() == "chry" and p.isdigit() and L <= int(p) <= R:
                sites[int(p)][branch, a, b].add(name)
    panel = []
    for x in sorted(sites.keys() | special.keys()):
        entries = sites[x]
        relevant = [k for k in entries if k[0] in paths and {k[1], k[2]} <= DNA and k[1] != k[2]]
        r = special.get(x, {})
        if not relevant and not r:
            continue
        if relevant:
            node, a, b = sorted(relevant)[0]
            if r:
                require((a, b) == (r["ancestral"], r["derived"]), r)
        else:
            node, a, b = "..", r["ancestral"], r["derived"]
        c = context(seq, dups, x)
        labels = sorted(
            set().union(*entries.values()) | (set(r["aliases"].split(",")) if r else set())
        )
        unresolved = (
            len(entries) > 1 or c["reference"] not in (a, b) or bool(entries and not relevant)
        )
        panel.append(
            dict(
                pos=x,
                markers=",".join(labels),
                branch=node,
                path=",".join(paths.get(node, [".."])),
                target=r.get("marker", ".."),
                external=r.get("external", ".."),
                ancestral=a,
                derived=b,
                tv=int((a in "AG") != (b in "AG")),
                ambiguous=int(unresolved),
                **c,
            )
        )
    return sorted(details, key=lambda r: r["pos"]), panel


def prepare(refs, base, out):
    named, sites = targets(refs, base)
    write(out, "inputs", sources(refs, base))
    write(out, "people", cohort())
    write(out, "named", named)
    write(out, "panel", sites)


if __name__ == "__main__":
    prepare(HERE / "work/refs", REF, OUT)
