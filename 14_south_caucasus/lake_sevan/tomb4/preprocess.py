"""Reconcile the three nuclear libraries with the frozen Lake Sevan sample."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
from pathlib import Path
import sys
from time import monotonic
from types import SimpleNamespace

import numpy as np
import pysam

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"outputs"
ROOT = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(ROOT/"02_pacific/adaptive")]
from cohort import SNP, TRIO, digest, read, require, write
from measure import Lake, extract
from report import identities
from epi_alignments import check_build, compile_counter, stream

A, B, C = TRIO
PAIRS = {"AB": (A, B), "BC": (B, C), "AC": (A, C)}


def roster():
    people = {r["master_id"]: r for r in read(BASE/"people.tsv")}
    cases = [people[k] for k in TRIO]
    require(len(people) == 52 and all(p["assessment"] == "Pass" and p["family"] == B
                                   and p["accession"] == "ENA:PRJEB54831" for p in cases), "Cohort")
    for key, labels in (("site", ["Noratus","Lchashen","Noratus"]), ("sex", ["F","M","M"]),
                        ("mt", ["N1b1a3","N1b1a3","C1"]),
                        ("y", ["n/a (female)","I-Y16419","I-L596"])):
        require([p[key] for p in cases] == labels, key)
    for key in ("skeletal_code", "libraries", "genetic_id"):
        require(len({p[key] for p in cases}) == 3, key)
    review = {r["master_id"]:r for r in read(BASE/"source_review.tsv")}
    require([review[k]["s1_row"] for k in TRIO] == ["87","68","86"], "Publication identity")
    listed = {(r["a"],r["b"]):r["parent"] for r in read(BASE/"relationships.tsv")}
    require(listed[B,A] == A and listed[B,C] == "unknown" and (A,C) not in listed, "Recorded links")
    checks = list(identities(people, read(BASE/"mismatch.tsv")))
    require(all(r["status"] == "usable" for r in checks) and
            [{k:str(v) for k,v in r.items()} for r in checks] == read(BASE/"identity.tsv"),
            "Review the 22-autosome identity profiles")
    return people


def alleles(lake, snp):
    # Match the archive decoder's physical map, including removal of all duplicate coordinates.
    with snp.open() as f:
        n = sum(1 for _ in f)
    chrom, bp = np.zeros((2,n), np.int32)
    a, b = np.zeros((2,n), np.uint8)
    with snp.open() as f:
        for i, line in enumerate(f):
            _, c, _, x, u, v = line.split()
            c, x = int(c), int(float(x))
            if (1 <= c <= 22 and not (c == 6 and 25000000 <= x <= 35000000)
                    and not (c == 8 and 7000000 <= x <= 13000000)
                    and u in set("ACGT") and v in set("ACGT") and u != v):
                chrom[i], bp[i], a[i], b[i] = c, x, ord(u), ord(v)
    idx = np.flatnonzero(chrom)
    idx = idx[np.lexsort((bp[idx],chrom[idx]))]
    repeat = (np.diff(chrom[idx]) == 0) & (np.diff(bp[idx]) == 0)
    idx = idx[~(np.r_[repeat,False] | np.r_[False,repeat])]
    require(np.array_equal(chrom[idx],lake.chrom) and np.array_equal(bp[idx],lake.bp), "Map mismatch")
    lake.first, lake.second = a[idx], b[idx]
    require(np.array_equal(lake.tv, ~np.isin(a[idx].astype(int)+b[idx],
                            [ord("A")+ord("G"),ord("C")+ord("T")])), "Transversions")


def counts(run, folder, lake, counter, work):
    k = run["person"]
    name = k+".bam"
    source = folder/name
    require(run["url"].endswith("/"+run["run"]+"/"+name) and run["library"] == k+".1240K"
            and source.stat().st_size == int(run["size_bytes"]), "Wrong alignment "+k)
    with source.open("rb") as f:
        require(file_digest(f,"md5").hexdigest() == run["md5"], "Archive checksum "+k)
    pinned = dict(input_id=name, public_source_accession="ENA:PRJEB54831 "+run["run"],
                  size_bytes=source.stat().st_size, sha256=digest(source))
    # Keep indexes next to local work links. Source files remain read-only.
    bam = work/name
    bam.symlink_to(source.resolve())
    pysam.index(str(bam))

    def groups(handle, person):
        check_build(handle)
        header = handle.header.to_dict()
        require(header["HD"]["SO"] == "coordinate" and handle.lengths[4] == 180915260,
                "Alignment coordinates")
        groups = {}
        for r in header["RG"]:
            require(r["SM"] == person and r["LB"] == lake.people[person]["libraries"]
                    and r["ID"] not in groups, "Unexpected sample or library "+person)
            groups[r["ID"]] = 0
        require(groups, "Missing read groups")
        return groups

    s = stream(k, bam, counter, lake, read_groups=groups, extra_windows=((5,40000000),))
    first, second, other = s.counts.sum(axis=1, dtype=np.int32).T
    total = first+second
    ok = (total >= 1) & (total <= 20) & (other == 0)
    certain = ok & (total >= 2) & ((first == 0) | (second == 0))
    concordance = []
    for other_id, g in lake.data.items():
        use = certain & (g < 2)
        # The first marker allele is encoded as two in the packed diploid archive.
        n = int(use.sum())
        same = int(((first[use] > 0) == (g[use] == 1)).sum())
        concordance.append(dict(capture=k, archive=other_id, sites=n, same=same, agreement=round(same/n,8)))
    own, = [r for r in concordance if r["archive"] == k]
    require(own["sites"] >= 5000 and own["agreement"] >= .95 and all(
        r["agreement"] < own["agreement"] for r in concordance if r["archive"] != k),
        "Hold for identity review "+k)
    arr = np.stack((first,second))
    arr[:,~ok] = 0
    np.save(work/(k+".npy"), arr.astype(np.uint8), allow_pickle=False)
    qc = dict(person=k, library=lake.people[k]["libraries"], groups=len(s.groups), primary=s.stats[0],
              filtered=s.stats[1], targets=len(total), raw_bases=s.raw.sum(), filtered_bases=s.counts.sum(),
              covered=(total > 0).sum(), third=(other > 0).sum(), high_depth=(total > 20).sum(),
              retained=ok.sum(), transversions=(ok & lake.tv).sum(), multiple=(ok & (total >= 2)).sum(),
              unanimous=certain.sum(), count_sha256=digest(work/(k+".npy")))
    return pinned, qc, [dict(person=k,**row) for row in s.checks], concordance


def preprocess(archive, alignments, out, workers):
    start = monotonic()
    people = roster()
    runs = read(HERE/"runs.tsv")
    require(tuple(r["person"] for r in runs) == TRIO, "Capture selection")
    out.mkdir(parents=True, exist_ok=False)
    work = out/"work"
    work.mkdir()
    packed = extract(archive, BASE, people, work)
    lake = Lake(packed, archive/SNP, people)
    alleles(lake, archive/SNP)
    print("Public archive and target map checked", round(monotonic()-start,1), "seconds",flush=True)
    counter = compile_counter(work)
    with ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(lambda run: counts(run,alignments,lake,counter,work),runs))
    write(out,"inputs",read(BASE/"inputs.tsv")+[row[0] for row in rows])
    write(out,"quality",[row[1] for row in rows])
    write(out,"recounts",[r for row in rows for r in row[2]])
    write(out,"identity",[r for row in rows for r in row[3]])
    print("Verified and counted three libraries", round(monotonic()-start,1), "seconds",flush=True)


def prepared(archive, out):
    people = roster()
    work = out/"work"
    require(digest(archive/SNP) == next(r["sha256"] for r in read(out/"inputs.tsv") if r["input_id"] == SNP),
            "Changed SNP map")
    lake = Lake(work/"lake.npz", archive/SNP, people)
    samples = {}
    for r in read(out/"quality.tsv"):
        k = r["person"]
        path = work/(k+".npy")
        require(digest(path) == r["count_sha256"], "Changed counts "+k)
        x, y = np.load(path, allow_pickle=False).astype(np.int32)
        require(len(x) == len(lake.bp) and np.count_nonzero(x+y) == int(r["retained"]), "Count grid")
        samples[k] = SimpleNamespace(a=x,b=y,depth=x+y)
    require(tuple(samples) == TRIO, "Sample order")
    omit = lake.data[lake.refs[B]]
    return lake, samples, (lake.ones-(omit==1), lake.zeros-(omit==0))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("archive","alignments","out"):
        cli.add_argument("--"+flag,type=Path,required=True)
    cli.add_argument("--workers",type=int,choices=(1,2,3),default=3)
    preprocess(**vars(cli.parse_args()))
