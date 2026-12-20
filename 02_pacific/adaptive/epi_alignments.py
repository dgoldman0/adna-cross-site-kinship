"""Reconcile the public capture alignments with the pooled single-call archive."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import tempfile
from types import SimpleNamespace

import numpy as np

from epi_download import CACHE, FILES, check, url
from toolkit import ROOT, OUT, TOOLKIT
from panels import PACIFIC, digest, primary_rows, read, write

DEST = OUT/"epi_reads"
IDS = ("I4096", "I4106")
VERSION = "PRJEB24938"


def targets(snp):
    p = panel_targets(snp, IDS, lambda r: r["country"] == "Vanuatu", 10)
    if (p.joint.sum(), p.retained.sum(), (p.retained & p.tv).sum()) != (896131, 442848, 85201):
        raise ValueError("Single-call counts disagree with the previous Epi test")
    p.vancalls, p.vanminor = p.local_calls, p.local_minor
    return p


def panel_targets(snp, ids, local, expected_local):
    """Keep excluded markers for comparison, including positions missing a focal call."""
    roster = PACIFIC/"outputs/pooled/roster.tsv"
    archive = TOOLKIT/"work/pacific.npz"
    sources = read(OUT/"pacific/sources.tsv")
    for path, row in zip((roster, archive, snp), sources, strict=True):
        if digest(path) != row["sha256"]:
            raise ValueError(f"Changed panel input {path.name}")
    with np.load(archive, allow_pickle=False) as data:
        rows, keep = primary_rows(read(roster), data["genetic_id"].astype(str))
        packed = data["packed_mat"]
    n = 4*packed.shape[1]
    chrom, bp = np.zeros(n, np.int32), np.zeros(n, np.int32)
    first, second = np.zeros(n, np.uint8), np.zeros(n, np.uint8)
    cm = np.zeros(n)
    with snp.open() as f:
        for i, line in enumerate(f):
            _, c, genetic, pos, a, b = line.split()
            c, pos = int(c), int(float(pos))
            if not 1 <= c <= 22 or (c == 6 and 25000000 <= pos <= 35000000) or (
                    c == 8 and 7000000 <= pos <= 13000000):
                continue
            if a not in ("A", "C", "G", "T") or b not in ("A", "C", "G", "T") or a == b:
                continue
            chrom[i], bp[i], first[i], second[i], cm[i] = c, pos, ord(a), ord(b), float(genetic)*100
    if (i+4)//4 != packed.shape[1]:
        raise ValueError("Changed archive width")
    idx = np.flatnonzero(chrom)
    idx = idx[np.lexsort((bp[idx], chrom[idx]))]
    duplicate = (np.diff(chrom[idx]) == 0) & (np.diff(bp[idx]) == 0)
    unique = ~(np.r_[duplicate, False] | np.r_[False, duplicate])
    chrom, bp, first, second, cm = [v[idx] for v in (chrom, bp, first, second, cm)]
    tv = ~np.isin(first.astype(int)+second, [ord("A")+ord("G"), ord("C")+ord("T")])
    called, dose, local_calls, local_dose, late_calls, late_dose = np.zeros((6, len(idx)), np.int32)
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    focal = {}
    count = 0
    for k, r in zip(keep, rows, strict=True):
        g = lut[packed[k]].ravel()[idx]
        ok = g != 3
        observed = np.where(ok, g, 0)
        if r["period"] == "late":
            late_calls += ok
            late_dose += observed
        if r["master_id"] in ids:
            if r["genetic_id"] != r["master_id"]+".AG":
                raise ValueError("Unexpected assay")
            focal[r["master_id"]] = g
            continue
        called += ok
        dose += observed
        if local(r) and r["damage"] == "0":
            count += 1
            local_calls += ok
            local_dose += observed
    if len(rows) != 302 or count != expected_local or len(focal) != 2:
        raise ValueError("Unexpected reference membership")
    left, right = [focal[i] for i in ids]
    joint = (left != 3) & (right != 3)
    total = called+(left != 3)+(right != 3)
    p = (dose + np.where(left == 3, 0, left) + np.where(right == 3, 0, right))/(2*np.maximum(total, 1))
    retained = joint & (total >= 50) & (2*p*(1-p) >= .02)
    late_p = late_dose/(2*np.maximum(1, late_calls))
    retained_late = joint & (late_calls >= 50) & (2*late_p*(1-late_p) >= .02)
    minor_first = dose <= called
    maf = np.minimum(dose, 2*called-dose)/(2*np.maximum(1, called))
    local_minor = np.where(minor_first, local_dose, 2*local_calls-local_dose)
    fields = dict(archive_index=idx, chrom=chrom, bp=bp, cm=cm, first=first, second=second, tv=tv, joint=joint,
                  retained=retained, left=left, right=right, called=called, minor_first=minor_first,
                  maf=maf, local_calls=local_calls, local_minor=local_minor, retained_late=retained_late)
    print("Biallelic positions", len(idx), "nonunique rows", (~unique).sum(),
          "joint", joint[unique].sum(), "retained", retained[unique].sum(), flush=True)
    return SimpleNamespace(**{k: v[unique] for k, v in fields.items()}, excluded=int((~unique).sum()))


def check_build(bam):
    if bam.references[:22] != tuple(map(str, range(1, 23))) or bam.lengths[:3] != (
            249250621, 243199373, 198022430) or not bam.check_index():
        raise ValueError("Expected indexed human GRCh37 autosomes")


def headers(bam, person):
    check_build(bam)
    groups = {}
    for row in bam.header.to_dict()["RG"]:
        name = row["ID"]
        match = re.fullmatch(r".+__S"+person[1:]+r"\.E1\.L([123])__(minus|half)", name)
        if not match or (match[1] == "3") != (match[2] == "half"):
            raise ValueError(f"Unexpected read group {name}")
        groups[name] = int(match[1])-1
    if set(groups.values()) != {0, 1, 2}:
        raise ValueError("Missing library")
    return groups


def compile_counter(directory):
    import pysam
    output = Path(directory)/"epi_counts.so"
    ct.CDLL(pysam.libchtslib.__file__, mode=ct.RTLD_GLOBAL)
    subprocess.run(["g++", "-std=c++17", "-Wall", "-O3", "-fPIC", "-shared", "-I"+pysam.get_include()[1],
                    str(ROOT/"epi_counts.cpp"), "-o", str(output)], check=True)
    counter = ct.CDLL(str(output)).count_bases

    def arr(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype, flags="C_CONTIGUOUS")
    counter.argtypes = [ct.c_char_p, ct.c_int, arr(np.int32), arr(np.int32), arr(np.uint8),
                         arr(np.uint8), ct.c_int, ct.POINTER(ct.c_char_p), arr(np.int32),
                         arr(np.uint32), arr(np.uint32), arr(np.uint64)]
    counter.restype = ct.c_int
    return counter


def recount(bam, p, groups, raw, counts, extra_windows=()):
    """Independently count every site in selected 250 kb windows through indexed pysam."""
    rows = []
    for c, start in ((4, 35000000), (9, 28000000), (11, 106000000), (13, 21000000), *extra_windows):
        end = start+250000
        indices = np.flatnonzero((p.chrom == c) & (p.bp > start) & (p.bp <= end))
        lookup = {int(p.bp[i]-1): j for j, i in enumerate(indices)}
        seen = np.zeros(len(indices), np.uint32)
        check_counts = np.zeros_like(counts[indices])
        for record in bam.fetch(str(c), start, end):
            if record.is_unmapped or record.is_secondary or record.is_supplementary:
                continue
            lib = groups[record.get_tag("RG")]
            for q, pos in record.get_aligned_pairs(matches_only=True):
                if pos not in lookup:
                    continue
                j = lookup[pos]
                seen[j] += 1
                if (record.is_duplicate or record.is_qcfail or not 30 <= record.mapping_quality < 255
                        or not 5 <= q < record.query_length-5 or record.query_qualities is None
                        or not 30 <= record.query_qualities[q] < 255):
                    continue
                base = record.query_sequence[q]
                if base in "ACGT":
                    i = indices[j]
                    allele = 0 if ord(base) == p.first[i] else 1 if ord(base) == p.second[i] else 2
                    check_counts[j, lib, allele] += 1
        if (not check_counts.sum() or not np.array_equal(check_counts, counts[indices])
                or not np.array_equal(seen, raw[indices])):
            raise ValueError(f"Independent read counts disagree on chromosome {c}")
        rows.append(dict(chrom=c, start_bp=start+1, end_bp=end, sites=len(indices),
                         raw_bases=int(seen.sum()), filtered_bases=int(check_counts.sum())))
    return rows


def stream(person, path, counter, p, *, read_groups=headers, extra_windows=()):
    import pysam
    with pysam.AlignmentFile(str(path), "rb") as bam:
        groups = read_groups(bam, person)
        names = (ct.c_char_p*len(groups))(*(name.encode() for name in groups))
        library = np.array(list(groups.values()), np.int32)
        n = len(p.bp)
        counts = np.zeros((n, 3, 3), np.uint32)
        raw = np.zeros(n, np.uint32)
        stats = np.zeros(2, np.uint64)
        status = counter(bytes(path), n, p.chrom, p.bp, p.first, p.second,
                         len(groups), names, library, raw, counts, stats)
        if status:
            raise RuntimeError(f"Native counter for {person} returned {status}")
        checks = recount(bam, p, groups, raw, counts, extra_windows)
        if np.any(counts.sum(axis=(1, 2)) > raw):
            raise ValueError("More counted than available bases")
        print(person, "primary alignments", stats[0], "passed read filters", stats[1],
              "checked sites", sum(r["sites"] for r in checks), flush=True)
        return SimpleNamespace(raw=raw, counts=counts, stats=stats, groups=groups,
                               checks=checks, person=person)


def source(record, cache=CACHE, project=VERSION):
    run, filename, size, md5 = record
    path = cache/filename
    check(path, size, md5)
    return dict(project=project, run=run, input_id=filename, size_bytes=size,
                md5=md5, sha256=digest(path), url=url(run, filename))


def alignments(p):
    with ThreadPoolExecutor(2) as pool, tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        inputs = list(pool.map(source, FILES))
        write(DEST/"inputs.tsv", inputs)
        counter = compile_counter(tmp)
        jobs = [pool.submit(stream, person, CACHE/row["input_id"], counter, p)
                for person, row in zip(IDS, inputs[::2], strict=True)]
        people = [j.result() for j in jobs]
    write(DEST/"recounts.tsv", [dict(person=s.person, **r) for s in people for r in s.checks])
    write(DEST/"libraries.tsv", [dict(person=s.person, library="L"+str(k+1),
          treatment="half" if k == 2 else "minus", groups=sum(x == k for x in s.groups.values()),
          first=int(s.counts[:, k, 0].sum()), second=int(s.counts[:, k, 1].sum()),
          other=int(s.counts[:, k, 2].sum()), sites=int(np.any(s.counts[:, k, :2], axis=1).sum()))
          for s in people for k in range(3)])
    return people
