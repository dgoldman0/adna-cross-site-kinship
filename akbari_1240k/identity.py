"""Run only Discovery's chromosome-wise duplicate guard on imported assays."""
import argparse
from collections import defaultdict
from dataclasses import replace
from pathlib import Path
import subprocess
import sys

import numpy as np
import adaptive_kinship
import genetic_kinship
import genetic_network
from adaptive_kinship.bundle import read_bundle
from adaptive_kinship.packed import unpack_dosage
from tools import prescreen_global
from tools.markers import load_autosomal_map

from ingest import BUNDLE, COLLECTION, TARGET, VERSIONS, file_pin
from roster import read, reference, require, write


def fill(matrix, packed, indices, columns):
    """Use the same compact codes as Discovery, rejecting any selected diploid call."""
    decoder = ((np.arange(256, dtype=np.uint8)[:, None] >> [6, 4, 2, 0]) & 3)
    words = np.array([0, 3, 1, 2], np.uint8)[decoder].view(np.uint32).ravel()
    buffer = np.empty(packed.shape[1], np.uint32)
    require(len(indices) == len(matrix), "Wrong number of rows")
    for i, k in enumerate(indices):
        np.take(words, packed[k], out=buffer, mode="clip")
        np.take(buffer.view(np.uint8), columns, out=matrix[i], mode="clip")
        require(matrix[i].max() <= 2, "Heterozygous reference call")


def count_pools(counts, n_query):
    internal = np.triu(counts[:, :n_query], k=1)
    return [
        ("capture_capture", n_query * (n_query - 1) // 2, int((internal >= 12).sum())),
        ("capture_reference", n_query * (counts.shape[1] - n_query),
         int((counts[:, n_query:] >= 12).sum())),
    ]


def query_map(smap, packed):
    # Missing is 11. A column survives if at least one query has a call.
    union = np.bitwise_and.reduce(packed, axis=0, keepdims=True)
    keep = unpack_dosage(union, [0], smap.idx)[0] != 3
    return replace(smap, **{field: getattr(smap, field)[keep]
                            for field in ("idx", "chrom", "cm", "bp", "tv", "sub_class")})


def audit(matrix, smap, names, n_query, out, backend, nominated):
    """Record assessability during the actual count pass, before selecting candidates."""
    available = np.zeros((n_query, len(names)), dtype=np.uint8)
    seen = []
    # Check a fixed spread of rows on the CPU for every chromosome.
    sample_left = np.linspace(0, n_query - 1, min(8, n_query), dtype=int)
    sample_right = np.linspace(0, len(names) - 1, min(12, len(names)), dtype=int)

    def count(left, right, *, chunk):
        ov, mismatch = counter(left, right, chunk=chunk)
        cpu = prescreen_global._accumulate_gemm_block(left[sample_left], right[sample_right], chunk=chunk)
        for result, expected in zip((ov, mismatch), cpu):
            require(np.array_equal(result[np.ix_(sample_left, sample_right)], expected),
                    "Counts disagree with CPU check")
        seen.append(left.shape[1])
        print(f"Chromosome {len(seen)}: {seen[-1]} markers", flush=True)
        available[:] += ov >= 30
        return ov, mismatch

    with prescreen_global.counting_backend(backend, None) as counter:
        centers, hits, n_sites = prescreen_global.run_identity_audit(
            matrix, smap, names, query_idx=np.arange(n_query), count_block=count, seed=142)
    require(len(seen) == 22 and sum(seen) == n_sites == len(smap.idx)
            and all(c["median"] != "NA" for c in centers), "Incomplete identity guard")
    write(out / "identity_centers.tsv", centers)
    pools = []
    for pool, expected, assessed in count_pools(available, n_query):
        pools.append(dict(pool=pool, tested=expected, assessable=assessed, sparse=expected - assessed,
                          flagged=sum((h["a"].startswith("akbari4:") and h["b"].startswith("akbari4:"))
                                      == (pool == "capture_capture") for h in hits)))
    write(out / "identity_counts.tsv", pools)
    sparse = []
    for i, row in enumerate(available):
        for j in np.flatnonzero(row[i + 1:] < 12) + i + 1:
            sparse.append(dict(a=names[i], b=names[j], observed_chroms=int(row[j])))
    require(len(sparse) == sum(r["sparse"] for r in pools), "Sparse comparisons disagree")
    prescreen_global.write_tsv(out / "identity_sparse.tsv", sparse, ["a", "b", "observed_chroms"])
    fields = "a b status observed_chroms n_le65 min_ratio median_ratio max_ratio".split()
    prescreen_global.write_tsv(out / "identity_audit.tsv", hits, fields)
    # Verify both directions for all flags and for every identifier match, even a miss.
    pairs = []
    lookup = {name: i for i, name in enumerate(names)}
    review = nominated | {(h["a"], h["b"]) for h in hits}
    for a, b in sorted(review):
        left, right = matrix[lookup[a]], matrix[lookup[b]]
        for c in range(1, 23):
            keep = smap.chrom == c
            x, y = left[keep], right[keep]
            xy = prescreen_global._accumulate_gemm_block(x[None], y[None])
            yx = prescreen_global._accumulate_gemm_block(y[None], x[None])
            joint = (x != 2) & (y != 2)
            ov, diff = int(joint.sum()), int(np.count_nonzero(joint & (x != y)))
            for result in (xy, yx):
                require(tuple(v.item() for v in result) == (ov, diff), "Asymmetric mismatch counts")
            pairs.append(dict(a=a, b=b, chromosome=c, joint=ov, mismatches=diff))
    prescreen_global.write_tsv(out / "identity_chromosomes.tsv", pairs,
                               ["a", "b", "chromosome", "joint", "mismatches"])
    print(n_sites, "identity markers", pools, flush=True)


def review_pairs(out, release):
    """Keep the original labels for both sides of every nomination without merging them."""
    profiles = release / "context" / "merged" / "historical_profiles.tsv"
    pin = file_pin(profiles, profiles.name, "genetic-networks",
                   "a7b1c5de1bff27390e68eb55c69acc557569811e2158fe3a9c3defc177e633f6")
    reference_rows = {r["genetic_id"]: r for r in read(profiles)}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read(out / "capture.tsv")}
    flags = {(r["a"], r["b"]): r["status"] for r in read(out / "identity_audit.tsv")}
    counts = defaultdict(list)
    for row in read(out / "identity_chromosomes.tsv"):
        counts[row["a"], row["b"]].append(row)
    results = []
    for (a, b), records in sorted(counts.items()):
        if a not in capture:
            a, b = b, a
        row = capture[a]
        if b in capture:
            other = capture[b]
            sex, mt, y, source = other["sex"], other["mt_library_labels"], "", "capture"
        else:
            other = reference_rows[b]
            sex = other["sex_pedigree"] or other["sex_aadr"]
            mt, y, source = other["mt_branch"], other["y_branch"], other["primary_panel"]
        shared = (set(row["mt_library_labels"].split(",")) & set(mt.split(","))) - {""}
        named = row["registry_match"] if b in row["registry_assays"].split(",") else ""
        results.append(dict(
            capture=a, other=b, other_panel=source, identifier_match=named,
            status=flags.get(tuple(sorted((a, b))), "unflagged"),
            joint=sum(int(r["joint"]) for r in records),
            mismatches=sum(int(r["mismatches"]) for r in records),
            capture_sex=row["sex"], other_sex=sex, capture_mt=row["mt_library_labels"],
            other_mt=mt, shared_mt_labels=",".join(sorted(shared)), other_y=y))
    fields = ("capture other other_panel identifier_match joint mismatches "
              "capture_sex other_sex capture_mt other_mt shared_mt_labels other_y status")
    prescreen_global.write_tsv(out / "identity_review.tsv", results, fields.split())
    return pin


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--registry", required=True, type=Path)
    p.add_argument("--work", required=True, type=Path)
    p.add_argument("--count-backend", choices=("numpy", "rocm"), default="numpy")
    args = p.parse_args()
    versions = adaptive_kinship.__version__, genetic_kinship.__version__, genetic_network.__version__
    print("Adaptive Kinship, Genetic Kinship, Discovery:", *versions, flush=True)
    require(versions == VERSIONS, "Wrong toolkit versions")
    pin = file_pin(Path(prescreen_global.__file__), "prescreen_global.py",
                   "genetic-network-discovery c8ce6a2",
                   "64533d7d5ad076bdf5f1658a7f24aeb3c18ae666493d6b7dee8790da4c839d24")
    release = args.registry / "releases" / COLLECTION
    ref = Path(subprocess.check_output([sys.executable, "-B", str(args.registry / "genotype_bundle.py"),
                                        str(release), "--bundle-id", BUNDLE], text=True).strip())
    _, selection = reference(release, ref)
    out = args.work / "outputs"
    pins = read(out / "bundle.tsv")
    label = pins[0]["source"]
    require(label in {"capture_panel", "range_replay"}, "Unknown bundle")
    panel = args.work / label
    query = read_bundle(panel)
    require(query.digests == {p["name"]: p["sha256"] for p in pins}
            and query.digests["markers.snp"] == TARGET, "Changed import")
    require(len(query.rows) == (25 if label == "range_replay" else 9426), "Unexpected query size")
    smap = query_map(load_autosomal_map(panel / "markers.snp"), query.packed)
    names = [r["genetic_id"] for r in query.rows]
    nq = len(names)
    names += [selection.profiles[i][0] for i in selection.indices]
    require(len(set(names)) == len(names), "Unscoped or duplicate assay IDs")
    eligible = set(names[nq:])
    nominated = {tuple(sorted((r["genetic_id"], other))) for r in query.rows
                 for other in r["registry_assays"].split(",") if other in eligible}
    matrix = np.empty((len(names), len(smap.idx)), np.uint8)
    fill(matrix[:nq], query.packed, range(nq), smap.idx)
    del query
    historical = read_bundle(ref)
    fill(matrix[nq:], historical.packed, selection.indices, smap.idx)
    del historical
    print("Counting with", args.count_backend, matrix.shape, flush=True)
    audit(matrix, smap, names, nq, out, args.count_backend, nominated)
    review_pin = review_pairs(out, release)
    write(out / "identity_inputs.tsv", [pin, review_pin] + [
        file_pin(out / k, k, label) for k in ("inputs.tsv", "bundle.tsv")])


if __name__ == "__main__":
    main()
