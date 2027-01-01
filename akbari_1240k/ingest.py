#!/usr/bin/env python3
"""Create an isolated Akbari source panel on the verified 45-panel grid."""
import argparse
import hashlib
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import adaptive_kinship
import genetic_kinship
import genetic_network
from adaptive_kinship.bundle import digest, read_bundle
from adaptive_kinship.packed import pack_dosage, unpack_dosage
from tools import pack_panel

from roster import BUNDLE, COLLECTION, CONTROL, GRAPH, cohort, read, reference, require, write

HERE = Path(__file__).resolve().parent
DATAVERSE = "doi:10.7910/DVN/7RVV9N v4.0"
AADR = "doi:10.7910/DVN/FFIDCW v66.p1"
PREFIX = "akbari_2026_v4_1240k"
MAP = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
TARGET = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"
HEADER = "2d2bec9f41613754ec54af76df50511d25e86a5fca5d96c23f61f9543082b61f"
ROW_BYTES = 308254
GENO_BYTES = 5036562154
GENO_MD5 = "9bf5534239a08eb6c001568cf88d3d1e"
VERSIONS = ("0.6.0", "0.2.7", "0.10.0")


def file_pin(path, name, source, expected=None):
    actual = digest(path)
    require(expected is None or actual == expected, f"SHA-256 mismatch for {name}")
    return dict(name=name, source=source, bytes=path.stat().st_size, sha256=actual)


def verify_geno(path):
    require(path.stat().st_size == GENO_BYTES, "Incomplete TGENO file")
    md5 = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as f:
        header = f.read(48)
        require(hashlib.sha256(header).hexdigest() == HEADER, "Wrong TGENO header or order")
        md5.update(header)
        for block in iter(lambda: f.read(4 << 20), b""):
            md5.update(block)
    require(md5.hexdigest() == GENO_MD5, "TGENO MD5 mismatch")


def byte_range(number):
    start = 48 + (number - 1) * ROW_BYTES
    return start, start + ROW_BYTES - 1


def source_records(ids, base, full, pins):
    """Use either the complete source or the independently pinned public range replay."""
    checks = read(HERE / "ranges.tsv")
    if full:
        verify_geno(full)
        pins.append(file_pin(full, "TGENO.geno", DATAVERSE + " file 13596747"))
        raw = np.memmap(full, dtype=np.uint8, mode="r", offset=48, shape=(len(ids), ROW_BYTES))
        records = dict(zip(ids, raw))
    else:
        header = base / (PREFIX + ".header48.bin")
        pins.append(file_pin(header, "TGENO header", DATAVERSE + " file 13596747 bytes 0-47", HEADER))
        records = {}
    for row in checks:
        gid, n = row["genetic_id"], int(row["source_row"])
        require(1 <= n <= len(ids) and ids[n - 1] == gid and
                byte_range(n) == (int(row["first_byte"]), int(row["last_byte"])),
                f"Wrong source coordinates for {gid}")
        if not full:
            records[gid] = np.fromfile(base / "records" / (gid + ".tgeno_record.bin"), dtype=np.uint8)
        data = records[gid]
        require(len(data) == ROW_BYTES and hashlib.sha256(data).hexdigest() == row["sha256"],
                f"Bad record: {gid}")
    return records


def align(snp, target, out):
    markers = pack_panel.read_snp(snp)
    lines, src, dst, flip, counts = pack_panel.build_alignment(markers, target, False, "morgans")
    require(len(markers) == 1233013 and len(lines) == 1243531 and len(src) == 711580
            and counts["matched_direct"] == len(src) and not flip.any(), "Unexpected map overlap")
    require(np.all(np.diff(src) > 0) and np.all(np.diff(dst) > 0), "Non-unique or reordered positions")
    chrom = np.empty(len(src), np.uint8)
    tv = np.empty(len(src), bool)
    classes = Counter()
    for j, (i, k) in enumerate(zip(src, dst)):
        sid, c, _, bp, a, b = markers[i]
        name, ref_c, _, ref_bp, first, second = lines[k].split()
        require((sid, c, bp, a, b) == (name, int(ref_c), int(ref_bp), first, second),
                f"Marker disagreement at {sid}")
        pair = "".join(sorted((a, b)))
        chrom[j], tv[j] = c, pair not in ("AG", "CT")
        classes[c, pair] += 1
    covered = Counter(c for _, c, *_ in markers)
    write(out / "markers.tsv", [
        dict(chromosome=c, source=covered[c], shared=int((chrom == c).sum()),
             **{p: classes[c, p] for p in ("AC", "AG", "AT", "CG", "CT", "GT")})
        for c in range(1, 23)])
    return src, dst, chrom, tv, len(lines)


def decode(record, src):
    """TGENO stores four consecutive markers per byte, most significant first."""
    byte = record[src >> 2]
    calls = (byte >> (6 - 2 * (src & 3)).astype(np.uint8)) & 3
    require(not np.any(calls == 1), "Heterozygous call in a pseudo-haploid row")
    return calls


def control_check(control, historical, selected, src, dst, chrom, out):
    index = [k for k in selected.indices if selected.profiles[k][0] == CONTROL]
    require(len(index) == 1, "Control unavailable after identity exclusions")
    ref = unpack_dosage(historical.packed, index, dst)[0]
    observed = decode(control, src)
    joint = (observed != 3) & (ref != 3)
    mismatch = joint & (observed != ref)
    require(joint.sum() >= 20000 and set(chrom[joint]) == set(range(1, 23))
            and mismatch.sum() <= joint.sum() * 0.001,
            f"R42.SG control failed: {mismatch.sum()} disagreements in {joint.sum()} calls")
    write(out / "control.tsv", [dict(assay=CONTROL, chromosome=c, joint=int(joint[chrom == c].sum()),
                                     mismatches=int(mismatch[chrom == c].sum())) for c in range(1, 23)])
    print(f"{CONTROL}: {mismatch.sum()} discrepancies in {joint.sum()} joint calls", flush=True)


def pack(rows, records, target, alignment, panel, out):
    src, dst, chrom, tv, width = alignment
    roster, coverage = [], []
    packed = np.empty((len(rows), (width + 3) // 4), np.uint8)
    expanded = np.full((1, width), 3, np.uint8)
    for i, r in enumerate(rows):
        gid = r["genetic_id"]
        calls = decode(records[gid], src)
        expanded[0, dst] = calls
        packed[i] = pack_dosage(expanded)[0]
        observed = calls != 3
        coverage.append(dict(genetic_id=gid, observed=int(observed.sum()),
                             transversions=int(np.count_nonzero(observed & tv)),
                             autosomes=int(np.count_nonzero(np.bincount(chrom[observed])))))
        roster.append(dict(genetic_id="akbari4:" + gid, master_id="akbari4:" + r["master_id"],
                           role="PRIMARY", source_genetic_id=gid, source_master_id=r["master_id"],
                           source_dataset="DVN/7RVV9N", **{k: v for k, v in r.items()
                                                           if k not in {"genetic_id", "master_id"}}))
        if (i + 1) % 1000 == 0:
            print(f"Packed {i + 1} assays", flush=True)
    panel.mkdir()
    write(panel / "panel.tsv", roster)
    shutil.copyfile(target, panel / "markers.snp")
    np.savez(panel / "panel.npz", packed_mat=packed, snp_sha256=TARGET,
             genetic_id=np.array([r["genetic_id"] for r in roster], dtype="U"))
    verified = read_bundle(panel)
    require(np.array_equal(packed, verified.packed), "Packed readback mismatch")
    for k in sorted({0, len(rows) // 2, len(rows) - 1}):
        raw = records[rows[k]["genetic_id"]]
        bits = np.unpackbits(raw).reshape(-1, 2)
        expected = np.full(width, 3, dtype=np.uint8)
        expected[dst] = 2 * bits[src, 0] + bits[src, 1]
        recovered = unpack_dosage(verified.packed, [k], np.arange(width))[0]
        require(np.array_equal(expected, recovered), f"Incorrect dosage or missing slot, row {k}")
    write(out / "coverage.tsv", coverage)
    write(out / "bundle.tsv", [file_pin(panel / name, name, panel.name, sha)
                               for name, sha in verified.digests.items()])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "registry", "annotation", "work"):
        p.add_argument("--" + arg, type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--geno", type=Path, help="Complete unmodified Dataverse file 13596747")
    mode.add_argument("--replay-ranges", action="store_true", help="Only the 26 archived records")
    args = p.parse_args()
    versions = (adaptive_kinship.__version__, genetic_kinship.__version__, genetic_network.__version__)
    print("Adaptive Kinship, Genetic Kinship, Discovery:", *versions, flush=True)
    require(versions == VERSIONS, "Wrong toolkit versions")
    base = args.inputs
    release = args.registry / "releases" / COLLECTION
    cmd = [sys.executable, "-B", str(args.registry / "genotype_bundle.py"), str(release),
           "--bundle-id", BUNDLE]
    ref = Path(subprocess.check_output(cmd, text=True).strip())
    require(ref.name == BUNDLE, "Wrong registry companion")
    target = ref / "markers.snp"
    snp, ind = (base / (PREFIX + suffix) for suffix in (".snp", ".ind"))
    aadr_ind = base / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    book, ena = base / "supp.xlsx", base / "ena.tsv"
    pins = [
        file_pin(ind, "TGENO.ind", DATAVERSE + " file 13596743",
                 "c9ba3b1a4a2a6cb4862480b29c041df994336938f97f8656419488dc60297c65"),
        file_pin(snp, "TGENO.snp", DATAVERSE + " file 13596746", MAP),
        file_pin(book, "supplement", "doi:10.1038/s41586-026-10358-1 MOESM3",
                 "0f1ffa445752d37c2df5a2686b972a9d6092c6b8e1e3767c7132702819a1a0c1"),
        file_pin(ena, "ENA", "PRJEB106907"),
        file_pin(base / "v66.p1_1240K.aadr.patch.PUB.snp", "1240K.snp", AADR, MAP),
        file_pin(aadr_ind, "2M.ind", AADR, "90f4afa19115bcbacc65ad5c4cf149a80cf8b9cd7d622cf0591da64ff0e3fe8b"),
        file_pin(args.annotation, "1240K.anno", AADR,
                 "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a"),
        file_pin(release / "checksums.tsv", "checksums.tsv", "genetic-networks", COLLECTION),
        file_pin(release / "merged.jsonl", "merged.jsonl", "genetic-networks", GRAPH),
        file_pin(ref / "merge_manifest.tsv", "merge_manifest.tsv", "genetic-networks", BUNDLE),
        file_pin(target, "markers.snp", "genetic-networks", TARGET),
        file_pin(HERE / "ranges.tsv", "ranges.tsv", DATAVERSE + " file 13596747",
                 "46489029fbd2c8863b624877c7f34ad98a2fb770a0db890b5427a223f93b397a"),
        file_pin(Path(pack_panel.__file__), "pack_panel.py", "genetic-network-discovery c8ce6a2",
                 "2532f2d25de9c195abb5f7d1928a80ae71f84c125fa54234168e813a53488ba7"),
    ]
    args.work.mkdir(parents=True)
    out = args.work / "outputs"
    out.mkdir()
    registry, selected = reference(release, ref)
    ids, capture = cohort(ind, book, ena, args.annotation, aadr_ind, registry, out)
    records = source_records(ids, base, args.geno, pins)
    rows = [r for r in capture if r["genetic_id"] in records]
    require(len(rows) == (9426 if args.geno else 25), "Incomplete capture selection")
    alignment = align(snp, target, out)
    historical = read_bundle(ref)
    control_check(records[CONTROL], historical, selected, *alignment[:3], out)
    del historical
    pack(rows, records, target, alignment,
         args.work / ("capture_panel" if args.geno else "range_replay"), out)
    write(out / "inputs.tsv", pins)
    print(f"Verified {len(rows)} / {len(capture)} capture assays", flush=True)


if __name__ == "__main__":
    main()
