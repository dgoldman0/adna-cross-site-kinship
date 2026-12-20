"""Check the bounded ERR16680394 transfer and count alleles at the archived sites."""
import argparse
from hashlib import sha256
from pathlib import Path
from struct import unpack_from
import zlib

import h5py
import numpy as np
import pysam

from fetch import RANGES, path

START, END = 165_000_000, 205_000_000
LEFT, RIGHT = 175_389_466, 193_411_741
PERCENT = (100, 50, 25, 10)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def blocks(data):
    # The two cut blocks need not be complete. All intervening blocks must
    # be consecutive and pass gzip's CRC and length checks.
    magic = bytes.fromhex("1f8b0804")
    i = data.index(magic)
    while i + 18 <= len(data):
        require(data[i:i+4] == magic and data[i+12:i+14] == b"BC", i)
        end = i + unpack_from("<H", data, i+16)[0] + 1
        if end > len(data):
            break
        yield zlib.decompress(data[i:end], wbits=31)
        i = end


def header(data):
    require(data[:4] == b"BAM\1", "missing BAM header")
    i = 8 + unpack_from("<i", data, 4)[0]
    nref = unpack_from("<i", data, i)[0]
    i += 4
    for _ in range(nref):
        i += 8 + unpack_from("<i", data, i)[0]
    require(i <= len(data), "truncated header")
    return data[:i]


def first_record(data):
    # A cut BGZF block can end inside a record. Find four consecutive
    # plausible records on chromosome 1 before walking the entire stream.
    for start in range(len(data)-128):
        i, previous = start, -1
        for _ in range(4):
            if i + 36 > len(data):
                break
            size, ref, pos = unpack_from("<iii", data, i)
            if not (36 <= size <= 20000 and ref == 0 and previous <= pos < START):
                break
            previous = pos
            i += 4 + size
        else:
            return start
    raise ValueError("No intact chromosome 1 reads found")


def rebuild(folder, dest):
    for lo, hi in RANGES:
        require(path(folder, lo, hi).stat().st_size == hi-lo, (lo, hi))
    hd = header(b"".join(blocks(path(folder, *RANGES[0]).read_bytes())))
    payload = b"".join(path(folder, a, b).read_bytes() for a, b in RANGES[1:])
    tail = b""
    first, last, n = 0, -1, 0
    with pysam.BGZFile(str(dest), "wb0") as out:
        out.write(hd)
        for k, chunk in enumerate(blocks(payload), 1):
            data = tail + chunk
            if k == 1:
                data = data[first_record(data):]
            i = 0
            while i + 12 <= len(data):
                size, ref, pos = unpack_from("<iii", data, i)
                require(36 <= size <= 20000 and ref == 0 and pos >= last, (k, i, size, ref, pos))
                if i + 4 + size > len(data):
                    break
                if not n:
                    first = pos + 1
                last = pos
                i += 4 + size
                n += 1
            out.write(data[:i])
            tail = data[i:]
    require(first < START-50000 and last > END+50000, (first, last))
    with pysam.AlignmentFile(str(dest), "rb") as bam:
        require(bam.references[0] == "1" and bam.lengths[0] == 249250621 and
                bam.header.to_dict()["HD"]["SO"] == "coordinate", "reference or sort order")
    pysam.index(str(dest))
    print(k, "blocks,", n, "reads,", first, last+1)
    return dict(blocks=k, records=n, first_bp=first, last_bp=last+1)


def pileup(bam_path, sites):
    with h5py.File(sites) as f:
        pos, ref, alt, af = (f["variants/"+s][:] for s in ("POS", "REF", "ALT", "AF_ALL"))
    keep = (pos >= START) & (pos <= END) & (af >= .05) & (af <= .95)
    idx = {int(pos[j])-1: j for j in np.flatnonzero(keep)}
    require(len(idx) == keep.sum(), "duplicate position")
    retained = np.zeros((len(PERCENT), len(pos), 2), dtype=np.int32)
    limits = [(1 << 64)*k // 100 for k in PERCENT]
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for col in bam.pileup("1", START-1, END, truncate=True, stepper="samtools",
                              min_base_quality=30, min_mapping_quality=30):
            j = idx.get(col.reference_pos)
            if j is None:
                continue
            a, b = ref[j].decode(), alt[j].decode()
            for read in col.pileups:
                q, aln = read.query_position, read.alignment
                if (read.is_del or read.is_refskip or q is None or aln.is_duplicate
                        or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30
                        or q < 5 or q >= aln.query_length-5):
                    continue
                base = aln.query_sequence[q].upper()
                if base == a or base == b:
                    digest = sha256(b"Study13|" + aln.query_name.encode("ascii")).digest()
                    key = int.from_bytes(digest[:8], "big")
                    for k, limit in enumerate(limits):
                        if key >= limit:
                            break
                        retained[k, j, int(base == b)] += 1
    print("Covered", int((retained[0].sum(1) > 0).sum()), "of", len(idx))
    return dict(pos=pos, ref=ref.astype("U1"), alt=alt.astype("U1"),
                counts=retained[0], reduced=retained[1:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("ranges", type=Path)
    parser.add_argument("sites", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    dest = args.work / "bounded.bam"
    audit = rebuild(args.ranges, dest)
    data = pileup(dest, args.sites)
    np.savez_compressed(args.work/"counts.npz", **audit, **data)
