"""Extract only complete indexed mitochondrial records from the second I18481 capture."""

from hashlib import md5
import struct
import zlib

from iron import digest, require

URL = "https://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10042921/I18481.bam"
TOTAL = 589042465
FIRST = 581277453
LAST = 584377423
PIECES = {
    "header.dat": (
        URL,
        0,
        99999,
        "2255f81ec39e1bad04e1c41ce1f783418eba33244f8307034c2d04d9e7e1fc52",
    ),
    "segment.dat": (
        URL,
        FIRST,
        LAST,
        "aed514970bc373aa85c5507e06822cdf1ae154ed9dbb1d2b4c17f0a851f4dd30",
    ),
    "I18481.bam.bai": (
        URL + ".bai",
        0,
        6095511,
        "fcadb7cef2411e000126f011fdcb9d2731dd882966c7466744445f05167b466c",
    ),
}


def blocks(data):
    cursor = 0
    while cursor + 18 <= len(data):
        size = struct.unpack_from("<H", data, cursor + 16)[0] + 1
        if cursor + size > len(data):
            break
        yield cursor, zlib.decompress(data[cursor : cursor + size], 31)
        cursor += size


def extract(folder, out):
    import pysam

    for name, (_, a, b, h) in PIECES.items():
        require(digest(folder / name) == h and (folder / name).stat().st_size == b - a + 1, name)
    header = b"".join(raw for _, raw in blocks((folder / "header.dat").read_bytes()))
    index = (folder / "I18481.bam.bai").read_bytes()
    require(md5(index).hexdigest() == "03cc007f2e30354b3d86ae2e7462a7ed", "ENA index checksum")
    require(header.startswith(b"BAM\x01") and index.startswith(b"BAI\x01"), "Header")

    def u32(buf, pos):
        return struct.unpack_from("<I", buf, pos)[0]

    cursor = u32(header, 4) + 8
    n = u32(header, cursor)
    require(n == u32(index, 4), "Index size")
    cursor += 4
    off = 8
    intervals = []
    for _ in range(n):
        length = u32(header, cursor)
        name = header[cursor + 4 : cursor + 3 + length]
        cursor += length + 8
        bins = u32(index, off)
        off += 4
        for _ in range(bins):
            bin_id, count = struct.unpack_from("<II", index, off)
            off += 8
            if name == b"MT" and bin_id == 37450:
                require(count == 2, "BAI metadata")
                intervals.append(struct.unpack_from("<QQQQ", index, off))
            off += 16 * count
        off += 4 + 8 * u32(index, off)
    ((start, stop, mapped, unmapped),) = intervals
    require(
        start >> 16 == FIRST and (stop >> 16) + 65535 == LAST and (mapped, unmapped) == (84889, 0),
        "Indexed interval",
    )
    with pysam.BGZFile(str(out), "wb") as dest:
        dest.write(header[:cursor])
        for offset, raw in blocks((folder / "segment.dat").read_bytes()):
            left = (start & 65535) if offset == 0 else 0
            end = offset + FIRST == stop >> 16
            right = (stop & 65535) if end else len(raw)
            dest.write(raw[left:right])
            if end:
                break
        else:
            raise ValueError("Incomplete mitochondrial span")
    with pysam.AlignmentFile(out, "rb") as f:
        require(sum(r.reference_name == "MT" for r in f) == mapped, "Indexed count")
