"""Read the full Y interval from the public BAI index. Never expose a partial BAM."""

import re
import struct
import subprocess
import zlib
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from reads import check_file, observe
from study import require

BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def retrieve(path, url, size, fetch, start=0, end=None):
    if not path.exists() and fetch:
        with TemporaryDirectory(dir=path.parent) as tmp:
            tmp = Path(tmp)
            args = [] if end is None else ["--range", f"{start}-{end}"]
            count = size if end is None else end - start + 1
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--max-time",
                    "180",
                    "--max-filesize",
                    str(count),
                    *args,
                    "-D",
                    tmp / "meta",
                    "-o",
                    tmp / "data",
                    url,
                ],
                check=True,
            )
            if end is not None:
                require(
                    re.search(
                        rf"^Content-Range: bytes {start}-{end}/{size}\s*$",
                        (tmp / "meta").read_text(),
                        re.I | re.M,
                    ),
                    "Unexpected range",
                )
            require((tmp / "data").stat().st_size == count, "Short response")
            (tmp / "data").rename(path)
    data = path.read_bytes()
    require(len(data) == (size if end is None else end - start + 1), path.name)
    return data


def y_interval(header, bai):
    # Decode complete BGZF blocks until the end of the reference dictionary.
    buf = b""
    while header:
        z = zlib.decompressobj(31)
        block = z.decompress(header)
        if not z.eof:
            break
        buf += block
        header = z.unused_data
    require(buf[:4] == b"BAM\x01" and bai[:4] == b"BAI\x01", "BAM or BAI magic")

    def integer(data, pos):
        return struct.unpack_from("<I", data, pos)[0]

    cursor = integer(buf, 4) + 8
    require(integer(buf, cursor) == integer(bai, 4), "Reference count")
    cursor += 4
    off = 8
    for _ in range(integer(bai, 4)):
        n = integer(buf, cursor)
        name = buf[cursor + 4 : cursor + 3 + n]
        cursor += n + 8
        bins = integer(bai, off)
        off += 4
        for _ in range(bins):
            bin_id, chunks = struct.unpack_from("<II", bai, off)
            off += 8
            if name == b"Y" and bin_id == 37450:
                require(chunks == 2, "BAI pseudo-bin")
                beg, end, mapped, unmapped = struct.unpack_from("<QQQQ", bai, off)
                return beg >> 16, end >> 16, mapped + unmapped
            off += 16 * chunks
        off += 4 + 8 * integer(bai, off)
    raise ValueError("No Y metadata")


def indexed(info, index, work, fetch=False):
    import pysam

    run, url, size = info["run"], info["url"], int(info["bytes"])
    require(url + ".bai" == index["url"], "Wrong index")
    folder = work / "selected"
    folder.mkdir(parents=True, exist_ok=True)
    inputs = []

    def record(label, source, raw):
        inputs.append(
            dict(
                input_id=run + label,
                public_source_accession=source,
                size_bytes=len(raw),
                sha256=sha256(raw).hexdigest(),
            )
        )

    bai_path = work / (run + ".bam.bai")
    bai = retrieve(bai_path, index["url"], int(index["bytes"]), fetch)
    check_file(bai_path, index)
    record(".bam.bai", index["url"], bai)

    def region(label, beg, end):
        data = b""
        for i in range(beg, end + 1, 1500000):
            last = min(end, i + 1499999)
            data += retrieve(folder / f"{run}_{i}_{last}", url, size, fetch, i, last)
        record(label, f"{url} bytes={beg}-{end}", data)
        return data

    header = region(".header", 0, 131071)
    first, last, count = y_interval(header, bai)
    require(len(header) < first <= last < size, "Y offsets")
    span = region(".Y", first, min(last + 65535, size - 1))
    # HTSlib seeks to original compressed offsets. The sparse file exists only
    # during this one indexed fetch and cannot be used for other chromosomes.
    with TemporaryDirectory(dir=work) as tmp:
        path = Path(tmp) / "slice.bam"
        with path.open("wb") as f:
            f.write(header)
            f.seek(first)
            f.write(span)
            if not span.endswith(BGZF_EOF):
                f.write(BGZF_EOF)
        Path(str(path) + ".bai").write_bytes(bai)
        with pysam.AlignmentFile(str(path), "rb") as bam:
            profile, rows, detail = observe(bam, info, indexed=True)
        require(profile["y_records"] == count, "Indexed Y record count")
    return profile, rows, detail, inputs
