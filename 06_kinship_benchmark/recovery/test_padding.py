"""Check BED packing on artificial panels with zero to three trailing slots."""
from contextlib import chdir
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from calibrate import convert, roundtrip


def test():
    with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
        for n in (12, 13, 14, 15, 16):
            m = 121
            g = np.random.default_rng(n).choice([0, 2, 3], (n, m)).astype(np.uint8)
            p = SimpleNamespace(rows=list(range(n)), g=g, chrom=np.ones(m), cm=np.zeros(m),
                                bp=np.arange(1, m+1), tv=np.ones(m, bool))
            snp = Path("dummy.snp")
            snp.write_text("".join(f"M{k} 1 0 {k} A C\n" for k in p.bp))
            args = SimpleNamespace(size=n, snp=snp, stage="roundtrip")
            convert(args, p)
            roundtrip(args, p)
            assert len(Path("calls.fam").read_text().splitlines()) == n
            assert Path("calls.bed").stat().st_size == 3+m*((n+3)//4)
            if n % 4:
                path = Path("calls.bed")
                buf = bytearray(path.read_bytes())
                buf[-1] |= 128
                path.write_bytes(buf)
                try:
                    roundtrip(args, p)
                except ValueError as exc:
                    assert str(exc) == "BED padding"
                else:
                    raise AssertionError("Undetected nonzero padding")


if __name__ == "__main__":
    test()
