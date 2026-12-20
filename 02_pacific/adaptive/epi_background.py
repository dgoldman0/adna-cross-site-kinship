"""Extract Epi read counts for the cross-panel background benchmark."""
import argparse
from pathlib import Path
import tempfile

import numpy as np

import toolkit
from panels import digest, read


def extract(snp, out):
    """Recount the two public alignments without altering the original read analysis."""
    from epi_alignments import CACHE, DEST, FILES, IDS, compile_counter, source, stream, targets
    p = targets(snp)
    sources = [source(r) for r in FILES]
    if [{k: str(v) for k, v in r.items()} for r in sources] != read(DEST/"inputs.tsv"):
        raise ValueError("Changed public alignments")
    counts = []
    with tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        counter = compile_counter(tmp)
        for person, row in zip(IDS, sources[::2], strict=True):
            result = stream(person, CACHE/row["input_id"], counter, p)
            counts.append(result.counts[:, :, :2].sum(axis=1, dtype=np.int32))
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("wb") as f:
        np.savez_compressed(f, snp_sha256=digest(snp), genetic_id=[s+".AG" for s in IDS],
                            chrom=p.chrom, bp=p.bp, cm=p.cm, tv=p.tv,
                            a=np.array(counts)[:, :, 0], b=np.array(counts)[:, :, 1])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    extract(args.snp, args.out)
