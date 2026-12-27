"""Check the observed bases behind archived single-allele calls and depth-two mixtures."""
import numpy as np

from phase2_common import HITS, OUT, RUNS, WORK, write
from phase2_loci import bounds
from phase2_reads import majority


def components(counts, gt, mask):
    first, second = counts.T
    mixed = (first > 0) & (second > 0)
    exactly_two = mask & ((first + second) == 2)
    call = majority(counts)
    compared = mask & (call >= 0) & ((gt == 0) | (gt == 2))
    different = compared & (gt != 2*call)
    return np.array([compared.sum(), different.sum(), (different & mixed).sum(),
                     exactly_two.sum(), (exactly_two & mixed).sum()], dtype=int)


def main():
    rows = []
    for k, rec in enumerate(RUNS[:2]):
        sid = rec["sample"]
        total = np.zeros(5, dtype=int)
        with np.load(WORK / f"counts/{sid}.npz") as z:
            for ch in range(1, 23):
                with np.load(WORK / f"slices/ancient{ch}.npz") as sl:
                    assert sl["gids"][k] == rec["genetic_id"]
                    g, tv, bp = sl["G"][k], sl["tv"], sl["bp"]
                counts = z[str(ch)]
                total += components(counts, g, tv)
                for h in HITS:
                    if int(h["chrom"]) == ch and h["ancient_id"] == rec["genetic_id"]:
                        a, b = bounds(h)
                        for zone, mask in (("inside", (bp >= a) & (bp <= b)),
                                           ("rest_chr", (bp < a) | (bp > b))):
                            rows.append([sid, h["modern_id"], zone, *components(counts, g, tv & mask)])
        rows.append([sid, "", "all_autosomes", *total])
    columns = ["sample", "interval", "scope", "compared_tv", "different_tv",
               "different_with_both_alleles", "two_reads_tv", "two_reads_mixed_tv"]
    write(OUT / "p2_allele_qc.tsv", [dict(zip(columns, row, strict=True)) for row in rows])


if __name__ == "__main__":
    main()
