"""Descriptive checks of the actual ancIBD boundaries, separate from the frozen tests."""
import h5py
import numpy as np

from phase2_common import CTRL, OUT, WORK, read, roster, write
from phase2_loci import compare, majority, phase_data


def cores():
    panel = roster()[1]
    ids = [p["genetic_id"] for p in panel]
    for row in read(OUT / "p2_overlaps.tsv"):
        if row["half"] != "1":
            continue
        sid, m = row["ancient"], row["modern"]
        ch = int(row["chrom"])
        lo = max(int(row["call_lo"]), int(row["lo_bp"]))
        hi = min(int(row["call_hi"]), int(row["hi_bp"]))
        with np.load(WORK / f"counts/{sid}.npz") as z:
            raw = majority(z[str(ch)])
        data = phase_data(ch, panel)
        keep = (data[0] >= lo) & (data[0] <= hi)
        yield dict(ancient=sid, modern=m, chrom=ch, lo_bp=lo, hi_bp=hi,
                   **compare(ids.index(m), raw, keep, *data[1:]))


def gaps():
    """Show the largest gap between typed markers for every dense focal call >=8 cM."""
    rows = read(OUT / "p2_segments.tsv")
    for ch in range(1, 23):
        with h5py.File(CTRL / f"ancibd_h5/ch{ch}.h5") as f:
            bp = f["variants/POS"][:].astype(int)
            cm = f["variants/MAP"][:].astype(float) * 100
        for r in rows:
            if (int(r["chrom"]) != ch or r["ancient"] == "I11095" or
                    int(r["dense"]) != 1 or float(r["cm"]) < 8):
                continue
            lo, hi = int(r["lo_bp"]), int(r["hi_bp"])
            j = np.flatnonzero((bp >= lo) & (bp <= hi))
            assert bp[j[0]] == lo and bp[j[-1]] == hi and np.all(np.diff(j) == 1)
            k = j[np.argmax(np.diff(bp[j]))]
            yield dict(ancient=r["ancient"], modern=r["modern"], chrom=ch, lo_bp=lo, hi_bp=hi,
                       cm=r["cm"], gap_left_bp=bp[k], gap_right_bp=bp[k+1], step_bp=bp[k+1]-bp[k],
                       left_cm=round(cm[k]-cm[j[0]], 6), gap_cm=round(cm[k+1]-cm[k], 6),
                       right_cm=round(cm[j[-1]]-cm[k+1], 6))


if __name__ == "__main__":
    write(OUT / "p2_cores.tsv", list(cores()))
    write(OUT / "p2_marker_gaps.tsv", list(gaps()))
