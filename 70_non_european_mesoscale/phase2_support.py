"""Diagnostic after the fixed tests. Which imputed conflicts have direct observations?"""
import argparse

import h5py
import numpy as np
import pysam

from phase2_common import HAP, HITS, OUT, RUNS, WORK, write
from phase2_loci import bounds
from phase2_reads import crosswalk, majority
from stage2_ancient_bam_and_ibd import decode_allele_arr


def inspect(hit):
    sid = next(r["sample"] for r in RUNS if r["genetic_id"] == hit["ancient_id"])
    chrom = int(hit["chrom"])
    lo, hi = bounds(hit)
    i, j, flip = crosswalk(chrom)
    with h5py.File(HAP / f"chr{chrom}.hdf5") as h:
        pos = h["variants/POS"][:]
        ref = decode_allele_arr(h["variants/REF"][:])
        alt = decode_allele_arr(h["variants/ALT"][:])
        tv = np.array([(a+b) not in ("AG", "GA", "CT", "TC") for a, b in zip(ref, alt)])
    with np.load(WORK / f"slices/modern{chrom}.npz") as sl:
        k = sl["gids"].tolist().index(hit["modern_id"])
        typed = sl["G"][k].astype(int)
        assert np.array_equal(tv[j], sl["tv"][i])
    with np.load(WORK / f"counts/{sid}.npz") as z:
        counts = z[str(chrom)]
        raw = majority(counts)
    with np.load(WORK / f"checkpoints/{sid}.npz") as z:
        agp = z[f"gp_{chrom}"]
    with np.load(WORK / f"modern_ckpts/modern_chr{chrom}.npz") as z:
        assert z["gids"][k] == hit["modern_id"]
        mgp = z["gp"][:, k, :]
    # Mark as observed only if a site can be compared on the same grid as the direct test.
    a = np.full(len(pos), -1, dtype=int)
    m = np.full(len(pos), -1, dtype=int)
    a[j] = np.where(raw[i] >= 0, np.where(flip, 1-raw[i], raw[i]), -1)
    m[j] = np.where(typed[i] < 3, np.where(flip, 2-typed[i], typed[i]), -1)
    hom = ((agp[:, 0] >= .99) | (agp[:, 2] >= .99)) & ((mgp[:, 0] >= .99) | (mgp[:, 2] >= .99))
    mismatch = agp.argmax(axis=1) != mgp.argmax(axis=1)
    region = (pos >= lo) & (pos <= hi)
    # A marker missing from the direct comparison grid may still have raw reads.
    # Inspect every transversion on the imputation grid in this interval as well.
    lut = {int(pos[t])-1: t for t in np.flatnonzero(region & tv)}
    extra = np.zeros((len(pos), 2), dtype=int)
    with pysam.AlignmentFile(WORK / f"filtered/{sid}.masked.bam", "rb") as bam:
        for col in bam.pileup(str(chrom), lo-1, hi, stepper="all", truncate=True,
                              min_mapping_quality=30, min_base_quality=30):
            t = lut.get(col.reference_pos)
            if t is not None:
                bases = [b.upper() for b in col.get_query_sequences()]
                extra[t] = bases.count(ref[t]), bases.count(alt[t])
    observed_alt = majority(extra)
    shared = region & tv & (a >= 0)
    assert np.array_equal(a[shared], observed_alt[shared])
    for name, observed in [("both", (a >= 0) & (m >= 0)), ("ancient", (a >= 0) & (m < 0)),
                           ("modern", (a < 0) & (m >= 0)), ("neither", (a < 0) & (m < 0))]:
        inside = region & hom & observed
        conflicts = inside & mismatch
        confirmed = conflicts & (a >= 0) & (m >= 0) & (m != 2*a)
        read_conflicts = conflicts & tv & (observed_alt >= 0)
        supports = read_conflicts & (2*observed_alt == agp.argmax(axis=1))
        yield dict(ancient=sid, modern=hit["modern_id"], chrom=chrom, direct_2M=name,
                   gp_hom=int(inside.sum()), gp_opp=int(conflicts.sum()),
                   gp_tv_hom=int((inside & tv).sum()), gp_tv_opp=int((conflicts & tv).sum()),
                   raw_conflict=int(confirmed.sum()), raw_tv_conflict=int((confirmed & tv).sum()),
                   tv_conflicts_with_reads=int(read_conflicts.sum()),
                   tv_reads_support_ancient_gp=int(supports.sum()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", choices=[r["sample"] for r in RUNS[:2]])
    args = ap.parse_args()
    rows = [row for hit in HITS if args.sample is None or hit["ancient_id"] == args.sample + ".AG"
            for row in inspect(hit)]
    if args.sample:
        for r in rows:
            print(r)
    else:
        write(OUT / "p2_conflicts.tsv", rows)
