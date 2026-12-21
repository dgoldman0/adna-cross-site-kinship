"""Prepare the study archive for the independent Genetic Kinship package."""
import numpy as np

# Keep current Python callers on the same selector and scoring implementation.
from genetic_kinship.markers import (
    FIELDS, SPACING_CM, audit, eligible, select, spaced, trio_scores, validate,
)


def from_archive(archive, people):
    """Read a decoded Study 8 archive before Archive.observe discards nearby sites."""
    if len(set(people)) != len(people) or not 3 <= len(people) <= 6:
        raise ValueError("Expected three to six distinct people")
    ones, zeros = archive.ones.copy(), archive.zeros.copy()
    for family in {archive.people[x]["family"] for x in people}:
        omit = archive.data[archive.refs[family]]
        ones -= omit == 1
        zeros -= omit == 0
    calls = np.column_stack([archive.data[x] for x in people])
    keep = eligible(ones, zeros, calls)
    if len(np.unique(archive.chrom[keep])) != 22:
        raise ValueError("Missing chromosome in archive observations")
    return dict(chrom=archive.chrom[keep], bp=archive.bp[keep], cm=archive.cm[keep],
                ones=ones[keep], zeros=zeros[keep], calls=calls[keep], tv=archive.tv[keep])
