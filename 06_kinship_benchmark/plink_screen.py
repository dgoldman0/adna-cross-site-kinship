"""PLINK 1.9 mismatch fractions and equal-capacity ranking on masked calls."""
import numpy as np


def distances(directory, overlap):
    """Check the full matrix, including pairs outside the adaptive eligibility mask."""
    n = len(overlap)
    ids = [line.split() for line in (directory / "pairs.mdist.id").read_text().splitlines()]
    if ids != [["0", f"P{i:04d}"] for i in range(n)]:
        raise ValueError("PLINK changed the sample order or identities")
    path = directory / "pairs.mdist.bin"
    if path.stat().st_size != n*n*8:
        raise ValueError("Expected a square PLINK double-precision matrix")
    x = np.fromfile(path, dtype="<f8").reshape(n, n)
    if not np.array_equal(x, x.T, equal_nan=True) or np.any(x.diagonal() != 0):
        raise ValueError("Invalid PLINK symmetry or diagonal")
    observed = overlap > 0
    np.fill_diagonal(observed, True)
    if not np.array_equal(np.isnan(x), ~observed):
        raise ValueError("Missing PLINK distance disagrees with pair overlap")
    # On pseudo-haploid calls each difference contributes exactly one mismatch.
    # Recover the integer numerator to break true ties by key instead of roundoff.
    products = x[observed] * overlap[observed]
    counts = np.rint(products)
    if (not np.isfinite(products).all() or np.any(counts < 0) or
            np.any(counts > overlap[observed]) or np.any(abs(products-counts) > 1e-6)):
        raise ValueError("PLINK distances are inconsistent with joint marker counts")
    x[observed] = counts / np.maximum(overlap[observed], 1)
    return x


def shortlist(i, j, scores, *, lower):
    """Return indices in rank order. P0000, P0001, ... are the opaque sample keys."""
    if not np.isfinite(scores).all():
        raise ValueError("Missing score in the common eligible set")
    limit = min(25, (len(i) + 99) // 100)
    return np.lexsort((j, i, scores if lower else -scores))[:limit]
