"""Descriptive contrasts for earlier-source and later-recipient comparisons."""

from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class Contrasts:
    toward_b: float
    toward_a: float
    affinity_b: float
    affinity_a: float


def contrasts(*, a0, b0, a1, b1):
    """Score earlier A affinity on common observations, with A oriented high.

    A positive value is a test statistic. Drift, exchange and other sources
    require independent controls before interpreting a change as migration.
    """
    if not all(isinstance(x, (float, int)) and isfinite(x) for x in (a0, b0, a1, b1)):
        raise ValueError("All four cell means must be observed and finite")
    gap = a0 - b0
    gain_b = gap - abs(a0 - b1)
    gain_a = gap - abs(b0 - a1)
    return Contrasts(gain_b - abs(a1 - a0), gain_a - abs(b1 - b0), gain_b, gain_a)


def replicated(nominated, early_a, early_b, late_b):
    """Return exact lead IDs supported in all three assessable comparisons.

    Each mapping supplies site-averaged carrier fractions for eligible
    patterns only. An omitted entry means unassessed, including at early B.
    """
    shared = set(nominated).intersection(early_a, early_b, late_b)
    hits = []
    for key in sorted(shared):
        source, baseline, later = early_a[key], early_b[key], late_b[key]
        if not all(isfinite(x) and 0 <= x <= 1 for x in (source, baseline, later)):
            raise ValueError("Invalid carrier fraction")
        if source > 0 and later > baseline:
            hits.append(key)
    return tuple(hits)
