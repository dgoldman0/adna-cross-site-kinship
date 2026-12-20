"""Remove only a missed pair's direct contribution to each development fit."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np

import toolkit
from adaptive import apply_quality, cross_fit, passes, screen_mask
from benchmark import references
from hierarchy import learn, MIN_SUPPORT
from panels import ROOT, moments, write
from periods import REPORT, PERIODS, cache, original, separate


def exclude(sums, i, j):
    """Restore the observed scoring counts after the development comparisons are hidden."""
    held = sums[:, :, :, i, j].copy()
    masked = sums.copy()
    masked[:, :, :, i, j] = 0
    masked[:, :, :, j, i] = 0
    predictions = np.zeros((3, 2))
    variance = np.zeros(2)
    available = True
    for h in range(3):
        _, _, fits, _, unstable = learn(masked[(h+1) % 3], masked[(h+2) % 3])
        if unstable[i] or unstable[j]:
            available = False
        for mode, (baseline, _, dispersion, peers, _) in enumerate(fits):
            predictions[h, mode] = baseline[i, j]
            variance[mode] += dispersion[i, j]/3
            if min(peers[i], peers[j]) < MIN_SUPPORT-1e-8:
                available = False
    expected = (held[:, :, 2]*predictions).sum(axis=0)
    ratio = held[:, :, 1].sum(axis=0, dtype=float)/expected
    score = (1-ratio)/np.sqrt(.7/np.maximum(expected, 1)+variance)
    available &= bool(np.all(np.ptp(predictions, axis=0) <= [.06, .10]))
    return ratio, score, available


def study(panel, name, path, known):
    sums = moments(panel, path)
    result = cross_fit(sums)
    apply_quality(result, panel.rows)
    ix = {row["genetic_id"]: i for i, row in enumerate(panel.rows)}
    members = {(r["held"], r["idx"]): r["component"] for r in result.members}
    flags = screen_mask(result)
    rows = []
    for a, b in sorted(known):
        if a not in ix or b not in ix:
            continue
        i, j = sorted((ix[a], ix[b]))
        if result.reason[i, j] or flags[i, j]:
            continue
        ratio, score, available = exclude(sums, i, j)
        rows.append(dict(run=name, id1=panel.rows[i]["genetic_id"], id2=panel.rows[j]["genetic_id"],
                         shared_component=sum(members[h, i] == members[h, j] for h in range(3)),
                         original_ratio=round(float(result.ratio[0, i, j]), 8),
                         excluded_ratio=round(float(ratio[0]), 8),
                         original_z=round(float(result.score[0, i, j]), 6),
                         excluded_z=round(float(score[0]), 6), excluded_z_tv=round(float(score[1]), 6),
                         scorable=int(available), passes_scores=int(available and passes(score, ratio))))
    print(name, "missing the score thresholds", len(rows), "cross after withholding",
          sum(row["passes_scores"] for row in rows), flush=True)
    return rows


def main(snp):
    panel = original("pacific", snp)
    groups, _ = references("pacific", {r["genetic_id"]: r for r in panel.rows})
    rows = study(panel, "pooled", ROOT/"work/pacific.moments.npz", groups["known"])
    for period in PERIODS:
        rows.extend(study(separate(period, snp), period, cache(period), groups["known"]))
    write(REPORT/"withheld_pairs.tsv", rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    main(cli.parse_args().snp)
