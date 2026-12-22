"""Two marker orientations on one fitted panel, always inferred in genetic order."""
import ctypes as ct
import multiprocessing as mp

import numpy as np
from adaptive_kinship import adaptive, location, segment, stability
from adaptive_kinship.stability_rules import DRAWS, MAJORITY, WIDTH, encode, frequencies, profile


class RightSelection(stability.Selection):
    """Reflect baseline and priority ranks together, restoring indices for inference."""
    def thin(self, mode, chrom, n, cm, gap, output):
        reflected = -np.ctypeslib.as_array(cm, shape=(n,))[::-1]
        count = super().thin(mode, chrom, n,
                             reflected.ctypes.data_as(ct.POINTER(ct.c_double)), gap, output)
        kept = np.ctypeslib.as_array(output, shape=(count,))
        kept[:] = n - 1 - kept[::-1]
        return count


def supported_starts(anchor, draws):
    # Coordinates are integer hundredths of a cM. The last possible start counts.
    starts = [(c, max(x, u), min(y, v)-WIDTH+1) for draw in draws for c, x, y in draw
              for d, u, v in anchor if c == d and min(y, v)-max(x, u) >= WIDTH]
    return [(c, x, y) for c, x, y, votes in profile(starts) if votes >= MAJORITY]


def common_window(left, right):
    for c, x, y in left:
        for d, u, v in right:
            if c == d and max(x, u) < min(y, v):
                start = max(x, u)
                return encode([(c, start, start + WIDTH)])
    return "-"


def direction(sampler, panel, fit, data, k):
    i, j = int(data["i"][k]), int(data["j"][k])
    values = [v for v in adaptive.profile(panel, fit, i, j) if v is not None]
    scales = fit.adjustment[:, i, j]

    def expectation(mode, chrom, start, end, indices):
        factor = data["factor"][int(mode == "tv"), k, data["index"][start:end][indices]]
        return np.ascontiguousarray(panel.hs[start:end][indices].astype(np.float32)*factor, np.float32)

    def evaluate(arm, draw):
        sampler.begin(arm, draw)
        h, tracts = segment.run_pair_hmm(
            sampler, panel.g[i], panel.g[j], panel.slices, panel.cm, panel.freq, expectation,
            panel.tv, float(scales[0]), float(scales[1]), int(fit.overlap[1, i, j]), thin=sampler.thin)
        call = adaptive.segment_disposition(h, values, data["ratio"][1, k])
        audit = location.audit(h, tracts, call)
        if not audit or not audit["joint"]:
            return []
        return [(c, x, y) for c, x, y in location.coincident(tracts) if y-x >= WIDTH]

    anchor = evaluate("forward", 0)
    if not anchor:
        return dict(baseline="none", votes="NA", window="NA"), []
    draws = []
    for draw in range(1, DRAWS+1):
        draws.append(evaluate("priority", draw))
        # The original density-control subset is not a vote.
        sampler.controls.clear()
    counts, _ = frequencies(anchor, draws)
    supported = supported_starts(anchor, draws)
    if bool(supported) != (counts["votes"] >= MAJORITY):
        raise ValueError("Full window vote mismatch")
    return dict(baseline=encode(anchor), votes=counts["votes"], window=counts["window"]), supported


def init_worker(panel, fit, data, lib, priority):
    global context
    context = panel, fit, data, lib, priority


def measure(k):
    panel, fit, data, lib, priority = context
    row, spans = {}, []
    for name, cls in (("left", stability.Selection), ("right", RightSelection)):
        result, retained = direction(cls(lib, priority), panel, fit, data, k)
        spans.append(retained)
        row.update({name+"_"+field: value for field, value in result.items()})
    row["common_window"] = common_window(*spans)
    return row


def measure_all(keys, panel, fit, data, lib, priority, workers):
    with mp.get_context("fork").Pool(workers, init_worker, (panel, fit, data, lib, priority)) as pool:
        return dict(zip(keys, pool.map(measure, keys, chunksize=1), strict=True))
