"""Cross-period regional predictions. All regression folds exclude a complete early area."""

import sys

import numpy as np
from common import ARMS, CHROMS, REGIONS, W, save


def ranking(x, y):
    i, j = np.triu_indices(x.shape[1], 1)
    return 0.5 + 0.5 * np.sign(x[:, i] - x[:, j]) * np.sign(y[:, i] - y[:, j])


def fit(y, *inputs):
    x = np.stack(inputs, axis=-1)
    ans = np.empty_like(y)
    for i in range(len(y)):
        tr = np.arange(len(y)) != i
        train = x[tr].reshape(-1, len(inputs))
        target = y[tr].ravel()
        center, sd = train.mean(0), train.std(0)
        assert (sd > 0).all()
        z = (train - center) / sd
        coeff = np.linalg.solve(
            z.T @ z + np.eye(len(inputs)), z.T @ (target - target.mean())
        )
        ans[i] = target.mean() + (x[i] - center) / sd @ coeff
    return ans


def aggregate(rows):
    a = np.sum(rows, 0)
    n = int(np.sqrt(len(a) - 1))
    return int(a[0]), a[1:].reshape(n, n) / max(a[0], 1)


def raw(rawset, n, group, chrom):
    return aggregate([rawset[f"{n}_{c}_{group}"] for c in chrom])


def readout(y, obs):
    rows = []
    for name, x in obs.items():
        score = ranking(x, y)
        rows.append([name, round(score.sum(), 2), score.size, score.mean()])
    return rows


def audit(rawset):
    control = []
    matrices = []
    for n in (7, 9):
        refs = {}
        for group, chrom, k in [
            ("odd", range(1, 19, 2), "all"),
            ("even", range(2, 19, 2), "all"),
            ("all", range(1, 19), "all"),
            ("target", range(1, 19), "target"),
            ("near", range(1, 19), "near"),
            ("far", range(1, 19), "far"),
            ("targets_19_22", CHROMS, "target"),
            ("near_19_22", CHROMS, "near"),
            ("expanded_19_22", CHROMS, "expanded"),
        ]:
            count, x = raw(rawset, n, k, chrom)
            if count >= 100:
                refs[group] = x
                for i, area in enumerate(REGIONS[:n]):
                    matrices.append((n, group, count, area, ",".join(map(str, x[i]))))
        for a, b in [
            ("odd", "even"),
            ("target", "near"),
            ("target", "far"),
            ("targets_19_22", "all"),
            ("near_19_22", "all"),
            ("expanded_19_22", "all"),
            ("targets_19_22", "target"),
            ("expanded_19_22", "target"),
            ("targets_19_22", "near"),
            ("expanded_19_22", "near"),
        ]:
            if a in refs and b in refs:
                match = ranking(refs[a], refs[b])
                control.append([n, a, b, match.sum(), match.size, match.mean()])
    save("raw", "areas set sites early later_scores", matrices)
    save("controls", "areas first second agree comparisons fraction", control)
    print(*control, sep="\n", flush=True)


def totals(rawset, results, n, cs):
    values = {}
    for key in results[cs[0]]:
        if not key.startswith(f"{n}_"):
            continue
        count, x = aggregate([results[c][key] for c in cs])
        if count >= 100:
            values[key.split("_", 1)[1]] = (count, x)
    for name in ("target", "near", "expanded", "far"):
        count, x = raw(rawset, n, name, cs)
        if count >= 100:
            values["raw_" + name] = (count, x)
    return values


def predictions(y, stats, drop=None):
    def get(key):
        v = stats[key][1]
        if drop is None:
            return v
        z = np.delete(np.delete(v, drop, axis=0), drop, axis=1)
        return z - z.mean(0) - z.mean(1, keepdims=True) + z.mean()

    def blended(a, b):
        m, n = stats[a][0], stats[b][0]
        return (get(a) * m + get(b) * n) / (m + n)

    if drop is not None:
        y = np.delete(np.delete(y, drop, axis=0), drop, axis=1)
        y = y - y.mean(0) - y.mean(1, keepdims=True) + y.mean()
    pred = {
        key: get(key)
        for key in ("raw_target", "raw_near", "raw_expanded")
        if key in stats
    }
    for distance, kind in [
        ("short", "common"),
        ("long", "common"),
        ("short", "rare"),
        ("short", "joint"),
    ]:
        block = distance + "_" + kind + "_"
        if block + "include_phase" not in stats:
            continue
        primary = distance == "short" and kind == "common"
        tag = {
            "short_common_": "",
            "long_common_": "long_",
            "short_rare_": "rare_",
            "short_joint_": "joint_",
        }[block]
        if block + "available" in stats:
            pred[tag + "available"] = get(block + "available")
        for arm in ARMS:
            sub = block + arm + "_"
            label = tag + arm + "_"
            freq, ld = get(sub + "freq"), get(sub + "phase")
            pred[label + "freq"] = fit(y, freq)
            pred[label + "linked"] = fit(y, freq, ld)
            pred[label + "only"] = ld
            if arm in ("include", "omit"):
                if sub + "matched" in stats:
                    pred[label + "matched"] = get(sub + "matched")
                pred[label + "direct"] = freq
                pred[label + "corrected"] = fit(y, freq, get(sub + "residual"))
                pred[label + "unphased"] = fit(y, freq, get(sub + "unphased"))
                if primary:
                    if "raw_near" in stats:
                        pred[label + "expanded"] = blended(sub + "freq", "raw_near")
                    pred[label + "residual_only"] = get(sub + "residual")
                    # Increment from phase conditional on the unphased predictor.
                    pred[label + "both"] = fit(y, freq, get(sub + "unphased"), ld)
                if kind == "joint" and "short_rare_include_phase" in stats:
                    pred[label + "separate"] = fit(
                        y,
                        freq,
                        get("short_common_" + arm + "_phase"),
                        get("short_rare_" + arm + "_phase"),
                    )
        if primary:
            f = (get(block + "include_freq") + get(block + "omit_freq")) * 0.5
            l = (get(block + "include_phase") + get(block + "omit_phase")) * 0.5
            pred["average_freq"] = fit(y, f)
            pred["average_linked"] = fit(y, f, l)
    return y, pred


def main():
    with np.load(W / "raw_scores.npz") as z:
        rawset = dict(z)
    audit(rawset)
    if "raw" in sys.argv:
        return
    results = {}
    for c in CHROMS:
        with np.load(W / f"metrics{c}.npz") as z:
            results[c] = dict(z)
    metrics, per_area, swaps, features, other = [], [], [], [], []
    for n in (7, 9):
        count, y = raw(rawset, n, "all", range(1, 19))
        assert count >= 100
        for excluded in ["none", *CHROMS, *REGIONS[:n]]:
            cs = [c for c in CHROMS if c != excluded]
            drop = REGIONS.index(excluded) if excluded in REGIONS else None
            stats = totals(rawset, results, n, cs)
            truth, pred = predictions(y, stats, drop)
            if excluded == "none":
                for name, (support, x) in stats.items():
                    for i, area in enumerate(REGIONS[:n]):
                        features.append(
                            (n, name, support, area, ",".join(map(str, x[i])))
                        )
                for name, x in pred.items():
                    m = ranking(x, truth)
                    for i, area in enumerate(REGIONS[:n]):
                        per_area.append(
                            (
                                n,
                                name,
                                area,
                                m[i].sum(),
                                m.shape[1],
                                ",".join(map(str, x[i])),
                            )
                        )
                for group in ("target", "near"):
                    total, comparison = raw(rawset, n, group, range(1, 19))
                    if total >= 100:
                        other.extend(
                            (n, group, *line) for line in readout(comparison, pred)
                        )
            metrics.extend((n, excluded, *line) for line in readout(truth, pred))
            for name, a in pred.items():
                if "include_" not in name:
                    continue
                b = pred[name.replace("include_", "omit_")]
                sign = ranking(a, b)
                u, v = ranking(a, truth), ranking(b, truth)
                swaps.append(
                    [
                        n,
                        excluded,
                        name,
                        sign.size,
                        (1 - sign).sum(),
                        int((u > v).sum()),
                        int((v > u).sum()),
                    ]
                )
    save("metrics", "areas omitted prediction agree comparisons fraction", metrics)
    save(
        "predictions", "areas prediction early agree comparisons later_scores", per_area
    )
    save(
        "sensitivity",
        "areas omitted prediction comparisons reversals include_wins omit_wins",
        swaps,
    )
    save("features", "areas measure support early later_scores", features)
    save("criterion", "areas criterion prediction agree comparisons fraction", other)
    print("rankings", len(metrics), "panel comparisons", len(swaps))


if __name__ == "__main__":
    main()
