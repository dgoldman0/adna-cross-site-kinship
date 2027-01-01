"""Compare allele sharing in southwest captures, including alternating chromosome tests."""
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np
from adaptive_kinship.packed import unpack_dosage
from tools.markers import load_autosomal_map
from prepare import read, require, sha, versions, write


PRIMARY = (("Algeria", "Iberia"), ("Canaries", "Iberia"))
ALTERNATIVES = ("Italy", "Levant", "Nubia")
CONTRASTS = PRIMARY + tuple((a, b) for a, _ in PRIMARY for b in ALTERNATIVES) + tuple(
    (a, "Iberia") for a in ALTERNATIVES)
CONTROL = ("Algeria", "Italy", "Canaries", "Iberia")


def estimate(values, chromosomes, keep, expected):
    good = keep & np.isfinite(values)
    counts = np.bincount(chromosomes[good], minlength=23)
    sums = np.bincount(chromosomes[good], weights=values[good], minlength=23)
    use = counts > 0
    n, total = int(counts.sum()), sums.sum()
    require(n >= 10000 and use.sum() == expected, "Insufficient chromosome coverage")
    leave = (total - sums[use]) / (n - counts[use])
    se = np.sqrt((expected - 1) * np.mean((leave - leave.mean())**2))
    require(se > 0, "Degenerate jackknife")
    return dict(n_sites=n, chromosomes=expected, estimate=total/n, se=se, z=total/n/se,
                min_loco=leave.min(), max_loco=leave.max()), counts, sums


def frequency(total, count, minimum):
    return np.divide(total, count, out=np.full(count.shape, np.nan), where=count >= minimum)


def residual(means):
    """Moment order: DW, DA, BW, BA. All means must use identical sites."""
    dw, da, bw, ba = means
    require(np.all(ba > 0), "Unstable proxy contrast")
    return dw - da*bw/ba


def specificity(out, groups, people, freqs, make_group, markers):
    # With orthogonal signals of unit variance the residual recovers the second weight.
    n = np.array([1., 1., -1., -1.])
    w = np.array([1., -1., 1., -1.]) + .2*n
    for amount in (0., .1):
        d = .5*n + amount*(w-.2*n)
        require(abs(residual([x.mean() for x in (d*w, d*n, n*w, n*n)]) - amount) < 1e-12,
                "Synthetic residual")
    for group in ("Nubia", "Iberia"):
        order = sorted(groups[group], key=lambda g: (-int(people[g]["called_tv"]), g))
        for j in (0, 1):
            make_group(group + str(j), set(order[j::2]))
    make_group("known_island", groups["Canaries"] - {"CAN.005.SG"})
    delta = freqs["selected"] - freqs["others"]
    contrasts = [freqs["Nubia"+i] - freqs["Iberia"+i] for i in ("0", "1")]
    rows, blocks = [], []
    for i, (a, b) in enumerate((contrasts, contrasts[::-1])):
        for label in ("Algeria", "Canaries", "known_island"):
            w = freqs[label] - freqs["Iberia"+str(i)]
            use = markers.tv & np.isfinite(delta + a + b + w)
            chrom = markers.chrom[use]
            count = np.bincount(chrom, minlength=23)[1:]
            require(count.sum() >= 10000 and (count > 0).all(), "Insufficient sites")
            sums = np.array([np.bincount(chrom, weights=v[use], minlength=23)[1:]
                             for v in (delta*w, delta*a, b*w, b*a)])
            total = sums.sum(axis=1)
            full = total/count.sum()
            value = residual(full)
            leave = residual((total[:, None] - sums)/(count.sum() - count))
            se = np.sqrt(21*np.mean((leave-leave.mean())**2))
            identity = dict(half=i, western=label)
            rows.append(dict(**identity, sites=count.sum(), observed=full[0], predicted=full[0]-value,
                             residual=value, se=se, z=value/se, min_loco=leave.min(), max_loco=leave.max()))
            for j, (ct, (dw, da, bw, ba)) in enumerate(zip(count, sums.T), 1):
                blocks.append(dict(**identity, chrom=j, sites=ct, dw=dw, da=da, bw=bw, ba=ba))
            print("Residual", i, label, round(value, 7), "Z", round(value/se, 3))
    write(out / "specificity.tsv", rows)
    write(out / "moments.tsv", blocks)


def run(root):
    versions()
    out = root / "results"
    groups = defaultdict(set)
    for row in read(out / "groups.tsv"):
        groups[row["group"]].add(row["id"])
    source = root / "punic/markers.snp"
    markers = load_autosomal_map(source)
    with np.load(root / "data.npz", allow_pickle=False) as z:
        ids, packed = z["ids"].tolist(), z["packed"]
        require(sha(source) == z["snp"].item(), "Map disagreement")
    require(len(markers.idx) == 704968 and markers.tv.sum() == 137825, "Marker counts")
    people = {r["id"]: r for r in read(out / "people.tsv")}
    core = ("eligible", "discovery", "Algeria", "Canaries", "Iberia", *ALTERNATIVES)
    observed = sorted(set.union(*(groups[k] for k in core)))
    require(sum(len(groups[k]) for k in core) == len(observed), "Overlapping reference sets")
    idx = {g: i for i, g in enumerate(ids)}
    calls = {}
    for g in observed:
        raw = unpack_dosage(packed, [idx[g]], markers.idx)[0]
        require(not (raw == 1).any() and (raw != 3).sum() == int(people[g]["called"])
                and (raw[markers.tv] != 3).sum() == int(people[g]["called_tv"]), "Call audit: " + g)
        calls[g] = np.array([0, 0, 1, -1], np.int8)[raw]

    totals, freqs = {}, {}

    def make_group(label, members, half=False):
        groups[label] = members
        total = np.zeros(len(markers.idx), np.int16)
        count = np.zeros_like(total)
        for g in sorted(members):
            total += calls[g] == 1
            count += calls[g] >= 0
        totals[label] = (total, count)
        freqs[label] = frequency(total, count, (len(members)+1)//2 if half else 1)

    for k in core:
        make_group(k, groups[k], k == "eligible")
    for k in ("selected", "others"):
        make_group(k, groups[k], True)
    odd = markers.chrom % 2 == 1
    tv = markers.tv
    all_sites = np.ones(tv.shape, bool)
    splits = [("original_tv", "selected", "others", tv, 22),
              ("original_all", "selected", "others", all_sites, 22)]
    ranking = []
    training = freqs["discovery"] - freqs["Iberia"]
    for name, mask in (("odd", odd), ("even", ~odd)):
        scores = {}
        for g in groups["eligible"]:
            obs = calls[g]
            use = mask & tv & (obs >= 0) & np.isfinite(freqs["eligible"]) & np.isfinite(training)
            require(use.sum() >= 10000, "Sparse ranking: " + g)
            scores[g] = (np.mean((obs[use] - freqs["eligible"][use]) * training[use]), int(use.sum()))
        order = sorted(scores, key=lambda g: (-scores[g][0], g))
        top = set(order[:len(groups["selected"])])
        for rank, g in enumerate(order, start=1):
            ranking.append(dict(training=name, id=g, rank=rank, score=scores[g][0],
                                sites=scores[g][1], selected=int(g in top), original=int(g in groups["selected"])))
        make_group(name + "_top", top, True)
        make_group(name + "_rest", groups["eligible"] - top, True)
        splits.append(("train_" + name, name + "_top", name + "_rest", ~mask & tv, 11))
    write(out / "ranking.tsv", ranking)

    estimates, blocks, omissions = [], [], []

    def test(mode, quartet, mask, num):
        x, y, a, b = quartet
        identity = dict(mode=mode, x=x, y=y, a=a, b=b)
        values = (freqs[x] - freqs[y]) * (freqs[a] - freqs[b])
        stats, count, sums = estimate(values, markers.chrom, mask, num)
        estimates.append(dict(**identity, **stats))
        for chrom in np.nonzero(count)[0]:
            blocks.append(dict(**identity, chrom=chrom, sites=count[chrom], total=sums[chrom]))
        if (a, b) in PRIMARY or mode == "control":
            print(mode, *quartet, stats["n_sites"], "f4", round(stats["estimate"], 6), "Z", round(stats["z"], 2))

    test("control", CONTROL, tv, 22)
    for mode, x, y, mask, n in splits:
        for a, b in CONTRASTS:
            test(mode, (x, y, a, b), mask, n)
    for a, b in PRIMARY:
        for label in ("selected", a, b):
            total, count = totals[label]
            keep = freqs[label]
            for g in sorted(groups[label]):
                k = len(groups[label]) - 1
                obs = calls[g]
                freqs[label] = frequency(total - (obs == 1).astype(np.int16),
                                         count - (obs >= 0).astype(np.int16),
                                         (k + 1)//2 if label == "selected" else 1)
                values = (freqs["selected"] - freqs["others"]) * (freqs[a] - freqs[b])
                stats, _, _ = estimate(values, markers.chrom, tv, 22)
                omissions.append(dict(a=a, b=b, group=label, omitted=g, **stats))
            freqs[label] = keep
    write(out / "affinity.tsv", estimates)
    write(out / "chromosomes.tsv", blocks)
    write(out / "omissions.tsv", omissions)
    specificity(out, groups, people, freqs, make_group, markers)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
