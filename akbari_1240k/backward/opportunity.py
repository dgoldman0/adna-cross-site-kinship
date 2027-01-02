"""All-intermediate check of repeat opportunities against every other matched substitute."""

import multiprocessing as mp
import os
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

import extend
from neighbors import Eligibility
from records_io import RESULT, W, read, save, versions


def disjoint(seeds):
    return any(partners[x].isdisjoint(partners[y]) for x, y in combinations(seeds, 2))


def score(indices, pos, mid):
    calls = np.ascontiguousarray(raw[pos].T)
    q, t, c = extend.freq[0, pos], tv[pos].astype(float), cm[pos]
    passed = extend.evaluate(calls, indices, q, t, c, (pos < mid).sum())[:, 0] == 4
    if passed.any():
        passed[passed] = extend.sensitivity(calls, indices[passed], q, t, c, pos, mid)
    return passed


def window(key):
    lo, mid, hi = bounds[key]
    with np.load(W / "direct" / (key + ".npz")) as z:
        masks = np.unpackbits(z["masks"], axis=2, count=len(ids), bitorder="little").view(bool)
        seeds = z["indices"]
        targets = {int(s): np.flatnonzero(b & ~c) for s, (_, b, c) in zip(seeds, masks)}
    by = defaultdict(list)
    for r in read(W / "direct" / (key + ".tsv")):
        if int(r["local"]):
            by[int(r["row"])].append(int(r["seed"]))
    candidates = []
    for a, starts in by.items():
        if len(starts) < 2 or el.block[a] < 0:
            continue
        offered = defaultdict(list)
        for s in starts:
            b = targets[s]
            for dest in b[el.include(a, b)]:
                offered[int(dest)].append(s)
        for j, pool in offered.items():
            if len(pool) >= 2:
                candidates.append((a, j, pool))
    if not candidates:
        return {}, []
    # Put the observed person first. The same ordered substitutes apply to both masks.
    batch = []
    offsets = [0]
    for a, j, _ in candidates:
        batch.append((a, j))
        batch.extend((x, j) for x in blocks[el.block[a]] if x != a)
        offsets.append(len(batch))
    pairs = np.array(batch, "i4")
    passes = np.zeros(len(pairs), np.uint8)
    for mask in range(2):
        use = np.repeat(
            [any(grid[s] == mask for s in p) for _, _, p in candidates], np.diff(offsets)
        )
        if use.any():
            pos = np.flatnonzero(outside[mask][lo:hi]) + lo
            passes[use] |= score(pairs[use], pos, mid).astype("u1") << mask
    stats = defaultdict(Counter)
    detail = []
    for (a, j, pool), l, h in zip(candidates, offsets, offsets[1:]):
        c = stats[a]
        c["offers"] += 1
        c["disjoint_offers"] += int(disjoint(pool))
        survived = {}
        for m in set(passes[l:h]):
            keep = [s for s in pool if m & (1 << grid[s])]
            survived[m] = (len(keep) >= 2, disjoint(keep))
        found, separate = survived[passes[l]]
        n = sum(int(survived[m][0]) for m in passes[l + 1 : h])
        d = sum(int(survived[m][1]) for m in passes[l + 1 : h])
        c.update(repeats=int(found), disjoint=int(separate), peer_total=n, peer_disjoint=d)
        if found:
            detail.append(
                dict(
                    window=key,
                    intermediate=ids[a],
                    target=ids[j],
                    offered=len(pool),
                    disjoint=int(separate),
                    substitutes=h - l - 1,
                    repeats=n,
                    disjoint_repeats=d,
                )
            )
    return dict(stats), detail


def main(exclude_all=False):
    global el, blocks, raw, ids, partners, grid, outside, bounds, tv, cm
    versions()
    roster = read(RESULT / "roster.tsv")
    ids = [r["id"] for r in roster]
    el = Eligibility(roster, [int(r["block"]) for r in read(RESULT / "blocks.tsv")])
    blocks = defaultdict(list)
    for i, b in enumerate(el.block):
        if b >= 0:
            blocks[b].append(i)
    starts = read(W / "starts.tsv")
    partners = [{s["a"], s["b"]} for s in starts]
    grid = [int(exclude_all or "G" in s["grid"]) for s in starts]
    bounds = {
        r["window"]: tuple(int(r[k]) for k in ("left", "mid", "right"))
        for r in read(RESULT / "windows.tsv")
    }
    extend.lib = extend.load_lib()
    raw = np.load(W / "raw.npy", mmap_mode="r")
    f = np.load(W / "freq.npz")
    extend.freq = f["q"]
    regions = list(f["regions"])
    extend.regions = np.array([regions.index(r["region"]) for r in roster])
    outside = [f["valid"] & ~f[k] for k in ("union", "three")]
    axis = np.load(W / "axis.npz")
    tv, cm = axis["tv"], axis["cm"]
    totals = defaultdict(Counter)
    detail = []
    with mp.get_context("fork").Pool(int(os.environ.get("WORKERS", "10"))) as pool:
        keys = sorted(p.stem for p in (W / "direct").glob("W*.npz"))
        for stats, rows in pool.imap_unordered(window, keys):
            for i, c in stats.items():
                totals[i].update(c)
            detail.extend(rows)
    for k in keys:
        for row in read(W / "direct" / (k + ".tsv")):
            totals[int(row["row"])].update(direct=1, regional=int(row["local"]))
    prefix = "union_" if exclude_all else ""
    assert sum(c["repeats"] for c in totals.values()) == len(detail)
    if not exclude_all:
        assert len(detail) == 2774 and sum(c["disjoint"] for c in totals.values()) == 531
    save(
        RESULT / (prefix + "repeat_controls.tsv"),
        sorted(detail, key=lambda r: (r["window"], r["intermediate"], r["target"])),
    )
    rows = []
    for i, h in enumerate(ids):
        c = totals[i]
        n = max(0, len(blocks[el.block[i]]) - 1)
        rows.append(
            dict(
                intermediate=h,
                direct=c["direct"],
                regional=c["regional"],
                substitutes=n,
                opportunities=c["offers"],
                observed=c["repeats"],
                mean=round(c["peer_total"] / n, 6) if n else "NA",
                disjoint_opportunities=c["disjoint_offers"],
                disjoint=c["disjoint"],
                disjoint_mean=round(c["peer_disjoint"] / n, 6) if n else "NA",
            )
        )
    rows.sort(key=lambda r: (-r["observed"], -r["disjoint"], r["intermediate"]))
    save(RESULT / (prefix + "intermediates.tsv"), rows)
    print("Opportunities", sum(c["offers"] for c in totals.values()), "examples", rows[:2])


if __name__ == "__main__":
    main()
