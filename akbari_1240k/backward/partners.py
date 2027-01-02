"""Extend the unchanged Behar–Bray start list to the held-out and additional public rows."""

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from records_io import MODERN, MP, PUBLIC, RESULT, W, protected, read, save, versions

sys.path.insert(0, str(MP / "03_blind"))
sys.path.insert(0, str(MP / "04_backward"))
import arrays
import common
import modern


def duplicates(groups, markers):
    # Even a complete row with 2% discordance could have at most this many
    # differences in any subsample. Reject only demonstrably different pairs.
    cuts = []
    for left, right, pos, first, second in markers:
        n, m = len(first), len(second)
        assert len(pos) >= 2000
        chosen = np.linspace(
            0, len(pos) - 1, min(len(pos), max(4096, int(0.22 * len(pos)))), dtype=int
        )

        def bits(g):
            y = g[:, chosen]
            return [np.packbits(x, axis=1).view("u1") for x in (y & 1, y >> 1, y < 3)]

        l, h, c = bits(first)
        l2, h2, c2 = bits(second)
        flagged = 0
        for j in range(m):
            top = j if left == right else n
            diff = ((l[:top] ^ l2[j]) | (h[:top] ^ h2[j])) & c[:top] & c2[j]
            for i in np.flatnonzero(np.bitwise_count(diff).sum(1) < 0.02 * len(pos)):
                ok = (first[i] < 3) & (second[j] < 3)
                count = int(ok.sum())
                discord = int(((first[i] != second[j]) & ok).sum())
                if count < 2000 or discord < 0.02 * count:
                    cuts.append(
                        dict(
                            prior=f"{left}{i:04}",
                            held=f"{right}{j:04}",
                            joint=count,
                            discord=discord,
                        )
                    )
                    flagged += 1
        groups[left + right] = flagged
    return cuts


def main():
    versions()
    files = {r["key"]: Path(r["path"]) for r in read(W / "sources.tsv")}
    axis = np.load(W / "axis.npz")
    tv, cm = axis["tv"], axis["cm"]
    coord, bases = axis["coord"], axis["bases"]
    valid = ~protected(axis["chrom"], axis["bp"])
    raw = {}
    union = np.load(MODERN / "both_arrays.npy")
    pilot = sorted(int(r["row"]) for r in read(files["people"]))
    meta = {r["orig_id"]: r for r in read(files["tsv"])}
    names = [s.split()[1] for s in files["fam"].read_text().splitlines()]
    kept = np.setdiff1d(np.arange(len(names)), pilot)
    assert (len(kept), len(pilot)) == (1449, 325)
    labels = {}
    for tag, ind in [("A", kept), ("P", pilot)]:
        for i, k in enumerate(ind):
            d = meta[names[k]]
            labels[f"{tag}{i:04}"] = (d["broad_group"], d["fine_pop"])
    for i, r in enumerate(read(files["labels"])):
        assert labels[f"A{i:04}"] == (r["broad"], r["population"])
    l, order, flip = arrays.match(files["bim"], coord, bases)
    assert len(l) == 155282
    g = arrays.calls(files["bed"], len(names), order, flip, np.arange(len(names)))
    raw["A"] = (l, g[kept])
    raw["P"] = (l, g[pilot])
    br = [s.split()[1] for s in files["br_fam"].read_text().splitlines()]
    keep = np.array(
        [
            br.index(r["ind_id"])
            for r in read(files["retained"])
            if r["cohort"] == "GSE23636_unrel" and r["is_ancestry_outlier"] == "False"
        ]
    )
    assert len(keep) == len(set(keep)) == 467
    b, order, flip = arrays.match(files["br_bim"], coord, bases, files["snp"])
    assert len(b) == 141028 and np.array_equal(np.union1d(l, b), union)
    raw["B"] = (b, arrays.calls(files["br_bed"], len(br), order, flip, keep))
    with np.load(PUBLIC / "shared_public/aadr_cache/tier2_matched.npz", allow_pickle=False) as z:
        raw["G"] = (z["t1_idx"], z["gh_geno"])
    for tag, label in [("B", "Bray"), ("G", "Gladstein-Hammer")]:
        for i in range(len(raw[tag][1])):
            labels[f"{tag}{i:04}"] = (label, "Ashkenazi")
    assert len(labels) == 2513
    # Assert allele, row and marker identity on all original grids.
    grids = ["AA", "AB", "BB", "AP", "BP", "PP", "AG", "BG", "PG", "GG"]

    def paired(tag):
        a, b = tag
        x, g = raw[a]
        y, h = raw[b]
        ix, i, j = np.intersect1d(x, y, return_indices=True, assume_unique=True)
        return a, b, ix, g[:, i], h[:, j]

    def original(tag):
        key = {"AP": "AA", "BP": "AB", "PP": "AA"}.get(tag, tag)
        with np.load(MODERN / (key + ".npz")) as z:
            return z["loc"], z["p"], z["g"]

    flags = {}
    cuts = duplicates(flags, (paired(tag) for tag in grids))
    save(RESULT / "modern_holds.tsv", cuts, ["prior", "held", "joint", "discord"])
    blocked = {r["held"] for r in cuts}
    assert not any(x[0] in "AB" for x in blocked)
    print("Modern holds", len(blocked), flush=True)
    windows = read(MODERN / "windows.tsv")
    by = {r["window"]: r for r in windows}
    common.OUT = MODERN
    common.WORK = W
    modern.WORK = W
    lib = modern.kernel()
    rng = np.random.default_rng(1349)
    extra = []
    baseline = read(MODERN / "all.tsv")
    records = []
    for tag in grids:
        a, b, pos, u, v = paired(tag)
        pair = a != b
        if "G" not in tag:
            loc, p, original_calls = original(tag)
            ii = np.searchsorted(pos, loc)
            assert (pos[ii] == loc).all()
            calls = np.vstack([u[:, ii], v[:, ii]]) if pair else u[:, ii].copy()
            if tag in grids[:3]:
                assert np.array_equal(original_calls, calls)
            else:
                assert a == "P" or np.array_equal(
                    calls[: len(u)], original("AB")[2][1449:] if tag == "BP" else original_calls
                )
        else:
            calls = np.vstack([u, v]) if pair else u
            p = arrays.freq(calls)
            good = (p >= 0.1) & (p <= 0.9) & valid[pos]
            loc = pos[good].astype("i8")
            p = p[good]
            calls = calls[:, good]
        ids = [f"{a}{i:04}" for i in range(len(u))] + (
            [f"{b}{j:04}" for j in range(len(v))] if pair else []
        )
        for i, name in enumerate(ids):
            if name in blocked:
                calls[i, :] = 3
        with np.load(MODERN / "map.npz") as z:
            corr = arrays.correlation(arrays.freq(calls), z["q"][loc])
        assert corr > 0.85, (tag, corr)
        # The upstream pair kernel calls a same-array comparison AA and a
        # cross-array comparison AB. Row identifiers retain the original panel.
        kind = "AB" if pair else "AA"
        np.savez(
            W / (kind + ".npz"), loc=loc, g=np.ascontiguousarray(calls), p=p, tv=tv[loc], cm=cm[loc]
        )
        modern.N = (len(u), len(v))
        t = {"labels": [dict(broad=labels[i][0], population=labels[i][1]) for i in ids]}
        inp = modern.setup(lib, t, kind, rng)
        spans = modern.spans(loc, tv[loc])
        if not spans:
            summary = inp[-1]
            summary.update(windows=0, passes=0, shift1=0, shift2=0, shift3=0)
            hits = []
            audit = dict(original=0, planted=0, trials=0)
        else:
            _, hits, audit = modern.collect(lib, kind, inp, False, rng)
            summary = inp[-1]
        taken = defaultdict(list)
        items = []
        for i, j, win, x, y, _ in sorted(hits, key=lambda r: (-min(r[3:5]), r[2], r[0], r[1])):
            w = by[win]
            used = taken[i, j, w["chrom"]]
            left = int(w["start_cm"])
            if any(abs(left - t) < 12 for t in used):
                continue
            used.append(left)
            assert ids[i] not in blocked and ids[j] not in blocked
            items.append(
                dict(
                    window=win,
                    grid=tag,
                    a=ids[i],
                    b=ids[j],
                    left_lr=x,
                    right_lr=y,
                    **{
                        key: w[key] for key in ("chrom", "start_cm", "end_cm", "start_bp", "end_bp")
                    },
                )
            )
        if tag in grids[:3]:
            key = lambda r: (r["window"], r["a"], r["b"], float(r["left_lr"]), float(r["right_lr"]))
            assert sorted(map(key, items)) == sorted(
                key(s) for s in baseline if s["grid"] == tag
            ), tag
        else:
            extra.extend(items)
        Path(W / (kind + ".npz")).replace(W / ("grid_" + tag + ".npz"))
        rec = dict(
            grid=tag,
            markers=len(loc),
            aligned=len(pos),
            corr=round(corr, 6),
            flags=flags[tag],
            **{k: v for k, v in summary.items() if k != "grid"},
            trials=audit["trials"],
            planted=audit["planted"],
            unchanged=audit["original"],
            starts=len(items),
        )
        records.append(rec)
        print(rec, flush=True)
    extra.sort(key=lambda s: (s["window"], s["grid"], s["a"], s["b"]))
    for i, r in enumerate(extra, 1):
        r["seed"] = f"E{i:06}"
    save(RESULT / "grids.tsv", records)
    save(
        RESULT / "modern.tsv",
        [
            dict(person=k, group=a, label=b, hold=int(k in blocked))
            for k, (a, b) in sorted(labels.items())
        ],
    )
    save(W / "starts.tsv", baseline + extra)
    save(RESULT / "windows.tsv", windows)
    print(len(baseline), len(extra))


if __name__ == "__main__":
    main()
