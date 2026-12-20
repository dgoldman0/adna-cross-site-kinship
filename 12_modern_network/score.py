"""Run the frozen direct screen and the leave-family-out sensitivity."""
from collections import Counter, defaultdict
from pathlib import Path
import sys
import time

import numpy as np

from align import raw
from tables import WORK, check, digest, read, rows, save

sys.path.insert(0, str(WORK/"04_backward"))
import common
import historical_screen as hs

common.WORK = WORK
START = time.monotonic()


def load(prepared):
    for r in rows("inputs"):
        if r["input_id"].startswith("prepared/"):
            name = r["input_id"].split("/")[1]
            check(digest(prepared/name) == r["sha256"], name)
    common.OUT = prepared
    hs.WORK = prepared
    with np.load(prepared/"map.npz") as z:
        q, tv, cm = (z[k] for k in ("q", "tv", "cm"))
    return (np.load(WORK/"calls.npy", mmap_mode="r"), q, tv, cm, hs.groups(),
            read(prepared/"all.tsv"), rows("people"))


def reference(packed, people, pac, loci):
    # Family assignments and one reference per family come from the archive.
    fam = np.array([people[i]["family"] for i in pac])
    refs = np.array([people[i]["representative"] == "1" for i in pac])
    names = list(fam[refs])
    check(len(names) == len(set(fam)) == len(set(names)) == 56, "family representatives")
    genotypes = raw(packed[pac[refs]], loci)
    n = (genotypes != 3).sum(0) - (genotypes != 3)
    genotypes[genotypes == 3] = 0
    total = genotypes.sum(0) - genotypes
    freq = total / np.maximum(1, 2*n)
    freq[n < 10] = -1.
    return freq, np.array([names.index(x) for x in fam])


def screen(prepared):
    packed, q, tv, cm, windows, seeds, people = load(prepared)
    names = [r["person"] for r in people]
    check(len(seeds) == 41315 and len({s["seed"] for s in seeds}) == len(seeds), "modern starts")
    grids = hs.modern_data()
    pac = np.array([i for i, r in enumerate(people) if r["family"]], 'i4')
    west = np.array([i for i, r in enumerate(people) if not r["family"]], 'i4')
    idx = np.arange(len(names), dtype="i4")
    loci = np.unique(np.concatenate([grid[0] for grid in grids.values()]))
    freq, family = reference(packed, people, pac, loci)
    col = np.full(len(q), -1, 'i4')
    col[loci] = np.arange(len(loci))
    # Use a neutral frequency only to obtain all resolved modern alleles.
    # Each family then gets its own 0.05–0.95 mask before testing.
    neutral = np.full_like(q, .5)
    calls = raw(packed[pac], loci)
    compiled = hs.kernel()
    v = np.empty((len(idx), 2, 7), 'f8')
    rng = np.random.default_rng(1350)
    control = defaultdict(lambda: np.zeros(4, 'i8'))
    hits, alternate = [], []
    counts = defaultdict(lambda: np.zeros((len(names), 3), 'i8'))
    original = {(r["seed"], r["id"]): r for r in read(WORK/"original.tsv")}
    anchors = {p for _, p in original}
    check(len(anchors) == 26 and len(original) == 1566, "original")
    checked = set()

    def record(table, model, subset, values, y, f, loc, a, mid, s):
        adequate, passed = hs.assess(values)
        ok = passed.all(1)
        counts[model, s["grid"]][subset] += np.column_stack((np.ones(len(ok), int),
                                                             adequate.all(1), ok))
        for j in np.flatnonzero(ok):
            i = subset[j]
            if model == "frozen":
                hist = hs.fraction(raw(packed[i], loc))
                back = f
            else:
                hist, back = y[j], f[j]
            t = hs.detail(s, names[i], values[j], a, hist, back, tv[loc], cm[loc], mid)
            if not (t["priority"] and t["balanced"]):
                continue
            if model == "frozen" and names[i] in anchors:
                key = s["seed"], names[i]
                check(key in original and all(abs(float(original[key][k]) - float(t[k])) < 1e-7
                                               for k in hs.HEADER[2:]), key)
                checked.add(key)
            table.append(dict(seed=s["seed"], window=s["window"], grid=s["grid"],
                              a=s["a"], b=s["b"], chrom=s["chrom"], person=names[i],
                              minimum_z=min(t["left_z"], t["right_z"]),
                              minimum_tv_z=min(t["left_ztv"], t["right_ztv"]),
                              gain=t["gain"], tv_gain=t["tv_gain"],
                              peak_min=min(t["post_left"], t["post_right"])))

    for num, s in enumerate(seeds):
        loc, mid, a, p = hs.template(s, grids, windows, q)
        f, t = q[loc], tv[loc]
        compiled(len(names), packed.shape[1], len(loc), mid, packed, idx, loc, f, p, a, t.view('u1'), v)
        record(hits, "frozen", idx, v, None, f, loc, a, mid, s)
        if num % 80 == 0:
            for region, subset in [("other", west), ("pacific", pac)]:
                select = rng.choice(subset, 12, replace=False)
                y = hs.fraction(raw(packed[select], loc))
                check(np.allclose(hs.both(a, y, p, f, t, mid), v[select], atol=1e-10), s["seed"])
                planted = np.where((rng.random(y.shape) < .5) & np.isfinite(y), a, y)
                enough, passed = hs.assess(v[select])
                recovered = hs.assess(hs.both(a, planted, p, f, t, mid))[1]
                control[region, s["grid"]] += (len(select), enough.all(1).sum(),
                                               passed.all(1).sum(), recovered.all(1).sum())

        loc, mid, a, p = hs.template(s, grids, windows, neutral)
        ix = col[loc]
        back = freq[:, ix][family]
        y = hs.fraction(calls[:, ix])
        mask = (back < .05) | (back > .95)
        y[mask] = np.nan
        back[mask] = .5
        values = np.stack([hs.metrics(a[sl], y[:, sl], p[sl], back[:, sl], tv[loc[sl]])
                           for sl in (slice(None, mid), slice(mid, None))], axis=1)
        if num % 80 == 0:
            j = num // 80 % len(pac)
            check(np.allclose(hs.both(a, y[j], p, back[j], tv[loc], mid), values[j]),
                  "target-specific frequencies")
        record(alternate, "local", pac, values, y, back, loc, a, mid, s)
        if (num+1) % 5000 == 0:
            print(num+1, "windows", len(hits), "direct", len(alternate), "local",
                  round(time.monotonic()-START, 1), "s")
    check(checked == set(original), "entry reproduction")
    save("controls", [dict(panel=k, grid=g, sampled=n, adequate=e, original=o, planted=r)
                      for (k,g), (n,e,o,r) in sorted(control.items())])
    save("entries", hits)
    save("local", alternate, list(hits[0]))
    successes = Counter((m, r["grid"], r["person"]) for m, table in
                        [("frozen", hits), ("local", alternate)] for r in table)
    save("opportunities", [dict(model=m, grid=g, person=names[i], tried=n, adequate=e, both=b,
                                entries=successes[m,g,names[i]])
                           for (m,g), counts_ in sorted(counts.items())
                           for i, (n,e,b) in enumerate(counts_) if n])
    print("Verified", len(checked), "archived matches.", len(hits), "direct", len(alternate),
          "local", round(time.monotonic()-START, 1), "s")


if __name__ == "__main__":
    screen(Path(sys.argv[1]))
