"""Disconnected routes with a common modern pair. Audit sites outside both arrays."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys
import time

import numpy as np

from background import DRAWS, distribution
from score import load, hs
from tables import check, rows, save, WORK


def cross(prepared):
    clock = time.monotonic()
    packed, q, tv, cm, windows, seeds, people = load(prepared)
    names = [r["person"] for r in people]
    index = {x:i for i,x in enumerate(names)}
    group = [r["component"] for r in people]
    connected = [int(r["size"]) > 1 for r in people]
    pac = [bool(r["family"]) for r in people]
    local = {(r["seed"], r["person"]) for r in rows("local")}
    starts = defaultdict(list)
    for r in rows("entries"):
        starts[r["seed"]].append(index[r["person"]])
    cells, cases = defaultdict(Counter), defaultdict(dict)
    sharing = []
    for s in seeds:
        seed, win = s["seed"], s["window"]
        g = sorted(starts[seed])
        cell = cells[win, s["grid"]]
        cell["total"] += 1
        cell["other"] += any(not pac[i] for i in g)
        for model in ("frozen", "retained"):
            sel = [i for i in g if model == "frozen" or not pac[i] or (seed, names[i]) in local]
            cell[model] += any(pac[i] for i in sel)
            different = len({group[i] for i in sel}) >= 2
            linked = len({group[i] for i in sel if connected[i]}) >= 2
            both = any(pac[i] for i in sel) and any(not pac[i] for i in sel)
            if different:
                sharing.append(dict(model=model, seed=seed, window=win, a=s["a"], b=s["b"],
                                    linked=int(linked), interpanel=int(both)))
            for i, j in combinations(sel, 2):
                if group[i] != group[j]:
                    cases[win].setdefault((i,j), [0, 0])[int(model == "retained")] += 1

    summaries, calibration = [], []
    for model in ("frozen", "retained"):
        rng = np.random.default_rng(1349)
        simulated = np.zeros(DRAWS, 'i8')
        movable = 0
        for cell in cells.values():
            m, n, k = cell["other"], cell["total"], cell[model]
            if 0 < m < n and 0 < k < n:
                simulated += rng.hypergeometric(m, n-m, k, size=DRAWS)
                movable += 1
            elif m and k:
                simulated += min(m, k)
        for key in ("all", "linked", "interpanel"):
            examples = [r for r in sharing if r["model"] == model and (key == "all" or r[key])]
            summaries.append(dict(model=model, components=key, starts=len(examples),
                                  participants=len({r[k] for r in examples for k in "ab"}),
                                  windows=len({r["window"] for r in examples})))
            if key == "interpanel":
                calibration.append(dict(distribution(model, "shared_starts", len(examples), simulated),
                                        cells=len(cells), variable_cells=movable))
    save("shared", summaries)
    save("exchange", calibration)
    save("shared_starts", sharing)
    print("Independent pair-window opportunities", sum(map(len,cases.values())))
    outside = (q >= .05) & (q <= .95)
    outside[np.load(prepared/"both_arrays.npy")] = False
    results, passed, ledger = defaultdict(Counter), [], []
    for win, group_cases in sorted(cases.items()):
        start, mid, end = windows[win]
        pos = np.flatnonzero(outside[start:end]) + start
        split = np.searchsorted(pos, mid)
        f, t, c = q[pos], tv[pos], cm[pos]
        pairs = sorted(group_cases)
        for k in range(0, len(pairs), 128):
            block = pairs[k:k+128]
            x, y = [hs.fraction(hs.raw(packed, np.array(side), pos)) for side in zip(*block)]
            stats = hs.metrics(x, y, f, f, t)
            for h, (i, j) in enumerate(block):
                n, nt, z, zt = stats[h, :4]
                adequate = n >= 100 and nt >= 20
                strong = adequate and z >= 3 and zt >= 2
                ok = False
                if strong:
                    half = hs.both(x[h], y[h], f, f, t, split)[:, 2]
                    if min(half) > 0:
                        gain, tg = hs.fit(x[h], y[h], f, t, c, split)[:2]
                        ok = min(gain, tg) > 0
                kind = ("interpanel" if pac[i] != pac[j] else "pacific" if pac[i] else "other")
                linked = int(connected[i] and connected[j])
                count, retained = group_cases[i,j]
                row = dict(window=win, a=names[i], b=names[j], panel=kind, linked=linked,
                           starts=count, retained=retained, adequate=int(adequate), passed=int(ok))
                ledger.append(row)
                if ok:
                    passed.append(dict(row, n=int(n), tv=int(nt), z=round(float(z), 6),
                                       ztv=round(float(zt), 6), gain=round(gain, 6), tv_gain=round(tg, 6)))
                for model in ("frozen", "retained") if retained else ("frozen",):
                    stats_ = results[model,kind,linked]
                    stats_.update(dict(tried=1, adequate=int(adequate), scores=int(strong), passed=int(ok)))
    save("marker_trials", ledger, folder=WORK)
    save("marker_pass", passed, list(ledger[0]) + ["n", "tv", "z", "ztv", "gain", "tv_gain"], folder=WORK)
    save("markers", [dict(model=m, panel=p, linked=l, **v)
                     for (m,p,l), v in sorted(results.items())])
    check(sum(v["tried"] for (m,_,_),v in results.items() if m == "frozen") == len(ledger),
          "marker opportunities")
    print("Passed", len(passed), "seconds", round(time.monotonic()-clock,1))


if __name__ == "__main__":
    cross(Path(sys.argv[1]))
