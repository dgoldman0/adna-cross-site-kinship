"""Exploratory control for the Pacific comparisons surviving both frequency models."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import sys

import numpy as np

from background import DRAWS, distribution
from score import hs, load
from tables import check, pair, rows, save


def compute(prepared):
    packed, q, tv, cm, windows, seeds, people = load(prepared)
    ids = {r["person"]:i for i,r in enumerate(people)}
    local = {(r["seed"],r["person"]) for r in rows("local")}
    cells = defaultdict(lambda: [defaultdict(list), defaultdict(list)])
    for r in rows("entries"):
        i, s = ids[r["person"]], r["seed"]
        pac = bool(people[i]["family"])
        if not pac or (s,r["person"]) in local:
            cells[r["window"],r["grid"]][int(pac)][s].append(i)
    known = {(r["window"], r["a"], r["b"]) for r in rows("marker_retained")
             if r["panel"] == "interpanel"}
    outside = (q >= .05) & (q <= .95)
    outside[np.load(prepared/"both_arrays.npy")] = False
    rng = np.random.default_rng(1351)
    trials = np.zeros(DRAWS, 'i8')
    reps, checks = [], set()
    for (w, grid), (other,pac) in sorted(cells.items()):
        shared = sorted(other.keys() & pac.keys())
        if not shared:
            continue
        # Freeze the number of shared starts, randomize *which* positive
        # starts coincide, and move a seed's whole set of histories together.
        a,b = sorted(other),sorted(pac)
        hit = np.zeros((len(a),len(b)), dtype='i8')
        l,m,h = windows[w]
        loc = np.flatnonzero(outside[l:h]) + l
        split = np.searchsorted(loc,m)
        f,t = q[loc], tv[loc]
        solved = {}
        for i,j in product(range(len(a)),range(len(b))):
            for left,right in product(other[a[i]],pac[b[j]]):
                x,y = pair(left,right)
                if (x,y) not in solved:
                    a1,b1 = hs.fraction(hs.raw(packed,np.array([x,y]),loc))
                    v = hs.metrics(a1,b1,f,f,t)
                    ok = v[0] >= 100 and v[1] >= 20 and v[2] >= 3 and v[3] >= 2
                    if ok and min(hs.both(a1,b1,f,f,t,split)[:,2]) > 0:
                        ok = min(hs.fit(a1,b1,f,t,cm[loc],split)[:2]) > 0
                    else:
                        ok = False
                    solved[x,y] = bool(ok)
                if solved[x,y]:
                    hit[i,j] = 1
                    if a[i] == b[j]:
                        checks.add((w,people[x]["person"],people[y]["person"]))
        n = len(shared)
        seen = sum(int(hit[a.index(s),b.index(s)]) for s in shared)
        # Independent draws of k ordered distinct indices in each list give
        # a uniform partial bijection conditional on the observed overlap.
        def choose(k):
            if n == 1:
                return rng.integers(k, size=(DRAWS,1))
            return rng.random((DRAWS,k)).argsort(axis=1)[:, :n]
        sim = hit[choose(len(a)), choose(len(b))].sum(1)
        trials += sim
        reps.append(dict(window=w, grid=grid, other=len(a), pacific=len(b), shared=n, observed=seen,
                         expected=f"{n*hit.mean():.6f}", variable=int(sim.min()!=sim.max())))
    check(checks == known, "reserved-marker replay")
    save("bridge_cells", reps)
    save("bridge_check", [dict(distribution("conditional", "starts_with_marker_support",
                                             sum(r["observed"] for r in reps),trials),
                               shared=sum(r["shared"] for r in reps),
                               variable_starts=sum(r["shared"] for r in reps if r["variable"]))])


if __name__ == "__main__":
    compute(Path(sys.argv[1]))
