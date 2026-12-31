"""Sensitivity to excluding the whole placement whenever a strong clue exists."""
import argparse
from pathlib import Path
import numpy as np

from analyze import cubes, load
from fragments import (FRACTIONS, HIGH, PAIRS, VIEWS, balance, bootstrap, combine, complete,
                       read, require, site_table, weak, write)


def detail(folder, work):
    users, _ = load(folder)
    d = cubes(folder, work, users)
    ledger = {(r["panel"], r["fraction"], r["row"]): r for r in read(folder/"placements.tsv")}
    sign = np.array([u["side"] for u in users])[:, None, None]
    for t, f in enumerate(FRACTIONS):
        for panel in VIEWS:
            if panel == "common":
                raw = d["common"][t]
                any_strong = (abs(raw) >= HIGH).any(axis=-1)
                usable = np.where(weak(raw), raw, 0.)
            else:
                any_strong = d[panel+"_strong"][t].any(axis=-1)
                usable = d[panel+"_weak"][t]
            n, pooled, best, _ = combine(sign*usable)
            for i, person in enumerate(users):
                ok = ~any_strong[i]
                prior = ledger[panel, str(f), str(person["row"])]
                require((ok & (n[i] >= 2)).sum() == int(prior["exclusively_weak"]), "Support drift")
                mask = ok & (n[i] >= 3)
                if mask.any():
                    yield dict(fraction=f, panel=panel, row=person["row"], pair=person["pair"],
                               side=person["side"], site=person["site"], placements=int(mask.sum()),
                               pooled=float(pooled[i, mask].mean()), best=float(best[i, mask].mean()))


def summary(records):
    rng = np.random.default_rng([9001, 500])
    for f in FRACTIONS:
        for panel in VIEWS:
            group = [r for r in records if r["fraction"] == f and r["panel"] == panel]
            sites = site_table(group, ["pooled", "best"])
            for key in [*PAIRS, "balanced", "supported"]:
                rows = [r for r in group if key in ("balanced", "supported", r["pair"])]
                valid = [p for p in complete(sites, 3 if key == "supported" else 1)
                         if key in ("balanced", "supported", p)]
                counted = [r for r in rows if r["pair"] in valid]
                p, b = balance(sites, valid) if valid else (np.nan, np.nan)
                num_sites = len({r["site"] for r in counted})
                lo = hi = np.nan
                if key == "supported" and len(valid) >= 4 and num_sites >= 30:
                    boot = bootstrap(sites, valid, rng)
                    lo, hi = np.quantile(boot[:, 0]-boot[:, 1], [.025, .975])
                counts = {}
                for side, name in ((1, "first"), (-1, "second")):
                    members = [r for r in rows if r["side"] == side]
                    counts[name+"_trials"] = sum(r["placements"] for r in members)
                    counts[name+"_donors"] = len(members)
                    counts[name+"_sites"] = len({r["site"] for r in members})
                yield dict(fraction=f, panel=panel, pair=key, trials=sum(r["placements"] for r in rows),
                           donors=len(rows), **counts, pairs=len(valid), counted=len(counted),
                           sites=num_sites, pooled=p, best=b, gain=p-b, low=lo, high=hi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("tables", "work", "out"):
        parser.add_argument("--"+k, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    records = list(detail(args.tables, args.work))
    write(args.out/"all_weak_donors.tsv", records)
    write(args.out/"all_weak.tsv", summary(records))
