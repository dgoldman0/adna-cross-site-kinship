"""Enumerate the exact pair pools once, keeping controls and transversion leads separate."""
import argparse
from collections import Counter
from pathlib import Path
import numpy as np

from fit import (COLLECTION, GRAPH, INTAKE, NQ, NR, digest, pg, read, require, versions, write)

METRICS = ("ov_all", "ov_tv", "r_all", "r_tv", "z_all", "z_tv")
FIELDS = "a b pool ov_all ov_tv r_all r_tv z_all z_tv assessable primary conservative tv_pass review".split()
STAT = ("tested", "assessable", "tv_assessable", "primary", "conservative", "tv_pass", "tv_extra", "review")


def classify(oa, ot, ra, rt, za, zt):
    ok = (oa >= 20000) & (ot >= 4000)
    primary = ok & (ra <= .975) & (za >= 4.5) & (zt >= 2.5)
    conservative = primary & (ra <= .85) & (rt <= .85)
    tv = (ot >= 4000) & (rt <= .85) & (zt >= 4.5)
    review = primary & ((ra <= .65) | (rt <= .65))
    return ok, primary, conservative, tv, review


def ranking(row):
    return (max(float(row["r_all"]), float(row["r_tv"])),
            -float(row["z_tv"]), row["a"], row["b"])


def describe(ids, arrays, i, j, pool):
    # Retain float32 decisions at the threshold and print enough digits to reproduce them.
    i, j = sorted([i, j])
    values = [m[i, j:j+1] for m in arrays]
    flags = [int(mask[0]) for mask in classify(*values)]
    a, b = sorted([ids[i], ids[j]])
    metrics = [int(x[0]) if k < 2 else float(x[0]) for k, x in enumerate(values)]
    return dict(zip(FIELDS, [a, b, pool, *metrics, *flags]))


def saved(work):
    info = read(work / "outputs/fit.tsv")[0]
    rows = read(work / "panel/panel.tsv")
    n, q = len(rows), int(info["queries"])
    require((q, n) in {(NQ, NQ + NR), (9426, 9426)}, "Unexpected pool")
    for pin in read(work / "outputs/screen_panel.tsv"):
        if pin["name"] == "panel.tsv":
            require(pin["sha256"] == digest(work / "panel/panel.tsv"), "Roster changed")
    for pin in read(work / "outputs/fit_files.tsv"):
        require(pin["sha256"] == digest(work / pin["name"]), "Saved fit changed")
    ids = [r["genetic_id"] for r in rows]
    require(len(set(ids)) == n and all(k.startswith("akbari4:") == (i < q)
                                       for i, k in enumerate(ids)), "Pool order")
    with np.load(work / "embedding.npz", allow_pickle=False) as z:
        require(z["genetic_id"].tolist() == ids, "Embedding order")
        arrays = [z[k] if k == "r_all" else np.load(work / (k + ".npy"), mmap_mode="r")
                  for k in METRICS]
    require(all(m.shape == (n, n) and m.dtype == np.float32 for m in arrays), "Incomplete fit")
    return rows, ids, arrays, q


def control_rows(registry, work, ids, arrays, joint):
    idx = {g: i for i, g in enumerate(ids)}
    if joint:
        path = registry / "releases" / COLLECTION / "context/merged/relationships.tsv"
        pins = {r["name"]:r["sha256"] for r in read(work / "outputs/inputs.tsv")}
        require(digest(path) == pins[path.name], "Control table changed")
        refs = [(r["a"], r["b"], r["relationship"]) for r in read(path) if r["release"] == GRAPH
                and r["decision"] in {"accept", "existing"} and r["relationship"] in
                {"full_sibling", "parent_child"}]
    else:
        refs = [("akbari4:I22103.AG.TW", "akbari4:I23273.AG.TW", "full_sibling")]
    result = []
    for a, b, kind in refs:
        if a in idx and b in idx:
            item = describe(ids, arrays, idx[a], idx[b], kind)
            item["eligibility"] = "assessed" if item["assessable"] else "sparse"
        else:
            item = {k: "NA" for k in FIELDS}
            item.update(a=a, b=b, pool=kind, eligibility="excluded")
        result.append(item)
    return sorted(result, key=lambda r: (r["a"], r["b"]))


def enumerate_pools(rows, ids, arrays, q):
    n = len(rows)
    focus = np.array([r["focus"] == "1" for r in rows])
    overlap = np.array([r["review_counterpart"] == "1" for r in rows])
    stats = {}
    leads, focal = [], []
    # Traversal in source order fixes the triangle even when names sort differently.
    for i in range(q):
        for lo, hi, pool in ((i+1, q, "internal"), (q, n, "historical")):
            if hi <= lo:
                continue
            data = [m[i, lo:hi] for m in arrays]
            oa, ot, ra, rt, za, zt = data
            ok, primary, strong, tv, review = classify(*data)
            require(np.all((oa >= ot) & (ot >= 0)) and
                    np.all(~ok | (np.isfinite(ra) & np.isfinite(rt) & np.isfinite(za) & np.isfinite(zt))),
                    "Impossible coverage or non-finite assessable score")
            flags = (ok, ot >= 4000, primary, strong, tv, tv & ~primary, review)

            def add(label, subset=None):
                total = stats.setdefault(label, np.zeros(len(STAT), np.int64))
                if subset is None:
                    total[0] += hi - lo
                    total[1:] += [np.count_nonzero(x) for x in flags]
                else:
                    total[0] += np.count_nonzero(subset)
                    total[1:] += [np.count_nonzero(x & subset) for x in flags]

            add(pool)
            if pool == "internal":
                added = overlap[i] | overlap[lo:hi]
                add("overlap_involved", added)
                add("common_people", ~added)
                add("focus_internal", focus[i] & focus[lo:hi])
                add("focus_other", focus[i] ^ focus[lo:hi])
            elif focus[i]:
                add("focus_historical")
            for j in np.flatnonzero(primary | tv) + lo:
                leads.append(describe(ids, arrays, i, int(j), pool))
            if pool == "internal" and focus[i]:
                for j in np.flatnonzero(focus[lo:hi]) + lo:
                    focal.append(describe(ids, arrays, i, int(j), "focus_internal"))
    result = [dict(pool=k, **dict(zip(STAT, values))) for k, values in stats.items()]
    return result, sorted(leads, key=ranking), sorted(focal, key=ranking)


def targets(leads, controls, rows, joint_leads=None, common_leads=None):
    focus = {r["genetic_id"] for r in rows if r["focus"] == "1"}
    overlap = {r["genetic_id"] for r in rows if r["review_counterpart"] == "1"}
    counts = Counter()
    selection = {}

    def take(r, category, cap):
        if counts[category] < cap:
            counts[category] += 1
            selection.setdefault((r["a"], r["b"]), []).append(category)

    for r in leads:
        if not r["primary"] or r["review"]:
            continue
        pair = r["a"], r["b"]
        if joint_leads is None:
            take(r, r["pool"], 10)
            n = len(set(pair) & focus)
            if n:
                category = "focus_internal" if n == 2 else (
                    "focus_other" if r["pool"] == "internal" else "focus_historical")
                take(r, category, 5)
        elif not overlap.intersection(pair):
            if common_leads is None and pair not in joint_leads:
                take(r, "internal_added", 5)
            if common_leads is not None and pair not in common_leads:
                take(r, "native_added", 5)
    if joint_leads is None:
        for r in controls:
            if r["eligibility"] == "assessed":
                take(r, r["pool"], 2)
    return [dict(a=a, b=b, reason=",".join(reasons)) for (a, b), reasons in selection.items()]


def primary_pairs(path):
    return {(r["a"], r["b"]) for r in read(path / "outputs/leads.tsv") if r["primary"] == "1"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--joint", type=Path)
    ap.add_argument("--common", type=Path)
    args = ap.parse_args()
    versions()
    out = args.work / "outputs"
    rows, ids, arrays, q = saved(args.work)
    require((q == NQ) == (args.joint is None), "Wrong joint comparison")
    stats, leads, focal = enumerate_pools(rows, ids, arrays, q)
    require(len(focal) == 351, "Incomplete focus comparisons")
    controls = control_rows(args.registry, args.work, ids, arrays, q == NQ)
    choices = targets(leads, controls, rows, primary_pairs(args.joint) if args.joint else None,
                      primary_pairs(args.common) if args.common else None)
    write(out / "pools.tsv", stats)
    pg.write_tsv(out / "leads.tsv", leads, FIELDS)
    write(out / "focus_internal.tsv", focal)
    write(out / "controls.tsv", controls)
    pg.write_tsv(out / "targets.tsv", choices, ["a", "b", "reason"])
    print("Comparisons", stats, "targets", len(choices), flush=True)


if __name__ == "__main__":
    main()
