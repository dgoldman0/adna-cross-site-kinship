"""Recount transfer opportunities and compare pooled and single predictions."""
import argparse
from collections import defaultdict
from pathlib import Path
from time import monotonic
import numpy as np

from fragments import (EPS, FRACTIONS, HIGH, PAIRS, REPEATS, ROOT, VIEWS, balance, bootstrap,
                       combine, complete, digest, read, require, select, site_table, weak, win, write)

METRICS = ("pooled", "best", "random_one", "variants", "gain")
PANELS = ("regional", "period", "all_clusters")


def load(out):
    pins = {r["input"]: r["sha256"] for r in read(out/"inputs.tsv")}
    for k in ("extract.py", "fragments.py", "DESIGN.md"):
        require(digest(ROOT/k) == pins[k], k)
    users = read(out/"donors.tsv")
    for r in users:
        r.update(row=int(r["row"]), side=int(r["side"]))
    events = defaultdict(list)
    for e in read(out/"events.tsv"):
        for k in ("score", "period_score", "variants"):
            e[k] = float(e[k]) if e[k] != "NA" else np.nan
        e.update(chrom=int(e["chrom"]), regional=int(e["regional"]))
        events[int(e["row"])].append(e)
    return users, events


def selected(users, events):
    for panel in PANELS:
        col = "period_score" if panel == "period" else "score"
        for person in users:
            obs = [e for e in events[person["row"]] if panel == "all_clusters" or e["regional"]]
            good = select(obs, col)
            k = len(good)
            sign = person["side"]
            res = dict(panel=panel, row=person["row"], pair=person["pair"], side=sign, site=person["site"],
                       calls=len(obs), measured=sum(int(np.isfinite(e[col])) for e in obs),
                       strong=sum(int(abs(e[col]) >= HIGH) for e in obs), weak_chrom=k,
                       states=",".join(e["state"] for e in good) or ".")
            if k:
                x = sign*np.array([e[col] for e in good])
                _, pooled, best, single = combine(x)
                variants = win(sign*sum(e["variants"] for e in good))
                res.update(pooled=float(pooled), best=float(best), random_one=float(single),
                           variants=float(variants), gain=float(pooled-best))
            else:
                res.update({k: np.nan for k in METRICS})
            yield res


def selection_table(cases):
    for panel in PANELS:
        for rule in ("two_plus", "three_plus", "two_only", "no_strong"):
            minimum = 3 if rule == "three_plus" else 2
            group = [x for x in cases if x["panel"] == panel and x["weak_chrom"] >= minimum
                     and (rule != "two_only" or x["weak_chrom"] == 2)
                     and (rule != "no_strong" or x["strong"] == 0)]
            sites = site_table(group, METRICS)
            for key in [*PAIRS, "balanced", "supported"]:
                valid = complete(sites, 3 if key == "supported" else 1)
                pairs = [p for p in valid if key in (p, "balanced", "supported")]
                subset = [x for x in group if x["pair"] == key or key in ("balanced", "supported")]
                counted = [x for x in subset if x["pair"] in pairs]
                values = balance(sites, pairs) if pairs else [np.nan]*len(METRICS)
                yield dict(panel=panel, rule=rule, pair=key, eligible=len(subset),
                           first=sum(x["side"] == 1 for x in subset), second=sum(x["side"] == -1 for x in subset),
                           pairs=len(pairs), counted=len(counted), sites=len({x["site"] for x in counted}),
                           rescued=sum(x["gain"] == 1 for x in counted),
                           lost=sum(x["gain"] == -1 for x in counted), **dict(zip(METRICS, values)))


def cubes(out, work, users):
    info = read(out/"chromosomes.tsv")
    require([int(i["chrom"]) for i in info] == list(range(1, 23)), "Missing autosome")
    arrays = {}
    for c in info:
        file = work/f"chr{int(c['chrom']):02d}.npz"
        require(digest(file) == c["archive"], file)
        with np.load(file, allow_pickle=False) as data:
            for k in data.files:
                x = data[k]
                require(x.shape == (len(FRACTIONS), len(users), REPEATS), "Unexpected shape")
                if k not in arrays:
                    arrays[k] = np.empty((*x.shape, 22), x.dtype)
                arrays[k][..., int(c["chrom"])-1] = x
    require(np.all(~arrays["retained_any"] | (arrays["mixed_any"] & arrays["regional_any"])),
            "Unobserved retained call")
    require(np.all(~arrays["regional_any"] | arrays["all_clusters_any"]), "Dictionary nesting")
    return arrays


def placement_table(users, arrays):
    sides = np.array([r["side"] for r in users])[:, None, None]
    for t, fraction in enumerate(FRACTIONS):
        for panel in VIEWS:
            if panel == "common":
                all_scores = sides*arrays["common"][t]
                measured = arrays["measured"][t]
                count = (measured > 0).sum(axis=-1)
                strong = (abs(all_scores) >= HIGH).any(axis=-1)
                x = np.where(weak(all_scores), all_scores, 0.)
                full = win(all_scores.sum(axis=-1))
                require(np.all(measured.sum(axis=-1) > 0), "No common-marker evidence")
            else:
                x = sides*arrays[panel+"_weak"][t]
                count = arrays[panel+"_any"][t].sum(axis=-1)
                strong = arrays[panel+"_strong"][t].any(axis=-1)
            n, pooled, best, single = combine(x)
            require(np.all(n <= count), "Too many weak chromosomes")
            for i, r in enumerate(users):
                w = n[i]
                row = dict(fraction=fraction, panel=panel, row=r["row"], pair=r["pair"],
                           side=r["side"], zero=int((count[i] == 0).sum()),
                           one=int((count[i] == 1).sum()), two=int((count[i] == 2).sum()),
                           three_plus=int((count[i] >= 3).sum()), strong=int(strong[i].sum()),
                           weak_one=int((w == 1).sum()), weak_two=int((w == 2).sum()),
                           weak_three_plus=int((w >= 3).sum()),
                           exclusively_weak=int(((w >= 2) & ~strong[i]).sum()))
                for m in (2, 3):
                    sel = w >= m
                    for k, val in (("pooled", pooled), ("best", best), ("single", single)):
                        row[k+str(m)] = float(val[i, sel].sum())
                row["common_wins"] = float(full[i].sum()) if panel == "common" else "."
                row["common_sites"] = int(measured[i].sum()) if panel == "common" else "."
                yield row


def placement_summary(rows, users):
    site = {r["row"]: r["site"] for r in users}
    for f in FRACTIONS:
        for panel in VIEWS:
            subset = [r for r in rows if r["fraction"] == f and r["panel"] == panel]
            for pair in [*PAIRS, "all"]:
                chosen = [r for r in subset if pair in ("all", r["pair"])]
                totals = {k: sum(r[k] for r in chosen) for k in
                          ("zero", "one", "two", "three_plus", "strong", "weak_one", "weak_two",
                           "weak_three_plus", "exclusively_weak")}
                row = dict(fraction=f, panel=panel, pair=pair, donors=len(chosen),
                           trials=len(chosen)*REPEATS, **totals)
                for m in (2, 3):
                    cases = []
                    for r in chosen:
                        n = r["weak_three_plus"] + (r["weak_two"] if m == 2 else 0)
                        if n:
                            cases.append(dict(site=site[r["row"]], pair=r["pair"], side=r["side"],
                                              pooled=r["pooled"+str(m)]/n, best=r["best"+str(m)]/n,
                                              single=r["single"+str(m)]/n))
                    fields = ("pooled", "best", "single")
                    sites = site_table(cases, fields)
                    valid = complete(sites)
                    row["donors"+str(m)] = len(cases)
                    row["pairs"+str(m)] = len(valid)
                    row["counted"+str(m)] = sum(r["pair"] in valid for r in cases)
                    vals = balance(sites, valid) if valid else [np.nan]*3
                    row.update({k+str(m): v for k, v in zip(fields, vals)})
                if panel == "common":
                    ss = site_table([dict(**r, site=site[r["row"]]) for r in chosen], ["common_wins"])
                    row["common_accuracy"] = balance(ss, complete(ss))[0]/REPEATS
                    row["mean_common_sites"] = sum(r["common_sites"] for r in chosen)/row["trials"]
                else:
                    row.update(common_accuracy=".", mean_common_sites=".")
                yield row


def positive(users, rows, summary):
    site = {r["row"]: r["site"] for r in users}
    scores = [dict(**r, site=site[r["row"]]) for r in rows
              if r["fraction"] == .10 and r["panel"] == "common"]
    sites = site_table(scores, ["common_wins"])
    require(complete(sites) == list(PAIRS), "Incomplete positive control")
    actual = float(balance(sites, list(PAIRS))[0])/REPEATS
    value, = [r["common_accuracy"] for r in summary if r["fraction"] == .1
              and r["panel"] == "common" and r["pair"] == "all"]
    require(abs(value-actual) < EPS, "Positive check")
    rng = np.random.default_rng([9001, 210])
    null = np.zeros(999)
    for p in PAIRS:
        a, b = sites[p, 1][:, 0]/REPEATS, sites[p, -1][:, 0]/REPEATS
        first = np.r_[a, 1-b]
        shuffled = np.array([rng.permutation(first) for _ in range(len(null))])
        null += (shuffled[:, :len(a)].mean(axis=1)+1-shuffled[:, len(a):].mean(axis=1))/(2*len(PAIRS))
    return actual, (1+int((null >= actual-EPS).sum()))/1000, null


def decide(cases, actual, tail):
    rng = np.random.default_rng([9001, 300])
    for panel in PANELS:
        group = [x for x in cases if x["panel"] == panel and x["weak_chrom"] >= 3]
        sites = site_table(group, METRICS)
        valid = complete(sites, 3)
        n = sum(len(v) for (p, _), v in sites.items() if p in valid)
        sufficient = len(valid) >= 4 and n >= 30
        value = balance(sites, valid) if valid else [np.nan]*len(METRICS)
        low = high = [np.nan]*3
        leave = np.nan
        if len(valid) >= 2:
            leave = min(balance(sites, [p for p in valid if p != omit])[-1] for omit in valid)
        if sufficient:
            boot = bootstrap(sites, valid, rng)
            low, high = np.quantile(boot[:, [0, -1, 3]], [.025, .975], axis=0)
        if panel != "regional":
            status = "descriptive"
        elif actual <= .5 or tail > .05:
            status = "control_failed"
        elif not sufficient:
            status = "insufficient_support"
        elif value[-1] >= .05 and leave > 0 and low[1] > 0 and low[0] > .5:
            status = "advantage"
        else:
            status = "advantage_not_demonstrated"
        yield dict(panel=panel, status=status, control=actual, upper_tail=tail, eligible=len(group),
                   pairs=len(valid), donors=sum(x["pair"] in valid for x in group), sites=n,
                   **dict(zip(METRICS, value)), min_omission=leave, accuracy_low=low[0],
                   accuracy_high=high[0], gain_low=low[1], gain_high=high[1],
                   variants_low=low[2], variants_high=high[2])


def main():
    start = monotonic()
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    folder = args.out
    users, events = load(folder)
    cases = list(selected(users, events))
    write(folder/"selected.tsv", cases)
    write(folder/"selection.tsv", selection_table(cases))
    placements = list(placement_table(users, cubes(folder, args.work, users)))
    write(folder/"placements.tsv", placements)
    summary = list(placement_summary(placements, users))
    write(folder/"coverage.tsv", summary)
    actual, tail, null = positive(users, placements, summary)
    write(folder/"control.tsv", (dict(draw=i, accuracy=v) for i, v in enumerate(null, 1)))
    decision = list(decide(cases, actual, tail))
    write(folder/"decision.tsv", decision)
    write(folder/"checksums.tsv", (dict(file=f.name, sha256=digest(f))
                                   for f in [ROOT/"analyze.py", *sorted(folder.glob("*.tsv"))]
                                   if f.name != "checksums.tsv"))
    print(decision[0], flush=True)
    print(f"Analysis took {monotonic()-start:.2f}s", flush=True)


if __name__ == "__main__":
    main()
