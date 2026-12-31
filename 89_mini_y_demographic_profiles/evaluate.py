"""Study 89. Fit calibration-site models and evaluate disjoint historical pairs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

from profiles import (
    AppendRidge, CENSUS, DESIGN, EPOCHS, ROOT, SCALES, comparisons, concordance,
    fit_ridge, groups, normalize, pairs, rank_weights, require, save, sha, weights,
)

FOLDS = ("odd", "even")  # predictors, always scoring the opposite set
MODELS = ("ancestry", "variants", "baseline", "place", "history", "raw_profile")
PERMS = 999
WORK = None


def load(folder):
    meta = json.loads((folder/"input.json").read_bytes())
    pins = meta["pins"]
    require(sha(folder/"study.npz") == pins["prepared"] and pins["mini_y_summary"] == CENSUS,
            "Study input changed")
    require(sha(ROOT/"DESIGN.md") == DESIGN, "Design changed")
    for file in ("prepare.py", "profiles.py"):
        require(sha(ROOT/file) == pins[file], "Preparation source changed")
    with np.load(folder/"study.npz", allow_pickle=False) as f:
        d = dict(f)
    require(d["hit"].shape == (8586, 93), "Wrong cohort")
    for i, a in enumerate(("history", "calibration", "evaluation")):
        for b in ("history", "calibration", "evaluation")[:i]:
            require(not set(d["site"][d["role"] == a]) & set(d["site"][d["role"] == b]),
                    "Site leakage")
    return d, meta


def distributions(d, index):
    n = len(d["keys"])
    peak_labels, peak = np.unique(d["peak"], return_inverse=True)
    w = weights(d["hit"][index], d["chrom"])
    minor = d["variant"][index] == 1
    sw = weights(minor, d["snp_chr"])
    peak_w = w @ np.eye(len(peak_labels))[peak]
    state = [d[k+"_mass"][:n] for k in SCALES]
    alleles = [sw @ d[k+"_mass"][n:] for k in SCALES[:2]]
    freq = np.log(np.maximum(d["pooled"], 1e-6))
    # Observed counts and mean log frequencies are person-level nuisance terms.
    extras = np.column_stack([d["hit"][index].sum(axis=1), d["breadth"][index],
                              normalize(d["hit"][index]) @ freq[:n], minor.sum(axis=1),
                              normalize(minor) @ freq[n:]])
    return w, peak_w, state, alleles, extras, minor


def matrix(p):
    v = np.sqrt(p)
    return v @ v.T


def feature_pair(v, i, j):
    return [(v[i]+v[j])*.5, abs(v[i]-v[j])]


def prepare_models(d, minimum):
    train, test = [pairs(d, r, minimum) for r in ("calibration", "evaluation")]
    n = len(train[0])
    i, j = np.r_[train[0], test[0]], np.r_[train[1], test[1]]
    index, inverse = np.unique(np.r_[i, j], return_inverse=True)
    a, b = np.split(inverse, 2)
    w, peak, mass, snps, extra, minor = distributions(d, index)
    require(n >= 1 and len(i) > n, "No calibration or evaluation pairs")
    require(np.allclose(w.sum(axis=1), 1) and np.allclose(peak.sum(axis=1), 1),
            "Invalid personal profile")
    scores = [matrix(w @ x)[a, b] for x in mass]
    history = np.column_stack(scores[:2])
    place = np.column_stack(scores[2:])
    common_minor = matrix(minor.astype(float))[a, b]
    snp_features = [*feature_pair(extra, a, b), common_minor, *(matrix(v)[a, b] for v in snps)]
    peak_score = matrix(peak)[a, b]
    u, v = d["local"][i], d["local"][j]
    require(min(u.min(), v.min()) >= 0, "Carrier missing from prepared scores")
    gap = d["first"][i] - d["last"][j]
    models, folds = [], []
    for f in range(2):
        truth = d["genetic_score"][1-f, u, v]
        pc, cov = d["pc"][f], d["coverage"][f]
        ancestry = [d["genetic_score"][f, u, v], pc[u]*pc[v], abs(pc[u]-pc[v]),
                    *feature_pair(cov, u, v), d["overlap"][f, u, v],
                    d["assay"][i] == d["assay"][j], np.log(gap)]
        base = np.column_stack(ancestry + snp_features + [peak_score])
        ridge = AppendRidge(base[:n], truth[:n], base[n:])
        models.append(ridge)
        predictions = {"truth": truth[n:]}
        for name, features in (("ancestry", ancestry), ("variants", ancestry+snp_features)):
            x = np.column_stack(features)
            predictions[name] = fit_ridge(x[:n], truth[:n], x[n:])
        predictions.update(baseline=ridge.original, place=ridge.predict(place[:n], place[n:]),
                           history=ridge.predict(history[:n], history[n:]),
                           raw_profile=history[n:].mean(axis=1))
        full = np.column_stack([base, history])
        direct = fit_ridge(full[:n], truth[:n], full[n:])
        require(np.allclose(direct, predictions["history"], atol=1e-10, rtol=0),
                "Inconsistent ridge predictions")
        folds.append(predictions)
    context = (w, mass[:2], a, b, models, n)
    ii, jj = test[:2]
    flags = {
        "reciprocal": ((~d["hit"][ii] | d["negative"][jj]).all(axis=1) &
                       (~d["hit"][jj] | d["negative"][ii]).all(axis=1)),
        "different_peaks": peak_score[n:] == 0,
        "within_region": d["region"][ii] == d["region"][jj],
    }
    return train, test, folds, flags, context, history[n:], peak_score[n:]


def rank(d, i, j, pred, mask, geography=False):
    k = np.flatnonzero(mask)
    x, y = i[k], j[k]
    truth = pred["truth"]
    if geography:
        country = d["country"]
        ok = ~np.isin(country, ("", "..", "NA", "Unknown"))
        k = k[ok[x] & ok[y]]
        x, y = i[k], j[k]
        truth = (country[i] == country[j]).astype(float)
    left, right, owners = comparisons(x, y, d["site"], truth[k])
    left, right = k[left], k[right]
    q, inv, counts = np.unique(owners, return_inverse=True, return_counts=True)
    candidates = np.unique(np.r_[j[left], j[right]])
    summary = dict(pairs=len(k), queries=len(q), later_sites=len(set(d["site"][q])),
                   earlier_people=len(candidates), earlier_sites=len(set(d["site"][candidates])),
                   comparisons=len(left))
    weights_ = rank_weights(owners, d["site"])
    rows = [dict(query=int(t), site=d["site"][t], candidates=int((x == t).sum()),
                 candidate_sites=len(set(d["site"][y[x == t]])), comparisons=int(count))
            for t, count in zip(q, counts)]
    for name in MODELS:
        wins = concordance(pred[name], truth, left, right)
        summary[name] = np.sum(weights_*wins) if len(q) else np.nan
        for row, value in zip(rows, np.bincount(inv, weights=wins)/counts):
            row[name] = value
    summary["gain"] = summary["history"] - summary["baseline"]
    return summary, rows, (left, right, weights_, truth)


def averaged(results):
    return {key: (x+results[1][key])*.5 for key, x in results[0].items()}


def evaluate(d, test, folds, flags, minimum, out):
    i, j = test[:2]
    summaries, queries, primary = [], [], []
    masks = {"main" if minimum == 2 else "one_or_more": np.ones(len(i), bool)}
    if minimum == 2:
        masks.update(flags)
        masks["country_target"] = masks["main"]
    for name, mask in masks.items():
        results = []
        for f, pred in enumerate(folds):
            s, rows, r = rank(d, i, j, pred, mask, geography=name == "country_target")
            if name == "main":
                primary.append(r)
            summaries.append(dict(comparison=name, predictors=FOLDS[f], **s))
            results.append(s)
            for row in rows:
                queries.append(dict(comparison=name, predictors=FOLDS[f], **row))
        summaries.append(dict(comparison=name, predictors="average", **averaged(results)))
    return summaries, queries, primary


def omit_sites(d, test, folds):
    i, j = test[:2]
    for site in sorted(set(d["site"][np.r_[i, j]])):
        mask = (d["site"][i] != site) & (d["site"][j] != site)
        result = averaged([rank(d, i, j, f, mask)[0] for f in folds])
        yield dict(omitted=site, **result)


def trial(order):
    context, ranks = WORK
    w, mass, i, j, models, n = context
    score = np.column_stack([matrix(w @ m[order])[i, j] for m in mass])
    statistics = []
    for model, (left, right, wt, truth) in zip(models, ranks):
        pred = model.predict(score[:n], score[n:])
        wins = concordance(pred, truth, left, right)
        statistics.append(np.sum(wt*wins))
    return statistics


def exchange(peak, rng):
    result = np.arange(len(peak))
    for label in np.unique(peak):
        keep = np.flatnonzero(peak == label)
        result[keep] = rng.permutation(keep)
    return result


def controls(d, context, ranks, primary, workers):
    global WORK
    rng = np.random.default_rng(8901)
    orders = [exchange(d["peak"], rng) for _ in range(PERMS)]
    require(all(np.array_equal(d["peak"][order], d["peak"]) for order in orders),
            "Peak changed")
    WORK = context, ranks
    try:
        actual = trial(np.arange(len(d["keys"])))
        require(abs(np.mean(actual)-primary["history"]) < 1e-10, "Observed permutation score")
        if workers == 1:
            values = list(map(trial, orders))
        else:
            with ProcessPoolExecutor(workers, mp_context=mp.get_context("fork")) as pool:
                values = list(pool.map(trial, orders, chunksize=10))
    finally:
        WORK = None
    return [dict(draw=k, odd=u, even=v, gain=(u+v)*.5-primary["baseline"])
            for k, (u, v) in enumerate(values, 1)]


def decision(primary, training, omitted, null):
    enough = (training >= 100 and primary["queries"] >= 12 and primary["later_sites"] >= 8
              and primary["earlier_sites"] >= 10)
    gains = np.array([r["gain"] for r in null])
    valid = bool(np.isfinite(primary["gain"]) and len(gains))
    tail = (1+sum(gains >= primary["gain"]-1e-12))/(1+len(gains)) if valid else np.nan
    low = np.min([o["gain"] for o in omitted]) if omitted else np.nan
    if not enough or not valid:
        result = "insufficient_support"
    elif primary["ancestry"] <= .5:
        result = "background_control_failed"
    elif primary["gain"] >= .01 and low > 0 and tail <= .05:
        result = "advantage"
    else:
        result = "advantage_not_demonstrated"
    return dict(status=result, training_pairs=training, gain=primary["gain"], min_omission=low,
                permutations=len(gains), upper_tail=tail,
                null_median=np.median(gains) if valid else np.nan,
                null_95=np.quantile(gains, .95) if valid else np.nan)


def write_roster(d, out):
    rows = []
    def list_keys(i):
        return ",".join(d["keys"][d["hit"][i]]) or "."
    for i in range(len(d["role"])):
        rows.append(dict(row=i, role=d["role"][i], master=d["master"][i], assay_id=d["genetic"][i],
                         site=d["site"][i], country=d["country"][i], region=d["region"][i],
                         assay=d["assay"][i], treatment=d["treatment"][i], first=d["first"][i],
                         last=d["last"][i], date_source=d["date_source"][i],
                         mean_ce=d["mean"][i], period=EPOCHS[int(d["period"][i])],
                         calls=int(d["hit"][i].sum()), chromosomes=d["breadth"][i],
                         observed_states=list_keys(i)))
    save(out/"roster.tsv", rows)
    save(out/"states.tsv", (
        dict(state=k, chrom=d["chrom"][t], markers=d["width"][t], peak=d["peak"][t],
             history_observed=d["total"][t], history_frequency=d["pooled"][t],
             **{r:int(d["hit"][d["role"] == r, t].sum())
                for r in ("history", "calibration", "evaluation")})
        for t, k in enumerate(d["keys"])))
    counts = []
    for role in ("history", "calibration", "evaluation", "excluded"):
        select = d["role"] == role
        for breadth in sorted(set(d["breadth"][select])):
            part = select & (d["breadth"] == breadth)
            counts.append(dict(role=role, chromosomes=breadth, people=int(part.sum()),
                               sites=len(set(d["site"][part])), calls=int(d["hit"][part].sum())))
    save(out/"abundance.tsv", counts)


def write_profiles(d, out):
    cell_rows, person_rows = [], []
    people = np.flatnonzero((d["role"] == "evaluation") & (d["breadth"] > 0))
    w = weights(d["hit"][people], d["chrom"])
    for scale in SCALES:
        cells = groups(d, scale)
        k = len(d["keys"])
        profiles = d[scale+"_mass"][:k]
        for m, label in enumerate(d["keys"]):
            for c, ((place, period), ix) in enumerate(cells.items()):
                cell_rows.append(dict(scale=scale, state=label, place=place, period=period, sample=len(ix),
                                      observed=d[scale+"_n"][m, c], strict=int(d["hit"][ix, m].sum()),
                                      frequency=d[scale+"_freq"][m, c], mass=profiles[m, c]))
        if scale.endswith("_time"):
            for i, scores in zip(people, w @ profiles):
                for pos, c in enumerate(np.argsort(-scores, kind="stable")[:3], 1):
                    place, period = list(cells)[c]
                    person_rows.append(dict(row=i, scale=scale, rank=pos, place=place,
                                            period=period, mass=scores[c]))
    save(out/"histories.tsv", cell_rows)
    save(out/"profiles.tsv", person_rows)


def write_pairs(d, test, folds, flags, history, peak):
    i, j = test[:2]
    for k, (x, y) in enumerate(zip(i, j)):
        row = dict(later=x, earlier=y, min_gap_years=d["first"][x]-d["last"][y],
                   **{s: int(t[k]) for s, t in flags.items()},
                   peak=peak[k], region_time=history[k, 0], country_time=history[k, 1])
        for b, f in enumerate(FOLDS):
            row[f+"_joint"] = d["overlap"][b, d["local"][x], d["local"][y]]
            row.update({f+"_"+key: vals[k] for key, vals in folds[b].items()})
        yield row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    require(1 <= args.workers <= 16, "Worker count")
    d, meta = load(args.input)
    print("Prepared with", meta["runtime"], "scoring numpy", np.__version__, flush=True)
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    meta["pins"].update({name: sha(ROOT/name) for name in ("DESIGN.md", "evaluate.py")})
    save(out/"inputs.tsv", (dict(input=name, sha256=digest)
                            for name, digest in sorted(meta["pins"].items())))
    save(out/"versions.tsv", (dict(package=name, version=ver)
                              for name, ver in sorted(dict(**meta["runtime"], scoring_numpy=np.__version__).items())))
    save(out/"markers.tsv", (dict(parity=fold, use=use, markers=len(d[fold+"_"+use]),
                                 columns_sha256=sha256(d[fold+"_"+use].astype("<i8").tobytes()).hexdigest())
                             for fold in FOLDS for use in ("cols", "axes")))
    write_roster(d, out)
    write_profiles(d, out)
    pool, totals, people = [], [], []
    for minimum in (2, 1):
        train, test, folds, flags, context, history, peak = prepare_models(d, minimum)
        pool.extend([train[2], test[2]])
        print("Pairs", train[2], test[2], flush=True)
        summaries, queries, ranks = evaluate(d, test, folds, flags, minimum, out)
        totals.extend(summaries)
        people.extend(queries)
        if minimum == 2:
            primary = summaries[2]
            print(primary, flush=True)
            save(out/"pairs.tsv", write_pairs(d, test, folds, flags, history, peak))
            omissions = list(omit_sites(d, test, folds))
            save(out/"omit_site.tsv", omissions)
            null = controls(d, context, ranks, primary, args.workers)
            save(out/"permutations.tsv", null)
            result = decision(primary, len(train[0]), omissions, null)
            save(out/"decision.tsv", [result])
            print(result, flush=True)
    save(out/"flow.tsv", pool)
    save(out/"rankings.tsv", totals)
    save(out/"queries.tsv", people)
    save(out/"checksums.tsv", (dict(file=f.name, sha256=sha(f))
                               for f in sorted(out.glob("*.tsv")) if f.name != "checksums.tsv"))


if __name__ == "__main__":
    main()
