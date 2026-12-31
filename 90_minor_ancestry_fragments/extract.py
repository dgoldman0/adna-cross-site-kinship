"""Reconstruct the Atlas observations, histories and known-interval experiments."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import multiprocessing as mp
from pathlib import Path
import sys
from time import monotonic

import numpy as np

from fragments import (DESIGN, FRACTIONS, GROUPS, HIGH, PAIRS, PRIOR, REPEATS, ROOT, VIEWS,
                       circular_sums, digest, extent, participants, read, require, starts, weak, write)

sys.path.insert(0, str(PRIOR))
import prepare as previous
from pattern_atlas.adapters.discovery import unpack_dosage
from pattern_atlas.models.recognition import (
    em_frequency_subset, extract_rare_clusters, fit_rare_cluster, polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws

STATE = {}
CLOCK = monotonic()


def log(*args):
    print(f"{monotonic()-CLOCK:.2f}s", *args, flush=True)


def prepare(args):
    require(digest(ROOT/"DESIGN.md") == DESIGN, "Design drift")
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    args.work.mkdir(parents=True, exist_ok=False)
    pins = {"study89_inputs": "860d19233bbc0520054a966e1137aa87d36d5e4c8ef7e81ed8689ff6ea344906",
            "study89_roster": "a0a89676d430892023179fdfc035e08968d5c7280f501dae3646219aa2618db1",
            "study89_states": "7ed4ab0fc08a57bbc86bcb6c80d0ae3780d43abfae74491e1be2ac7dd346a1ce"}
    for k, value in pins.items():
        require(digest(PRIOR/"outputs"/(k.split("_")[1]+".tsv")) == value, k)
    prior = {r["input"]: r["sha256"] for r in read(PRIOR/"outputs/inputs.tsv")}
    for file in ("profiles.py", "prepare.py", "DESIGN.md"):
        require(digest(PRIOR/file) == prior[file], file)
        pins["study89_"+file] = prior[file]
    cat, rows, census, meta = previous.inputs(args)
    for key, val in meta["pins"].items():
        require(val == prior[key], key)
        pins[key] = val
    data = previous.roster(cat, rows, args.release)
    roster = read(PRIOR/"outputs/roster.tsv")
    for key in ("role", "site", "master", "region", "country", "treatment"):
        require(data[key].tolist() == [r[key] for r in roster], key)
    require(data["genetic"].tolist() == [r["assay_id"] for r in roster], "Assay mismatch")
    users, histories, back = participants(roster)
    previous.local_models(cat, rows, census, data)
    expected = [set(r["observed_states"].split(",")) - {"."} for r in roster]
    require(all(set(data["keys"][h]) == e for h, e in zip(data["hit"], expected, strict=True)),
            "Carrier mismatch")
    keys = {k: t for t, k in enumerate(data["keys"])}
    clusters = sorted(extract_rare_clusters(cat.store), key=lambda cl: cl.cluster_id)
    all_cols = [int(k) for cl in clusters for k in cl.cols]
    require(len(clusters) == 3131 and len(all_cols) == len(set(all_cols)) == 8425, "Dictionary")
    donors = np.array([u["row"] for u in users])
    hosts = np.random.default_rng([9001, 0]).choice(back, size=(len(users), REPEATS))
    times = data["period"]
    history = np.flatnonzero(data["role"] == "history")
    idx = {p: np.array([i for i, u in enumerate(users) if u["pair"] == p]) for p in PAIRS}
    STATE.update(cat=cat, rows=rows, data=data, keys=keys, clusters=clusters, users=users,
                 donors=donors, hosts=hosts, history=history, groups={k: np.array(v) for k, v in histories.items()},
                 idx=idx, times=times, work=args.work)
    write(out/"donors.tsv", users)
    write(out/"sources.tsv", (dict(pair=p, side=side, country=country, region=region,
                                  people=len(histories[p, side]),
                                  sites=len(set(data["site"][histories[p, side]])),
                                  history_rows=",".join(map(str, histories[p, side])))
                             for (country, region), (p, side) in GROUPS.items()))
    write(out/"versions.tsv", (dict(package=k, version=v) for k, v in sorted(meta["runtime"].items())))
    for f in ("DESIGN.md", "fragments.py", "extract.py"):
        pins[f] = digest(ROOT/f)
    pins["background_draws"] = sha256(hosts.astype("<i8").tobytes()).hexdigest()
    write(out/"inputs.tsv", (dict(input=k, sha256=v) for k, v in sorted(pins.items())))
    log(len(users), "donors. All archived calls matched.")


def proportions(x):
    n = (x >= 0).sum(axis=0)
    return n, (x == 1).sum(axis=0)/np.maximum(n, 1)


def smooth(n, freq, prior):
    return (n*freq + 20*prior)/(n+20)


def alleles(x, pooled, a, b):
    n1, f1 = proportions(x[a])
    n2, f2 = proportions(x[b])
    u = np.clip(smooth(n1, f1, pooled), .005, .995)
    v = np.clip(smooth(n2, f2, pooled), .005, .995)
    return np.log(u/v), np.log((1-u)/(1-v)), np.minimum(n1, n2)


def allele_scores(obs, params):
    return np.where(obs == 1, params[0], np.where(obs == 0, params[1], 0.))


def common(c, start, cm, cols, rare, bounds):
    cat, rows = STATE["cat"], STATE["rows"]
    keep = ~np.isin(cols, rare)
    cm, cols = cm[keep], cols[keep]
    ref = cat.cohort.panel_rows[cat.cohort.reference]
    n, freq = proportions(single_draws(unpack_dosage(cat.packed, ref, cols)))
    keep = (n >= .4*len(ref)) & (np.minimum(freq, 1-freq) >= .05)
    cm, cols = cm[keep], cols[keep]
    order = np.argsort(cm, kind="stable")
    cm, cols = cm[order], cols[order]
    coords = (cm-bounds[0])/(bounds[1]-bounds[0])
    # The endpoints represent different positions. Keep the terminal one just inside the map.
    coords = np.minimum(coords, np.nextafter(1., 0.))
    obs = single_draws(unpack_dosage(cat.packed, cat.cohort.panel_rows[rows], cols))
    _, pooled = proportions(obs[STATE["history"]])
    scores = np.zeros((len(FRACTIONS), *start.shape))
    measured = np.zeros(scores.shape, dtype=np.int32)
    for p, ix in STATE["idx"].items():
        pars = alleles(obs, pooled, STATE["groups"][p, 1], STATE["groups"][p, -1])
        x = obs[STATE["donors"][ix]]
        values = allele_scores(x, pars)
        use = pars[2] >= 10
        for k, f in enumerate(FRACTIONS):
            scores[k, ix] = circular_sums(values[:, use], coords[use], start[ix], 2*f)
            measured[k, ix] = np.rint(circular_sums((x[:, use] >= 0), coords[use], start[ix], 2*f))
    return scores, measured, cols


def rates(x, model, regional):
    pool = em_frequency_subset(x[STATE["history"]], model)
    has_data = (x >= 0).any(axis=1)
    table = {}
    for group, ix in STATE["groups"].items():
        for period in (range(-1, 5) if regional else (-1,)):
            sub = ix if period < 0 else ix[STATE["times"][ix] == period]
            n = int(has_data[sub].sum())
            freq = smooth(n, em_frequency_subset(x[sub], model), pool) if n >= 10 else np.full_like(pool, np.nan)
            table[group, period] = (n, freq)
    return table


def call(draws, model):
    passed = (((draws >= 0).sum(axis=1)*2 >= draws.shape[1]) & ((draws == 1).sum(axis=1) >= 2))
    hit = np.zeros((len(draws), model.n_states-1), dtype=bool)
    if passed.any():
        hit[passed] = two_copy_carrier_posterior(draws[passed], model) >= .8
    return hit


def record(arr, view, active, raw, dist):
    if not active.any():
        return
    w = np.where(weak(raw), raw, 0.)
    for t, frac in enumerate(FRACTIONS):
        inside = active & (dist <= 2*frac)
        arr[view+"_any"][t] |= inside
        arr[view+"_strong"][t] |= inside & (abs(raw) >= HIGH)
        current = arr[view+"_weak"][t]
        use = inside & (abs(w) > abs(current))
        np.copyto(current, np.broadcast_to(w, use.shape), where=use)


def chromosome(c):
    s = STATE
    cat, donors = s["cat"], s["donors"]
    start = starts(c, len(donors))
    shape = (len(FRACTIONS), *start.shape)
    clusters = [cl for cl in s["clusters"] if cl.chrom == c]
    rare = np.concatenate([cl.cols for cl in clusters])
    cm, cols = cat.tv[c]
    bounds = float(cm.min()), float(cm.max())
    require(set(rare) <= set(cols), "Non-transversion")
    rng = np.random.default_rng([9001, c, 1])
    arr = {}
    for view in VIEWS[:-1]:
        for name in ("any", "strong", "weak"):
            arr[view+"_"+name] = np.zeros(shape, dtype=float if name == "weak" else bool)
    events = []
    seen, total = 0, 0
    for cl in clusters:
        values = unpack_dosage(cat.packed, cat.cohort.panel_rows, cl.cols)
        draws = polarize_minor_draws(single_draws(values), cl.minor_draws)
        model = fit_rare_cluster(draws[cat.cohort.catalog], cl.p_ref_minor, max_k=2)
        x = draws[s["rows"]]
        sample = x[donors]
        hit = call(sample, model)
        keys = [cl.cluster_id+":h"+str(k+1) for k in range(hit.shape[1])]
        total += len(keys)
        regional = any(key in s["keys"] for key in keys)
        if regional:
            choose = rng.random((*start.shape, cl.n_markers)) < .5
            mixed = np.where(choose, sample[:, None, :], x[s["hosts"]])
            mixhit = call(mixed.reshape(-1, cl.n_markers), model).reshape(*start.shape, -1)
        elif not hit.any():
            continue
        lo = (cl.start_cm-bounds[0])/(bounds[1]-bounds[0])
        hi = (cl.end_cm-bounds[0])/(bounds[1]-bounds[0])
        require(0 <= lo <= hi <= 1, "Off-map interval")
        dist = extent(start, lo, hi)
        freq = rates(x, model, regional)
        _, prior = proportions(x[s["history"]])
        params = {}
        for j, key in enumerate(keys):
            primary = key in s["keys"]
            if primary:
                seen += 1
                require(np.array_equal(hit[:, j], s["data"]["hit"][donors, s["keys"][key]]),
                        "Regional state mismatch")
            raw = np.full(len(donors), np.nan)
            for p, ix in s["idx"].items():
                n1, f1 = freq[(p, 1), -1]
                n2, f2 = freq[(p, -1), -1]
                if min(n1, n2) >= 10:
                    raw[ix] = np.log(max(1e-6, f1[j])/max(1e-6, f2[j]))
            for u in np.flatnonzero(hit[:, j]):
                row = s["users"][u]
                p = row["pair"]
                n1, f1 = freq[(p, 1), -1]
                n2, f2 = freq[(p, -1), -1]
                if p not in params:
                    params[p] = alleles(x, prior, s["groups"][p, 1], s["groups"][p, -1])
                snp = allele_scores(sample[u], params[p]).sum()
                when = np.nan
                if primary:
                    t = s["times"][donors[u]]
                    a, v = freq[(p, 1), t]
                    b, z = freq[(p, -1), t]
                    if min(a, b) >= 10:
                        when = np.log(max(v[j], 1e-6)/max(z[j], 1e-6))
                events.append(dict(row=row["row"], state=key, regional=int(primary), chrom=c,
                                   lo=cl.start_cm, hi=cl.end_cm, positions=cl.n_markers,
                                   observed=int((sample[u] >= 0).sum()), minor=int((sample[u] == 1).sum()),
                                   n_first=n1, n_second=n2, first=f1[j], second=f2[j],
                                   score=raw[u], period_score=when, variants=snp))
            record(arr, "all_clusters", hit[:, j, None], raw[:, None], dist)
            if primary:
                for view, active in (("regional", hit[:, j, None]), ("mixed", mixhit[:, :, j]),
                                     ("retained", mixhit[:, :, j] & hit[:, j, None])):
                    record(arr, view, active, raw[:, None], dist)
    arr["common"], arr["measured"], common_cols = common(c, start, cm, cols, rare, bounds)
    file = s["work"]/f"chr{c:02d}.npz"
    np.savez_compressed(file, **arr)
    info = dict(chrom=c, start_cm=bounds[0], end_cm=bounds[1], rare_cols=len(rare),
                clusters=len(clusters), states=total, regional=seen, common_cols=len(common_cols),
                common_sha256=sha256(common_cols.astype("<i8").tobytes()).hexdigest(),
                starts_sha256=sha256(start.astype("<f8").tobytes()).hexdigest(), archive=digest(file))
    log(c, len(events), "observations")
    return info, events


def main():
    parser = argparse.ArgumentParser()
    for key in ("release", "store", "panel", "census", "out", "work"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    require(1 <= args.workers <= 16, "Worker count")
    prepare(args)
    with ProcessPoolExecutor(args.workers, mp_context=mp.get_context("fork")) as pool:
        output = list(pool.map(chromosome, range(1, 23)))
    require(sum(i["regional"] for i, events in output) == 93, "Missing regional state")
    write(args.out/"chromosomes.tsv", (i for i, events in output))
    write(args.out/"events.tsv", (e for i, events in output for e in events))
    log("Completed", sum(len(e) for i, e in output), "observations")


if __name__ == "__main__":
    main()
