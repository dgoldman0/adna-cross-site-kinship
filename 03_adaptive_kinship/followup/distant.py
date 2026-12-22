"""Select a review tier from one frozen regional fit. Never add edges to it."""
from collections import defaultdict
from math import asin, cos, radians, sin, sqrt

import numpy as np

from adaptive_kinship import adaptive, location, panels, regional, segment
from genetic_kinship import markers, model
from genetic_network.pedigrees.families import Family, lineage

from archive import CLASSES, observations, require

LADDER = (Family("unrelated", ()),) + tuple(
    Family("onlyAB", lineage("A", "B", d), (d,)) for d in range(1, 7))


def distance(a, b):
    lat, lon, y, x = [radians(float(r[k])) for r in (a, b) for k in ("lat", "lon")]
    half = sin((lat-y)/2)**2 + cos(lat)*cos(y)*sin((lon-x)/2)**2
    return 12742 * asin(sqrt(min(1, half)))


def regional_screen(panel, holds, peers):
    counts = panels.moments(panel)
    fit = adaptive.cross_fit(counts)
    adaptive.apply_quality(fit, panel.rows)
    index = {r["master_id"]: i for i, r in enumerate(panel.rows)}
    for a, b in holds:
        if a in index and b in index:
            i, j = index[a], index[b]
            fit.reason[i, j] = fit.reason[j, i] = 6
    data, _ = regional.regional_fit(panel, counts, fit, peers)
    return fit, data


def nominate(panel, fit, data):
    """Index ordinary flags once, then inspect only scorable, unflagged pairs."""
    neighbours = defaultdict(set)
    pairs = list(zip(data["i"], data["j"], strict=True))
    for k, (i, j) in enumerate(pairs):
        require(i < j and not fit.reason[i, j], "Unscorable pair in regional results")
        if data["trigger"][k]:
            neighbours[i].add(j)
            neighbours[j].add(i)
    rows = {}
    for k, (i, j) in enumerate(pairs):
        x, y = panel.rows[i], panel.rows[j]
        a, b = x["master_id"], y["master_id"]
        km = distance(x, y)
        gap = max(0, int(x["early"])-int(y["late"]), int(y["early"])-int(x["late"]))
        overlap = int(fit.overlap[0, i, j])
        z, tv = data["z"][:, k]
        triggered = bool(data["trigger"][k])
        nearby = (not triggered and x["site"] == y["site"] and km < 10 and overlap >= 100000)
        local = nearby and z >= 2.5 and tv >= 2.
        common = set() if triggered else neighbours.get(i, set()) & neighbours.get(j, set())
        rows[k] = dict(a=a, b=b, site_a=x["site"], site_b=y["site"], km=round(km, 3),
                       gap_years=gap, overlap=overlap, tv=int(fit.overlap[1, i, j]),
                       ratio=round(float(data["ratio"][0, k]), 7),
                       ratio_tv=round(float(data["ratio"][1, k]), 7),
                       z=round(float(z), 6), z_tv=round(float(tv), 6),
                       trigger=int(triggered), nearby=int(nearby), local=int(local),
                       triangle=int(bool(common)), selected=int(bool(local or common)),
                       via=",".join(sorted(panel.rows[h]["master_id"] for h in common)) or "-")
    return rows


def reverse_thin(mode, chrom, n, cm, gap, output):
    """Select from the right, then run the ordinary model in ascending map order."""
    coords = np.ctypeslib.as_array(cm, shape=(n,))
    kept = []
    last = float("inf")
    for i in range(n-1, -1, -1):
        if last-coords[i] >= gap:
            kept.append(i)
            last = coords[i]
    np.ctypeslib.as_array(output, shape=(n,))[:len(kept)] = kept[::-1]
    return len(kept)


def segments(key, panel, fit, data, k, lib, tables):
    i, j = int(data["i"][k]), int(data["j"][k])
    scales = fit.adjustment[:, i, j]

    def expected(mode, chrom, start, end, indices):
        correction = data["factor"][int(mode == "tv"), k, data["index"][start:end][indices]]
        return panel.hs[start:end][indices].astype(np.float32)*correction

    spans = []
    for direction, thin in (("forward", None), ("reverse", reverse_thin)):
        h, tracts = segment.run_pair_hmm(lib, panel.g[i], panel.g[j], panel.slices,
                                        panel.cm, panel.freq, expected, panel.tv,
                                        float(scales[0]), float(scales[1]),
                                        int(fit.overlap[1, i, j]), thin=thin)
        spans.append(location.coincident(tracts))
        for mode in ("all", "tv"):
            tables["segments"].append(dict(
                **key, direction=direction, markers=mode, log_ratio=h["llr_"+mode],
                total_cm=h["ibd_cm_"+mode], longest_cm=h["max_tract_"+mode],
                intervals=",".join(f"{t['chrom']}:{t['start_cm']:.2f}-{t['end_cm']:.2f}"
                                   for t in tracts if t["mode"] == mode) or "-"))
    common = [(c, max(x, u), min(y, v)) for c, x, y in spans[0] for d, u, v in spans[1]
              if c == d and max(x, u) < min(y, v)]
    c, lo, hi = max(common, key=lambda t: t[2]-t[1], default=(0, 0, 0))
    return dict(chrom=c or "NA", start_cm=lo/100 if c else "NA", end_cm=hi/100 if c else "NA",
                common_cm=(hi-lo)/100, common_12=int(hi-lo >= location.MINIMUM))


def reference_peers(sc, smap, rows, a, b, flags):
    """Match sampled alleles by transversion mismatch outside the flag graph."""
    pool = [r["master_id"] for r in rows if r.get("representative", "1") == "1"
            and r["master_id"] in sc and r["master_id"] not in flags | {a, b}]
    distances = defaultdict(list)
    for endpoint in (a, b):
        idx = np.flatnonzero(smap.tv & (sc[endpoint] < 2))
        focal = sc[endpoint][idx]
        for other in pool:
            g = sc[other][idx]
            valid = g < 2
            if valid.sum() >= 500:
                distances[other].append(float(np.count_nonzero((focal != g) & valid)/valid.sum()))
    return sorted((sum(ds)/2, peer) for peer, ds in distances.items() if len(ds) == 2)[:40]


def degree_ladder(key, data, engine, tables):
    """Chromosome resets make the joint log ratio a sum of chromosome scores."""
    if not markers.eligible(data["ones"], data["zeros"], data["calls"]).any():
        return "no_eligible_markers"
    maps = markers.select(data)
    for mode, idx in maps.items():
        if not len(idx):
            continue
        matrix = model.probabilities(data["ones"][idx], data["zeros"][idx])
        odds = model.emissions(matrix, data["calls"][idx])
        chrom, cm = data["chrom"][idx], data["cm"][idx]
        by_chrom = np.zeros((23, len(LADDER)))
        for c in range(1, 23):
            here = chrom == c
            if here.any():
                q = model.transitions(chrom[here], cm[here])
                values = model.fit(engine, odds[here], q, LADDER)
                by_chrom[c] = [values[h.name] for h in LADDER]
        total = by_chrom.sum(axis=0)
        full = model.fit(engine, odds, model.transitions(chrom, cm), LADDER)
        require(np.allclose(total, [full[h.name] for h in LADDER], rtol=0, atol=0.000002),
                "Chromosome reset mismatch")
        for omitted, values in enumerate(total-by_chrom):
            sites = int((chrom != omitted).sum())
            if sites == 0:
                continue
            top = values.max()
            tables["omissions"].append(dict(
                **key, markers=mode, omit=omitted, sites=sites,
                best=",".join(str(d) for d, v in enumerate(values) if top-v <= 1e-5),
                within_two=",".join(str(d) for d, v in enumerate(values) if top-v <= 2),
                **{"d"+str(d): round(float(v), 6) for d, v in enumerate(values)}))
    return "scored" if len(maps["tv"]) else "no_transversions"


def substitutions(key, data, smap, interval, tables):
    a, b, _ = data["calls"].T
    n = data["ones"]+data["zeros"]
    valid = (a < 2) & (b < 2) & (n >= 14)
    regions = {"genome": valid}
    if interval["common_cm"]:
        regions["common"] = (valid & (smap.chrom == interval["chrom"])
                             & (smap.cm >= interval["start_cm"]) & (smap.cm <= interval["end_cm"]))
    for region, mask in regions.items():
        for code, label in enumerate(CLASSES):
            idx = np.flatnonzero(mask & (smap.sub == code))
            p = data["ones"][idx]/n[idx]
            x, y = a[idx], b[idx]
            obs = int((x != y).sum())
            expected = float(np.sum(2*p*(1-p)))
            d00 = float(np.sum(((x == 0) & (y == 0)) - (1-p)**2))
            d11 = float(np.sum(((x == 1) & (y == 1)) - p**2))
            tables["substitutions"].append(dict(
                **key, region=region, substitution=label, tv=int(code >= 2), sites=len(idx),
                observed=obs, expected=round(expected, 4),
                ratio=round(obs/expected, 6) if expected else "NA",
                d00=round(d00, 4), d11=round(d11, 4), both=int(d00 > 0 and d11 > 0)))


def review(name, panel, fit, data, rows, smap, sc, lib, engine, tables):
    flags = {r[k] for r in rows.values() if r["trigger"] for k in ("a", "b")}
    for k, r in rows.items():
        if not r["selected"]:
            continue
        a, b = r["a"], r["b"]
        key = dict(panel=name, a=a, b=b)
        interval = segments(key, panel, fit, data, k, lib, tables)
        peers = []
        status = "requires_single_allele"
        if a in sc and b in sc:
            peers = reference_peers(sc, smap, panel.rows, a, b, flags)
            status = "too_few_peers"
            if len(peers) >= 20:
                obs = observations(smap, sc, (a, b), [p for _, p in peers])
                status = degree_ladder(key, obs, engine, tables)
                substitutions(key, obs, smap, interval, tables)
        tables["reviews"].append(dict(**key, local=r["local"], triangle=r["triangle"], via=r["via"],
                                      **interval, status=status, n_peers=len(peers),
                                      peers=",".join(p for _, p in peers) or "-"))
        r["common_12"] = interval["common_12"]
