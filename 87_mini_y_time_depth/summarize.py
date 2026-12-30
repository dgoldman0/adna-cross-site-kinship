"""Separate genetic decisions from geographic descriptions of Study 87 matches."""
from collections import Counter

import numpy as np
from scipy.stats import t

from measure import BANDS, METHODS, jack_stats, mean


def summarize(roster, positive, markers, matches, records):
    long = np.array([r["effect"] for r in positive])
    positive_ok = np.isfinite(long).sum() >= 30 and mean(long) > 0
    results, geography, inventory = [], [], []
    regions = np.array([r["region"] for r in roster])
    sites = np.array([r["site"] for r in roster])
    bases = {}
    for band in BANDS:
        book = {method: {key: x for (key, m, b), x in records.items() if (m, b) == (method, band)}
                for method in METHODS}
        for method in METHODS:
            selected = book[method]
            ctrls = jack_stats([(int(k[:2]), [(x.persons, x.placebo)]) for k, x in selected.items()
                                if np.isfinite(x.placebo).any()])
            placebo_ok = (ctrls["chromosomes"] >= 10 and
                          abs(ctrls["estimate"]) <= 2 * max(ctrls["se_chr"], ctrls["se_person"]))
            for question in (["excess"] if method == "pattern" else ["excess", "gain"]):
                # Gains have both measurements for exactly the same candidate keys.
                keys = [k for k in selected if question == "excess" or k in book["pattern"]]
                methods = [method] if question == "excess" else ["pattern", method]
                recs = [(int(k[:2]), [(book[m][k].persons, book[m][k].effect) for m in methods])
                        for k in keys]
                counts = [sum(len(book[m][k].near) for k in keys) for m in methods]
                stats = jack_stats(recs)
                near = [mean(np.array([mean(book[m][k].near) for k in keys])) for m in methods]
                near_delta = near[0] - (near[1] if len(near) == 2 else 0)
                se = max(stats["se_chr"], stats["se_person"])
                limit = stats["estimate"] - t.ppf(1-.05/9, stats["chromosomes"]-1) * se
                supported = limit > 0 and stats["min_chr"] > 0 and near_delta > 0
                if band == BANDS[0] or (question == "excess" and method != "pattern"):
                    status = "context"
                elif len(keys) < 30 or min(counts) < 100 or stats["chromosomes"] < 10:
                    status = "sparse"
                elif not positive_ok or not placebo_ok or (question == "gain" and not bases[band]):
                    status = "control_flag"
                else:
                    status = "supported" if supported else "inconclusive"
                if method == "pattern":
                    bases[band] = positive_ok and placebo_ok
                results.append(dict(band=band, question=question, method=method, markers=len(keys),
                                    comparisons=counts[0], comparator_n=counts[-1] if question == "gain" else 0,
                                    near=near_delta, **stats, lower=limit, placebo=ctrls["estimate"],
                                    placebo_se=max(ctrls["se_chr"], ctrls["se_person"]),
                                    placebo_markers=sum(np.isfinite(x.placebo).any() for x in selected.values()),
                                    placebo_ok=int(placebo_ok), positive_ok=int(positive_ok), status=status))
            # Summarize the already measured observations. No geographic restriction
            # or result from this section feeds back into discovery or decisions.
            pools = {}
            for key, x in selected.items():
                a, c, b, d = x.persons.T
                same = regions[a] == regions[b]
                masks = dict(all_pairs=np.ones(len(a), bool), fixed_band=x.stable,
                             other_site=(sites[a] != sites[b]) & (sites[a] != "Unknown") & (sites[b] != "Unknown"),
                             regional_controls=(regions[a] == regions[c]) & (regions[b] == regions[d]),
                             same_region=same, different_region=~same)
                for scope, mask in masks.items():
                    if mask.any():
                        effects = (x.near, x.mid, x.far, x.distant, x.effect)
                        pools.setdefault(scope, []).append([mask.sum()] + [mean(e[mask]) for e in effects])
            for scope, values in pools.items():
                n, *columns = np.asarray(values).T
                geography.append(dict(band=band, method=method, scope=scope, markers=len(n),
                                      comparisons=int(n.sum()), near=mean(columns[0]), mid=mean(columns[1]),
                                      mid_markers=np.isfinite(columns[1]).sum(), far=mean(columns[2]),
                                      far_markers=np.isfinite(columns[2]).sum(), distant=mean(columns[3]),
                                      effect=mean(columns[4])))
    by_marker = {}
    for r in markers:
        key, band = r["key"], r["band"]
        if r["method"] != "pattern":
            status = "comparator"
        elif band == BANDS[0]:
            status = "context"
        elif not np.isfinite(r["p"]):
            status = "sparse"
        elif not bases[band]:
            status = "control_flag"
        elif r["adjusted"] <= .05 and r["near"] > 0 and r["min_omit"] > 0:
            status = "supported"
        else:
            status = "inconclusive"
        r["status"] = status
        if r["method"] == "pattern":
            by_marker.setdefault(key, {})[band] = r
    for call in matches:
        if call["method"] != "pattern":
            continue
        key = call["key"]
        rows = by_marker[key]
        dated = [roster[int(s)] for s in call["carrier_ids"].split(",")
                 if s != "." and np.isfinite(roster[int(s)]["first"])]
        dated.sort(key=lambda r: (r["first"] + r["last"], r["person"]))
        def endpoint(row):
            return f'{row["master_id"]} ({row["first"]:.0f}..{row["last"]:.0f}, {row["country"]})'
        def oldest(statuses):
            return next((b for b in BANDS[:0:-1] if rows[b]["status"] in statuses), "none")
        distribution = Counter(r["region"] for r in dated)
        inventory.append(dict(key=key, carriers=call["carriers"], dated=len(dated),
                              first_by_midpoint=endpoint(dated[0]) if dated else ".",
                              last_by_midpoint=endpoint(dated[-1]) if dated else ".",
                              broad_regions=",".join(f"{r}:{n}" for r,n in sorted(distribution.items())) or ".",
                              max_tested_band=oldest({"inconclusive", "supported", "control_flag"}),
                              max_supported_band=oldest({"supported"})))
    return dict(summary=results, sensitivity=geography, inventory=inventory)
