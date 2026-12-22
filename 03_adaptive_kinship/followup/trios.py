"""Compare all three possible centre assignments with the saved ordered fits."""
from adaptive_kinship.panels import read, write
from genetic_kinship import fit_unordered_trio
from genetic_kinship.unordered import ORDERS

from archive import XJ, observations, require


def replay(rows, sc, smap, out):
    excluded = {x for r in read(XJ/"clusters.tsv") for x in r["members"].split(",")}
    markers = {r["master_id"]: int(r["markers"]) for r in rows}
    refs = sorted(set(sc)-excluded, key=lambda x: (-markers[x], x))[:100]
    require(len(refs) >= 20, "Insufficient outside references")
    archived = read(XJ/"trios.tsv")
    scores, centres, results = [], [], []
    for r in archived:
        if r["markers"] != "all":
            continue
        cid = r["cluster_id"]
        ids = [r[k] for k in "abc"]
        fitted, audit = fit_unordered_trio(observations(smap, sc, ids, refs), ids)
        scores.extend(dict(cluster=cid, **row) for row in fitted)
        for mode in ("all", "tv"):
            saved, = [s for s in archived if s["cluster_id"] == cid and s["markers"] == mode]
            group = [s for s in fitted if s["markers"] == mode]
            peak = max(s["log_ratio"] for s in group)
            close = [s for s in group if peak-s["log_ratio"] <= 2]
            best = [s for s in group if s["best"]]
            record = dict(cluster=cid, markers=mode)
            for order in ORDERS:
                candidates = [(name.split("/")[1], s["log_ratio"]) for s in group
                              for name in s["aliases"].split(",") if name.startswith(order + "/")]
                require(len(candidates) == 70, "Ordered menu mismatch")
                top = max(v for _, v in candidates)
                a, b, c = [sorted(ids)[ord(k)-65] for k in order]
                near = [name for name, v in candidates if top-v <= 2]
                if b == ids[1]:
                    require([a, b, c] == ids and round(top, 4) == float(saved["best_log_ratio"])
                            and len(near) == int(saved["n_models_within_2ll"])
                            and dict(candidates)[saved["best_model"]] == top
                            and group[0]["sites"] == int(saved["sites_n"]), "Ordered mismatch " + cid)
                centres.append(dict(**record, order=order, a=a, b=b, c=c, previous=int(b == ids[1]),
                                    peak=top, loss=round(peak-top, 7), within_two=len(near),
                                    histories=",".join(sorted(near))))
            results.append(dict(**record, previous_middle=ids[1], sites=group[0]["sites"], peak=peak,
                                top=",".join(s["model"] for s in best),
                                within_two=len(close), histories=",".join(s["model"] for s in close),
                                centres=",".join(sorted({s["b"] if s["centered"] else "none" for s in close})),
                                indices_sha256=audit[mode+"_indices_sha256"], refs=len(refs)))
        print(cid, "ordered scores reproduced", flush=True)
    require(len(results) == 8, "Expected four trios, two maps each")
    write(out/"trios.tsv", results)
    write(out/"centres.tsv", centres)
    write(out/"trio_scores.tsv", scores)
    write(out/"trio_references.tsv", [dict(master_id=x, markers=markers[x]) for x in refs])
