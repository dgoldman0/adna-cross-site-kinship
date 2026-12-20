"""Audit all coded comparisons, construct the prespecified lists and lock the predictions."""
import argparse
from collections import defaultdict
from itertools import combinations
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from run import check, digest, distances, read, write, utc, verify_lock
from audit_calibration import segment_reference
from background import classify
from background_peers import compile_peers, select
from plink_screen import shortlist
from stability_rules import frequencies
from summaries import ranges

NATIVE = {"First Degree":1, "Second Degree":2, "Third Degree":3,
          "Unrelated/Consistent with Third Degree":-1, "IdenticalTwins/SameIndividual":-2, "Unrelated":0}
ROUTES = ("adaptive_flag","read_native","ordinary","wide","direct","ordinary_stable",
          "read_stable","wide_stable","automatic","adaptive_top","plink_top","read_top",
          "adaptive_top_stable","plink_top_stable","read_top_stable","review")


def native(base, ov, diff, mismatch):
    pairs = np.triu(ov > 0, 1)
    median = float(np.median(mismatch[pairs]))
    check(median > 0, "Invalid normalization")
    read_score = np.full(ov.shape, np.nan)
    read_call = np.full(ov.shape, -3, np.int8)
    for r in read(base/"Read_Results.tsv"):
        a,b = (int(x.removeprefix("P")) for x in r["PairIndividuals"].split(","))
        check(0 <= a < b < len(ov) and pairs[a,b] and read_call[a,b] == -3, "READv2 pair")
        check(int(float(r["OverlapNSNPs"])) == ov[a,b], "READv2 overlap")
        check(abs(float(r["Nonnormalized_P0"])*ov[a,b] - diff[a,b]) < 1e-6, "READv2 count")
        value = float(r["P0_mean"])
        check(abs(mismatch[a,b]/median-value) < 1e-10, "READv2 normalization")
        read_score[a,b], read_call[a,b] = value, NATIVE[r["Rel"]]
    check(np.array_equal(np.isfinite(read_score), pairs), "Missing READv2 pair")
    return read_score, read_call


def votes(base, ids, i, j, records, details):
    seen = defaultdict(dict)
    if details:
        for r in read(base/"draws.tsv"):
            key = r["id1"],r["id2"]
            event = r["arm"],int(r["draw"])
            check(event not in seen[key], "Repeated draw")
            seen[key][event] = r
    check(len(seen) == len(details), "Unexpected draw pair")
    for k, info in details.items():
        batch = seen[ids[i[k]], ids[j[k]]]
        check(len(batch) == 40 and records[k]["original"] == "segment", "Joint disposition")
        for arm in ("priority","density"):
            draws = [batch[arm,n] for n in range(1,21)]
            check(all((t["all_n"],t["tv_n"]) == (batch["priority",q]["all_n"],
                      batch["priority",q]["tv_n"]) for q,t in enumerate(draws,1)), "Marker count control")
            result,_ = frequencies(list(ranges(records[k]["intervals"])),
                                   [list(ranges(t["intervals"])) for t in draws])
            expected = records[k]["votes"] if arm == "priority" else info["density_votes"]
            check(result["votes"] == int(expected) and result["window"] == info[arm+"_window"],
                  "Vote replay")
    return sum(len(samples) for samples in seen.values())


def background(out, d, records, details, compiled):
    if not details:
        return {}
    members = [dict(held=int(r["held"]), idx=int(r["idx"]), component=int(r["component"]),
                    path=r["path"], weight=float(r["weight"])) for r in read(out/"members.tsv")]
    result = SimpleNamespace(overlap=d["overlap"], members=members)
    targets = np.array(sorted(details), dtype=np.int64)
    (_, _, peers), family, _ = select(compiled, targets, d["sample"], np.zeros(len(records),bool),
                                      dict(enumerate(records)), result, d)
    write(out.parent/"families.tsv", [dict(code=x, family=f) for x,f in zip(d["names"],family,strict=True)])
    ranked = {}
    for k, comparisons in zip(targets, peers, strict=True):
        use = comparisons[comparisons >= 0]
        ge = sum(int(records[t]["retained"]) >= int(records[k]["retained"]) for t in use)
        ranked[k] = dict(index=k, **classify(len(use), ge, int(records[k]["votes"])),
                         references=",".join(map(str,use)) or "none")
    write(out.parent/"peers.tsv", list(ranked.values()))
    return ranked


def rank(i,j,values,lower):
    order = shortlist(i,j,values,lower=lower)
    control = sorted(range(len(i)), key=lambda k: (values[k] if lower else -values[k], i[k], j[k]))
    check(order.tolist() == control[:min(25,math.ceil(len(i)*.01))], "Rank replay")
    return {k:n for n,k in enumerate(order,1)}


def predict(base, compiled):
    verify_lock(base)
    for stage in ("prepare","sweep","read"):
        for r in read(base/(stage+".done.tsv")):
            check(digest(base/r["file"]) == r["sha256"], "Changed "+stage+" artifact")
    ids = [r["master_id"] for r in read(base/"panel.tsv")]
    out = base/"panel"
    with np.load(base/"direct.npz") as f:
        ov, diff = f["ov"], f["diff"]
    with np.load(out/"measurements.npz") as f:
        d = dict(f)
    check(ids == list(d["names"]) and np.array_equal(ov,d["overlap"][0]), "Names or overlap")
    check(ids == sorted(set(ids)), "Coded order")
    p = distances(base,ov)
    check(np.array_equal(p[ov>0],diff[ov>0]/ov[ov>0]), "Mismatch")
    scores, calls = native(base,ov,diff,p)
    i,j = np.where(np.triu(d["reason"] == 0,1))
    n = len(i)
    records, details, peers = [],{},{}
    lists, draw_count = {}, 0
    if n:
        records, details = segment_reference(out)
        check(len(records) == n and np.array_equal(i,d["i"]) and np.array_equal(j,d["j"]), "Missing scan")
        check(np.all(ov[i,j] >= 3000) and np.all(d["overlap"][1,i,j] >= 600), "Call floors")
        z, tv = d["z"]
        check(np.array_equal(d["trigger"], (z >= 4.43) & (tv >= 2) & (d["ratio"][0] <= .95))
              and np.array_equal(d["route"], (z >= 1.5) & (tv >= .5)), "Routing")
        check(np.isfinite(scores[i,j]).all(), "Incomplete READ common set")
        draw_count = votes(base, ids, i, j, records, details)
        peers = background(out,d,records,details,compiled)
        lists["adaptive"] = rank(i,j,z,False)
        lists["plink"] = rank(i,j,p[i,j],True)
        lists["read"] = rank(i,j,scores[i,j],True)
        check(lists["plink"] == lists["read"], "Mismatch rankings disagree")
    else:
        lists = dict(adaptive={}, plink={}, read={})
    index = np.full(ov.shape,-1)
    index[i,j] = np.arange(n)
    review = []
    for k,r in enumerate(records):
        a,b = i[k], j[k]
        count = int(r["votes"])
        if (calls[a,b] > 0 or d["route"][k] or count >= 11) and r["original"] != "check_identity":
            automatic = int(d["route"][k]) * peers.get(k,{}).get("exceptional",0)
            review.append((-automatic,-count,-int(r["total"]),a,b,k))
    reviewers = {row[-1]:q for q,row in enumerate(sorted(review)[:25],1)}
    ledger = []
    for a,b in combinations(range(len(ids)),2):
        k = index[a,b]
        ok = k >= 0
        r = records[k] if ok else {}
        flag = int(calls[a,b]) > 0
        stable = ok and int(r["joint"]) == 1 and int(r["votes"]) >= 11
        trigger = ok and bool(d["trigger"][k])
        wider = ok and bool(d["route"][k])
        ordinary = trigger and r["original"] in ("segment","genome")
        auto = wider and bool(peers.get(k,{}).get("exceptional",0))
        routes = dict(adaptive_flag=ordinary,read_native=flag,ordinary=trigger,wide=wider,
                      direct=stable,ordinary_stable=trigger and stable,read_stable=flag and stable,
                      wide_stable=wider and stable,automatic=auto,review=k in reviewers)
        for name, chosen in lists.items():
            routes[name+"_top"] = k in chosen
            routes[name+"_top_stable"] = k in chosen and stable
        check(set(routes) == set(ROUTES) and (not auto or stable), "Route accounting")
        ledger.append(dict(a=ids[a], b=ids[b], status=d["reasons"][d["reason"][a,b]],
                           markers=ov[a,b], tv=int(d["overlap"][1,a,b]), read_degree=calls[a,b],
                           disposition=r.get("original","NA"), joint=r.get("joint","NA"),
                           votes=r.get("votes","NA"), matched=details.get(k,{}).get("density_votes","NA"),
                           n_peers=peers.get(k,{}).get("peers","NA"), review_rank=reviewers.get(k,"NA"),
                           adaptive_rank=lists["adaptive"].get(k,"NA"), mismatch_rank=lists["plink"].get(k,"NA"),
                           **{name:int(routes[name]) for name in ROUTES}))
    write(base/"predictions.tsv", ledger)
    check(len(ledger) == len(ids)*(len(ids)-1)//2, "Pair census")
    prepared, = read(base/"prepared.tsv")
    converted, = read(base/"conversion.tsv")
    return dict(panel=base.name, people=len(ids), possible=len(ledger), scored=n,
                read_pairs=int(np.isfinite(scores).sum()), slots=len(lists["adaptive"]),
                draw_rows=draw_count, **{key:prepared[key] for key in ("roster_sha256","packed_sha256")},
                **converted, read_sha256=digest(base/"Read_Results.tsv"),
                predictions_sha256=digest(base/"predictions.tsv"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("coded", type=Path)
    cli.add_argument("population", choices=["S","V","lock"])
    args = cli.parse_args()
    coded = args.coded
    check(not (coded/"prediction_lock.tsv").exists(), "Predictions already locked")
    panels = [r["panel"] for r in read(coded/"fits.tsv") if r["status"]=="fit"]
    if args.population != "lock":
        compiled = compile_peers()
        results = []
        for panel in panels:
            if panel[0] == args.population:
                results.append(predict(coded/panel,compiled))
                print(utc(), "Verified", panel, "pairs", results[-1]["possible"])
        write(coded/(args.population+".checks.tsv"),results)
    else:
        checks = read(coded/"S.checks.tsv")+read(coded/"V.checks.tsv")
        check([r["panel"] for r in checks] == panels, "Incomplete fit inventory")
        for rec in checks:
            base = coded/rec["panel"]
            check(digest(base/"predictions.tsv") == rec["predictions_sha256"], "Prediction changed")
        write(coded/"checks.tsv",checks)
        files = ["fits.tsv","checks.tsv"]
        for panel in panels:
            for name in ("predictions.tsv", "prepare.done.tsv", "sweep.done.tsv",
                         "read.done.tsv","peers.tsv","families.tsv","prepared.tsv"):
                if (coded/panel/name).exists():
                    files.append(panel+"/"+name)
        stamp = utc()
        write(coded/"prediction_lock.tsv", [dict(utc=stamp,file=f,sha256=digest(coded/f)) for f in files])
        print(stamp, "Sealed", digest(coded/"prediction_lock.tsv"))
