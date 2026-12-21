"""Summarize the frozen pair, family and allele calculations without genotype files."""
from collections import defaultdict
from math import asin, cos, radians, sin, sqrt
from statistics import mean

from roster import OUT, HVAR, QED, TRIO, SITES, read, require, write


def context(a, b):
    gap = max(0, max(int(r["early"]) for r in (a, b)) - min(int(r["late"]) for r in (a, b)))
    result = dict(gap=gap, direct=int(a["direct"] == b["direct"] == "1"))
    if a["region"] == b["region"] == "Bronze":
        u, v, x, y = (radians(float(r[f])) for r in (a, b) for f in ("lat", "lon"))
        km = 12742*asin(sqrt(sin((u-x)/2)**2 + cos(u)*cos(x)*sin((v-y)/2)**2))
        where = "same" if a["site"] == b["site"] else "near" if km < 10 else "far"
        result.update(km=round(km, 3), location=where)
    return result


def key(r):
    return r["a"], r["b"]


def decision(r):
    clear = r["status"] == "scored" and r["original"] in ("genome", "segment")
    lead = clear and r["trigger"] == "1"
    recurrent = clear and r["joint"] == "1" and int(r["priority_votes"]) >= 11
    return dict(lead=int(lead), stable_lead=int(lead and recurrent), recurrent=int(recurrent),
                wider=int(clear and float(r["z"]) >= 1.5 and float(r["z_tv"]) >= .5))


def strata(pair, people, controls, ctx):
    a, b = (people[k] for k in pair)
    if a["region"] == b["region"] == "Bronze":
        yield "bronze"
        if pair in controls:
            yield "recorded"
            yield controls[pair]
        if ctx["location"] == "same":
            yield "same_site"
            if pair not in controls:
                yield "same_unlisted"
        else:
            yield "cross_site"
            if ctx["location"] == "near":
                yield "under_10km"
            else:
                yield "at_least_10km"
                if ctx["gap"] == 0:
                    yield "overlapping"
                    if ctx["direct"]:
                        yield "both_direct"
    elif "Bronze" in (a["region"], b["region"]):
        later = b if a["region"] == "Bronze" else a
        yield "mixed"
        if later["panel"] == "1":
            yield "portable"
        if later["root"] == "1":
            yield "starts"
        if later["master_id"] in QED:
            yield "Qornet"
        if later["region"] != "panel":
            yield "inventory"
            yield "inventory_" + later["region"]
    elif pair in HVAR:
        yield "Hvar"
    else:
        yield "original"
        if pair == QED:
            yield "Qornet_control"
        if set(pair).intersection(QED) and "1" in (a["root"], b["root"]):
            yield "start_Qornet"


def summarize(name, group, rows):
    counts = dict(fit=name, group=group, pairs=len(rows),
                  min_gap=min(r["gap"] for r in rows), max_gap=max(r["gap"] for r in rows))
    for status in ("scored", "low_overlap", "damage", "few_peers", "iteration_limit", "unstable_prediction"):
        counts[status] = sum(r["status"] == status for r in rows)
    counts["threshold"] = sum(r["trigger"] == "1" for r in rows)
    counts["asymmetric_threshold"] = sum(r["trigger"] == "1" and r["original"] == "asymmetric" for r in rows)
    for field in ("lead", "stable_lead", "recurrent", "wider"):
        counts[field] = sum(r[field] for r in rows)
    return counts


def pairs(src, out, people):
    controls = {key(r): r["degree"] for r in read(src/"controls.tsv")}
    holds = {key(r) for r in read(src/"identity.tsv") if r["status"] != "usable"}
    focus = set(controls) | {tuple(sorted((TRIO[0], TRIO[2])))} | HVAR | {QED}
    summary, selected, context_rows = [], [], []
    for name in ("local", "historical", "pooled"):
        batches = defaultdict(list)
        for row in read(src/(name+".tsv")):
            pair = key(row)
            require(pair not in holds, "Held identity")
            ctx = context(*(people[k] for k in pair))
            tags = list(strata(pair, people, controls, ctx))
            row.update(decision(row), gap=ctx["gap"])
            if name == "local":
                context_rows.append(dict(a=pair[0], b=pair[1], **ctx))
            for label in tags:
                batches[label].append(row)
            if pair in focus or "start_Qornet" in tags or row["trigger"] == "1" or row["joint"] == "1" or row["wider"]:
                selected.append(dict(fit=name, group=tags[0], recorded=controls.get(pair, "-"), **row))
        for label, rows in sorted(batches.items()):
            summary.append(summarize(name, label, rows))
    write(out, "summary", summary)
    write(out, "review", selected)
    write(out, "geography", context_rows)


def effects(src, out):
    measures = defaultdict(dict)
    for r in read(src/"contrasts.tsv"):
        measures[r["contrast"], r["markers"]][r["site"], int(r["chrom"])] = (int(r["observed"]), float(r["total"]))
    summaries, details = [], []
    for (label, mode), values in measures.items():
        chrom = sorted(set(range(1, 23)) - {18})
        def total(s, omit=0):
            n, products = zip(*(values[s, c] for c in chrom if c != omit))
            return sum(n), sum(products)/sum(n)
        by_site = {s: total(s)[1] for s in SITES}
        drops = [mean(total(s, c)[1] for s in SITES) for c in chrom]
        center = mean(drops)
        se = sqrt((len(drops)-1)/len(drops)*sum((x-center)**2 for x in drops))
        removed = {s: mean(v for t, v in by_site.items() if s != t) for s in SITES}
        summaries.append(dict(contrast=label, markers=mode, estimate=mean(by_site.values()), se=se,
                              positive_sites=sum(x > 0 for x in by_site.values()), min_without_site=min(removed.values()),
                              max_without_site=max(removed.values()), min_without_chrom=min(drops),
                              max_without_chrom=max(drops)))
        for site, value in by_site.items():
            details.append(dict(contrast=label, markers=mode, site=site, observed=total(site)[0],
                                estimate=value, without_site=removed[site]))
    write(out, "effects", summaries)
    write(out, "sites", details)


def models(src, out):
    records = defaultdict(lambda: defaultdict(dict))
    for r in read(src/"likelihood.tsv"):
        records[r["markers"]][r["model"]][int(r["chrom"])] = float(r["log_ratio"])
    rows, omissions = [], []
    for mode, values in records.items():
        for omit in [0, *sorted(set(range(1, 23)) - {18})]:
            scores = {model: sum(v for c, v in contributions.items() if c != omit)
                      for model, contributions in values.items()}
            top = max(scores.values())
            order = sorted(scores, key=lambda x: -scores[x])
            def within(tolerance):
                return ",".join(sorted(k for k in scores if top-scores[k] <= tolerance))
            omissions.append(dict(markers=mode, omitted=omit, best=within(.00001), retained=within(2.),
                                  margin=top-scores[order[1]]))
            if not omit:
                for model in order:
                    rows.append(dict(markers=mode, model=model, log_ratio=scores[model], loss=top-scores[model]))
    write(out, "models", rows)
    write(out, "omissions", omissions)


def report(src, out):
    people = {r["master_id"]: r for r in read(src/"people.tsv")}
    pairs(src, out, people)
    effects(src, out)
    models(src, out)


if __name__ == "__main__":
    report(OUT, OUT)
