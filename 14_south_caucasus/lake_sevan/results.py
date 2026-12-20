"""Reduce the registered comparisons and chromosome omissions to review tables."""
from collections import defaultdict
from itertools import combinations
from cohort import TRIO, read, require, write
from report import context, decision, identities

TOL = .00001


def pairs(src, out):
    def index(stem):
        return {r["master_id"]: r for r in read(src/(stem+".tsv"))}
    people, sources = index("people"), index("source_review")
    known = {(r["a"], r["b"]): r["recorded"] for r in read(src/"relationships.tsv")}
    profiles = list(identities(people, read(src/"mismatch.tsv")))
    write(out, "identity", profiles)
    rows = []
    for r, check, key in zip(read(src/"screen.tsv"), profiles, combinations(sorted(people), 2), strict=True):
        require((r["a"], r["b"]) == key == (check["a"], check["b"]), "Pair order")
        a, b = key
        info = context(people[a], people[b], sources)
        flags = decision(r, check)
        rows.append(dict(a=a, b=b, recorded=known.get(key, "unlisted"), **info,
                         status=r["status"], identity=check["status"], **flags))
    write(out, "pairs", rows)
    cases = []
    for r, metrics in zip(rows, read(src/"screen.tsv"), strict=True):
        if (r["recorded"] != "unlisted" or r["lead"] or r["recurrent"] or
                (r["a"], r["b"]) == (TRIO[0], TRIO[2])):
            cases.append(dict(**r, **{k: metrics[k] for k in ("overlap", "tv", "z", "z_tv", "ratio",
                "original", "priority_votes", "priority_window", "density_votes")}))
    write(out, "cases", cases)
    summary = []
    for name in ("all", "same", "under_10", "at_least_10"):
        group = [r for r in rows if name == "all" or r["location"] == name]
        controls = [r for r in group if r["recorded"] != "unlisted"]
        summary.append(dict(location=name, pairs=len(group), scored=sum(r["status"]=="scored" for r in group),
             recorded=len(controls), recovered=sum(r["lead"] for r in controls),
             stable_recorded=sum(r["stable_lead"] for r in controls),
             leads=sum(r["lead"] for r in group), stable_leads=sum(r["stable_lead"] for r in group),
             recurrent_outside_screen=sum(r["recurrent"]-r["stable_lead"] for r in group)))
    write(out, "summary", summary)


def rank(scores, groups):
    ordered = sorted(scores, key=lambda k: (-scores[k], k))
    peak = scores[ordered[0]]
    best = [k for k in ordered if peak-scores[k] <= TOL]
    top_groups = sorted({groups[k] for k in best})
    sides = {}
    for side in ("maternal", "paternal"):
        k = next(k for k in ordered if groups[k] == side)
        sides[side] = k
        sides[side+"_score"] = round(scores[k], 7)
    alt = next(k for k in ordered if groups[k] != groups[ordered[0]])
    return dict(winners=",".join(best), groups=",".join(top_groups), best_score=round(peak, 7),
                runner_up=ordered[1], margin=round(peak-scores[ordered[1]], 7),
                best_other_group=alt, group_margin=round(peak-scores[alt], 7), **sides)


def comparisons(src):
    groups = {r["model"]: r["group"] for r in read(src/"models.tsv")}
    values, by_chr = defaultdict(dict), defaultdict(dict)
    for r in read(src/"scores.tsv"):
        values[r["markers"], r["view"]][r["model"]] = float(r["log_ratio"])
    for r in read(src/"chromosomes.tsv"):
        by_chr[r["markers"], int(r["chrom"])][r["model"]] = float(r["log_ratio"])
    for key, scores in values.items():
        markers, view = key
        require(groups.keys() == scores.keys(), "Missing family history")
        yield dict(markers=markers, view=view, omitted=0, **rank(scores, groups))
        if view == "joint":
            for chrom in range(1, 23):
                rest = {k: v-by_chr[markers, chrom][k] for k, v in scores.items()}
                yield dict(markers=markers, view=view, omitted=chrom, **rank(rest, groups))
