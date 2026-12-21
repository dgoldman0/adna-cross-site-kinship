"""Reconstruct the evidence groups and the direction-blind family control."""
from collections import Counter, defaultdict
from itertools import combinations
from statistics import median

from cohort_east import OUT, CHAIN, pair, gap, km, read, write, require
from plan import FITS, controls
from report import decision

REASONS = ("scored", "low_overlap", "identity_hold", "few_peers", "iteration_limit", "unstable_prediction", "damage")
ENDPOINTS = ("lead", "stable_lead", "recurrent", "wider")


def classify(r, people, known, prior, burial):
    a, b = pair(r)
    x, y = people[a], people[b]
    distance = km(x, y)
    position = ("same" if x["locality"] == y["locality"] else "unknown" if distance is None else
                "under10" if distance < 10 else "at_least10")
    direct = all(z["basis"].startswith("direct") for z in (x, y))
    direct_clear = all(z["basis"] == "direct" for z in (x, y))
    context = ("different_sites" if position != "same" else
               "different_cavities" if a in burial and b in burial and burial[a] != burial[b] else
               "same_cavity" if a in burial and b in burial else "one_site")
    evidence = "listed" if (a,b) in known else "prior_ibd" if (a,b) in prior else "unlisted"
    return dict(country_a=x["country"], country_b=y["country"], site_a=x["site"], site_b=y["site"],
                km=round(distance, 3) if distance is not None else "NA", position=position, burial=context,
                date_gap=gap(x,y), direct=int(direct), clear_direct=int(direct_clear), record=evidence,
                same_family=int(x["family"] == y["family"]))


def strata(name, r, people, known, external):
    k = pair(r)
    x,y = (people[key] for key in k)
    if name == "neighbors":
        if k in external:
            yield "external_control"
            return
        if k not in known:
            other = x if x["group"] != "core" else y
            yield "neighbor_contacts"
            yield other["group"]
            return
    yield "all"
    if k in known:
        yield "recorded"
        e = known[k]
        if e["first"] == "1":
            yield "first_degree"
        elif e["published"].startswith("5th"):
            yield "distant"
        else:
            yield "other_recorded"
    else:
        yield "outside_register"
        if r["same_family"]:
            yield "within_recorded_group"
    if x["country"] == y["country"]:
        yield x["country"]
    else:
        yield "between_countries"
        if not r["date_gap"]:
            yield "between_countries_overlap"
    if r["position"] == "same":
        yield "within_site"
        if r["burial"] != "one_site":
            yield r["burial"]
        if x["site"] == "Zaflah":
            yield "Zaflah"
            yield "Zaflah_" + ("recorded" if k in known else "other")
        return
    yield "between_sites"
    yield r["position"]
    if r["date_gap"]:
        yield "nonoverlap"
    else:
        yield "overlap"
        if r["position"] == "at_least10":
            yield "primary"
            if r["direct"]:
                yield "primary_direct"
            if r["clear_direct"]:
                yield "primary_clear_direct"


def totals(rows):
    c = Counter(r["status"] for r in rows)
    return dict(pairs=len(rows), **{k:c[k] for k in REASONS},
                threshold=sum(r["trigger"] == "1" for r in rows),
                asymmetric=sum(r["trigger"] == "1" and r["original"] == "asymmetric" for r in rows),
                **{k:sum(r[k] for r in rows) for k in ENDPOINTS})


def compare(src, out):
    people = {r["master_id"]:r for r in read(src/"people.tsv")}
    known = {pair(r):r for r in read(src/"relationships.tsv")}
    prior = {pair(r) for r in read(src/"published_ibd.tsv")}
    burial = {r["master_id"]:r["tafone"] for r in read(src/"soqotra.tsv")}
    _, external = controls()
    summary, review, geography, sites, region = [], [], [], [], []
    refits, leads = {}, {}
    for name in FITS:
        sets, places, countries = defaultdict(list), defaultdict(list), defaultdict(list)
        rows = read(src/(name+".tsv"))
        for r in rows:
            k = pair(r)
            meta = classify(r, people, known, prior, burial)
            r.update(decision(r), **meta)
            if k in external:
                r["record"] = "external_control"
            if name != "neighbors":
                refits[name,k] = r
            if name == "main":
                geography.append(dict(a=k[0], b=k[1], **meta))
                places[tuple(sorted((r["site_a"], r["site_b"])))].append(r)
                countries[tuple(sorted((r["country_a"], r["country_b"])))].append(r)
                if k in known or r["lead"] or r["recurrent"]:
                    leads[k] = r
            for group in strata(name, r, people, known, external):
                sets[group].append(r)
            if (k in known or k in external or r["trigger"] == "1" or r["joint"] == "1" or
                    r["original"] == "check_identity" or r["wider"]):
                review.append(dict(fit=name, **r))
        for group, batch in sorted(sets.items()):
            summary.append(dict(fit=name, group=group, **totals(batch)))
        for source, target in ((places, sites), (countries, region)):
            for (a,b), batch in sorted(source.items()):
                same_time = [r for r in batch if r["date_gap"] == 0]
                primary = [r for r in same_time if r["position"] == "at_least10"]
                target.append(dict(a=a, b=b, km=batch[0]["km"] if target is sites else "NA",
                                   overlap_dates=len(same_time), primary=len(primary),
                                   primary_scored=sum(r["status"] == "scored" for r in primary),
                                   primary_leads=sum(r["lead"] for r in primary), **totals(batch)))
    comparisons = []
    for k,r in sorted(leads.items()):
        local = next((n for n in ("continental", "island") if (n,k) in refits), None)
        other = refits.get((local,k), {})
        row = dict(a=k[0], b=k[1], site_a=r["site_a"], site_b=r["site_b"], record=r["record"],
                   same_family=r["same_family"], gap=r["date_gap"], refit=local or "none")
        for label, data in (("main", r), ("refit", other)):
            row.update({label+"_"+f:data.get(f, "NA") for f in ("status","lead","stable_lead","recurrent",
                        "ratio","ratio_tv","original","priority_window","priority_votes")})
        comparisons.append(row)
    for name, rows in (("summary",summary), ("review",review), ("geography",geography),
                       ("sites",sites), ("regions",region), ("comparisons",comparisons)):
        write(out, name, rows)


def omissions(src, out):
    fits = defaultdict(list)
    for r in read(src/"histories.tsv"):
        fits[tuple(r[f] for f in ("background","start","n","markers"))].append(r)
    rows = []
    for (background, start, size, mode), records in fits.items():
        present = [c for c in range(1, 23) if records[0]["chr"+str(c)] != "NA"]
        for omit in [0,*present]:
            values = defaultdict(list)
            for r in records:
                values[r["route"]].append(sum(float(r["chr"+str(c)]) for c in present if c != omit))
            scores = {k:max(v) for k,v in values.items()}
            require(set(scores) == {"grand","parents","full","half"}, "Path alternatives")
            top = max(scores.values())
            def names(margin):
                return ",".join(sorted(k for k,v in scores.items() if top-v <= margin))
            rows.append(dict(background=background, start=start, n=size, markers=mode, omitted=omit,
                             observed_chromosomes=len(present), a=CHAIN[int(start)], b=CHAIN[int(start)+2],
                             best=names(.00001), retained=names(2), margin=top-sorted(scores.values())[-2]))
    write(out,"omissions",rows)


def summarize(src, out):
    compare(src, out)
    omissions(src, out)


if __name__ == "__main__":
    summarize(OUT, OUT)
