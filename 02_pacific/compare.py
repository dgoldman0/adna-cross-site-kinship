"""Compare the pooled experiment with fixed, independent Pacific results."""
from collections import Counter, defaultdict
import re
from statistics import median, pstdev

from prepare import read, write


def pooled(name):
    return read("pooled/" + name + ".tsv")


def ids(r):
    return r["id1"], r["id2"]


def region(r):
    return "Saipan" if r["country"] == "USA" else r["country"]


def bounds(r):
    a, u, b, v = re.match(r"^(\d+)(?: (?:cal)?(BCE|CE))?\s*-\s*(\d+) (?:cal)?(BCE|CE)",
                          r["full_date"]).groups()
    return -int(a) if (u or v) == "BCE" else int(a), -int(b) if v == "BCE" else int(b)


def both_scores(p):
    return float(p["Z_all"]) >= 4.43 and float(p["Z_tv"]) >= 2


def available(p):
    return p["tier"] != "" and p["damage"] == "0"


def score_counts(sample):
    return dict(n=len(sample), both_scores=sum(map(both_scores, sample)),
                tier1=sum(p["tier"] == "1" for p in sample),
                tier2=sum(p["tier"] == "2" for p in sample))


def describe(sample):
    vals = [float(p["Z_all"]) for p in sample]
    return dict(median_z=round(median(vals), 4) if vals else "NA",
                sd_z=round(pstdev(vals), 4) if vals else "NA", **score_counts(sample))


def match_controls():
    original = {ids(r): r for r in read("controls.tsv") if r["run"] != "early20"}
    combined = {ids(r): r for r in pooled("controls")}
    assert set(original) == set(combined)
    results = []
    for period in ("early", "late"):
        for source in ("AADR", "S1Q", "all"):
            keys = [k for k, c in original.items() if c["run"] == period and c["control"] != "self"
                    and (source == "all" or source == c["control"])]
            for sample, valid in (("all", keys), ("matched", [k for k in keys if
                                   original[k]["usable"] == combined[k]["usable"] == "1"])):
                for label, table in (("separate", original), ("pooled", combined)):
                    obs = [table[k] for k in valid if table[k]["usable"] == "1"]
                    results.append(dict(period=period, source=source, sample=sample, run=label, listed=len(valid),
                                        usable=len(obs), recovered=sum(p["recovered"] == "True" for p in obs),
                                        screen_pass=sum(p["tier"] != "0" for p in obs),
                                        tier1=sum(p["tier"] == "1" for p in obs)))
    write("pooled/control_comparison.tsv", results)


def compare():
    roster = pooled("roster")
    by_index = {(r["period"], r["source_index"]): r["genetic_id"] for r in roster}
    people = {r["genetic_id"]: r for r in roster}
    old = {}
    same_background = defaultdict(set)
    for filename in ("pairs", "model"):
        for p in read(filename + ".tsv"):
            if p["run"] == "early20":
                continue
            k = tuple(by_index[p["run"], p[f]] for f in ("i", "j"))
            if filename == "pairs":
                old[k] = p
            else:
                for tag in p["tags"].split(","):
                    if tag.startswith("GATE3"):
                        same_background[tag[:6]].add(k)

    def index(r):
        return tuple(roster[int(r[f])]["genetic_id"] for f in ("i", "j"))

    model = {index(r): r for r in pooled("model")}
    new = {index(r): r for r in pooled("pairs")}
    excluded = {ids(r) for r in read("distance_review.tsv")}
    groups = defaultdict(list)
    areas = defaultdict(list)
    geography = defaultdict(Counter)
    interval = {k: bounds(r) for k, r in people.items()}
    for k, p in new.items():
        a, b = k
        x, y = people[a], people[b]
        split = x["period"] != y["period"]
        assert split == (k not in old)
        if split:
            assert float(p["gap_years"]) >= 592 and interval[b][0] > interval[a][1]
        else:
            assert p["cross"] == old[k]["cross"] and p["damage"] == old[k]["damage"]
        for label, rec in (("separate", old.get(k)), ("pooled", p)):
            if rec is None:
                continue
            for marker, floor in (("overlap", 3000), ("tv", 600)):
                if int(rec[marker]) >= floor:
                    for person, other in ((a, b), (b, a)):
                        bucket = geography[person, marker, label]
                        bucket["n"] += 1
                        bucket["marianas"] += region(people[other]) in ("Guam", "Saipan")
        if p["cross"] == "0" or k in excluded:
            if split:
                groups["across_local"].append(k)
            continue
        name = "across" if split else x["period"]
        groups[name].append(k)
        areas[(name, *sorted((region(x), region(y))))].append(k)
        if split and "Philippines" in (x["country"], y["country"]):
            groups["luzon_across"].append(k)
        elif not split and "Philippines" in (x["country"], y["country"]):
            groups["luzon_early"].append(k)

    shares = []
    for (person, marker, label), bucket in sorted(geography.items()):
        shares.append(dict(genetic_id=person, period=people[person]["period"], markers=marker,
                           run=label, n=bucket["n"], marianas=bucket["marianas"],
                           share=round(bucket["marianas"]/bucket["n"], 6)))
    write("pooled/baselines.tsv", shares)

    aggregate, matching, background, regional = [], [], [], []
    for group, keys in sorted(groups.items()):
        within = group in ("early", "late", "luzon_early")
        tables = [("separate", old), ("pooled", new)] if within else [("pooled", new)]
        for label, table in tables:
            if group == "across_local":
                covered = [k for k in keys if int(new[k]["overlap"]) >= 3000 and int(new[k]["tv"]) >= 600]
                assert all("LOCAL_TIME_CHECK" in model[k]["tags"] for k in covered)
                obs = [model[k] for k in covered if new[k]["damage"] == "0"]
            else:
                covered = [k for k in keys if table[k]["tier"]]
                obs = [table[k] for k in covered if available(table[k])]
            aggregate.append(dict(group=group, run=label, possible=len(keys), overlap=len(covered),
                                  min_mean_gap=min(float(new[k]["gap_years"]) for k in keys),
                                  min_interval_gap=min(max(0, interval[b][0] - interval[a][1],
                                                           interval[a][0] - interval[b][1]) for a, b in keys),
                                  **describe(obs)))
            if not within:
                continue
            shared = [k for k in keys if available(old[k]) and available(new[k])]
            if not shared:
                continue
            for subset, members in (("eligible", shared), ("distant", [k for k in shared if
                                    old[k]["background"] == new[k]["background"] == "1"])):
                matching.append(dict(period=group, run=label, subset=subset, **describe([table[k] for k in members])))
            for name, original in sorted(same_background.items()):
                selected = [k for k in keys if k in original]
                common = [k for k in selected if available(old[k]) and available(new[k])]
                assert all("PAIRED_CHECK" in model[k]["tags"] for k in common)
                background.append(dict(period=group, tag=name, run=label, original=len(selected),
                                       **describe([table[k] for k in common])))
    for (group, a, b), keys in sorted(areas.items()):
        tables = [("pooled", new)] if group == "across" else [("separate", old), ("pooled", new)]
        for label, table in tables:
            keep = [k for k in keys if available(table[k]) and (group == "across" or
                    (available(old[k]) and available(new[k])))]
            regional.append(dict(group=group, region1=a, region2=b, run=label, **describe([table[k] for k in keep])))
    for name, rows in (("coverage", aggregate), ("matched", matching),
                       ("original_background", background), ("matched_regions", regional)):
        write(f"pooled/{name}.tsv", rows)

    flags = {ids(x) for x in read("candidates.tsv")} | {ids(x) for x in pooled("candidates")}
    flags.update(k for k in groups["across_local"] if k in model and model[k]["tier"] != "0")
    comparisons = []
    for k in sorted(flags):
        a, b = k
        x, y = people[a], people[b]
        rec = new[k] if new[k]["cross"] == "1" else model[k]
        prior = old.get(k, {})
        group = x["period"] if x["period"] == y["period"] else "across"
        comparisons.append(dict(group=group, id1=a, id2=b, region1=region(x), region2=region(y),
                                gap_years=new[k]["gap_years"],
                                interval_gap=max(0, interval[b][0]-interval[a][1], interval[a][0]-interval[b][1]),
                                old_z=prior.get("Z_all") or "NA", old_tv_z=prior.get("Z_tv") or "NA",
                                old_tier=prior.get("tier") or "NA", pooled_z=rec["Z_all"], pooled_tv_z=rec["Z_tv"],
                                pooled_tier=rec["tier"], local=int(k in excluded or new[k]["cross"] == "0")))
    write("pooled/flag_comparison.tsv", comparisons)
    match_controls()


if __name__ == "__main__":
    compare()
