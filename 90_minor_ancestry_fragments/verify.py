"""Independent checks on the compact records. Use --masks to replay random positions."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import fsum, isclose, log
from pathlib import Path
from statistics import fmean
import argparse
import csv

ROOT = Path(__file__).resolve().parent
OUT = ROOT/"outputs"
PRE = ROOT.parent/"89_mini_y_demographic_profiles"
PANELS = ("regional", "period", "all_clusters")
COLUMNS = ("pooled", "best", "random_one", "variants", "gain")
R = 128


def check(ok, key):
    if not ok:
        raise ValueError(key)


def close(x, y):
    check(isclose(float(x), float(y), abs_tol=1e-10, rel_tol=1e-10), (x, y))


def read(file, folder=OUT):
    with (folder/(file+".tsv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(file):
    return sha256(file.read_bytes()).hexdigest()


def inventory():
    files = {r["file"]: r["sha256"] for r in read("checksums")}
    check(set(files) == {p.name for p in OUT.glob("*.tsv") if p.name != "checksums.tsv"} |
          {"analyze.py"}, "File inventory")
    for name, value in files.items():
        check(sha((ROOT if name.endswith(".py") else OUT)/name) == value, name)
    pins = {r["input"]: r["sha256"] for r in read("inputs")}
    old = {r["input"]: r["sha256"] for r in read("inputs", PRE/"outputs")}
    for file in ("extract.py", "fragments.py", "DESIGN.md"):
        check(sha(ROOT/file) == pins[file], file)
    for file in ("prepare.py", "profiles.py", "DESIGN.md"):
        check(sha(PRE/file) == pins["study89_"+file] == old[file], file)
    for file in ("roster", "states", "inputs"):
        check(sha(PRE/"outputs"/(file+".tsv")) == pins["study89_"+file], file)
    for k in set(old)-{"prepared", "prepare.py", "profiles.py", "evaluate.py", "DESIGN.md"}:
        check(pins[k] == old[k], k)
    chrom = read("chromosomes")
    check([int(r["chrom"]) for r in chrom] == list(range(1, 23)), "Chromosome order")
    check([sum(int(r[k]) for r in chrom) for k in ("clusters", "states", "regional", "rare_cols",
                                                   "common_cols")] == [3131, 3204, 93, 8425, 64456], "Panels")


def roster():
    old = read("roster", PRE/"outputs")
    sources = read("sources")
    sites = defaultdict(set)
    groups = {}
    for s in sources:
        key = s["country"], s["region"]
        groups[key] = (s["pair"], s["side"])
        ix = [r["row"] for r in old if r["role"] == "history" and (r["country"], r["region"]) == key]
        check(ix == s["history_rows"].split(",") and len(ix) == int(s["people"]), "History rows")
        check(len({old[int(k)]["site"] for k in ix}) == int(s["sites"]), "History sites")
    check(len(groups) == len(sources) == 20, "Source pairs")
    donors = {r["row"]: r for r in read("donors")}
    expected = set()
    for row in old:
        if row["role"] != "excluded" and row["site"]:
            sites[row["role"]].add(row["site"])
        g = groups.get((row["country"], row["region"]))
        if row["role"] == "evaluation" and row["site"] and g:
            expected.add(row["row"])
            d = donors[row["row"]]
            check((d["pair"], d["side"]) == g and all(row[k] == d[k] for k in d
                  if k not in ("pair", "side")), "Donor mismatch")
    check(sum(map(len, sites.values())) == len(set.union(*sites.values())), "Site overlap")
    check(expected == set(donors) and len(donors) == 403 and
          len({d["site"] for d in donors.values()}) == 259, "Donor set")
    states = {r["state"] for r in read("states", PRE/"outputs")}
    events = defaultdict(list)
    for e in read("events"):
        check(e["row"] in donors and int(e["regional"]) == int(e["state"] in states), "State identity")
        check(int(e["positions"]) >= int(e["observed"]) >= int(e["minor"]) >= 2 and
              int(e["observed"])*2 >= int(e["positions"]), "Carrier threshold")
        if min(int(e["n_first"]), int(e["n_second"])) < 10:
            check(e["score"] == "NA", "Poor observation")
        else:
            close(e["score"], log(max(1e-6, float(e["first"]))/max(1e-6, float(e["second"]))))
        events[e["row"]].append(e)
    for key in donors:
        called = {e["state"] for e in events[key] if e["regional"] == "1"}
        check(called == set(old[int(key)]["observed_states"].split(","))-{"."}, "Census")
        check(len(events[key]) == len({e["state"] for e in events[key]}), "Duplicate state")
    return donors, events


def near(score):
    return log(1.1) <= abs(score) < log(3.)


def credit(value):
    return .5 if abs(value) <= 1e-10 else float(value > 0)


def group_stats(rows, fields, minimum=1):
    by_site = defaultdict(list)
    for r in rows:
        by_site[r["pair"], r["side"], r["site"]].append(r)
    freq = Counter((p, s) for p, s, site in by_site)
    pairs = {p for p, _ in freq if min(freq[p, "1"], freq[p, "-1"]) >= minimum}
    values = {}
    if pairs:
        for k in fields:
            values[k] = fsum(fmean(float(r[k]) for r in members)/freq[p, side]
                             for (p, side, site), members in by_site.items() if p in pairs)/(2*len(pairs))
    return pairs, values


def selection(donors, events):
    cases = read("selected")
    check(len(cases) == len({(x["panel"], x["row"]) for x in cases}) == len(donors)*3, "Case count")
    for x in cases:
        row, panel = x["row"], x["panel"]
        check(all(donors[row][k] == x[k] for k in ("site", "pair", "side")), "Case label")
        obs = [e for e in events[row] if panel == "all_clusters" or e["regional"] == "1"]
        col = "period_score" if panel == "period" else "score"
        measured = [e for e in obs if e[col] != "NA"]
        check(len(obs) == int(x["calls"]) and len(measured) == int(x["measured"]) and
              sum(abs(float(e[col])) >= log(3.) for e in measured) == int(x["strong"]), "Support")
        chosen = {}
        for e in sorted(measured, key=lambda e: (-abs(float(e[col])), e["state"])):
            if near(float(e[col])):
                chosen.setdefault(int(e["chrom"]), e)
        use = [chosen[c] for c in sorted(chosen)]
        check((",".join(e["state"] for e in use) or ".") == x["states"] and
              len(use) == int(x["weak_chrom"]), "Chromosome selection")
        if not use:
            check(all(x[k] == "NA" for k in COLUMNS), "Unscorable case")
            continue
        sign = int(x["side"])
        scores = [sign*float(e[col]) for e in use]
        a, b = credit(fsum(scores)), credit(max(scores, key=abs))
        for k, v in zip(COLUMNS, (a, b, fmean(map(credit, scores)),
                                   credit(sign*fsum(float(e["variants"]) for e in use)), a-b)):
            close(x[k], v)
    for s in read("selection"):
        rule, pair = s["rule"], s["pair"]
        rows = [r for r in cases if r["panel"] == s["panel"] and pair in ("balanced", "supported", r["pair"])
                and int(r["weak_chrom"]) >= (3 if rule == "three_plus" else 2)
                and (rule != "two_only" or int(r["weak_chrom"]) == 2)
                and (rule != "no_strong" or int(r["strong"]) == 0)]
        valid, stats = group_stats(rows, COLUMNS, 3 if pair == "supported" else 1)
        counted = [r for r in rows if r["pair"] in valid]
        check(len(rows) == int(s["eligible"]) and len(counted) == int(s["counted"]) and
              len(valid) == int(s["pairs"]) and len({r["site"] for r in counted}) == int(s["sites"]),
              "Selected support")
        check(sum(float(r["gain"]) == 1 for r in counted) == int(s["rescued"]) and
              sum(float(r["gain"]) == -1 for r in counted) == int(s["lost"]), "Reversals")
        for k, value in stats.items():
            close(s[k], value)
    return cases


def coverage(donors, trials):
    check(len(trials) == len(donors)*3*5, "Placement table")
    for r in trials:
        check(sum(int(r[k]) for k in ("zero", "one", "two", "three_plus")) == R, "Trial totals")
        check(int(r["weak_three_plus"]) <= int(r["three_plus"]) and
              int(r["weak_two"])+int(r["weak_three_plus"]) <= int(r["two"])+int(r["three_plus"]),
              "Weak counts")
        for m in (2, 3):
            n = int(r["weak_three_plus"])+(int(r["weak_two"]) if m == 2 else 0)
            check(all(0 <= float(r[k+str(m)]) <= n+1e-8 for k in ("pooled", "best", "single")), "Wins")
    for s in read("coverage"):
        group = [r for r in trials if r["panel"] == s["panel"] and r["fraction"] == s["fraction"]
                 and s["pair"] in ("all", r["pair"])]
        check(len(group)*R == int(s["trials"]), "Placement exposure")
        for k in ("zero", "one", "two", "three_plus", "strong", "weak_one", "weak_two",
                  "weak_three_plus", "exclusively_weak"):
            check(sum(int(r[k]) for r in group) == int(s[k]), k)
        for m in (2, 3):
            scored = []
            for r in group:
                n = int(r["weak_three_plus"])+(int(r["weak_two"]) if m == 2 else 0)
                if n:
                    scored.append(dict(**donors[r["row"]], **{k: float(r[k+str(m)])/n
                                                             for k in ("pooled", "best", "single")}))
            valid, stats = group_stats(scored, ("pooled", "best", "single"))
            check(len(valid) == int(s["pairs"+str(m)]) and len(scored) == int(s["donors"+str(m)])
                  and sum(x["pair"] in valid for x in scored) == int(s["counted"+str(m)]), "Donors")
            for k, value in stats.items():
                close(s[k+str(m)], value)
        if s["panel"] == "common":
            rows = [dict(**donors[r["row"]], rate=float(r["common_wins"])/R) for r in group]
            close(group_stats(rows, ["rate"])[1]["rate"], s["common_accuracy"])
    return next(float(s["common_accuracy"]) for s in read("coverage") if
                (s["panel"], s["fraction"], s["pair"]) == ("common", "0.1", "all"))


def masks(donors, events, trials):
    """Rebuild both donor-only panels from positive observations, independent of the scorer."""
    import numpy as np
    coords = {}
    for info in read("chromosomes"):
        c = info["chrom"]
        x = np.random.default_rng([9001, int(c)]).random((len(donors), R))
        check(sha256(x.astype("<f8").tobytes()).hexdigest() == info["starts_sha256"], "Mask seed")
        coords[c] = float(info["start_cm"]), float(info["end_cm"]), x
    lookup = {(r["panel"], r["row"], r["fraction"]): r for r in trials}
    strict = {(r["panel"], r["row"], r["fraction"]): r
              for r in read("all_weak_donors", ROOT/"checks")}
    for i, (key, person) in enumerate(donors.items()):
        for panel in ("regional", "all_clusters"):
            obs = [e for e in events[key] if panel == "all_clusters" or e["regional"] == "1"]
            for f in ("0.02", "0.05", "0.1"):
                x = lookup[panel, key, f]
                present = [set() for _ in range(R)]
                strong = set()
                chosen = [dict() for _ in range(R)]
                for e in sorted(obs, key=lambda e: e["state"]):
                    lo, hi, u = coords[e["chrom"]]
                    a, b = (float(e["lo"])-lo)/(hi-lo), (float(e["hi"])-lo)/(hi-lo)
                    v = float(e["score"]) if e["score"] != "NA" else 0.
                    c = int(e["chrom"])
                    start = u[i]
                    # Does [a,b] fit in the ordinary interval or its part across the left end?
                    stop = start+2*float(f)
                    for j in np.flatnonzero(((a >= start) & (b <= stop)) | (b <= stop-1)):
                        present[j].add(c)
                        if abs(v) >= log(3.):
                            strong.add(j)
                        if near(v) and abs(v) > abs(chosen[j].get(c, 0.)):
                            chosen[j][c] = v*int(person["side"])
                for j, name in enumerate(("zero", "one", "two", "three_plus")):
                    check(sum(min(3, len(p)) == j for p in present) == int(x[name]), "Mask inclusion")
                    if j:
                        check(sum(min(3, len(p)) == j for p in chosen) == int(x["weak_"+name]), "Mask weakness")
                check(len(strong) == int(x["strong"]), "Excluded strong evidence")
                check(sum(j not in strong and len(d) >= 2 for j, d in enumerate(chosen)) ==
                      int(x["exclusively_weak"]), "Weak only")
                for m in (2, 3):
                    vals = [[d[c] for c in sorted(d)] for d in chosen if len(d) >= m]
                    close(sum(credit(fsum(y)) for y in vals), x["pooled"+str(m)])
                    close(sum(credit(max(y, key=abs)) for y in vals), x["best"+str(m)])
                    close(sum(fmean(map(credit, y)) for y in vals), x["single"+str(m)])
                no_strong = [[d[c] for c in sorted(d)] for j, d in enumerate(chosen)
                             if j not in strong and len(d) >= 3]
                r = strict.get((panel, key, f))
                check(len(no_strong) == (int(r["placements"]) if r else 0), "No strong call")
                if r:
                    close(fmean(credit(fsum(y)) for y in no_strong), r["pooled"])
                    close(fmean(credit(max(y, key=abs)) for y in no_strong), r["best"])
    print("PASS. Rebuilt all 154,752 donor-only masks for both pattern collections.")


def decision(cases, actual):
    draws = read("control")
    tail = (1+sum(float(r["accuracy"]) >= actual-1e-10 for r in draws))/1000
    check(len(draws) == 999 and tail <= .05 and actual > .5, "Common control")
    for r in read("decision"):
        close(actual, r["control"])
        close(tail, r["upper_tail"])
        s, = [x for x in read("selection") if (x["panel"], x["rule"], x["pair"]) ==
              (r["panel"], "three_plus", "supported")]
        check(r["eligible"] == s["eligible"] and r["donors"] == s["counted"] and
              r["sites"] == s["sites"] and r["pairs"] == s["pairs"], "Support rule")
        if r["panel"] == "regional":
            check(int(r["eligible"]) == 8 and int(r["pairs"]) == 0 and
                  r["status"] == "insufficient_support", "Primary decision")
        else:
            check(r["status"] == "descriptive", "Unexpected primary")
        if int(r["pairs"]) > 1:
            for k in COLUMNS:
                close(r[k], s[k])
            sub = [x for x in cases if x["panel"] == r["panel"] and int(x["weak_chrom"]) >= 3]
            valid, _ = group_stats(sub, ["gain"], 3)
            close(min(group_stats([x for x in sub if x["pair"] != p], ["gain"], 3)[1]["gain"]
                      for p in valid), r["min_omission"])
    print(f"PASS. 403 donors, 259 sites, 8 donors with at least three weak regional calls, control {actual:.4%}, p={tail:.3f}.")


def supplementary(rows):
    for line in (ROOT/"checks/checksums.tsv").read_text().splitlines()[1:]:
        name, value = line.split("\t")
        check(sha(ROOT/name) == value, name)
    by_key = {(r["fraction"], r["panel"], r["row"]): r for r in rows}
    stats = read("all_weak_donors", ROOT/"checks")
    for r in stats:
        v = by_key[r["fraction"], r["panel"], r["row"]]
        check(0 < int(r["placements"]) <= min(int(v["exclusively_weak"]), int(v["weak_three_plus"])),
              "Strict subset")
    for s in read("all_weak", ROOT/"checks"):
        sub = [r for r in stats if r["fraction"] == s["fraction"] and r["panel"] == s["panel"]
               and s["pair"] in ("balanced", "supported", r["pair"])]
        valid, vals = group_stats(sub, ("pooled", "best"), 3 if s["pair"] == "supported" else 1)
        check(len(sub) == int(s["donors"]) and sum(int(r["placements"]) for r in sub) == int(s["trials"])
              and len(valid) == int(s["pairs"]) and sum(r["pair"] in valid for r in sub) == int(s["counted"]),
              "No strong placement totals")
        if vals:
            close(vals["pooled"], s["pooled"])
            close(vals["best"], s["best"])
            close(vals["pooled"]-vals["best"], s["gain"])
    summary = {(x["fraction"], x["panel"]): x for x in read("coverage") if x["pair"] == "all"}
    for r in read("opportunity", ROOT/"checks"):
        s = summary[r["fraction"], r["panel"]]
        prefix = "" if r["kind"] == "any" else "weak_"
        check(sum(int(s[prefix+k]) for k in ("one", "two", "three_plus")[int(r["minimum"])-1:]) ==
              int(r["observed"]), "Opportunity counts")
        close(float(r["rate"])*int(s["trials"]), r["expected"])
    for r in read("uncertainty", ROOT/"checks"):
        s = summary[r["fraction"], r["panel"]]
        close(s["pooled3"], r["pooled"])
        close(s["best3"], r["best"])
        close(float(s["pooled3"])-float(s["best3"]), r["gain"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--masks", action="store_true")
    args = parser.parse_args()
    inventory()
    donors, events = roster()
    cases = selection(donors, events)
    rows = read("placements")
    decision(cases, coverage(donors, rows))
    supplementary(rows)
    if args.masks:
        masks(donors, events, rows)
