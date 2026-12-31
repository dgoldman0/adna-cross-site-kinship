"""Offline Study 89 audit using the standard library and published tables."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import isclose, sqrt
from pathlib import Path
from statistics import fmean
from io import StringIO
import argparse
import csv

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
SCORES = ("ancestry", "variants", "baseline", "place", "history", "raw_profile")
PARITIES = ("odd", "even")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def close(actual, expected):
    require(isclose(float(actual), float(expected), abs_tol=2e-9), (actual, expected))


def read(name):
    with (OUT / (name+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def files():
    hashes = {x["file"]: x["sha256"] for x in read("checksums")}
    require(set(hashes) == {f.name for f in OUT.glob("*.tsv") if f.name != "checksums.tsv"},
            "Inventory mismatch")
    for file, digest in hashes.items():
        data = (OUT/file).read_bytes()
        require(sha256(data).hexdigest() == digest, file)
        require(b"/home/" not in data and b"/media/" not in data, "Local path in table")
    pins = {x["input"]: x["sha256"] for x in read("inputs")}
    for file in ("DESIGN.md", "prepare.py", "profiles.py", "evaluate.py"):
        require(sha256((ROOT/file).read_bytes()).hexdigest() == pins[file], file)
    prior = {r["input"]: r["sha256"] for r in csv.DictReader(
        (ROOT.parent/"87_mini_y_time_depth/outputs/inputs.tsv").read_text().splitlines(), delimiter="\t")}
    for key in ("store_manifest", "collection", "network", "markers_snp", "panel_tsv",
                "panel_npz", "merge_manifest", "pedigrees", "relationships", "calendar"):
        require(prior[key] == pins[key], key)
    require(pins["mini_y_summary"] == "34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21",
            "Wrong input census")


def census():
    rows = read("roster")
    states = {r["state"]: r for r in read("states")}
    require(len(rows) == len({p["master"] for p in rows}) == len({p["assay_id"] for p in rows})
            == 8586 and len(states) == 93, "Unexpected cohort or states")
    clusters = Counter(k.split(":")[0] for k in states)
    require(len(clusters) == 92 and len({r["chrom"] for r in states.values()}) == 21,
            "Interval or chromosome count")
    require(all(r["chrom"] == "15" and r["evaluation"] == "0"
                for k, r in states.items() if clusters[k.split(":")[0]] > 1),
            "Multiple state interval")
    require(Counter(p["role"] for p in rows) ==
            dict(evaluation=587, excluded=2552, history=3801, calibration=1646), "Roster")
    held = {p["site"] for p in rows[7999:]}
    for i, r in enumerate(rows):
        s = r["site"]
        cal = int(sha256(("89|"+s).encode()).hexdigest(), 16) % 3 == 0
        role = ("evaluation" if i >= 7999 else "excluded" if not s or s in held
                else "calibration" if cal else "history")
        require(r["role"] == role and int(r["row"]) == i, "Role or row mismatch")
        h = set(r["observed_states"].split(",")) - {"."}
        require(h <= states.keys() and len(h) == int(r["calls"]), "Call count")
        r["hit"] = h
        r["peaks"] = {states[k]["peak"] for k in h}
        r["chrom"] = Counter(states[k]["chrom"] for k in h)
        require(len(r["chrom"]) == int(r["chromosomes"]), "Chromosome count")
        if r["last"] != "NA":
            require(float(r["first"]) <= float(r["last"]), "Inverted date")
    require(sum(bool(p["hit"]) for p in rows) == 2471, "Atlas census")
    for role in ("history", "calibration", "evaluation"):
        calls = Counter(k for p in rows if p["role"] == role for k in p["hit"])
        require(all(calls[k] == int(r[role]) for k, r in states.items()), "State census")
    for r in read("abundance"):
        chosen = [p for p in rows if (p["role"], p["chromosomes"]) == (r["role"], r["chromosomes"])]
        require(len(chosen) == int(r["people"]) and sum(len(p["hit"]) for p in chosen) == int(r["calls"])
                and len({p["site"] for p in chosen}) == int(r["sites"]), "Breadth")
    return rows, states


def profiles(rows, states):
    cell_n, cell_hit = Counter(), Counter()
    for p in rows:
        if p["role"] != "history":
            continue
        for scale in ("region", "country", "region_time", "country_time"):
            label = p[scale.split("_")[0]]
            if label.lower() in ("", "unknown", "..", "na", "other"):
                continue
            cell = (scale, label, p["period"] if "_" in scale else "all")
            cell_n[cell] += 1
            for k in p["hit"]:
                cell_hit[cell, k] += 1
    by_type = defaultdict(dict)
    for r in read("histories"):
        cell = (r["scale"], r["place"], r["period"])
        marker = r["state"]
        require(int(r["sample"]) == cell_n[cell] >= 10 and cell_hit[cell, marker] == int(r["strict"]),
                "History support")
        n = int(r["observed"])
        require(int(r["strict"]) <= n <= cell_n[cell], "Observations")
        pooled = float(states[marker]["history_frequency"])
        score = sqrt(cell_n[cell])*(n*float(r["frequency"])+20*pooled)/(n+20)
        by_type[cell[0], marker][cell[1:]] = (score, float(r["mass"]))
    require(len(by_type) == 4*93, "History coverage")
    for (scale, marker), block in by_type.items():
        require(len(block) == sum(s == scale and v >= 10 for (s, _, _), v in cell_n.items()),
                "Missing cells")
        total = sum(s for s, _ in block.values())
        for score, mass in block.values():
            close(mass, score/total)
    known = {}
    for r in read("profiles"):
        i, scale = int(r["row"]), r["scale"]
        if (i, scale) not in known:
            p = rows[i]
            value = Counter()
            for k in p["hit"]:
                w = 1 / (len(p["chrom"])*p["chrom"][states[k]["chrom"]])
                for loc, (_, mass) in by_type[scale, k].items():
                    value[loc] += mass*w
            known[i, scale] = value
        v = known[i, scale]
        close(r["mass"], v[r["place"], r["period"]])
        close(r["mass"], sorted(v.values(), reverse=True)[int(r["rank"])-1])
    require(len(known) == 416, "Personal profiles")
    return known


def pairs(rows, known):
    edges = read("pairs")
    by_id = {(int(e["later"]), int(e["earlier"])): e for e in edges}
    require(len(edges) == len(by_id) == 1603, "Duplicate or missing pair")
    labels = {x["state"]: x for x in read("states")}
    peaks = defaultdict(Counter)
    for p in rows:
        if p["role"] != "evaluation":
            continue
        for k in p["hit"]:
            count = p["chrom"][labels[k]["chrom"]]
            peaks[int(p["row"])][labels[k]["peak"]] += 1/(count*len(p["chrom"]))
    for f in read("flow"):
        selected = [p for p in rows if p["role"] == f["role"]]
        counts = Counter(people=len(selected), possible=len(selected)*(len(selected)-1)//2)
        callers = [p for p in selected if len(p["chrom"]) >= int(f["chromosomes"])]
        counts["carriers"] = len(callers)
        for a, b in combinations(callers, 2):
            counts["carrier_pairs"] += 1
            if not a["site"] or not b["site"] or "NA" in (a["first"], b["first"]):
                continue
            counts["dated_sites"] += 1
            if a["site"] == b["site"]:
                continue
            counts["cross_site"] += 1
            if float(a["first"]) < float(b["first"]):
                a, b = b, a
            delta = float(a["first"])-float(b["last"])
            if delta < 500:
                continue
            counts["separated"] += 1
            if a["hit"] & b["hit"]:
                continue
            counts["disjoint"] += 1
            if f["role"] != "evaluation" or f["chromosomes"] != "2":
                continue
            i, j = int(a["row"]), int(b["row"])
            e = by_id[i, j]
            close(e["min_gap_years"], delta)
            close(e["peak"], sum(sqrt(v*peaks[j][key]) for key, v in peaks[i].items()))
            require(min(int(e[t+"_joint"]) for t in PARITIES) >= 2000, "Joint coverage")
            require(int(e["different_peaks"]) == (not a["peaks"] & b["peaks"])
                    and int(e["within_region"]) == (a["region"] == b["region"]), "Sensitivity flag")
            for scale in ("country_time", "region_time"):
                close(e[scale], sum(sqrt(x*known[j, scale][loc]) for loc, x in known[i, scale].items()))
        for k, count in counts.items():
            require(count == int(f[k]), (k, count, f[k]))
        require(int(f["assessable"]) <= counts["disjoint"], "Support")
    return edges


def outcomes(rows, edges):
    queries = read("queries")
    tables = {(s["comparison"], s["predictors"]): s for s in read("rankings")}
    grouped = defaultdict(list)
    for e in edges:
        grouped[e["later"]].append(e)
    for r in queries:
        name, fold, person = r["comparison"], r["predictors"], r["query"]
        if name == "one_or_more":
            continue  # Only the by-query results for the larger sensitivity run are archived.
        candidates = [e for e in grouped[person] if name in ("main", "country_target") or e[name] == "1"]
        query_country = rows[int(person)]["country"]
        def value(e, key):
            if key == "truth" and name == "country_target":
                return int(rows[int(e["earlier"])]["country"] == query_country)
            return float(e[fold+"_"+key])
        sites = [rows[int(e["earlier"])]["site"] for e in candidates]
        require(len(candidates) == int(r["candidates"]) >= 5 and len(set(sites)) >= 3, "Choices")
        wins, n = Counter(), 0
        for i, j in combinations(range(len(candidates)), 2):
            a, b = candidates[i], candidates[j]
            diff = value(a, "truth") - value(b, "truth")
            if sites[i] == sites[j] or not diff:
                continue
            n += 1
            for k in SCORES:
                delta = diff * (value(a, k)-value(b, k))
                wins[k] += 1 if delta > 0 else 0 if delta < 0 else .5
        require(int(r["comparisons"]) == n > 0, "Alternatives")
        for k in SCORES:
            close(r[k], wins[k]/n)
    for (name, fold), table in tables.items():
        if fold == "average":
            for k in SCORES:
                close(table[k], fmean(float(tables[name, f][k]) for f in PARITIES))
        else:
            items = [q for q in queries if (q["comparison"], q["predictors"]) == (name, fold)]
            sites = {q["site"] for q in items}
            require(len(items) == int(table["queries"]) and len(sites) == int(table["later_sites"]),
                    "Query census")
            for k in SCORES:
                close(table[k], fmean(fmean(float(q[k]) for q in items if q["site"] == s) for s in sites))
        close(table["gain"], float(table["history"])-float(table["baseline"]))
    return tables["main", "average"]


def participation(rows, edges):
    """Recount both roles, including people who never qualified as a later query."""
    selected = {int(q["query"]) for q in read("queries") if q["comparison"] == "main"}
    earlier = defaultdict(list)
    later = defaultdict(list)
    for e in edges:
        i, j = int(e["later"]), int(e["earlier"])
        earlier[i].append(j)
        if i in selected:
            later[j].append(i)
    counts = Counter()
    data = StringIO()
    writer = csv.writer(data, delimiter="\t", lineterminator="\n")
    writer.writerow(["row", "master", "site", "later_role", "eligible_earlier_people",
                     "eligible_earlier_sites", "orderings_as_later", "ranked_later_people",
                     "ranked_later_sites", "orderings_as_earlier"])
    for i, r in enumerate(rows):
        if r["role"] != "evaluation":
            continue
        sites = Counter(rows[j]["site"] for j in earlier[i])
        if len(r["chrom"]) < 2:
            role = "fewer_than_two_chromosomes"
        elif not r["site"] or "NA" in (r["first"], r["last"]):
            role = "missing_site_or_date"
        elif not earlier[i]:
            role = "no_earlier_candidate"
        elif len(earlier[i]) < 5 or len(sites) < 3:
            role = "too_few_candidates_or_sites"
        else:
            role = "ranked"
        require((i in selected) == (role == "ranked"), "Query eligibility")
        a = sum(n*(len(earlier[i])-n) for n in sites.values())//2 if i in selected else 0
        b = sum(rows[k]["site"] != r["site"] for j in later[i] for k in earlier[j])
        counts.update(later=a, earlier=b)
        writer.writerow([i, r["master"], r["site"], role, len(earlier[i]), len(sites), a,
                         len(later[i]), len({rows[j]["site"] for j in later[i]}), b])
    require(counts == dict(later=23481, earlier=2*23481), "Candidate contributions")
    return data.getvalue()


def labels_alone(rows, edges):
    """Compare untrained scores on exactly the same queries and outcome orderings."""
    grouped = defaultdict(list)
    for e in edges:
        grouped[e["later"]].append(e)
    queries = read("queries")
    scores = read("rankings")
    data = StringIO()
    writer = csv.writer(data, delimiter="\t", lineterminator="\n")
    writer.writerow(["comparison", "predictors", "queries", "sites", "orderings",
                     "peak_tie_fraction", "peak_accuracy", "profile_accuracy", "difference"])
    for name in ("main", "reciprocal", "different_peaks", "within_region", "country_target"):
        record = {}
        for fold in PARITIES:
            by_site = defaultdict(list)
            n = total = 0
            for q in queries:
                if q["comparison"] != name or q["predictors"] != fold:
                    continue
                query = q["query"]
                country = rows[int(query)]["country"]
                candidates = [e for e in grouped[query] if name in ("main", "country_target") or e[name] == "1"]
                def truth(e):
                    if name == "country_target":
                        return int(rows[int(e["earlier"])]["country"] == country)
                    return float(e[fold+"_truth"])
                ties = wins = count = 0
                for a, b in combinations(candidates, 2):
                    if rows[int(a["earlier"])]["site"] == rows[int(b["earlier"])]["site"]:
                        continue
                    delta = truth(a)-truth(b)
                    if not delta:
                        continue
                    diff = delta*(float(a["peak"])-float(b["peak"]))
                    ties += diff == 0
                    wins += 1 if diff > 0 else 0 if diff < 0 else .5
                    count += 1
                require(count == int(q["comparisons"]) > 0, "Label comparison set")
                by_site[q["site"]].append((ties/count, wins/count, float(q["raw_profile"])))
                n += 1
                total += count
            ties, peaks, full = [fmean(fmean(r[k] for r in people) for people in by_site.values())
                                 for k in range(3)]
            s, = [r for r in scores if r["comparison"] == name and r["predictors"] == fold]
            close(full, s["raw_profile"])
            require(total == int(s["comparisons"]), "Label support")
            record[fold] = (n, len(by_site), total, ties, peaks, full, full-peaks)
        record["average"] = tuple(map(fmean, zip(*record.values())))
        for fold, values in record.items():
            writer.writerow([name, fold, *(f"{x:.10g}" for x in values)])
    return data.getvalue()


def check_omissions(rows, edges, omissions):
    """For each query, subtract the comparisons involving a given earlier site."""
    by_person = defaultdict(list)
    for e in edges:
        by_person[int(e["later"])].append(e)
    scores = {}
    for i, candidates in by_person.items():
        if len(candidates) < 5:
            continue
        sites = Counter(rows[int(e["earlier"])]["site"] for e in candidates)
        counts, wins = Counter(), Counter()
        for a, b in combinations(candidates, 2):
            x, y = (rows[int(e["earlier"])]["site"] for e in (a, b))
            if x == y:
                continue
            gain = 0.
            for f in PARITIES:
                delta = float(a[f+"_truth"]) - float(b[f+"_truth"])
                require(delta != 0, "Unexpected tied genetic outcome")
                for k, direction in (("history", 1), ("baseline", -1)):
                    diff = delta * (float(a[f+"_"+k]) - float(b[f+"_"+k]))
                    gain += .5 * direction * (1 if diff > 0 else 0 if diff < 0 else .5)
            for s in (None, x, y):
                counts[s] += 1
                wins[s] += gain
        scores[i] = (sites, counts, wins)
    for r in omissions:
        s = r["omitted"]
        group = defaultdict(list)
        comparisons = 0
        for i, (sites, counts, wins) in scores.items():
            site = rows[i]["site"]
            if site == s or sum(sites.values())-sites[s] < 5 or len(sites.keys()-{s}) < 3:
                continue
            n = counts[None] - counts[s]
            comparisons += n
            group[site].append((wins[None]-wins[s])/n)
        require(comparisons == int(r["comparisons"]) and len(group) == int(r["later_sites"]),
                "Omission support")
        close(fmean(map(fmean, group.values())), r["gain"])


def check_decision(rows, primary, edges):
    decision, = read("decision")
    omitted = read("omit_site")
    require({s["omitted"] for s in omitted} ==
            {rows[int(e[role])]["site"] for role in ("later", "earlier") for e in edges}, "Site omissions")
    check_omissions(rows, edges, omitted)
    close(min(float(o["gain"]) for o in omitted), decision["min_omission"])
    close(primary["gain"], decision["gain"])
    control = read("permutations")
    require(len(control) == 999, "Exchange count")
    for k, draw in enumerate(control, 1):
        require(k == int(draw["draw"]), "Draw order")
        close(draw["gain"], fmean(float(draw[f]) for f in PARITIES)-float(primary["baseline"]))
    tail = (1 + sum(float(d["gain"]) >= float(primary["gain"])-1e-12 for d in control))/1000
    close(tail, decision["upper_tail"])
    require(float(primary["ancestry"]) > .5 and tail > .05 and float(primary["gain"]) < .01
            and float(decision["min_omission"]) < 0 and decision["status"] == "advantage_not_demonstrated",
            "Decision")
    print(f"PASS. {len(edges)} pairs, {int(float(primary['queries']))} queries, "
          f"gain {float(primary['gain'])*100:+.3f} percentage points, upper tail {tail:.3f}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--participation", action="store_true", help="print the role table and exit")
    parser.add_argument("--labels", action="store_true", help="print the untrained comparison and exit")
    args = parser.parse_args()
    files()
    roster, markers = census()
    inspected = pairs(roster, profiles(roster, markers))
    report = participation(roster, inspected)
    if args.participation:
        print(report, end="")
        raise SystemExit
    labels = labels_alone(roster, inspected)
    if args.labels:
        print(labels, end="")
        raise SystemExit
    require(labels.encode() == (ROOT/"labels.tsv").read_bytes(), "Labels alone")
    require(report.encode() == (ROOT/"participation.tsv").read_bytes(), "Role report")
    check_decision(roster, outcomes(roster, inspected), inspected)
