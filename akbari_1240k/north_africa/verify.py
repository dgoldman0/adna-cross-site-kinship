"""Verify the North Africa follow-up with the standard library and tracked tables."""
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations, product
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
SCREEN = HERE.parent / "screen/outputs"
RUNS = ("punic", "southeast", "southwest", "internal")
WEST = ("Algeria", "Canaries")
CHROMS = set(range(1, 23))
TABLES = set("""affinity carthage chromosomes coverage groups inputs manifests moments omissions
                overlap peers people ranking specificity specimens substitutions targets tests tracts""".split())


def require(condition, problem):
    if not condition:
        raise ValueError(problem)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def unique(rows, key):
    result = {key(r): r for r in rows}
    require(len(result) == len(rows), "Duplicate keys")
    return result


def group(rows, key):
    out = defaultdict(list)
    for r in rows:
        out[key(r)].append(r)
    return out


def load(out):
    files = unique(read(out / "checksums.tsv"), lambda r: r["file"])
    require(set(files) == {k + ".tsv" for k in TABLES}
            == {f.name for f in out.glob("*.tsv")} - {"checksums.tsv"}, "Incomplete table list")
    for name, row in files.items():
        require(sha(out / name) == row["sha256"], "Digest mismatch " + name)
        require(not re.search(r"/(?:home|media|tmp|Users)/|[A-Za-z]:\\", (out / name).read_text()),
                "Private path in " + name)
    require(files["inputs.tsv"]["sha256"] ==
            "14ef0ef27d1fc425dcc8a07b4a509309fe145b46a318cd3c5233974d413563c6", "Input manifest changed")
    data = {k: read(out / (k + ".tsv")) for k in TABLES}
    pins = unique(data["inputs"], lambda r: r["input"])
    roots = {"screen": SCREEN, "intake": HERE.parent / "outputs",
             "study36": HERE.parents[1] / "36_punic_greek_med/outputs"}
    for name, row in pins.items():
        source, _, file = name.partition("/")
        if source in roots:
            path = (SCREEN.parent if name == "screen/checksums.tsv" else roots[source]) / file
            require(path.stat().st_size == int(row["bytes"]) and sha(path) == row["sha256"], name)
    prior = {r["name"]: r["sha256"] for r in read(SCREEN / "inputs.tsv")}
    require(len(pins) == 60 and pins["screen/checksums.tsv"]["sha256"] ==
            "5857970bc07fc81984be97e34ccf11b2c338c2ae336a3b4c6904ecac849192ec", "Different source")
    for name, key in (("bundle", "merge_manifest.tsv"), ("collection", "checksums.tsv"),
                      ("merged.jsonl", "merged.jsonl")):
        require(pins[name]["sha256"] == prior[key], name)
    for file in ("screen_panel.tsv", "fit_files.tsv"):
        for row in read(SCREEN / file):
            if row["screen"] == "joint":
                require(pins["joint/" + row["name"]]["sha256"] == row["sha256"], row["name"])
    return data


def pair(r):
    return tuple(sorted([r["a"], r["b"]]))


def test_key(r):
    return r["run"], pair(r)


def cohorts(data, people):
    groups = {}
    for label, rows in group(data["groups"], lambda r: r["group"]).items():
        groups[label] = set(unique(rows, lambda r: r["id"]))
        require(groups[label] <= people.keys(), label)
    sizes = dict(SE2500=34, SW1200=161, Carthage=14, Maghreb=70, islands=18,
                 discovery=15, nominees=19, eligible=123, selected=17, others=106,
                 Algeria=3, Canaries=11, Iberia=80, Italy=49, Nubia=17, Levant=18,
                 peers_punic=24, peers_southeast=29, peers_southwest=106, peers_internal=105)
    require({k: len(v) for k, v in groups.items()} == sizes, "Group sizes")
    held = {r["capture"] for r in read(HERE.parent / "outputs/identity_review.tsv")}
    held.update(g for r in read(SCREEN / "identity_review.tsv") for g in pair(r))
    require(held.isdisjoint(people) and len(people) == 450, "Identity or roster change")
    for k, region, bp in (("SW1200", "SW", "1200"), ("SE2500", "SE", "2500")):
        require(all(people[g]["region"] == region and people[g]["mean_bp"] == bp
                    for g in groups[k]), k)
    eligible = {g for g in groups["SW1200"] if people[g]["unrelated"] == "1"
                and people[g]["tv_guard"] == "0" and people[g]["assay"].startswith("Twist")
                and int(people[g]["called_tv"]) >= 30000}
    related = {pair(r) for r in read(SCREEN / "shared.tsv")}
    kept = set()
    for g in sorted(eligible, key=lambda g: (-int(people[g]["called_tv"]), g)):
        if all(tuple(sorted((g, h))) not in related for h in kept):
            kept.add(g)
    require(kept == groups["eligible"] and kept & groups["nominees"] == groups["selected"]
            and kept - groups["nominees"] == groups["others"], "Population selection")
    core = [groups[k] for k in ("eligible", "discovery", *WEST, "Iberia", "Italy", "Levant", "Nubia")]
    require(len(set.union(*core)) == sum(map(len, core)), "Repeated reference")
    return groups


def nominations(data, groups):
    leads = {(r["b"], r["a"]) if r["a"].startswith("akbari4:") else (r["a"], r["b"])
             for r in read(SCREEN / "joint_leads.tsv") if r["pool"] == "historical"}
    car = {(a, b) for a, b in leads if a in groups["Carthage"]}
    sw = {(a, b) for a, b in leads if b in groups["SW1200"]}
    left, right = map(set, zip(*car))
    require(len(car) == len(left) == len(right) == 5 and right - groups["SE2500"] == {"akbari4:I35168.TW"}
            and len(sw) == 85 and list(map(set, zip(*sw))) == [groups["discovery"], groups["nominees"]],
            "Nominations differ from joint screen")
    coverage = group(data["coverage"], lambda r: r["pool"])
    for label, past, n, adequate, pairs in (
        ("carthage", groups["Carthage"], 35, 490, car),
        ("maghreb", groups["Maghreb"] | groups["islands"], 161, 13188, sw),
    ):
        counts = Counter(a for a, b in pairs)
        rows = unique(coverage[label], lambda r: r["historical"])
        require(rows.keys() == past and sum(int(r["adequate"]) for r in rows.values()) == adequate
                and all(int(r["tested"]) == n and counts[g] == int(r["nominated"])
                        and counts[g] <= int(r["adequate"]) <= n for g, r in rows.items()), label)
    expected = {("punic", p): "reassigned" for p in product(left, right)}
    for run in RUNS[:2]:
        expected.update({(run, p): "lead" for p in car})
        expected[run, ("I24494.AG", "R11780.SG")] = "parent_child"
        expected[run, ("I24193.AG", "I24494.AG")] = "second_degree"
    expected.update({("southwest", tuple(sorted(p))): "lead" for p in sw})
    for run in ("southwest", "internal"):
        expected[run, ("I35804.TW", "I37209.TW")] = "parent_child"
    both = set.intersection(*[{r["id"] for r in data["ranking"]
                              if r["training"] == half and r["selected"] == "1"}
                             for half in ("odd", "even")])
    require(both - groups["nominees"] == {"akbari4:I39667.TW"}, "New candidate")
    strict = {pair(r) for r in read(SCREEN / "shared.tsv")}
    clusters = [set(r["members"].split(",")) for r in read(SCREEN / "components.tsv") if r["fit"] == "shared"]
    chosen = [c for c in clusters if c & (both | groups["nominees"])]
    require(len(chosen) == 5 and groups["peers_southwest"] - set.union(*chosen) == groups["peers_internal"],
            "Internal peer exclusions")
    for members in chosen:
        for ids in combinations(sorted(members), 2):
            expected["internal", ids] = "strict" if ids in strict else "additional"
    require(len(expected) == 128 and list(expected.values()).count("strict") == 6, "Internal comparisons")
    for table in ("tests", "targets"):
        rows = unique(data[table], test_key)
        require({k: r["role"] for k, r in rows.items()} == expected, table)
    specimens = unique(data["specimens"], lambda r: (r["historical"], r["capture"]))
    require(specimens.keys() == car, "Specimen roster")
    for r in specimens.values():
        libraries = set(r["prior_libraries"].split(","))
        require(r["original_library"] in libraries and libraries.isdisjoint(r["capture_libraries"].split(","))
                and r["capture_location"] == "anonymized"
                and bool(r["c14_lab"]) == (r["method"] == "direct"), r["specimen"])
    return car


def verify_pairs(data, groups, people):
    targets = unique(data["targets"], test_key)
    tests = unique(data["tests"], test_key)
    manifests = unique(data["manifests"], lambda r: r["run"])
    require(manifests.keys() == set(RUNS), "Missing run")
    for run, r in manifests.items():
        require(int(r["pairs_validated"]) == sum(k[0] == run for k in tests)
                and int(r["eligible_peer_pool"]) == len(groups["peers_" + run])
                and r["peer_ratios"] == "adjusted" and r["null_peers"] == "15"
                and r["peer_min_ratio"] == "0.94" and r["loco"] == "1", run)
    peers = group(data["peers"], test_key)
    subs = group(data["substitutions"], lambda r: (test_key(r), r["region"]))
    tracts = group(data["tracts"], test_key)
    require(peers.keys() == tests.keys() and tracts.keys() <= tests.keys(), "Pair detail")
    require(subs.keys() == ({(k, "genome") for k in tests} |
                            {(k, "common_4way") for k in tracts}), "Substitution detail")
    for (k, label), rows in subs.items():
        require(set(unique(rows, lambda r: r["sub_class"])) == {"A/C", "A/G", "A/T", "C/G", "C/T", "G/T"}
                and sum(int(r["both_alleles"]) for r in rows) == int(tests[k][label + "_sub_both6"]), k)
    passed, intervals = set(), defaultdict(list)
    for k, row in tests.items():
        run, ids = k
        t = targets[k]
        require(int(row["ov_all"]) >= 20000 and int(row["ov_tv"]) >= 4000
                and all(float(t["ov_" + m]) == int(row["ov_" + m]) and float(t["r_" + m]) > .65
                        for m in ("all", "tv")), k)
        require(len(unique(peers[k], lambda r: r["peer_id"])) == int(row["peers_selected"]) == 20, k)
        for p in peers[k]:
            g = p["peer_id"]
            require(g in groups["peers_" + run] and g not in ids
                    and people[g]["tv_guard"] == people[g]["review_counterpart"] == "0"
                    and int(p["n_called"]) == int(people[g]["called"]) >= 200000
                    and min(float(p["r_endpoint_" + i]) for i in "ab") >= .94, (k, g))
        require(len(tracts[k]) == int(row["n_tracts_4way"]), k)
        for r in tracts[k]:
            ok = (r["source"] == "4way_phmm" and float(r["length_cm"]) >= 12
                  and int(r["sub_both_6"]) >= 5 and r["tv_ratio"] != "NA"
                  and all(r["null_n_" + m] == "135" and r["null_le_pair_" + m] == "0"
                          for m in ("all", "tv")))
            require(int(r["interval_pass"]) == ok, ("Interval", k))
            if ok:
                intervals[k].append(r)
        stable = (row["gk_best_tv"] != "unrelated" and float(row["gk_llr_tv"]) > 0
                  and row["loco_tv"] == "22/22")
        if stable and intervals[k]:
            passed.add(k)
        require(int(row["n_strict"]) == len(intervals[k]) and int(row["tv_stable"]) == stable
                and int(row["n_chrom"]) == len({r["chrom"] for r in intervals[k]})
                and int(row["numerical_pass"]) == (k in passed), ("Pair decision", k))
        if row["role"] in ("second_degree", "parent_child"):
            require(k in passed, ("Control", k))
        elif run == "internal":
            require(k in passed and row["genome_sub_both6"] == "6", ("Revisit internal lead", k))
        elif row["role"] == "reassigned" or run == "southwest":
            require(not tracts[k], ("Revisit negative result", k))
    return intervals, passed


def spans(*lists):
    for rows in product(*lists):
        if len({r["chrom"] for r in rows}) != 1:
            continue
        starts, ends = zip(*[(int(r["start_bp"]), int(r["end_bp"])) for r in rows])
        if max(starts) < min(ends):
            yield (int(rows[0]["chrom"]), max(starts), min(ends), min(starts), max(ends))


def verify_carthage(data, car, intervals, passed):
    prior = {pair(r) for r in read(SCREEN / "validation.tsv") if r["screen"] == "joint"}
    original = group([r for r in read(SCREEN / "tracts.tsv")
                      if r["screen"] == "joint" and r["interval_pass"] == "1"], pair)
    results = unique(data["carthage"], lambda r: (r["historical"], r["capture"]))
    observed = group(data["overlap"], pair)
    require(results.keys() == car and observed.keys() <= car, "Carthage pair set")
    support = {}
    for p, r in results.items():
        local = [intervals[run, p] for run in RUNS[:2]]
        for run, rows in zip(RUNS, local):
            require(len(rows) == int(r[run + "_intervals"])
                    and int(r[run + "_pass"]) == ((run, p) in passed), (run, p))
        common = list(spans(*local))
        cols = ("chrom", "overlap_start_bp", "overlap_end_bp", "union_start_bp", "union_end_bp")
        require(sorted(common) == sorted(tuple(int(s[k]) for k in cols) for s in observed[p]), p)
        for s in observed[p]:
            _, a, b, c, d = (int(s[k]) for k in cols)
            require(float(s["fraction"]) == round((b-a)/(d-c), 6), p)
        n = len({s[0] for s in common})
        ok = n > 0 and all((run, p) in passed for run in RUNS[:2])
        require(int(r["common_chromosomes"]) == n and int(r["local_support"]) == ok, p)
        triple = {s[0] for s in spans(*local, original[p])}
        expected = (str(len(original[p])), str(len(triple))) if p in prior else ("untested", "untested")
        require((r["original_intervals"], r["all_three_chromosomes"]) == expected, p)
        if ok:
            support[p[0]] = n
    require(support == {"I35285.TW": 11, "I35286.TW": 15, "I35327.TW": 2}, support)


def close(row, **fields):
    for label, value in fields.items():
        require(math.isfinite(value) and math.isclose(float(row[label]), value, abs_tol=1e-13,
                                                     rel_tol=1e-9), (label, row[label], value))


def jackknife(row, parts, chroms, fields):
    blocks = unique(parts, lambda r: int(r["chrom"]))
    require(blocks.keys() == chroms and all(int(r["sites"]) > 0 for r in parts), "Chromosomes")

    def estimate(exclude):
        use = [r for c, r in blocks.items() if c != exclude]
        n = sum(int(r["sites"]) for r in use)
        values = [math.fsum(float(r[f]) for r in use) / n for f in fields]
        if len(values) == 1:
            return values[0]
        dw, da, bw, ba = values
        require(ba > 0, "Unstable proxy")
        if exclude is None:
            close(row, observed=dw, predicted=da*bw/ba)
        return dw - da*bw/ba

    total = sum(int(r["sites"]) for r in parts)
    require(total >= 10000, "Sparse comparison")
    value = estimate(None)
    leave = [estimate(c) for c in chroms]
    m = len(leave)
    mean = math.fsum(leave) / m
    se = math.sqrt((m-1)/m * sum((x-mean)**2 for x in leave))
    require(se > 0, "Zero error")
    close(row, se=se, z=value/se, min_loco=min(leave), max_loco=max(leave))
    if len(fields) == 1:
        close(row, n_sites=total, chromosomes=m, estimate=value)
    else:
        close(row, sites=total, residual=value)


def population(data, groups):
    ranks = group(data["ranking"], lambda r: r["training"])
    require(set(ranks) == {"odd", "even"}, "Training halves")
    top = {}
    for name, rows in ranks.items():
        require(unique(rows, lambda r: r["id"]).keys() == groups["eligible"], name)
        order = sorted(rows, key=lambda r: (-float(r["score"]), r["id"]))
        top[name] = {r["id"] for r in order[:17]}
        for rank, r in enumerate(order, 1):
            require(int(r["rank"]) == rank and int(r["selected"]) == (rank <= 17)
                    and int(r["sites"]) >= 10000 and math.isfinite(float(r["score"]))
                    and int(r["original"]) == (r["id"] in groups["selected"]), r["id"])
        require(len(top[name] & groups["selected"]) == 14, name)
    require(len(top["odd"] & top["even"]) == 12, "Split overlap")

    def identity(r):
        return r["mode"], r["x"], r["y"], r["a"], r["b"]
    blocks = group(data["chromosomes"], identity)
    estimates = unique(data["affinity"], identity)
    control = ("control", "Algeria", "Italy", "Canaries", "Iberia")
    alt = ("Italy", "Levant", "Nubia")
    contrasts = list(product(WEST, ("Iberia", *alt))) + [(a, "Iberia") for a in alt]
    modes = [("original_tv", "selected", "others"), ("original_all", "selected", "others"),
             ("train_odd", "odd_top", "odd_rest"), ("train_even", "even_top", "even_rest")]
    expected = {control} | {(*m, *ab) for m, ab in product(modes, contrasts)}
    require(estimates.keys() == blocks.keys() == expected, "Contrast list")
    for k, r in estimates.items():
        chroms = {"train_odd": set(range(2, 23, 2)), "train_even": set(range(1, 23, 2))}
        jackknife(r, blocks[k], chroms.get(k[0], CHROMS), ("total",))
        if k == control or k[3] in WEST and k[4] == "Iberia":
            require(float(r["z"]) > (3 if k[0] in ("control", "original_tv") else 0), k)
    omissions = unique(data["omissions"], lambda r: (r["a"], r["b"], r["group"], r["omitted"]))
    require(omissions.keys() == {(a, "Iberia", k, g) for a in WEST
                                  for k in ("selected", a, "Iberia") for g in groups[k]}, "Omissions")
    for k, r in omissions.items():
        require(int(r["chromosomes"]) == 22 and int(r["n_sites"]) >= 10000
                and float(r["estimate"]) > 0 and float(r["se"]) > 0, k)
        close(r, z=float(r["estimate"])/float(r["se"]))

    def key(r):
        return r["half"], r["western"]
    parts = group(data["moments"], key)
    checks = unique(data["specificity"], key)
    require(parts.keys() == checks.keys() == set(product("01", (*WEST, "known_island"))), "Proxy tests")
    for k, r in checks.items():
        jackknife(r, parts[k], CHROMS, ("dw", "da", "bw", "ba"))
        require((float(r["z"]) > 3) == (k != ("0", "Algeria")), k)


def main(out):
    data = load(out)
    people = unique(data["people"], lambda r: r["id"])
    groups = cohorts(data, people)
    car = nominations(data, groups)
    intervals, passed = verify_pairs(data, groups, people)
    verify_carthage(data, car, intervals, passed)
    population(data, groups)
    internal = Counter(r["role"] for r in data["tests"] if r["run"] == "internal" and r["numerical_pass"] == "1")
    print("Internal passes", dict(internal))
    print("Verified 128 pair tests, 3 supported Carthage pairs, 85 southwest leads without a four-way interval,")
    print("45 population contrasts, 208 omissions and 6 exploratory residuals.")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs")
