"""Checks shared by the benchmark and Pacific study. Only the standard library is needed."""
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations
import re

from study_paths import OUT, PACIFIC, VIKING, result_path

P = PACIFIC / "outputs"
V = VIKING / "outputs"
PANEL = {
    "pacific": (P/"pooled/roster.tsv", 302, 517511, 99883, (17, 14, 13), 5),
    "medieval": (OUT/"medieval_roster.tsv", 36, 483133, 104230, (2, 1, 2), 1),
    "viking": (V/"viking_roster.tsv", 1090, 756691, 158179, (1, 1, 1), 1)
}
STATUS = ("scored", "low_overlap", "few_peers", "iteration_limit", "unstable_prediction", "damage")
CALLS = ("asymmetric", "check_identity", "genome", "segment")


VARIANTS = ("original", "regional", "plain", "plain_regional")


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def get(name):
    return table(result_path(name+".tsv"))


def key(row):
    return tuple(sorted((row["id1"], row["id2"])))


def numbers(row, *names):
    return tuple(int(row[k]) for k in names)


def verify_structure(study, people, expected, shared):
    def rows(name):
        return get(f"{study}/{name}")
    valid = rows("validation")
    assert len(valid) == 6 and len(rows("agreement")) == 6
    for r in valid:
        assert set(numbers(r, "train", "validate", "held")) == {0, 1, 2}
        assert int(r["leaves"]) == expected[int(r["held"])] and r["stable"] == "1"
        if r["leaves"] == "1":
            assert r["flat_rmse"] == r["adaptive_rmse"]
        if study == "pacific":
            assert float(r["adaptive_rmse"]) < float(r["flat_rmse"])
    leaves = {}
    for k in range(3):
        nodes = {r["path"]: r for r in rows("nodes") if int(r["held"]) == k}
        leaves[k] = {p for p, r in nodes.items() if r["decision"] != "split"}
        assert "R" in nodes and len(leaves[k]) == expected[k]
        for p, r in nodes.items():
            if r["decision"] == "split":
                assert float(r["gain"]) >= .01 and len(p) <= 6
                for b in "01":
                    assert float(nodes[p+b]["effective"]) >= 6
        trace = [r for r in rows("iterations") if int(r["held"]) == k]
        assert len(trace) <= 6 and numbers(trace[-1], "added", "leaves") == (0, expected[k])
        for a, b in zip(trace, trace[1:]):
            assert int(a["masked_edges"]) + int(a["added"]) == int(b["masked_edges"])
            assert int(a["components"]) > int(b["components"])
    m = defaultdict(dict)
    components = {}
    for r in rows("memberships"):
        k, i, family = numbers(r, "held", "idx", "component")
        assert people[i]["genetic_id"] == r["genetic_id"]
        assert components.setdefault((k, i), family) == family
        assert r["path"] in leaves[k] and r["path"] not in m[k, i]
        assert 0 <= float(r["weight"]) <= 1
        m[k, i][r["path"]] = float(r["weight"])
    assert len(m) == 3*len(people) and all(abs(sum(v.values())-1) < 1e-7 for v in m.values())
    nodes = {r["path"]: r for r in rows("consensus")}
    terminal = [p for p in nodes if nodes[p]["decision"] != "split"]
    assert len(terminal) == shared
    weights = {(r["genetic_id"], r["path"]): float(r["weight"]) for r in rows("consensus_memberships")}
    totals = Counter()
    for p, r in nodes.items():
        vectors = []
        for k in range(3):
            prefix = r[f"rotation{k}"]
            vectors.append([sum(x for j, x in m[k, i].items() if j.startswith(prefix))
                            for i in range(len(people))])
        if p in terminal:
            for i, person in enumerate(people):
                x = weights.get((person["genetic_id"], p), 0)
                assert abs(x - sum(v[i] for v in vectors)/3) < 1e-7
                region = person["country"]
                if region == "USA" and study == "pacific":
                    region = "Saipan"
                totals[p, region] += x
        else:
            assert float(r["min_overlap"]) >= .75
            overlaps = []
            for child in (nodes[p+"0"], nodes[p+"1"]):
                mass = [[sum(x for j, x in m[k, i].items() if j.startswith(child[f"rotation{k}"]))
                         for i in range(len(people))] for k in range(3)]
                for a, b in combinations(mass, 2):
                    overlaps.append(sum(map(min, a, b))/sum(map(max, a, b)))
            assert abs(float(r["min_overlap"])-min(overlaps)) < 1e-6
        assert abs(sum(map(sum, vectors))/3-float(r["mass"])) < .0001
    assert abs(sum(totals.values())-len(people)) < .0001
    if study.startswith("periods/"):
        return
    saved = {(r["path"], r["region"]): float(r["mass"]) for r in get("composition") if r["study"] == study}
    assert all(abs(v-saved.get(k, 0)) < 1e-6 for k, v in totals.items())


def verify_panel(study, summary):
    roster, n, markers, tv, expected, shared = PANEL[study]
    rows = [r for r in table(roster) if r["role"] == "PRIMARY"]
    ids = {r["genetic_id"] for r in rows}
    assert len(ids) == len(rows) == n == len({r["master_id"] for r in rows})
    sources = get(f"{study}/sources")
    assert sources[0]["sha256"] == hashlib.sha256(roster.read_bytes()).hexdigest()
    assert sources[2]["sha256"] == next(r["sha256"] for r in get("inputs") if r["input_id"].endswith(".snp"))
    assert all(re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in sources)
    s, = get(f"{study}/summary")
    assert numbers(s, "people", "markers", "transversions", "pairs") == (n, markers, tv, n*(n-1)//2)
    assert numbers(s, *STATUS, *CALLS) == numbers(summary["all"], *STATUS, *CALLS)
    for field in ("possible", *STATUS, *CALLS):
        assert int(summary["all"][field]) == sum(int(summary[j][field]) for j in ("local", "cross_site"))
    verify_structure(study, rows, expected, shared)
    screen = {key(r): r for r in get(f"{study}/screen")}
    identity = {key(r): r for r in get("identity") if r["study"] == study}
    profiles = {key(r): r for r in get(f"{study}/chromosomes")}
    assert set(screen) == set(profiles) == set(identity) and len(screen) == int(s["triggers"])
    for k, r in screen.items():
        assert set(k) <= ids and k[0] != k[1] and r["status"] == "scored"
        assert int(r["overlap"]) >= 3000 and int(r["tv"]) >= 600
        assert float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and float(r["adjusted"]) <= .95
        assert r["score_fail"] == "none" and r["call"] == identity[k]["call"]
        values = [float(v) for j, v in profiles[k].items() if j.startswith("chr") and v != "NA"]
        assert len(profiles[k]) == 24 and len(values) == int(identity[k]["chromosomes"])
        if r["call"] in ("genome", "segment"):
            assert all(float(r[f"k1_{allele}_gw_{mode}"]) > 0 for mode in ("all", "tv")
                       for allele in ("alt", "ref"))
    for r in get(f"{study}/tracts"):
        assert screen[key(r)]["call"] in ("genome", "segment")
        assert 1 <= int(r["chrom"]) <= 22 and float(r["len_cm"]) > 0
    review = [r for r in get("review") if r["study"] == study]
    assert len(review) == len({key(r) for r in review})
    assert {key(r) for r in review if r["call"] in CALLS} == set(screen)
    for name, group in summary.items():
        assert sum(numbers(group, *STATUS)) == int(group["possible"])
        assert sum(numbers(group, *CALLS)) == int(group["triggers"])
        assert sum(numbers(group, "genome", "segment")) == int(group["flags"])
        sample = [r for r in review if name in r["groups"].split(",")]
        calls = Counter(r["call"] for r in sample)
        assert tuple(calls[t] for t in CALLS) == numbers(group, *CALLS)
        if name.startswith(("known", "prior")) or name in ("original_six", "fiji_unrelated", "background",
                                                          "erfurt_known", "norwich_siblings"):
            assert len(sample) == int(group["possible"])
            assert sum(int(r["flat_trigger"]) for r in sample) == int(group["flat_triggers"])
            for field in ("all", "tv", "deficit"):
                assert sum(field in r["score_fail"].split(",") for r in sample) == int(group["failed_"+field])
    return {key(r) for r in review if "known" in r["groups"].split(",")}
