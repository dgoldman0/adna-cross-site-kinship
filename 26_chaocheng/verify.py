"""Recheck accessions, calendars, tables and branch relationships offline."""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "outputs"
PANEL = ROOT / "24_beniamin_noratus/merged/outputs/people.tsv"
COVERAGE = ROOT / "21_lineage_branches/outputs/coverage.tsv"
NA = ".."


def check(test, msg):
    if not test:
        raise ValueError(msg)


def rows(name):
    path = name if isinstance(name, Path) else OUT / (name + ".tsv")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def index(name, *cols):
    data = rows(name)
    records = {(tuple(r[k] for k in cols) if len(cols) > 1 else r[cols[0]]): r for r in data}
    check(len(data) == len(records), "Duplicate key " + str(name))
    return records


def sources():
    src = index("inputs", "input_id")
    check(len(src) == 20 and src["merged.jsonl"]["sha256"] ==
          "011fa7aac661179587bb12c59932c3cb00dd75b3a671a6bb324a131e82448cc3", "Release")
    for name, r in src.items():
        if name.startswith(("21_", "22_", "24_")):
            data = (ROOT / name).read_bytes()
            check(sha256(data).hexdigest() == r["sha256"] and len(data) == int(r["size_bytes"]), name)
    for r in rows(PANEL.with_name("inputs.tsv"))[:2]:
        check(src[r["input_id"]] == r, "Upstream roster")
    check(src["HRA021148.xlsx"]["sha256"] ==
          "00446ec0dcbc5f43ceb4586c8727df18ab23276a738eeaecee3ce007f6a285f1" and
          src["HRA021148.canonical"]["sha256"] ==
          "09e3562c54a029d170a9226f2681a7a9183c836358ce99886a131f3d83621141", "Catalogue")
    records = index("archive", "person")
    check({k: (r["sample"], r["run"], int(r["bam_bytes"])) for k, r in records.items()} == {
        "CC_32": ("HRS2670049", "HRR3564484", 1041601464),
        "CC_35": ("HRS2670052", "HRR3547236", 60908401),
        "LX_8": ("HRS2670066", "HRR3547250", 194774717),
        "LX_9": ("HRS2670067", "HRR3547251", 123406148)}, "Identities")
    check(all(r["access"] == "controlled" and r["committee"] == "HDAC010170"
              for r in records.values()), "Archive decision at inspection")
    q = index("queries", "person")
    check({k: (r["grave"], r["sex"], r["mt"], r["Y"], r["reported_1240k"], r["assay"])
           for k, r in q.items()} == {
              "CC_32": ("M138", "XX", "Z3c", NA, "459572", "WGS"),
              "CC_35": ("M143", "XY", "F1c1a1", "R1b", "354897", "Targeted-Capture")},
          "S1 and S2")
    check(all(r["period"] == "Tang and Song" and r["assay"] == records[k]["strategy"]
              for k, r in q.items()), "Period and sequencing")
    pair, = rows("within")
    check((pair["pair"], pair["reported"], pair["overlap"]) == ("CC_32,CC35", "Unrelated", "134911"),
          "S4")
    checks = index("markers", "marker")
    check({m for m, r in checks.items() if r["used"] == "1"} == {"PF6250"} and
          checks["PF6250"]["concordant_node"] == "R1b" and checks["PF6250"]["reported"] == "G->A"
          and checks["PF6463"]["concordant_node"] == "R-P297" and
          checks["M781"]["concordant_node"] == NA, "Y marker gate")
    return q


def calendar():
    prior = {k: r for k, r in index(PANEL, "genetic_id").items() if r["networks"] != NA}
    people = index("people", "person")
    check(people.keys() == prior.keys() and len({r["master_id"] for r in people.values()}) == 763
          and sum("," in r["panels"] for r in people.values()) == 5, "Unique people")
    bands = ("dynasties", "envelope", "wider", "northern_song")
    for k, r in people.items():
        p = prior[k]
        check(all(r[f] == p[f] for f in ("country", "master_id", "date", "basis", "sex"))
              and p["locality"] == r["site"] and p["networks"] == r["panels"], k)
        lo, hi = int(p["early"]), int(p["late"])
        expected = [hi >= 618 and lo <= 1279 and (lo <= 907 or hi >= 960),
                    hi >= 618 and lo <= 1279, hi >= 500 and lo <= 1400, hi >= 960 and lo <= 1127]
        flags = [NA]*4 if k in {"GRO021.TW", "RKF074.AG"} else [str(int(v)) for v in expected]
        check([r[b] for b in bands] == flags, "Calendar " + k)
    check([sum(r[b] == "1" for r in people.values()) for b in bands] == [227, 227, 335, 37],
          "Overlap")
    refs = index("references", "s3_id")
    check(len(refs) == 8 and {r["site"] for r in refs.values()} == {"Ganj Dareh"}
          and {k for k, r in refs.items() if r["person"] == NA} == {"I1951"}
          and refs["I7527"]["person"] == "I7526.AG.TW", "Reference crosswalk")
    for r in refs.values():
        if r["person"] != NA:
            p = prior[r["person"]]
            check(set(r["shared_libraries"].split(",")) <= set(p["libraries"].split(","))
                  and (r["s3_id"] == p["master_id"] or r["specimen"] == p["skeletal_code"]),
                  "S3 libraries")
    return people


def matches(people, queries):
    paths = {k: r["path"].split(">") for k, r in index("paths", "system", "branch").items()}
    controls = rows("controls")
    check([r["tree"] for r in controls] == ["same_branch", "descendant", "descendant", "ancestor"]
          and [r["shared"] for r in controls] == ["U1a1", "E2", "J-M205", "J-M205"], "Controls")
    cov = index(COVERAGE, "person", "system")
    pairs = index("comparisons", "query", "system", "person")
    expected = {(a, s, b) for a, q in queries.items() for b, s in cov if q[s] != NA}
    check(len(pairs) == 1921 and pairs.keys() == expected, "Comparison universe")
    keep = {}
    for (a, s, b), r in pairs.items():
        x = queries[a][s]
        y, status = cov[b, s]["label"], cov[b, s]["state"]
        check((x, y, status) == (r["reported"], r["target"], r["eligibility"]), b)
        exact = "unresolved" if status in {"missing", "flagged"} else (
            "same_label" if x == y else "different_label")
        shared, state = NA, exact
        if status == "mapped":
            left, right = paths[s, x], paths[s, y]
            shared = next(n for n in left if n in right)
            check(left[left.index(shared):] == right[right.index(shared):], "Shared path")
            state = ("same_branch" if x == y else "ancestor" if shared == x else
                     "descendant" if shared == y else "unresolved")
        positive = state in ("same_label", "same_branch", "ancestor", "descendant")
        check((exact, state, shared, str(int(positive))) ==
              (r["literal"], r["tree"], r["shared"], r["compatible"]), (a, s, b))
        if positive:
            check(b not in keep, "Overlapping hits")
            keep[b] = {**r, **people[b]}
    check(keep == index("compatible", "person") and len(keep) == 58, "Review list")
    check({b for b, r in keep.items() if r["system"] == "mt"} == {"RKF062.AG", "ASH033.AG"},
          "Maternal")
    check({b for b, r in keep.items() if r["target"] == "R"} == {"I1946.AG"}, "Broad R")
    summary = index("summary", "query", "system", "scope")
    check(len(summary) == 30, "Group count")
    for (a, s, scope), r in summary.items():
        def include(p):
            if scope in p:
                return p[scope] == "1"
            if scope.startswith("Ganj_Dareh_"):
                return "Ganj Dareh" in p["site"] and ("BCE" in p["date"]) == scope.endswith("_BCE")
            return {"all": True, "Iran": p["country"] == "Iran", "Hasanlu": "Hasanlu" in p["site"],
                    "Iran_dynasties": p["country"] == "Iran" and p["dynasties"] == "1"}[scope]
        ids = {k for k, p in people.items() if include(p)}
        sub = [v for (x, y, b), v in pairs.items() if (x, y) == (a, s) and b in ids]
        ct = Counter(v["eligibility"] for v in sub)
        check([int(r[c]) for c in ("people", "observations", "missing", "flagged", "literal_only",
                                    "mapped", "exact", "compatible")] ==
              [len(ids), len(sub), ct["missing"], ct["flagged"], ct["unmapped"]+ct["other_source"],
               ct["mapped"], 0, sum(int(v["compatible"]) for v in sub)], (a, s, scope))
    supplement = index("kalmakareh", "query")
    check(supplement.keys() == queries.keys(), "Kalmakareh observations")
    for r in supplement.values():
        check(r["mt"] == "W3b" and cov[r["person"], "mt"]["state"] == "missing" and
              r["tree"] == "unresolved" and r["shared"] not in (r["mt"], r["reported"])
              and r["shared"] == next(n for n in paths["mt", r["mt"]]
                                      if n in paths["mt", queries[r["query"]]["mt"]]), "IRN85")
    men = {k: paths["Y", p["target"]] for k, p in keep.items() if p["system"] == "Y"}
    nodes = index("hasanlu", "branch")
    check(nodes.keys() == {n for k, path in men.items() if "Hasanlu" in people[k]["site"]
                           for n in path[:path.index("R1b")+1]}, "Hasanlu path coverage")
    for n, r in nodes.items():
        group = {k for k, route in men.items() if n in route}
        check(sorted(group) == r["people"].split(",") and int(r["men"]) == len(group)
              and int(r["hasanlu"]) == sum("Hasanlu" in people[k]["site"] for k in group)
              and int(r["iran"]) == sum(people[k]["country"] == "Iran" for k in group)
              and int(r["dynasties"]) == sum(people[k]["dynasties"] == "1" for k in group),
              "Path count " + n)
    check(nodes["R1b"]["people"] == nodes["R-P297"]["people"] and
          (nodes["R-M12149"]["men"], nodes["R-M12149"]["hasanlu"]) == ("15", "8"), "Resolution")


def tables():
    data = index("contrasts", "reference")
    pair = {k: r for k, r in data.items() if r["pair_Z"] != NA}
    check(len(data) == 240 and len(pair) == 201 and
          sum(float(r["pair_Z"]) <= -3 for r in pair.values()) == 13, "S13")
    for k, z, other, n in [("Iran_Hasanlu_IA.AG", "-4.397", "-1.201", "628632"),
                           ("Iran_GanjDareh_N.AG", "-3.103", "-1.112", "590561")]:
        r = pair[k]
        check((r["pair_Z"], r["other24_Z"], r["pair_total"]) == (z, other, n), k)
    tv = {k: r for k, r in data.items() if r["tv_Z"] != NA}
    check(len(tv) == 12 and "Iran_Hasanlu_IA.AG" in tv and "Iran_GanjDareh_N.AG" not in tv and
          all(r["same_five_values"] == "1" and r["pair_"+f] == r["tv_"+f]
              for r in tv.values() for f in ("f4", "Z", "n1", "n2", "total")), "Damage check")
    models = index("models", "B_source1", "C_source2")
    check(len(models) == 12 and len({k[1] for k in models}) == 6 and
          {k[1].split("_")[0] for k in models} == {"Russia", "Kazakhstan", "Uzbekistan"}, "S14B")


if __name__ == "__main__":
    matches(calendar(), sources())
    tables()
    print("Verified the archive crosswalk, 763 people, 1,921 comparisons, 58 nested labels,"
          " Iranian follow-ups and published contrasts.")
