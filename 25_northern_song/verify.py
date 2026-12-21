"""Reconstruct the comparisons, calendar, site calls and control gates offline."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "25_northern_song/outputs"
PREVIOUS = ROOT / "24_beniamin_noratus/merged/outputs/people.tsv"
COVERAGE = ROOT / "21_lineage_branches/outputs/coverage.tsv"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(name):
    path = name if isinstance(name, Path) else OUT / (name + ".tsv")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def unique(name, field):
    data = rows(name)
    records = {r[field]: r for r in data}
    check(len(records) == len(data), "Repeated " + field)
    return records


def sources():
    inputs = unique("inputs", "input_id")
    check(len(inputs) == 19 and inputs["merged.jsonl"]["sha256"] ==
          "011fa7aac661179587bb12c59932c3cb00dd75b3a671a6bb324a131e82448cc3", "Sources")
    for name, r in inputs.items():
        if name.startswith(("21_", "22_", "24_")):
            content = (ROOT / name).read_bytes()
            check(len(content) == int(r["size_bytes"]) and
                  sha256(content).hexdigest() == r["sha256"], name)
    for r in rows(PREVIOUS.with_name("inputs.tsv"))[:2]:
        check(inputs[r["input_id"]] == r, "Archive provenance")
    q = unique("queries", "person")
    check({k: (r["grave"], r["sex"], r["mt"], r["reported_1240k"]) for k, r in q.items()} ==
          {"LX_8": ("M5", "XX", "B4h", "114157"), "LX_9": ("M9", "XY", "G2a5", "59805")},
          "Qin et al. S1 and S2")
    check(all((r["period"], r["site"], r["early"], r["late"], r["y"]) ==
              ("Northern Song", "Xigao", "960", "1127", "..") for r in q.values()), "Scope")
    within = unique("within_site", "pair")
    check(len(within) == 59 and within["LX_8,LX_9"]["overlap"] == "5735" and
          within["LX_8,LX_9"]["reported"] == "Unrelated", "Qin et al. S4")
    return q


def calendar():
    people = unique("people", "person")
    prior = {r["genetic_id"]: r for r in rows(PREVIOUS) if r["networks"] != ".."}
    calls = {r["person"]: r for r in rows(COVERAGE) if r["system"] == "mt"}
    check(people.keys() == prior.keys() == calls.keys() and
          len({p["master_id"] for p in people.values()}) == 763, "Primary membership")
    check(sum("," in r["panels"] for r in people.values()) == 5, "Reviewed shared people")
    held = {p["person"] for p in rows(ROOT / "22_network_sweep/outputs/calendar.tsv")
            if p["kind"] == "hold"}
    check(held == {"GRO021.TW", "RKF074.AG"}, "Calendar holds")
    for k, r in people.items():
        p = prior[k]
        check(all(r[f] == p[f] for f in ("master_id", "locality", "country", "date", "basis", "sex"))
              and r["panels"] == p["networks"] and r["mt"] == calls[k]["label"]
              and r["status"] == calls[k]["state"], k)
        if k in held:
            check(all(r[f] == ".." for f in ("early", "late", "gap_years", "inside")), k)
            continue
        lo, hi = int(p["early"]), int(p["late"])
        gap = 960-hi if hi < 960 else lo-1127 if lo > 1127 else 0
        check([int(r[x]) for x in ("early", "late", "gap_years", "inside")] ==
              [lo, hi, gap, int(lo >= 960 and hi <= 1127)], "Dates " + k)
    overlap = [p for p in people.values() if p["gap_years"] == "0"]
    check(overlap == rows("overlap") and len(overlap) == 37 and
          sum(p["status"] == "mapped" for p in overlap) == 24, "Overlap")
    check({p["master_id"] for p in overlap if p["inside"] == "1"} == {"I20698", "I21108"}
          and sum(p["country"] == "Yemen" for p in overlap) == 22
          and sum(p["basis"].startswith("Direct") for p in overlap) == 9, "Date evidence")
    check(sum(int(r["early"]) <= 1127 and int(r["late"]) >= 960 for r in prior.values()) == 38,
          "Literal sensitivity")
    return people


def branches(q, people):
    paths = {r["branch"]: r["path"].split(">") for r in rows("paths")}
    for name, path in paths.items():
        check(path[0] == name and path[-1] == "mtMRCA" and len(set(path)) == len(path), name)
    controls = rows("controls")
    check(len(controls) == 2 and [r["tree"] for r in controls] == ["same_branch", "descendant"],
          "Control outcomes")
    for r in controls:
        a, b = people[r["a"]]["mt"], people[r["b"]]["mt"]
        check(r["shared"] == b and b in paths[a] and (a == b) == (r["exact"] == "same_label"),
              "Mother and child")
    grid = rows("comparisons")
    check(Counter((r["query"], r["person"]) for r in grid) == Counter(product(q, people)),
          "Complete one-to-one comparison grid")
    hits = set()
    splits = defaultdict(dict)
    groups = defaultdict(list)
    for r in grid:
        a, b = r["query"], r["person"]
        p = people[b]
        x, y = q[a]["mt"], p["mt"]
        check([r[k] for k in ("mt_query", "mt_target", "eligibility", "gap_years")] ==
              [x, y, p["status"], p["gap_years"]], "Source join")
        eligible = p["status"] in ("mapped", "unmapped")
        literal = "same_label" if x == y else "different_label"
        state = literal = literal if eligible else "unresolved"
        shared = y if literal == "same_label" else ".."
        if p["status"] == "mapped":
            shared = next(n for n in paths[y] if n in paths[x])
            state = ("same_branch" if x == y else "ancestor" if shared == x else
                     "descendant" if shared == y else "unresolved")
            if state == "unresolved":
                splits[a][b] = paths[x].index(shared)
        match = state in ("same_label", "same_branch", "ancestor", "descendant")
        check([r["literal"], r["tree"], r["shared"], r["match"]] ==
              [literal, state, shared, str(int(match))], f"{a} {b}")
        if match:
            hits.add((a, b))
        gap = int(r["gap_years"]) if r["gap_years"] != ".." else -1
        band = ("hold" if gap < 0 else "overlap" if not gap else "1-100" if gap <= 100
                else "101-280" if gap <= 280 else "over_280")
        groups[a, band].append(r)
        groups[a, "all"].append(r)
    check(hits == {("LX_8", "ASH033.AG"), ("LX_9", "KFJ036.AG")}, "Leads")
    separate = {(a, b) for a, group in splits.items() for b, d in group.items()
                if d == min(group.values())}
    review = rows("review")
    check(len(review) == len(separate | hits) == 5, "Branch review")
    for r in review:
        k = r["query"], r["person"]
        check(k in (hits if r["category"] == "compatible" else separate)
              and any(all(r[h] == v for h, v in p.items()) for p in grid), "Review rows")
    check(len(rows("summary")) == len(groups) == 12, "Calendar summaries")
    for s in rows("summary"):
        group = groups[s["query"], s["years"]]
        c = Counter(r["eligibility"] for r in group)
        check(list(map(int, list(s.values())[2:])) == [
            len(group), c["missing"], c["flagged"], c["unmapped"], c["mapped"],
            sum(r["literal"] == "same_label" for r in group), sum(int(r["match"]) for r in group)
        ], "Totals")


def markers():
    evidence = defaultdict(dict)
    for r in rows("markers"):
        key = r["person"], r["branch"], r["position"]
        bases = {} if r["bases"] == ".." else {
            b: int(n) for b, n in (s.split("=") for s in r["bases"].split(","))}
        n = sum(bases.values())
        check(n == int(r["fragments"]) == sum(int(r[f]) for f in ("forward","reverse","both")),
              "Fragment totals")
        status = ("missing" if not n else "mixed" if len(bases) > 1 or "mixed" in bases else
                  "single" if n == 1 else "other" if "other" in bases else
                  "supports" if r["target"] in bases else "contrary")
        check(status == r["status"] and r["trim"] not in evidence[key], "Site call")
        evidence[key][r["trim"]] = r
    check(Counter(p for p, _, _ in evidence) == {"ASH033": 14, "KFJ036": 22} and
          all(set(g) == {"0", "3", "5"} for g in evidence.values()), "Sites")
    expected = {"4688": "C", "12192": "A", "13383": "T", "14861": "A", "15562": "G",
                "16234": "T"}
    check({pos: g["3"]["target"] for (p, b, pos), g in evidence.items() if b == "G2a5"}
          == expected, "G2a5 identities")
    check({pos: g["3"]["target"] for (p, b, pos), g in evidence.items() if b == "B4h"}
          == {"5093": "C", "13269": "G", "16129": "A"}, "B4h identities")
    stable = Counter()
    for (person, branch, pos), g in evidence.items():
        check(int(g["0"]["fragments"]) >= int(g["3"]["fragments"]) >= int(g["5"]["fragments"]),
              "Trim nesting")
        if g["3"]["type"] == "substitution" and g["3"]["status"] == g["5"]["status"]:
            stable[person, branch, g["3"]["status"]] += 1
    checks = unique("checks", "person")
    check(checks.keys() == {"KFJ036", "ASH033"}, "Read follow-up coverage")
    for s in checks.values():
        p = s["person"]
        n = stable[p, s["control"], "supports"]
        check([n, stable[p, s["test"], "supports"], stable[p, s["test"], "contrary"], int(n >= 2)]
              == [int(s[k]) for k in ("stable_controls","stable_support","stable_contrary",
                                      "control_pass")], "Control threshold")
    check(stable["KFJ036", "G2a5", "contrary"] == 5 and stable["KFJ036", "G2a", "supports"] == 1
          and evidence["KFJ036", "G2a5", "14861"]["0"]["status"] == "mixed" and
          all(r["status"] == "missing" for r in evidence["KFJ036", "G2a5", "4688"].values()) and
          all(r["control_pass"] == "0" for r in checks.values()) and
          all(r["status"] == "missing" for (p,b,_), group in evidence.items()
              if b == "B4h" for r in group.values()), "Read interpretation")


if __name__ == "__main__":
    branches(sources(), calendar())
    markers()
    print("Verified 763 identities, 1,526 comparisons, 37 overlaps and 36 markers at three trims.")
