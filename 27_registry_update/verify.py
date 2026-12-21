"""Check the tables offline, or repeat all graph searches with the prepared release."""

import argparse
from collections import Counter, defaultdict, deque
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from snapshot import BASE, HERE, HOLDS, PANEL, PROJECTION, REGISTRY, RELEASE, ROOT
from shared import STUDY, TOOL, check, pair, sha, table
import sweep

OUT = HERE / "outputs"


def rows(name, folder=OUT):
    return table(folder / (name + ".tsv"))


def index(name):
    data = rows(name)
    pairs = {(r["a"], r["b"]): r for r in data}
    check(len(pairs) == len(data) and all(a < b for a, b in pairs) and HOLDS.isdisjoint(pairs), name)
    return pairs


def inputs():
    files = {r["input"]: r for r in rows("inputs")}
    check(len(files) == 138 and {r["revision"] for r in files.values()} == {STUDY, TOOL, REGISTRY},
          "Discovery, registry and reference revisions")
    for name, digest in (("release/checksums.tsv", RELEASE), ("release/merged.jsonl", PANEL),
                         ("projection.jsonl", PROJECTION), ("release/context/merged/projection.jsonl", PROJECTION)):
        check(files[name]["sha256"] == digest, name)
    for name, digest in (
        ("inputs", "15e497bfcb453c7c578a185989ab447aa65117a7cd995e75c526a3fba42bb4b5"),
        ("archive_inputs", "6dead10aa9dcac77800347e4e3de5d44f3243f42c7e2a2c574d15b8cdd728917"),
        ("study_inputs", "7cb26a933479a090511abb44b882e066c818d650d1fc9b9c7b708cd46fc09b70"),
    ):
        check(sha(OUT / (name + ".tsv")) == digest, name)
    for r in rows("archive_inputs") + rows("study_inputs") + [r for r in files.values() if r["revision"] == STUDY]:
        check(sha(ROOT / r["source"]) == r["sha256"], r["source"])
    for name, src in (("inputs", "merged/review_inputs"), ("trees", "merged/trees"),
                      ("iran", "middle_east/iran_lineages")):
        check(sha(HERE / "handoff" / (name + ".tsv")) ==
              files["release/context/" + src + ".tsv"]["sha256"], src)
    for r in rows("inputs", HERE / "handoff"):
        if r["public_source_accession"].startswith("adna-cross-site-kinship "):
            check(sha(ROOT / r["input_id"]) == r["sha256"], r["input_id"])


def roster():
    old = BASE / "outputs"
    persons = {r["person"]: r for r in rows("roster")}
    check(len(persons) == len({r["master_id"] for r in persons.values()}) == 837
          and sum(len(r["panels"].split(",")) for r in persons.values()) == 842
          and sum(int(r["root"]) for r in persons.values()) == 247, "Unique people")
    before = {r["person"] for r in rows("historical", old)}
    check(before == {w for w, r in persons.items() if r["added"] == "0"}, "Previous roster")
    new = [r for w, r in persons.items() if w not in before]
    check(Counter(r["panels"] for r in new) == {"lake_sevan": 69, "mediterranean": 5}
          and all(float(r["mean_ce"]) < 0 for r in new)
          and sum(int(r["root"]) for r in new) == 69, "Additional cohort")
    for name, keys in (("historical", "person"), ("calendar", "person"), ("matches", "a b"),
                       ("joint", "a b"), ("routes", "start end"), ("trios", "a via c")):
        check([r for r in rows(name) if all(r[k] in before for k in keys.split())] == rows(name, old), name)
    for name in ("modern", "calibration", "pacific", "contacts", "family_pairs", "family_paths",
                 "measured_pairs", "measured_paths"):
        check(rows(name) == rows(name, old), name)
    print("Verified source records, previous cohort, all prior matches and unchanged paths.")
    return persons


def lineages(persons):
    # Independent of Discovery. Test eligible identical labels and strict ancestor membership.
    parents = {(r["system"], r["branch"]): r["parent"] for r in rows("trees", HERE / "handoff")}
    ancestry = {}
    for system, node in parents:
        seen = set()
        ancestor = parents[system, node]
        while ancestor:
            check(ancestor not in seen, "Reference cycle")
            seen.add(ancestor)
            ancestor = parents[system, ancestor]
        ancestry[system, node] = seen
    calls = defaultdict(dict)
    coverage = rows("coverage")
    check(len(coverage) == len({r["key"] for r in coverage}) == 1278
          and sum(r["state"] == "mapped" for r in coverage) == 921, "Projection")
    iran = {r["person"] for r in rows("iran", HERE / "handoff")}
    check(len(iran) == 3 and sum(r["person"] in iran for r in coverage) == 4, "Iranian review")
    for r in coverage:
        w, s = r["person"], r["system"]
        check(w in persons and (w not in iran or r["state"] == "missing"), w)
        if r["state"] in ("mapped", "unmapped", "other_source"):
            calls[w][s] = r["label"], r["state"] == "mapped"
    check(len(calls) == 653, "People with eligible labels")
    matches = index("matches")
    found = 0
    for a, b in combinations(sorted(calls), 2):
        if (a, b) in HOLDS:
            continue
        r = matches.get((a, b))
        for s in ("mt", "Y"):
            x, xm = calls[a].get(s, (None, False))
            y, ym = calls[b].get(s, (None, False))
            exact = bool(x and x == y)
            shared = x if exact else ".."
            if xm and ym and not exact:
                if x in ancestry[s, y]:
                    shared = x
                elif y in ancestry[s, x]:
                    shared = y
            check((r[s] if r else "..") == shared and (not r or int(r["exact_" + s]) == exact), (a, b, s))
            found += shared != ".."
    check(found == 2935 + 6640 and len(matches) == 8759, "All lineage matches")
    for a, b, s, value in (("I20695.AG", "I20691.AG", "Y", "J-M205"),
                            ("I20694.AG", "I20695.AG", "Y", "J-M205"),
                            ("I24531.AG", "I24581.AG", "mt", "E2")):
        r = matches[pair(a, b)]
        check(r[s] == value and r["exact_" + s] == "0", (a, b))
    check(matches.get(("3DT26.SG", "I20691.AG"), {}).get("Y", "..") == "..", "Distinct descendants")
    neighbors = defaultdict(list)
    for (a, b), r in matches.items():
        neighbors[a].append((b, r))
        neighbors[b].append((a, r))
    starts = rows("starts")
    check(len(starts) == len({(r["person"], r["direction"]) for r in starts}) == 1674, "Search starts")
    for r in starts:
        w = r["person"]
        hits = [v for b, v in neighbors[w] if r["direction"] == "all"
                or float(persons[b]["mean_ce"]) <= float(persons[w]["mean_ce"])]
        check([int(r[k]) for k in ("either", "Y", "mt", "both", "exact")] == [
            len(hits), sum(v["Y"] != ".." for v in hits), sum(v["mt"] != ".." for v in hits),
            sum(".." not in (v["Y"], v["mt"]) for v in hits),
            sum("1" in (v["exact_Y"], v["exact_mt"]) for v in hits)], w)
    print("Reconstructed the matches from reported names and parent paths and checked both directions.")
    return matches


def calendar(persons, matches):
    dates = {r["person"]: r for r in rows("calendar")}
    check(dates.keys() == persons.keys() and {w for w, r in dates.items() if r["kind"] == "hold"}
          == {"GRO021.TW", "RKF074.AG"}, "Calendar exceptions")
    panels = {w: set(r["panels"].split(",")) for w, r in persons.items()}
    cross = index("cross_panel")
    check(len(cross) == 2615 and cross.keys() == {
        (a, b) for a, b in matches if panels[a].isdisjoint(panels[b])}, "Cross-panel comparison")
    scores = sweep.inventory(SimpleNamespace(p=SimpleNamespace(people=persons)))
    pending = {}
    gaps = {}
    for (a, b), r in matches.items():
        x, y = dates[a], dates[b]
        gap = None if "hold" in (x["kind"], y["kind"]) else max(
            0, int(x["earliest"]) - int(y["latest"]), int(y["earliest"]) - int(x["latest"]))
        gaps[a, b] = gap
        if (a, b) not in cross:
            continue
        c = cross[a, b]
        tests = scores[a, b]
        check(all(v == "0" for _, v in tests) and c["archived_scores"] ==
              (",".join(n for n, _ in tests) or ".."), (a, b))
        check(c["min_birth_gap"] == ("NA" if gap is None else str(gap))
              and all(c["shared_" + s] == r[s] for s in ("Y", "mt")), "Timing or label")
        if gap is not None and gap <= 180 and not tests:
            pending[a, b] = c
    priority = index("priority")
    check(len(priority) == 243 and priority.keys() == pending.keys()
          and all(row.items() <= priority[key].items() for key, row in pending.items())
          and sum(int(r["new_pair"]) for r in priority.values()) == 194, "Score inventory")
    check(Counter(r["timing"] for r in cross.values()) ==
          {"overlap": 259, "1_to_180": 123, "over_180": 2218, "unknown": 15}, "Window counts")
    groups = rows("cross_counts")
    check([sum(int(r[k]) for r in groups) for k in ("matches", "within180", "scored", "unscored")]
          == [2615, 382, 139, 243], "Unique membership totals")
    check(sum(int(r["matches"]) for r in groups if "," in r["panels_1"] + r["panels_2"]) == 40,
          "Multi-panel endpoints")
    data = json.loads((OUT / "explorer.html").read_text().split(
        '<script id="data" type="application/json">')[1].split("</script>")[0])
    check(data["people"].keys() == persons.keys() and len(data["pairs"]) == len(matches), "Explorer")
    for a, b, y, mt, g, disjoint, status in data["pairs"]:
        check(g == gaps[a, b] and disjoint == ((a, b) in cross)
              and (status == "No score listed") == (disjoint and not scores[a, b]), (a, b))
        for system, labels in (("Y", y), ("mt", mt)):
            check(bool(labels) == (matches[a, b][system] != "..")
                  and (not labels or matches[a, b][system] in labels), system)
    print("Verified dates, 243 outstanding comparisons and all explorer pairs.")


def dates_review():
    data = rows("armenian_dates")
    clade = [r for r in data if r["under_M12149"] == "1" and r["archived_scores"] == ".."]
    for r in data:
        for version in ("archive", "alternate"):
            check(max(0, int(r[version + "_burial_gap"]) - 100) == int(r[version + "_gap"]),
                  "Age allowance")
    check(len(data) == 225 and len(clade) == 86 and {r["country"] for r in clade} == {"Iran"}
          and len({r["armenia"] for r in clade}) == 12 and len({r["other"] for r in clade}) == 9
          and sum(int(r["direct_both"]) for r in clade) == 36
          and sum(r["direct_both"] == "1" and r["archive_burial_gap"] == "0" for r in clade) == 23
          and all(int(r["archive_gap"]) <= 180 for r in clade)
          and sum(int(r["alternate_gap"]) <= 180 for r in clade) == 81, "Date sensitivity")
    exact = [r for r in clade if r["direct_both"] == r["exact_Y"] == "1"]
    check({(r["armenia"], r["other"], r["archive_burial_gap"], r["archive_gap"]) for r in exact} == {
        ("I13948.AG", "I4232.AG", "128", "28"), ("I16707.AG", "I4232.AG", "0", "0")}, "Direct dates")


def distances(edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    for start in adj:
        q = deque([start])
        steps, counts = {start: 0}, Counter({start: 1})
        while q:
            a = q.popleft()
            for b in adj[a]:
                if b not in steps:
                    steps[b] = steps[a] + 1
                    q.append(b)
                if steps[b] == steps[a] + 1:
                    counts[b] += counts[a]
        for end, n in steps.items():
            if start < end and n > 1:
                yield (start, end), (n - 1, counts[end])


def graphs():
    links = index("joint")
    direct = {k for k, r in links.items() if r["direct_segment"] == "1"}
    family = direct | {k for k, r in links.items() if r["record"] != "none"}
    check(len(direct) == 212 and len(family) == 298
          and all(r["shared_panels"] != ".." for r in links.values()), "Direct links")
    for name, edges, hidden_count in (("measured", direct, 162), ("family", family, 173)):
        indirect = index(name + "_pairs")
        check(dict(distances(edges)) == {
            k: (int(r["intermediaries"]), int(r["shortest_paths"])) for k, r in indirect.items()}, name)
        hidden = index(name + "_hidden")
        check(hidden.keys() == direct and sum(int(r["shortest_paths"]) > 0 for r in hidden.values()) == hidden_count
              and sum(float(r["longest_cm"]) >= 4 for r in hidden.values()) == 95, "Hidden pairs")
    check(len(rows("trios")) == 1032 and all(
        sum(int(r[k]) for k in ("role_conflict", "date_conflict", "open")) == 70
        and pair(r["a"], r["via"]) in family and pair(r["via"], r["c"]) in family
        and pair(r["a"], r["c"]) not in HOLDS for r in rows("trios")), "Trio models")
    check(len(rows("routes")) == 585 and sum(int(r["reached_from_roots"]) for r in rows("historical")) == 250,
          "Historical expansion")
    placement, = rows("placements")
    check(placement["release"] == PANEL and [int(placement[k]) for k in (
        "registered", "with_entry", "with_extension", "participants_new", "intervals", "open_requests")]
        == [1916, 619, 122, 84, 110, 0], "Placements")
    print("Verified family paths, hidden links, intermediary models and modern placements.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path)
    p.add_argument("--lineages", type=Path)
    a = p.parse_args()
    if a.lineages and not a.input:
        p.error("--lineages requires --input")
    inputs()
    people = roster()
    calendar(people, lineages(people))
    dates_review()
    graphs()
    if a.input:
        with TemporaryDirectory() as temp:
            out = Path(temp) / "replay"
            sweep.build(a.input, a.lineages or OUT, out)
            check({f.name: sha(f) for f in out.iterdir()} == {f.name: sha(f) for f in OUT.iterdir()},
                  "Replay differs")
            print("All replay files match.")
