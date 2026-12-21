"""Check the tracked sweep offline, optionally replaying it with pinned Discovery inputs."""

import argparse
import json
from collections import Counter, defaultdict, deque
from itertools import pairwise
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from shared import (
    HERE,
    HOLD,
    PANEL,
    REGISTRY,
    STUDY,
    TOOL,
    Network,
    check,
    pair,
    sha,
    table,
)

OUT = HERE / "outputs"


def rows(name):
    return table(OUT / (name + ".tsv"))


def index(name):
    data = rows(name)
    by_pair = {(r["a"], r["b"]): r for r in data}
    check(
        len(data) == len(by_pair) and HOLD not in by_pair and all(a < b for a, b in by_pair), name
    )
    return by_pair


def lineages():
    data = rows("inputs")
    check(
        len(data) == 109 and {r["revision"] for r in data} == {REGISTRY, TOOL, STUDY},
        "Pinned sources",
    )
    sources = rows("archive_inputs") + [r for r in data if r["revision"] == STUDY]
    for r in sources:
        path = HERE.parent / r["source"]
        check(path.stat().st_size == int(r["bytes"]) and sha(path) == r["sha256"], r["source"])
    hits = index("matches")
    cross = index("cross_panel")
    calendar = {r["person"]: r for r in rows("calendar")}
    check(
        len(calendar) == 763
        and {k for k, v in calendar.items() if v["kind"] == "hold"} == {"GRO021.TW", "RKF074.AG"},
        "Date holds",
    )
    starts = rows("starts")
    check(
        len(starts) == 1526
        and {(r["person"], r["direction"]) for r in starts}
        == {(w, d) for w in calendar for d in ("all", "backward")},
        "Starts",
    )
    check(sum(int(r["either"]) for r in starts if r["direction"] == "backward") == 8309, "Backward")
    degree = Counter(w for k in hits for w in k)
    check(
        len(degree) == 583
        and all(int(r["either"]) == degree[r["person"]] for r in starts if r["direction"] == "all"),
        "Degree",
    )
    check(
        len(hits) == 7785
        and sum("1" in (r["exact_Y"], r["exact_mt"]) for r in hits.values()) == 3495,
        "Matches",
    )
    check(len(cross) == 1850 and set(cross) <= hits.keys(), "Cross-panel")
    check(
        Counter(r["timing"] for r in cross.values())
        == dict(overlap=84, unknown=12, over_180=1685, **{"1_to_180": 69}),
        "Timing",
    )
    for (a, b), r in cross.items():
        check(set(r["panels_a"].split(",")).isdisjoint(r["panels_b"].split(",")), (a, b))
        x, y = calendar[a], calendar[b]
        gap = (
            "NA"
            if "hold" in (x["kind"], y["kind"])
            else str(
                max(0, int(x["earliest"]) - int(y["latest"]), int(y["earliest"]) - int(x["latest"]))
            )
        )
        check(
            r["min_birth_gap"] == gap
            and all(r["shared_" + s] == hits[a, b][s] for s in ("Y", "mt")),
            (a, b),
        )
    near = [r for r in cross.values() if r["timing"] in ("overlap", "1_to_180")]
    both = [
        int(r["min_birth_gap"])
        for r in cross.values()
        if ".." not in (r["shared_Y"], r["shared_mt"])
    ]
    check(len(both) == 10 and min(both) == 628, "Two lineages")
    check(
        sum(r["shared_Y"] != ".." for r in near) == 39
        and sum(r["archived_scores"] == ".." for r in near) == 101
        and sum("1" in (r["exact_Y"], r["exact_mt"]) for r in near) == 17,
        "Near pairs",
    )
    yehud = [
        r
        for r in cross.values()
        if all(site in r["site_a"] + r["site_b"] for site in ("Yehud", "Soqotra"))
    ]
    check(
        len(yehud) == 36
        and sum(r["exact_Y"] == "1" for r in yehud) == 2
        and min(int(r["min_birth_gap"]) for r in yehud) == 2050
        and Counter(r["shared_Y"] for r in yehud) == {"J-M102": 24, "J-M205": 11, "J-Z533": 1},
        "Yehud",
    )
    for s, n, complete, overlap, overlap_complete in (("Y", 20, 2, 1, 0), ("mt", 158, 11, 16, 2)):
        triples = [r for r in rows("three_panels") if r["system"] == s]
        same = [r for r in triples if r["min_birth_span"] == "0"]
        check(
            (
                len(triples),
                sum(int(r["all_three"]) for r in triples),
                len(same),
                sum(int(r["all_three"]) for r in same),
            )
            == (n, complete, overlap, overlap_complete),
            s,
        )
        for r in triples:
            matched = [
                xy
                for xy in ("ab", "ac", "bc")
                if hits.get((r[xy[0]], r[xy[1]]), {}).get(s, "..") != ".."
            ]
            check(
                ",".join(matched) == r["matching_pairs"]
                and (len(matched) == 3) == (r["all_three"] == "1"),
                s,
            )
    for a, b, s, value in [
        ("I20695.AG", "I20691.AG", "Y", "J-M205"),
        ("I20694.AG", "I20695.AG", "Y", "J-M205"),
        ("I24531.AG", "I24581.AG", "mt", "E2"),
        ("3DT26.SG", "I7003.AG", "Y", "J-M205"),
        ("I20691.AG", "I7003.AG", "Y", "J-M205"),
    ]:
        r = hits[pair(a, b)]
        check(r[s] == value and r["exact_" + s] == "0", (a, b))
    check(
        hits.get(("3DT26.SG", "I20691.AG"), {}).get("Y", "..") == "..",
        "Separate J-M205 descendants",
    )
    check(
        {(x["a"], x["b"]) for x in near if x["exact_Y"] == "1"} == {("I3966.AG", "RISE423.SG")},
        "Hazor",
    )
    for a in ("I10769.AG", "I10770.AG"):
        for b in ("I15732.AG", "I15733.AG", "RISE423.SG"):
            if (a, b) == ("I10769.AG", "I15733.AG"):
                check((a, b) not in hits, "Separate descendants of E-PF6751")
            else:
                r = cross[a, b]
                check(
                    r["timing"] == "overlap"
                    and r["archived_scores"] == ".."
                    and r["shared_Y"] != "..",
                    (a, b),
                )
    html = (OUT / "explorer.html").read_text(encoding="utf-8")
    payload = json.loads(
        html.split('<script id="data" type="application/json">')[1].split("</script>")[0]
    )
    check(
        payload["people"].keys() == calendar.keys() and len(payload["pairs"]) == len(hits),
        "Explorer coverage",
    )
    for a, b, y, m, gap, disjoint, status in payload["pairs"]:
        r = hits[a, b]
        check(disjoint == ((a, b) in cross), "Explorer scope")
        for s, labels in (("Y", y), ("mt", m)):
            check(
                bool(labels) == (r[s] != "..")
                and (
                    not labels
                    or (r[s] in labels and (labels[0] == labels[1]) == (r["exact_" + s] == "1"))
                ),
                (a, b, s),
            )
    print("Verified source hashes, calendar, controls, pair counts and explorer rows.")


def distances(edges):
    """Independently count shortest paths without consulting the toolkit."""
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    for a in adj:
        steps = {a: 0}
        counts = Counter({a: 1})
        queue = deque([a])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v not in steps:
                    steps[v] = steps[u] + 1
                    queue.append(v)
                if steps[v] == steps[u] + 1:
                    counts[v] += counts[u]
        for b, n in steps.items():
            if a < b and n >= 2 and (a, b) != HOLD:
                yield (a, b), (n - 1, counts[b])


def graphs():
    joint = index("joint")
    direct = {k for k, r in joint.items() if r["direct_segment"] == "1"}
    family = direct | {k for k, r in joint.items() if r["record"] != "none"}
    check(
        len(direct) == 207
        and len(family) == 293
        and all(r["shared_panels"] != ".." for r in joint.values()),
        "Direct",
    )
    for name, edges, n_pairs, n_paths, n_cont, n_hidden in (
        ("measured", direct, 667, 1390, 209, 159),
        ("family", family, 838, 1721, 206, 170),
    ):
        candidates = index(name + "_pairs")
        check(
            len(candidates) == n_pairs
            and dict(distances(edges))
            == {
                k: (int(r["intermediaries"]), int(r["shortest_paths"]))
                for k, r in candidates.items()
            },
            name,
        )
        seen = defaultdict(dict)
        for r in rows(name + "_paths"):
            path = tuple(json.loads(r["path"]))
            k = r["a"], r["b"]
            check(
                (path[0], path[-1]) == k
                and set(HOLD) - set(path)
                and all(pair(x, y) in edges for x, y in pairwise(path)),
                path,
            )
            check(len(path) == int(candidates[k]["intermediaries"]) + 2, path)
            seen[k][path] = float(r["continuous_cm"])
        check(
            sum(map(len, seen.values())) == n_paths
            and all(
                len(seen[k]) == int(r["shortest_paths"])
                and max(seen[k].values()) == float(r["any_cm"])
                and tuple(json.loads(r["best_path"])) in seen[k]
                for k, r in candidates.items()
            ),
            name,
        )
        check(
            sum(float(r["any_cm"]) >= 4 for r in candidates.values()) == n_cont,
            "Continuous overlap",
        )
        hidden = index(name + "_hidden")
        check(
            hidden.keys() == direct
            and sum(int(r["shortest_paths"]) > 0 for r in hidden.values()) == n_hidden,
            "Hidden pairs",
        )
        supported = [r for r in hidden.values() if float(r["longest_cm"]) >= 4]
        check(
            len(supported) == 92 and all(r["intermediaries"] == "1" for r in supported),
            "Hidden support",
        )
    trios = rows("trios")
    check(
        len(trios) == 1029
        and sum(int(r["closed"]) for r in trios) == 516
        and all(
            int(r["role_conflict"]) + int(r["date_conflict"]) + int(r["open"]) == 70
            and r["challenged"] == "0"
            and pair(r["a"], r["via"]) in family
            and pair(r["via"], r["c"]) in family
            for r in trios
        ),
        "Trio models",
    )
    for field, total in (("required", 112), ("outer_required", 60)):
        check(
            sum(int(r["tree_" + field]) > int(r["exact_" + field]) for r in trios) == total, field
        )
    pac = [r for r in rows("pacific") if r["graph"] == "family"]
    check(
        [
            sum(float(r[k]) >= 4 for r in pac)
            for k in ("arm_cm", "with_direct_cm", "direct_all_scans_cm", "all_edges_all_scans_cm")
        ]
        == [205, 101, 26, 3],
        "Pacific",
    )
    check(
        sorted(float(r["direct_all_scans_cm"]) for r in pac if r["lineage"] == "added")
        == [0, 0, 53.5]
        and not any(float(r["all_edges_all_scans_cm"]) for r in pac if r["lineage"] == "added"),
        "Guam",
    )
    history = rows("historical")
    check(
        len(history) == 763
        and sum(int(r["registered"]) for r in history) == 178
        and sum(int(r["reached_from_roots"]) for r in history) == 181
        and len(rows("routes")) == 579,
        "Expansion",
    )
    (placement,) = rows("placements")
    check(
        placement["release"] == PANEL
        and [
            int(placement[k])
            for k in (
                "registered",
                "with_entry",
                "with_extension",
                "participants_new",
                "intervals",
                "open_requests",
            )
        ]
        == [1916, 619, 122, 84, 110, 0],
        "Placement",
    )
    cal = rows("calibration")
    check(
        len(cal) == 7
        and cal[0]["upper_tail"] == "0.2254"
        and all(int(r["draws"]) == 9999 and float(r["upper_tail"]) >= 0.05 for r in cal),
        "Reassignment",
    )
    print(
        "Verified both graphs, paths, hidden pairs, trios, Pacific checks and placement summaries."
    )


def replay(root, lineage_dir):
    import explorer
    import graphs as graph_search
    import pacific
    import synthesis

    check(sha(root / "inputs.tsv") == sha(OUT / "inputs.tsv"), "Unexpected input manifest")
    net = Network(root)
    with TemporaryDirectory() as tmp:
        out = Path(tmp) / "sweep"
        graph_search.run_all(net, out)
        copyfile(root / "inputs.tsv", out / "inputs.tsv")
        for name in ("matches.tsv", "starts.tsv", "trios.tsv"):
            copyfile(lineage_dir / name, out / name)
        pacific.audit_inputs(HERE.parent, out)
        pacific.check_paths(net, out, HERE.parent)
        synthesis.join(net, out, HERE.parent)
        explorer.build(net, out, out / "explorer.html")
        check(
            {r.name: sha(r) for r in out.iterdir()} == {r.name: sha(r) for r in OUT.iterdir()},
            "Replay differs",
        )
        print("All files match, including the three supplied lineage tables.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, help="Directory prepared from the committed snapshots")
    p.add_argument(
        "--lineages",
        type=Path,
        help="Compare a fresh lineages.py run instead of reusing the tracked tables",
    )
    args = p.parse_args()
    if args.lineages and not args.input:
        p.error("--lineages requires --input")
    lineages()
    graphs()
    if args.input:
        replay(args.input, args.lineages or OUT)
