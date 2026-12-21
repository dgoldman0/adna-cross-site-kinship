"""Join release-level results by reviewed person, keeping every evidence class separate."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

from shared import (
    HERE,
    PANELS,
    Network,
    check,
    disjoint,
    pair,
    save,
    source_set,
    table,
)


def previous(folder, net):
    """Existing genome-wide screens. An absent row carries no negative evidence."""
    scores = defaultdict(list)
    registry = net.p.people
    ids = {
        r["genetic_id"]: r["master_id"]
        for r in table(folder / "09_network_bridges/outputs/people.tsv")
    }
    for row in table(folder / "09_network_bridges/outputs/results.tsv"):
        a, b = row["a"], row["b"]
        if a in registry and b in registry and row["status"] == "scored":
            check(all(ids[w] == registry[w]["master_id"] for w in (a, b)), "Study 9 source ID")
            scores[pair(a, b)].append(("study9", row["genome"]))
    for sub, name, key in (
        ("", "neighbors", "status"),
        ("mediterranean", "comparisons", "regional_status"),
    ):
        base = folder / "20_middle_east" / sub / "outputs"
        lookup = {r["master_id"]: r["genetic_id"] for r in table(base / "people.tsv")}
        for r in table(base / (name + ".tsv")):
            a, b = lookup[r["a"]], lookup[r["b"]]
            if r[key] != "scored" or not {a, b} <= registry.keys():
                continue
            check(
                (registry[a]["master_id"], registry[b]["master_id"]) == (r["a"], r["b"]),
                "Source ID",
            )
            scores[pair(a, b)].append((name, r["trigger"] if not sub else r["regional_lead"]))
    return scores


def gap(times, a, b):
    x, y = times[a], times[b]
    if x is None or y is None:
        return None
    return max(0, x.first - y.last, y.first - x.last)


def label(net, w, s):
    keys = net.ev.calls.get((w, s))
    return net.ev.observations[keys[0]]["branch"] if keys else ".."


def panel_counts(net, matches, scores):
    p = net.p
    members = {w: source_set(p, w) for w in p.people}
    good = defaultdict(set)
    for (w, s), keys in net.ev.calls.items():
        r = net.ev.observations[keys[0]]
        if r["branch"] and not r["flags"] and r["support"] == "reported":
            good[w].add(s)
    scopes = ["all", "disjoint"] + ["/".join(k) for k in combinations(PANELS, 2)]
    counts = {s: Counter() for s in scopes}
    for a, b in combinations(sorted(p.people), 2):
        if (a, b) in net.ev.holds:
            continue
        r = matches.get((a, b))
        roles = members[a], members[b]
        groups = {"all"}
        if roles[0].isdisjoint(roles[1]):
            groups.add("disjoint")
        groups.update("/".join(pair(x, y)) for x, y in product(*roles) if x != y)
        eligible = good[a] & good[b]
        for group in groups:
            c = counts[group]
            c["pairs"] += 1
            c["eligible"] += int(bool(eligible))
            c["eligible_Y"] += int("Y" in eligible)
            c["eligible_mt"] += int("mt" in eligible)
            if not r:
                continue
            Y, mt = r["Y"] != "..", r["mt"] != ".."
            strict = "1" in (r["exact_Y"], r["exact_mt"])
            g = gap(net.times, a, b)
            c["exact"] += strict
            c["Y"] += Y
            c["mt"] += mt
            c["both"] += Y and mt
            c["either"] += 1
            c["added"] += not strict
            c["overlap"] += g == 0
            c["within180"] += g is not None and g <= 180
            c["new_within180"] += g is not None and g <= 180 and not strict
            c["unknown"] += g is None
            if "disjoint" in groups:
                c["disjoint_matches"] += 1
                if g is not None and g <= 180:
                    c["disjoint_within180"] += 1
                    c["disjoint_within180_scored"] += bool(scores.get((a, b)))
                    c["disjoint_within180_unscored"] += not scores.get((a, b))

    fields = "pairs eligible eligible_Y eligible_mt exact Y mt both either added overlap within180 new_within180 unknown"
    fields += (
        " disjoint_matches disjoint_within180 disjoint_within180_scored disjoint_within180_unscored"
    )
    for scope, c in counts.items():
        yield dict(scope=scope, **{s: c[s] for s in fields.split()})


def three_panels(net, cross):
    """Descriptive audit of possible three-panel matches without assuming transitivity."""
    for system in ("Y", "mt"):
        neighbors = defaultdict(set)
        for row in cross:
            if row["shared_" + system] == ".." or row["timing"] not in {"overlap", "1_to_180"}:
                continue
            a, b = row["a"], row["b"]
            neighbors[a].add(b)
            neighbors[b].add(a)
        triples = set()
        for center, arms in neighbors.items():
            for a, b in combinations(sorted(arms), 2):
                if (a, b) not in net.ev.holds and disjoint(net.p, a, b) and gap(net.times, a, b) <= 180:
                    triples.add(tuple(sorted((a, center, b))))
        for a, b, c in sorted(triples):
            people = (a, b, c)
            matched = [
                x + y
                for (x, y), (left, right) in zip(combinations("abc", 2), combinations(people, 2))
                if right in neighbors[left]
            ]
            latest_start = max(net.times[w].first for w in people)
            earliest_end = min(net.times[w].last for w in people)
            yield dict(
                system=system,
                a=a,
                b=b,
                c=c,
                panels="|".join(",".join(sorted(source_set(net.p, w))) for w in people),
                label_a=label(net, a, system),
                label_b=label(net, b, system),
                label_c=label(net, c, system),
                min_birth_span=max(0, latest_start - earliest_end),
                matching_pairs=",".join(matched),
                all_three=int(len(matched) == 3),
            )


def join(net, out, folder, *, scores=None):
    p = net.p
    matches = {(r["a"], r["b"]): r for r in table(out / "matches.tsv")}
    family = (set(net.layer.links) | set(net.layer.evidence)) - net.ev.holds
    previous_scores = previous(folder, net) if scores is None else scores
    measured, enhanced = [
        {(r["a"], r["b"]): r for r in table(out / (name + "_pairs.tsv"))}
        for name in ("measured", "family")
    ]
    groups = table(net.root / "release/context/pacific/people.tsv")
    locations = {r["person"]: r["locality"] for r in groups}

    def site(w):
        return locations[w] if w in locations else p.people[w]["site"]

    cross = []
    for (a, b), r in sorted(matches.items()):
        if not disjoint(p, a, b):
            continue
        g = gap(net.times, a, b)
        tests = previous_scores[a, b]
        check(all(value == "0" for name, value in tests), "Inspect earlier screen")
        cross.append(
            dict(
                a=a,
                b=b,
                panels_a=",".join(sorted(source_set(p, a))),
                panels_b=",".join(sorted(source_set(p, b))),
                site_a=site(a),
                site_b=site(b),
                date_a=p.people[a]["date"],
                date_b=p.people[b]["date"],
                min_birth_gap=g if g is not None else "NA",
                timing="unknown"
                if g is None
                else "overlap"
                if g == 0
                else "1_to_180"
                if g <= 180
                else "over_180",
                shared_Y=r["Y"],
                shared_mt=r["mt"],
                Y_a=label(net, a, "Y") if r["Y"] != ".." else "..",
                Y_b=label(net, b, "Y") if r["Y"] != ".." else "..",
                mt_a=label(net, a, "mt") if r["mt"] != ".." else "..",
                mt_b=label(net, b, "mt") if r["mt"] != ".." else "..",
                exact_Y=r["exact_Y"],
                exact_mt=r["exact_mt"],
                archived_scores=",".join(n for n, _ in tests) or "..",
            )
        )
    save(out, "cross_panel", cross)
    save(out, "three_panels", three_panels(net, cross))
    save(out, "panel_counts", panel_counts(net, matches, previous_scores))
    joint = []
    check(
        not family & enhanced.keys() and not net.layer.links.keys() & measured.keys(),
        "Direct vs indirect",
    )
    for a, b in sorted(family | enhanced.keys() | measured.keys()):
        k = a, b
        hit = matches.get(k, {})
        m = measured.get(k, {})
        f = enhanced.get(k, {})
        view = source_set(p, a) & source_set(p, b)
        joint.append(
            dict(
                a=a,
                b=b,
                shared_panels=",".join(sorted(view)) or "..",
                direct_segment=int(k in net.layer.links),
                record=net.layer.evidence.get(k, {}).get("evidence", "none"),
                measured_intermediaries=m.get("intermediaries", ".."),
                measured_cm=m.get("any_cm", ".."),
                family_intermediaries=f.get("intermediaries", ".."),
                family_cm=f.get("any_cm", ".."),
                Y=hit.get("Y", ".."),
                mt=hit.get("mt", ".."),
                match="none"
                if not hit
                else "exact"
                if "1" in (hit["exact_Y"], hit["exact_mt"])
                else "added",
            )
        )
    save(out, "joint", joint)

    def count(rows):
        return dict(
            pairs=len(rows),
            exact=sum(r["match"] == "exact" for r in rows),
            added=sum(r["match"] == "added" for r in rows),
            either=sum(r["match"] != "none" for r in rows),
            both=sum(r["Y"] != ".." and r["mt"] != ".." for r in rows),
            disjoint=sum(r["shared_panels"] == ".." for r in rows),
        )

    sets = {
        "direct_measured": lambda r: r["direct_segment"],
        "direct_record_only": lambda r: not r["direct_segment"] and r["record"] != "none",
        "all_direct": lambda r: r["direct_segment"] or r["record"] != "none",
        "measured_indirect": lambda r: r["measured_intermediaries"] != "..",
        "measured_continuous": lambda r: r["measured_cm"] != ".." and float(r["measured_cm"]) >= 4,
        "family_indirect": lambda r: r["family_intermediaries"] != "..",
        "family_continuous": lambda r: r["family_cm"] != ".." and float(r["family_cm"]) >= 4,
    }
    save(
        out,
        "evidence",
        [dict(view=name, **count([r for r in joint if use(r)])) for name, use in sets.items()],
    )
    print(
        "Cross-panel matches, previous scores",
        len(cross),
        sum(r["archived_scores"] != ".." for r in cross),
    )
    print("Direct and indirect records", len(joint))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    join(Network(a.root), a.out, HERE.parent)
