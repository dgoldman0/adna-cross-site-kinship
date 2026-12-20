"""Rebuild families after withholding queries. Score without their hidden labels."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations, product
from math import log

from evidence import AUS, pair, read, require


def components(people, edges):
    neighbors = {x: set() for x in people}
    for x, y in edges:
        if x in neighbors and y in neighbors:
            neighbors[x].add(y)
            neighbors[y].add(x)
    groups = {}
    for root in sorted(neighbors):
        if root in groups:
            continue
        linked, stack = {root}, [root]
        while stack:
            new = neighbors[stack.pop()] - linked
            linked.update(new)
            stack.extend(new)
        members = tuple(sorted(linked))
        groups.update(dict.fromkeys(members, members))
    return groups


@dataclass(frozen=True)
class Trial:
    query: tuple
    families: tuple
    targets: frozenset
    status: str


def withhold(roster, edges, query):
    remaining = set(roster).difference(query)
    groups = components(remaining, edges)
    families = tuple(sorted(g for g in set(groups.values()) if len(g) >= 2))
    # Only the assessment uses the removed links.
    relatives = {x for x in remaining if any(pair(x, q) in edges for q in query)}
    targets = frozenset(groups[x] for x in relatives if len(groups[x]) >= 2)
    if not relatives:
        status = "unlisted"
    elif not targets:
        status = "isolated"
    elif len(families) == len(targets):
        status = "no_rival"
    else:
        status = "eligible"
    return Trial(query, families, targets, status)


def rectangle(query, family, scan):
    """Exact cM statistics for one candidate, including every measured zero."""
    values = {(a, b): scan[pair(a, b)] for a, b in product(query, family)}
    x, y = min(values, key=lambda cell: (-values[cell], pair(*cell)))
    largest, count, total = values[x, y], len(values), sum(values.values())
    stats = dict(maximum=largest, residual=(total - largest) / (count - 1), mean=total / count)
    if len(query) == 1:
        first, second = sorted(values, key=lambda cell: (-values[cell], cell))[:2]
    else:
        # For a fixed first cell we need only the best remaining column per other row.
        order = {a: sorted(family, key=lambda b: -values[a, b])[:2] for a in query}
        choices = (((a, b), (c, order[c][int(order[c][0] == b)]))
                   for a, b in values for c in query if a < c)
        first, second = min(choices, key=lambda p: (-(values[p[0]] + values[p[1]]), p))
        remaining = [v for (a, b), v in values.items() if x != a and y != b]
        stats["without_people"] = sum(remaining) / len(remaining)
    stats["best_two"] = (values[first] + values[second]) / 2
    return pair(x, y), stats, first, second


def substitutes(trial, people, edges, original):
    """Match independent of scores. A substitute competes on all eligible families."""
    query = trial.query
    reference = {x: p["family"] for x, p in people.items()}
    blocked = {reference[x] for x in original[query[0]]}
    island = people[query[0]]["island"]
    if len(query) == 1:
        options = [(x,) for x in people if len(original[x]) == 1]
    else:
        options = sorted(edges)
    choices = {}
    for candidate in options:
        if people[candidate[0]]["island"] != island or blocked.intersection(map(reference.get, candidate)):
            continue
        group = reference[candidate[0]]
        # Every recorded edge lies in one conservative reference group.
        for ordered in permutations(candidate):
            costs = []
            for x, y in zip(query, ordered, strict=True):
                a, b = people[x], people[y]
                if abs(float(a["date_ce"]) - float(b["date_ce"])) > 200:
                    break
                ratio = Fraction(int(a["markers"]), int(b["markers"]))
                if max(ratio, 1 / ratio) > Fraction(5, 4):
                    break
                costs.append(abs(log(ratio)))
            else:
                match = (sum(costs), candidate, ordered)
                if group not in choices or match < choices[group]:
                    choices[group] = match
    for group, (_, candidate, ordered) in sorted(choices.items()):
        own = set(original[candidate[0]])
        keep = tuple(f for f in trial.families if all(x not in own and reference[x] != group for x in f))
        if trial.targets.issubset(keep) and len(keep) > len(trial.targets):
            yield ordered, keep


def winners(scores):
    high = max(scores.values())
    return tuple(sorted(f for f, v in scores.items() if v == high))


def assess(scores, targets, baseline):
    top = winners(scores)
    chosen = targets.intersection(top)
    best = max(scores[f] for f in targets)
    rival = max(v for f, v in scores.items() if f not in targets)
    return dict(leaders=",".join(f[0] for f in top), credit=Fraction(len(chosen), len(top)),
                unique=int(len(top) == len(chosen) == 1),
                gain=int(len(top) == len(chosen) == 1 and targets.isdisjoint(baseline)),
                loss=int(len(baseline) == 1 and baseline[0] in targets and not chosen),
                best_target=best, best_rival=rival,
                beats=int(rival > best), ties=int(rival == best))


def moedling():
    """Graph opportunities only. The prior trio study held out one endpoint pair."""
    roster = {r["person"] for r in read(AUS / "people.tsv")}
    edges = {pair(r["a"], r["b"]) for r in read(AUS / "recorded.tsv")}
    restored = ("MGS055", "MGS080")
    require(restored not in edges and any((r["first"], r["second"]) == restored
        and r["archive_degree"] == "2" for r in read(AUS / "source.tsv")), "Trio record")
    edges.add(restored)
    require(len(roster) == 375 and len(edges) == 1657 and
            all(a in roster and b in roster and a < b for a, b in edges), "Austrian graph")
    original = components(roster, edges)
    families = {f for f in original.values() if len(f) >= 2}
    scans = read(AUS / "arm_scans.tsv")
    measured = [{pair(r["a"], r["b"]) for r in scans if r["mode"] == m} for m in ("all", "tv")]
    require(measured[0] == measured[1] and len(measured[0]) == 35, "Measured arms")
    for kind, queries in [("one", [(x,) for x in sorted(roster)]), ("two", sorted(edges))]:
        trials = [withhold(roster, edges, q) for q in queries]
        eligible = [t for t in trials if t.status == "eligible"]
        largest = max(map(len, families))
        yield dict(kind=kind, people=len(roster), links=len(edges), families=len(families),
                   largest=largest, queries=len(queries), eligible=len(eligible),
                   components=len({original[t.query[0]] for t in eligible}),
                   in_largest=sum(len(original[t.query[0]]) == largest for t in eligible),
                   min_choices=min(len(t.families) for t in eligible),
                   max_choices=max(len(t.families) for t in eligible),
                   saved_pairs=len(measured[0]), possible=len(roster)*(len(roster)-1)//2,
                   complete=sum(all(pair(q, x) in measured[0] for f in t.families
                                    for q, x in product(t.query, f)) for t in eligible))
