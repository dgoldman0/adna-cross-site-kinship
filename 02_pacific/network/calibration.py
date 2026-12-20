"""Review one conditional contact at a time, then compare against local families."""
from collections import defaultdict

from network import best, compare, intersect, lengths
from study import CASES, pair, require, write


def comparable(x, y):
    return x > 0 and y > 0 and 4*max(x, y) <= 5*min(x, y)


def empirical(value, background):
    n = len(background)
    higher = sum(x > value for x in background)
    ties = background.count(value)
    return dict(peers=n, higher=higher, equal=ties,
                upper=round((1+higher+ties)/(1+n), 6) if n else "NA",
                resolution="sufficient" if n >= 19 else "limited")


def interval_rows(study, meta, checks):
    """Keep the exact positions of every positive overlap, including sensitivity checks."""
    for mode, spans in checks.items():
        for i, sp in enumerate(spans, 1):
            yield dict(**meta, mode=mode, interval=i, **study.coords(sp), cm=sp.length)


def evaluate(study, anchor, person, details):
    a, b = anchor
    across_a, across_b = pair(a, person), pair(b, person)
    people = study.people
    p = people[person]
    layers = study.layers([anchor, across_a, across_b])
    k, ac, bc = layers["all"]
    via_a, via_b = intersect(k, ac), intersect(k, bc)
    checks = compare(layers)
    # Each conditional suggestion includes exactly two maps until the third is tested.
    require(checks["all"] == intersect(via_a, bc) == intersect(via_b, ac),
            "The triangle depends on the direction of traversal")
    kind = "case" if anchor in CASES else "recorded"
    meta = dict(anchor=kind, id1=a, id2=b, person=person)
    details.extend(interval_rows(study, meta, checks))
    same = p["family"] in {people[a]["family"], people[b]["family"]}
    if anchor in CASES and people[a]["island"] != people[b]["island"]:
        location = "mixed_anchor"
    else:
        location = "within" if p["island"] == people[a]["island"] else "between"
    return dict(**meta, location=location, family="inside" if same else "outside",
                island=p["island"], markers_a=study.markers[across_a], markers_b=study.markers[across_b],
                via_a_cm=best(via_a), via_b_cm=best(via_b), intervals=len(checks["all"]),
                **lengths(checks))


def calibrate_anchor(people, rows):
    candidates = [r for r in rows if r["family"] == "outside" and people[r["person"]]["representative"]]
    for r in rows:
        if r["family"] == "inside":
            r.update(peers="NA", higher="NA", equal="NA", upper="NA", resolution="inside_family")
            continue
        peers = [s["all_cm"] for s in candidates if s["island"] == r["island"]
                 and people[s["person"]]["family"] != people[r["person"]]["family"]
                 and all(comparable(s[k], r[k]) for k in ("markers_a", "markers_b"))]
        r.update(empirical(r["all_cm"], peers))


def maxima(people, trios):
    """Allow the best recorded pair to vary for every person in the comparison."""
    by_person = defaultdict(list)
    for r in trios:
        if r["anchor"] == "recorded" and r["family"] == "outside":
            by_person[r["location"], r["person"]].append(r)
    for (location, who), trials in sorted(by_person.items()):
        subject = people[who]
        top = max(trials, key=lambda r: r["all_cm"])
        values = [max(t["all_cm"] for t in by_person[location, k]) for k, v in people.items()
                  if v["representative"] and v["island"] == subject["island"]
                  and v["family"] != subject["family"] and (location, k) in by_person
                  and comparable(v["markers"], subject["markers"])]
        value = top["all_cm"]
        yield dict(person=who, island=subject["island"], location=location, anchors=len(trials),
                   id1=top["id1"] if value else "NA", id2=top["id2"] if value else "NA",
                   maximum_cm=value, tied=sum(r["all_cm"] == value for r in trials),
                   **empirical(value, values))


def local_contacts(study, contacts):
    """Replace one endpoint at a time while retaining the full set of shared contacts."""
    people, maps = study.people, study.maps["all"]
    for (scenario, q), shared in contacts.items():
        excluded = {people[k]["family"] for k in (*q, *shared)}
        for who, fixed in (q, q[::-1]):
            def score(person):
                return max(best(intersect(maps.get(pair(person, fixed), ()),
                                          maps.get(pair(person, h), ()), maps[pair(h, fixed)]))
                           for h in shared)

            peers = [k for k, p in people.items() if p["representative"]
                     and p["island"] == people[who]["island"] and p["family"] not in excluded
                     and all(pair(k, h) not in study.held and
                             comparable(study.markers[pair(who, h)], study.markers[pair(k, h)])
                             for h in (fixed, *shared))]
            value = score(who)
            yield dict(scenario=scenario, id1=q[0], id2=q[1], replace=who, fixed=fixed,
                       contacts=",".join(sorted(shared)), all_cm=value,
                       **empirical(value, [score(k) for k in peers]))


def run(study, dest, contacts):
    write(dest/"local_contacts.tsv", local_contacts(study, contacts))
    all_rows, details = [], []
    for q in sorted(study.known | CASES.keys()):
        if not study.maps["all"].get(q):
            continue
        rows = [evaluate(study, q, who, details) for who in sorted(study.people)
                if who not in q and not any(pair(a, who) in study.held for a in q)]
        calibrate_anchor(study.people, rows)
        all_rows.extend(rows)
    all_rows.sort(key=lambda r: (r["anchor"] != "recorded", r["location"], -r["all_cm"],
                                 r["id1"], r["id2"], r["person"]))
    groups = defaultdict(list)
    for r in all_rows:
        groups[r["anchor"], r["location"]].append(r)
    for rows in groups.values():
        first, last = {}, {}
        for i, r in enumerate(rows, 1):
            first.setdefault(r["all_cm"], i)
            last[r["all_cm"]] = i
        for r in rows:
            r.update(first=first[r["all_cm"]], last=last[r["all_cm"]], total=len(rows))
    write(dest/"trios.tsv", all_rows)
    write(dest/"overlaps.tsv", details)
    write(dest/"maxima.tsv", maxima(study.people, all_rows))
