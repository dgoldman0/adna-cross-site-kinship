"""Count modern starting opportunities and new people at successive depths."""
from collections import defaultdict

from background import distribution
from continuity import BITS, assignments
from tables import rows, save


def cohorts(people):
    groups = defaultdict(list)
    local = {(r["seed"],r["person"]) for r in rows("local")}
    for r in rows("entries"):
        x = r["person"]
        pac = people[x]["family"]
        groups["full"].append(r)
        if not pac or (r["seed"], x) in local:
            groups["retained"].append(r)
        if int(people[x]["block"]) < 10:
            groups["original"].append(r)
        if pac:
            groups["pacific"].append(r)
            if (r["seed"], x) in local:
                groups["pacific_retained"].append(r)
        else:
            groups["other"].append(r)
    groups["pacific_local"] = rows("local")
    return groups


def direct(people, groups):
    summary = []
    for label, entries in groups.items():
        participants = {r[k] for r in entries for k in "ab"}
        sources = {r["person"] for r in entries}
        movable = [r for r in entries if int(people[r["person"]]["block_size"]) > 1]
        summary.append(dict(test=label, entries=len(entries), seeds=len({r["seed"] for r in entries}),
                            participants=len(participants), behar=sum(x[0]=="A" for x in participants),
                            bray=sum(x[0]=="B" for x in participants), people=len(sources),
                            components=len({people[x]["component"] for x in sources}),
                            active=sum(int(people[x]["size"]) > 1 for x in sources), movable=len(movable)))
    save("direct", summary)


def count(people, groups):
    roster = list(people.values())
    names = list(people)
    idx = {x:i for i,x in enumerate(names)}
    n = len(names)
    path = defaultdict(list)
    for r in rows("routes"):
        if not int(r["feasible"]):
            continue
        i, j = idx[r["a"]], idx[r["b"]]
        for a,b in ((i,j),(j,i)):
            prior = int(roster[b]["late"]) < int(roster[a]["early"])
            path[int(r["steps"])].append((a,b,int(r["disjoint"]),prior))
    summary, tests, sources = [], [], {}
    for label in ("original","full","retained"):
        hit = [0]*n
        for r in groups[label]:
            hit[idx[r["person"]]] |= BITS[r["a"]] | BITS[r["b"]]
        sources[label] = hit
    for label, direct_mask in sources.items():
        counts = defaultdict(list)
        for rep, order in enumerate(assignments(roster)):
            hits = [0]*n
            for i,j in enumerate(order):
                hits[j] = direct_mask[i]
            previous = [0]*n
            disjoint, earlier = [0]*n, [0]*n
            for depth in (1,2,3):
                reached = previous.copy()
                for a,b,multiple,prior in path[depth]:
                    extra = hits[a] & ~hits[b]
                    reached[b] |= extra
                    if multiple:
                        disjoint[b] |= extra
                    if prior:
                        earlier[b] |= extra
                total = sum(x.bit_count() for x in reached)
                counts[depth].append(total)
                if not rep:
                    new = [x & ~y for x,y in zip(reached, previous)]
                    active = participants = strict = independent = 0
                    for x,y,z,t in zip(reached, new, earlier, disjoint):
                        participants |= x
                        active |= y
                        strict |= z
                        independent |= t
                    summary.append(dict(test=label, steps=depth, added=sum(x.bit_count() for x in new),
                                        participants_added=active.bit_count(), cumulative=total,
                                        participants=participants.bit_count(), targets=sum(bool(x) for x in reached),
                                        first_reached=sum(bool(x) and not hits[i] for i,x in enumerate(reached)),
                                        disjoint=sum(x.bit_count() for x in disjoint),
                                        participants_disjoint=independent.bit_count(),
                                        earlier=sum(x.bit_count() for x in earlier),
                                        participants_earlier=strict.bit_count()))
                previous = reached
        for depth,v in counts.items():
            tests.append(dict(steps=depth, **distribution(label, "new_comparisons", v[0], v[1:])))
    save("reach", summary)
    save("reach_calibration", tests)


if __name__ == "__main__":
    people = {r["person"]:r for r in rows("people")}
    groups = cohorts(people)
    direct(people, groups)
    count(people, groups)
