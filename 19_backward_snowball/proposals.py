"""Rank masked searches. Only the originating entry is visible within a query."""
from collections import defaultdict
from dataclasses import dataclass, replace
from decimal import Decimal

from registry import check, old

ARMS = ("baseline", "roles", "joint", "parental", "expanded")
VIEWS = ("full", "restricted")
BUDGETS = ("one", "five")


@dataclass(frozen=True)
class Candidate:
    person: str
    origin: str
    target: str
    seed: str
    source: str
    path: str
    bounds: tuple
    earlier: int
    restricted: int
    coefficient: float | None
    side: str
    score: float
    details: str
    witness: str = ""
    overlap_score: float = 0.

    def task(self):
        return self.seed, self.target

    def test(self):
        return self.origin, self.target, self.seed, self.bounds

    def rank(self, arm):
        base = (-round(self.bounds[3]-self.bounds[2], 8), self.path.count(">"),
                self.path, self.source, self.seed, self.person, self.witness)
        if arm == "baseline":
            return base
        if arm == "roles":
            return (self.coefficient is None, *base)
        joint = (-(self.coefficient or 0.), *base)
        if arm == "joint":
            return joint
        parental = (-self.score, *joint)
        if arm == "parental":
            return parental
        check(arm == "expanded", "Unknown arm")
        return (-self.overlap_score, *parental)


def blind_routes():
    # Do not expose the destination, destination_retained or ordered flags.
    keys = "seed origin target a b window older retained path start_bp end_bp start_cm end_cm".split()
    return [{k:r[k] for k in keys} for r in old("continuations") if int(r["feasible"]) > 0]


def geometry(r):
    return (int(r["start_bp"]), int(r["end_bp"]), float(r["start_cm"]), float(r["end_cm"]))


def intersect(a, b):
    left, right = max(a[0], b[0]), min(a[1], b[1])
    low, high = max(a[2], b[2]), min(a[3], b[3])
    if left < right and Decimal(str(high))-Decimal(str(low)) >= 4:
        return left, right, low, high
    return None


def candidates(data, joint, routes, reverse):
    neighbors = defaultdict(list)
    for seed, r in data.seeds.items():
        for p, q in ((r["a"], r["b"]), (r["b"], r["a"])):
            neighbors[p, r["chrom"]].append((q, seed, geometry(r)))
    proposals, features, partners = [], [], []
    for r in routes[::-1] if reverse else routes:
        seed, o, t = r["seed"], r["origin"], r["target"]
        a, b = r["a"], r["b"]
        s, path, bounds = data.seeds[seed], r["path"].split(">"), geometry(r)
        check((a, b, r["window"]) == (s["a"], s["b"], s["window"]) and
              len(set(path)) == len(path) and (path[0], path[-1]) == (o, t) and
              intersect(bounds, geometry(s)) == bounds, "Unusable source path")
        coeff = joint.get((frozenset((o, t)), int(s["chrom"])))
        side, score, details = data.parent(o, t, seed, bounds)
        features.append(dict(seed=seed, origin=o, target=t, trio="NA" if coeff is None else coeff,
                             side=side, score=score, details=details))
        for p, q in ((a,b), (b,a)):
            orig = Candidate(p,o,t,seed,seed,r["path"],bounds,int(r["older"]),
                             int(r["retained"]),coeff,side,score,details)
            proposals.append(orig)
            for partner, new, extent in neighbors[p, s["chrom"]]:
                if partner == q:
                    continue
                both = intersect(bounds, extent)
                if not both:
                    continue
                result = data.partner(o, seed, new, both)
                if result is None:
                    continue
                left, right, n, agree = result
                # The shared portion supplies the priority signal. The original seed
                # keeps its registered validation interval regardless of priority.
                proposals.append(replace(orig, witness=new, overlap_score=left))
                side2, score2, details2 = data.parent(o, t, new, both)
                proposals.append(replace(orig, seed=new, witness=seed, overlap_score=right,
                                         bounds=both, side=side2, score=score2, details=details2))
                partners.append(dict(person=p, origin=o, target=t, source=seed, partner=new,
                                     a=data.seeds[new]["a"], b=data.seeds[new]["b"],
                                     window=data.seeds[new]["window"], n=n, agree=agree,
                                     original_z=left, partner_z=right, side=side2,
                                     score=score2, details=details2))
    order = lambda r: (r["seed"], r["origin"], r["target"])
    features.sort(key=order)
    partners.sort(key=lambda r: (r["person"], r["origin"], r["target"], r["source"], r["partner"]))
    return proposals, features, partners


def select(proposals):
    queues = defaultdict(list)
    for candidate in proposals:
        for view in VIEWS if candidate.restricted else ("full",):
            queues[view, "one", candidate.origin, candidate.person].append(candidate)
            queues[view, "five", candidate.origin, "*"].append(candidate)
    chosen, opportunities = [], []
    for key, queue in sorted(queues.items()):
        view, budget, origin, person = key
        originals = [r for r in queue if not r.witness]
        tasks = {r.task() for r in originals}
        limit = 1 if budget == "one" else min(5, len(tasks))
        check(limit > 0, "Missing baseline")
        opportunities.append(dict(view=view, budget=budget, origin=origin, person=person,
            slots=limit, original=len(tasks), expanded=len({r.task() for r in queue}),
            in_trio=int(any(r.coefficient is not None for r in originals)),
            joint=int(any(r.coefficient for r in originals)),
            parent_available=int(any(r.side not in ("unavailable", "target_masked") for r in originals)),
            parental=int(any(r.score for r in originals)), partners=int(len(queue)>len(originals))))
        for arm in ARMS:
            seen = set()
            pool = queue if arm == "expanded" else originals
            for item in sorted(pool, key=lambda r:r.rank(arm)):
                if item.task() in seen:
                    continue
                seen.add(item.task())
                chosen.append((key, arm, len(seen), item))
                if len(seen) == limit:
                    break
            check(len(seen) == limit, "Unequal budgets")
    return chosen, opportunities


def selection_rows(chosen, lookup):
    for (view,budget,o,p), arm, slot, r in chosen:
        yield dict(view=view, budget=budget, origin=o, person=p, arm=arm, slot=slot,
                   start=r.person, source=r.source, witness=r.witness or "-", test=lookup[r.test()])


def controls(seeds):
    cells = defaultdict(list)
    strength = {}
    for k, s in seeds.items():
        cells[s["window"],s["grid"]].append(k)
        strength[k] = min(float(s["left_lr"]), float(s["right_lr"]))
    def matches(seed):
        s = seeds[seed]
        used = {s["a"], s["b"]}
        options = [x for x in cells[s["window"],s["grid"]]
                   if not used.intersection((seeds[x]["a"], seeds[x]["b"]))]
        return sorted(options, key=lambda x:(abs(strength[x]-strength[seed]), x))[:10]
    return matches
