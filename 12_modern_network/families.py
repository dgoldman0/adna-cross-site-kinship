"""Extra support within recorded families and historical reference pairs."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import time

import numpy as np

from background import distribution
from continuity import CODES, BITS, assignments
from tables import check, rows, save


def mask(a):
    return int.from_bytes(np.packbits(a, bitorder="little").tobytes(), "little")


def family_counts(people, entries, ids):
    # Store the rank of the strongest match and its chromosome in the low
    # five bits, and keep an indicator for every other matching chromosome.
    code = {x:i for i,x in enumerate(CODES)}
    strongest = np.zeros((len(people), len(CODES)), 'u4')
    chroms = np.zeros_like(strongest)
    seeds = [set() for _ in people]
    partners = {}
    def rank(r):
        return (-float(r["minimum_z"]), -float(r["gain"]), r["person"], r["seed"])
    for j,r in enumerate(sorted(entries, key=rank, reverse=True), 1):
        i, c = ids[r["person"]], int(r["chrom"])
        seeds[i].add(r["seed"])
        partners[r["seed"]] = BITS[r["a"]] | BITS[r["b"]]
        for k in (code[r["a"]], code[r["b"]]):
            chroms[i,k] |= 1 << c
            strongest[i,k] = (j << 5) | c

    present = [mask(x > 0) for x in strongest]

    @lru_cache(None)
    def shared(i,j):
        value = 0
        for s in seeds[i] & seeds[j]:
            value |= partners[s]
        return value

    @lru_cache(32768)
    def count(group):
        any_hit = residual = same = 0
        for i in group:
            residual |= any_hit & present[i]
            any_hit |= present[i]
        for i,j in combinations(group,2):
            same |= shared(i,j)
        ix = list(group)
        ranked = strongest[ix]
        winner = ranked.max(0)
        others = np.where(ranked == winner, 0, chroms[ix])
        rest = np.bitwise_or.reduce(others, axis=0)
        cross = mask((rest & ~(np.uint32(1) << (winner & 31))) > 0)
        check(not (cross & ~residual or same & ~residual), group)
        return any_hit, residual, cross, same
    return count


def compute():
    start = time.monotonic()
    people, entries = rows("people"), rows("entries")
    ids = {r["person"]: i for i,r in enumerate(people)}
    local = {(r["person"], r["seed"]) for r in rows("local")}
    kept = [r for r in entries if not people[ids[r["person"]]]["family"]
            or (r["person"], r["seed"]) in local]
    frozen, retained = [family_counts(people, e, ids) for e in (entries, kept)]
    families = []
    for r in rows("families"):
        members = tuple(ids[x] for x in r["members"].split(","))
        pac = bool(people[members[0]]["family"])
        check(all(bool(people[i]["family"]) == pac for i in members), "mixed family")
        families.append((r,members,pac))
    results = defaultdict(list)
    detail = []
    outcomes = ("any", "remaining", "different_chromosome", "same_pair_window")
    for n, order in enumerate(assignments(people)):
        donor = [0]*len(order)
        for i,j in enumerate(order):
            donor[j] = i
        total = defaultdict(lambda: [0]*4)
        for r, members, pac in families:
            selection = tuple(sorted(donor[i] for i in members))
            all_hits = frozen(selection)
            kept_hits = retained(selection) if pac else all_hits
            if r["group"] == "prior":
                categories = [("prior", all_hits)]
            else:
                categories = [("recorded", all_hits), ("recorded_retained", kept_hits)]
                if pac:
                    categories += [("pacific", all_hits), ("pacific_retained", kept_hits)]
                else:
                    categories += [("other", all_hits)]
            for label, values in categories:
                for k,v in enumerate(values):
                    total[label][k] |= v
                if not n and label in ("prior","recorded","recorded_retained"):
                    detail.append(dict(test=label, members=r["members"], n=len(members),
                                       **dict(zip(outcomes, [v.bit_count() for v in values]))))
        for label,values in total.items():
            for k,v in zip(outcomes,values):
                results[label,k].append(v.bit_count())
    save("family_results", detail)
    save("family_calibration", [distribution(k,m,v[0],v[1:]) for (k,m),v in results.items()])
    print("Family checks complete", round(time.monotonic()-start,1), "s")


if __name__ == "__main__":
    compute()
