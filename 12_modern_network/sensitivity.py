"""Follow-up checks prompted by the regional and family results."""
from collections import defaultdict
import sys

from background import distribution
from continuity import assignments
from families import family_counts
from tables import HERE, check, digest, read, rows, save


def create_blocks():
    # Use the original study archive for site labels. Refining a block
    # never exchanges a person across the original strata.
    source = HERE.parent/"09_network_bridges/outputs/people.tsv"
    record, = [r for r in rows("inputs") if r["input_id"] == "study/09_network_bridges/outputs/people.tsv"]
    check(digest(source) == record["sha256"], "site metadata")
    sites = {r["genetic_id"]:r["site"] for r in read(source)}
    groups = defaultdict(list)
    for r in rows("people"):
        if not r["family"]:
            groups[int(r["block"]), sites[r["person"]]].append(r["person"])
    save("sites", [dict(block=b, site=s, members=",".join(g), n=len(g))
                   for (b,s),g in sorted(groups.items())])


def compute():
    people = rows("people")
    ids = {r["person"]:i for i,r in enumerate(people)}
    entries = [r for r in rows("entries") if not people[ids[r["person"]]]["family"]]
    groups = [tuple(ids[x] for x in r["members"].split(",")) for r in rows("families")
              if r["group"] == "recorded" and not people[ids[r["members"].split(",")[0]]]["family"]]
    sites = rows("sites")
    original = {int(r["block"]) for r in sites if int(r["block"]) < 10}
    check(original == set(range(10)), "baseline blocks")
    refined = [dict(r) for r in people]
    movable = set()
    for b, r in enumerate(sites):
        for x in r["members"].split(","):
            refined[ids[x]]["block"] = b
            if int(r["n"]) > 1:
                movable.add(x)
    for p in refined:
        if p["family"]:
            p["block"] = len(sites)+int(p["block"])
    hits = family_counts(people, entries, ids)
    results = defaultdict(list)
    labels = ("remaining", "different_chromosome", "same_pair_window")
    for rep, order in enumerate(assignments(refined)):
        donor = [0]*len(people)
        for i,j in enumerate(order):
            donor[j] = i
        totals = [0]*3
        for g in groups:
            values = hits(tuple(sorted(donor[i] for i in g)))
            for k,v in enumerate(values[1:]):
                totals[k] |= v
        for k,v in zip(labels,totals):
            results[k].append(v.bit_count())
    save("site_check", [dict(distribution("same_site", k,v[0],v[1:]),
                              movable_people=len(movable),
                              movable_entries=sum(r["person"] in movable for r in entries),
                              movable_relatives=sum(people[i]["person"] in movable for g in groups for i in g),
                              family_members=sum(map(len,groups)))
                        for k,v in results.items()])
    # Remove each entire group in turn. This is descriptive influence analysis.
    influence = []
    for omit in [None]+groups:
        masks = [0]*3
        for g in groups:
            if g != omit:
                for k, value in enumerate(hits(g)[1:]):
                    masks[k] |= value
        influence.append(dict(omitted=",".join(people[i]["person"] for i in omit) if omit else "none",
                              **dict(zip(labels,[v.bit_count() for v in masks]))))
    save("influence", influence)


if __name__ == "__main__":
    if sys.argv[1:] == ["--prepare"]:
        create_blocks()
    else:
        check(len(sys.argv) == 1, "sensitivity.py [--prepare]")
        compute()
