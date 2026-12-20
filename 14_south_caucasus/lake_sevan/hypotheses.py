"""Specified outbred histories for the Lchashen son B and Noratus burials A and C."""
from itertools import product
from pathlib import Path
from cohort import TRIO, require, write


def histories():
    from genetic_network.pedigrees.families import Family

    # A is the recorded mother of B. F is an unobserved father unless C is the father.
    parents = (("A", "B"), ("F", "B"))
    yield "unrelated", Family("unrelated", ())
    yield "mother_son", Family("mother_son", parents)
    yield "other", Family("father", (("A", "B"), ("C", "B")))
    yield "other", Family("brother", parents + (("A", "C"), ("F", "C")))
    yield "other", Family("nephew", parents + (("A", "S"), ("F", "S"), ("S", "C")))
    for label, path in (("son", "BC"), ("grandson", "BXC"), ("great_grandson", "BXYC")):
        yield "other", Family(label, parents + tuple(zip(path, path[1:])))
    for side, p in (("maternal", "A"), ("paternal", "F")):
        links = {
            "grandfather": (("C", p),),
            "uncle": tuple(product("XY", (p, "C"))),
            "half_brother": ((p, "C"),),
            "great_grandfather": (("C", "X"), ("X", p)),
            "half_uncle": (("X", p), ("X", "C")),
            "first_cousin": tuple(product("XY", (p, "S"))) + (("S", "C"),),
        }
        for kin, edges in links.items():
            yield side, Family(side + "_" + kin, parents + edges)


def designs(people):
    births = {k: (int(people[x]["early"])-100, int(people[x]["late"]))
              for k, x in zip("ABC", TRIO, strict=True)}
    for group, family in histories():
        ab, bc, ac = family.degrees()
        yield dict(model=family.name, group=group, ab=ab, bc=bc, ac=ac,
                   dates=int(family.feasible(births)),
                   transmissions=",".join(a+">"+b for a, b in family.edges) or "none")


def evaluate(lake, people, tmp, out):
    import numpy as np
    from joint.inference import scores
    from joint.model import engine, emissions, fit, transitions

    obs = lake.observe(TRIO)
    require(len({people[x]["family"] for x in TRIO}) == 1, "Unexpected reference exclusion")
    models = [m for _, m in histories()]
    fn = engine(Path(tmp))
    fits = list(scores(fn, obs, models))
    rows = []
    for markers, subset in (("all", obs), ("tv", obs.subset(obs.tv))):
        joint = {r["model"]: r["log_ratio"] for r in fits if r["markers"] == markers and r["view"] == "joint"}
        # Chromosomes are independent in the likelihood. Recompute each term, then
        # check the sum before using the terms to omit individual chromosomes.
        odds = emissions(subset.matrix(), subset.calls)
        values = []
        for c in range(1, 23):
            keep = subset.chrom == c
            per_chrom = fit(fn, odds[keep], transitions(subset.chrom[keep], subset.cm[keep]), models)
            values.append(per_chrom)
            rows.extend(dict(markers=markers, chrom=c, sites=int(keep.sum()), model=k, log_ratio=v)
                        for k, v in per_chrom.items())
        for k, full in joint.items():
            require(np.isclose(sum(s[k] for s in values), full, atol=.000002, rtol=0), "Chromosome sum")
    write(out, "models", designs(people))
    write(out, "scores", fits)
    write(out, "chromosomes", rows)
