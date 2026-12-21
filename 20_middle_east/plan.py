"""Keep the external comparison, reference refits and main graph distinct."""
from itertools import combinations
from cohort_east import OUT, LEVANT, SEVAN, gap, pair, read, require, CHAIN

FITS = ("main", "continental", "island", "lower", "neighbors")
SIZES = (137, 104, 29, 152, 283)
COUNTS = (9316, 5356, 406, 2160, 1506)


def controls():
    core = {pair(r) for r in read(OUT/"relationships.tsv") if r["group"] == "core"}
    external = {tuple(sorted(pair(r))) for folder, name in [(LEVANT, "controls"), (SEVAN, "relationships")]
                for r in read(folder/(name+".tsv"))} | {("QED-2", "QED-7")}
    require(len(core) == 44 and len(external) == 16, "Control counts")
    return core, external


def comparison(people, name):
    def include(p):
        if name == "neighbors":
            return p["group"] != "lower"
        if name == "lower":
            return p["group"] in ("core", "lower")
        return p["group"] == "core" and (name == "main" or
            name == "continental" and p["country"] in ("Iran", "Iraq") or
            name == "island" and p["country"] == "Yemen")
    selected = {k: p for k, p in people.items() if include(p)}
    core, external = controls()
    pairs = {}
    for a, b in combinations(selected, 2):
        x, y = selected[a], selected[b]
        if name == "lower" and "lower" not in (x["group"], y["group"]):
            continue
        if name == "neighbors" and (a,b) not in core | external:
            if (x["group"] == "core") == (y["group"] == "core") or gap(x, y):
                continue
        pairs[a, b] = "control" if (a,b) in core | external else "target"
    i = FITS.index(name)
    require((len(selected), len(pairs)) == (SIZES[i], COUNTS[i]), "Changed comparison " + name)
    return selected, pairs


def references(people):
    family = people[CHAIN[0]]["family"]
    outside = [k for k,r in people.items() if r["family"] != family and int(r["representative"])]
    island = [k for k in outside if people[k]["country"] == "Yemen"]
    gulf = [k for k in outside if people[k]["country"] == "Bahrain"]
    levant = [k for k in outside if people[k]["group"] == "later_Levant"]
    require((len(island), len(gulf), len(levant)) == (10, 4, 22), "Reference groups")
    return {"island_gulf": island+gulf, "with_Levant": island+gulf+levant}
