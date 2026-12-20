"""Audit identity, dates, location and the two predeclared levels of genetic evidence."""
from itertools import combinations
from math import radians, sin, cos, asin, sqrt
from statistics import median
from cohort import require


def identities(people, rows):
    pairs = {}
    for r in rows:
        key = r["a"], r["b"]
        profile = []
        for c in range(1, 23):
            x, n = map(int, r[f"chr{c}"].split("/"))
            require(0 <= x <= n, "Invalid chromosome counts")
            profile.append(x/n if n else None)
        pairs[key] = profile
    require(len(pairs) == len(rows) and set(pairs) == set(combinations(sorted(people), 2)),
            "Incomplete set of chromosome profiles")
    centers = [median(v[c] for (a, b), v in pairs.items() if v[c] is not None and
                      people[a]["family"] != people[b]["family"]) for c in range(22)]
    for (a, b), rates in pairs.items():
        ratios = [v/m for v, m in zip(rates, centers, strict=True) if v is not None]
        yield dict(a=a, b=b, autosomes=len(ratios), minimum=round(min(ratios), 6) if ratios else "NA",
                   maximum=round(max(ratios), 6) if ratios else "NA",
                   status="usable" if len(ratios) == 22 and max(ratios) > .65 else "hold")


def distance(a, b):
    u, v, x, y = (radians(float(r[f])) for r in (a, b) for f in ("lat", "lon"))
    return 12742*asin(sqrt(sin((u-x)/2)**2 + cos(u)*cos(x)*sin((v-y)/2)**2))


def context(a, b, sources):
    km = distance(a, b)
    same = a["site"] == b["site"]
    gap = max(0, max(int(p["early"]) for p in (a, b)) - min(int(p["late"]) for p in (a, b)))
    flags = []
    if any(p["location_review"] == "two_codes" for p in (a, b)):
        flags.append("two_codes")
    if abs(km-10) <= 1:
        flags.append("near_cutoff")
    if any(p["master_id"] in sources and distance(p, sources[p["master_id"]]) > 1 for p in (a, b)):
        flags.append("source_coordinates")
    return dict(site_a=a["site"], site_b=b["site"], km=round(km, 3),
                location="same" if same else "under_10" if km < 10 else "at_least_10",
                review=",".join(flags) or "none", gap_years=gap,
                date_class="overlap" if gap == 0 else "1_to_100" if gap <= 100 else "over_100",
                basis=a["basis"]+"+"+b["basis"])


def decision(row, identity):
    usable = row["status"] == "scored" and identity["status"] == "usable"
    clear = usable and row["original"] in ("genome", "segment")
    ordinary = clear and row["trigger"] == "1"
    wider = clear and float(row["z"]) >= 1.5 and float(row["z_tv"]) >= .5
    stable = clear and row["joint"] == "1" and int(row["priority_votes"]) >= 11
    return dict(lead=int(ordinary), stable_lead=int(ordinary and stable),
                recurrent=int(stable), wider=int(wider))
