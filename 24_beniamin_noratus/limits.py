"""Project calendar ranges through difference constraints on births and deaths."""

from math import inf

from families import ANCHOR, BASE, TESTS, controls, read, roster, templates, write

SCENARIOS = {"adult": (15, 45, 15, 60), "broad": (12, 60, 0, 100), "extreme": (12, 75, 0, 110)}
MODELS = {name: (degree, edges) for name, degree, edges in templates() if degree}


def closure(edges, assumptions, deaths, observed="AC", ages=None, sample=None):
    # m[u][v] bounds year(v) minus year(u). "zero" is the calendar origin.
    gmin, gmax, amin, amax = assumptions
    names = sorted(
        {"zero", *observed, *("d" + k for k in observed)} | {k for e in edges for k in e}
    )
    if sample is not None:
        names.append("tissue")
    m = {x: {y: 0 if x == y else inf for y in names} for x in names}

    def bound(x, y, lo, hi):
        m[x][y] = min(m[x][y], hi)
        m[y][x] = min(m[y][x], -lo)

    for parent, child in edges:
        bound(parent, child, gmin, min(gmax, amax))
        if parent in observed:
            bound("d" + parent, child, -inf, 0)
    for k in observed:
        bound(k, "d" + k, *(ages or {}).get(k, (amin, amax)))
    for k, (lo, hi) in deaths.items():
        bound("zero", "d" + k, lo, hi)
    if sample is not None:
        # Effective date of the carbon in C's petrous bone, allowed to precede death.
        interval, latest_age = sample
        bound("zero", "tissue", *interval)
        bound("C", "tissue", 0, latest_age)
        bound("tissue", "dC", 0, inf)
    for k in names:
        for x in names:
            if m[x][k] == inf:
                continue
            for y in names:
                m[x][y] = min(m[x][y], m[x][k] + m[k][y])
    if any(m[x][x] < 0 for x in names):
        return None
    return m


def fields(m):
    def value(x, y, sign):
        return ".." if m is None else f"{sign * m[x][y]:g}"

    data = {"feasible": int(m is not None)}
    for key, x, y in [
        ("death_a", "zero", "dA"),
        ("death_c", "zero", "dC"),
        ("age_a", "A", "dA"),
        ("age_c", "C", "dC"),
    ]:
        data[key + "_min"] = value(y, x, -1)
        data[key + "_max"] = value(x, y, 1)
    return data


def calendars():
    return {
        "publication": {
            r["master_id"]: tuple(float(r["source_" + k]) for k in ("early", "late"))
            for r in read(BASE / "dates.tsv")
        },
        "archive": {k: (float(r["early"]), float(r["late"])) for k, r in roster().items()},
    }


def check_controls(k, r):
    if r["recorded"].startswith("1.0"):
        if r["parent"] == "unknown":
            return ["full1_1"]
        return ["line1" if r["parent"] == k[0] else "reverse1"]
    return [n for n, (d, _) in MODELS.items() if d in (2, 3)]


def second_arm(edges):
    # Keep only A in common across arms. This relaxation gives an outer bound.
    def new(k):
        return "A" if k == "A" else "D" if k == "C" else "z" + k

    return tuple((new(p), new(c)) for p, c in edges)


def project(out):
    limits, focused, dual, known = [], [], [], []
    for scenario, rules in SCENARIOS.items():
        for name, (degree, edges) in MODELS.items():
            m = closure(edges, rules, {})
            limits.append(
                dict(
                    scenario=scenario,
                    model=name,
                    degree=degree,
                    c_earlier_max=m["dC"]["dA"],
                    c_later_max=m["dA"]["dC"],
                )
            )
        for source, years in calendars().items():
            for (a, c), r in controls().items():
                fits = [
                    n
                    for n in check_controls((a, c), r)
                    if closure(MODELS[n][1], rules, {"A": years[a], "C": years[c]}) is not None
                ]
                known.append(
                    dict(
                        a=a,
                        b=c,
                        scenario=scenario,
                        source=source,
                        reported=r["recorded"],
                        compatible=int(bool(fits)),
                        models=",".join(fits) or "..",
                    )
                )
            for a, c in sorted(TESTS):
                anchor = ANCHOR[a]
                for name, (d, edges) in MODELS.items():
                    base = dict(a=a, b=c, scenario=scenario, source=source, model=name, degree=d)
                    both = closure(edges, rules, {"A": years[a], "C": years[c]})
                    free = closure(edges, rules, {"C": years[c]})
                    lo, hi = -free["dA"]["zero"], free["zero"]["dA"]
                    focused.append(
                        dict(
                            **base,
                            **fields(both),
                            free_a_min=f"{lo:g}",
                            free_a_max=f"{hi:g}",
                            minimum_shift=f"{max(0, lo - years[a][1], years[a][0] - hi):g}",
                        )
                    )
                    if d not in (2, 3):
                        continue
                    for second, (extra, other) in MODELS.items():
                        if extra not in (2, 3):
                            continue
                        block = edges + second_arm(other)
                        dates = {"C": years[c], "D": years[anchor]}
                        loose = closure(block, rules, dates, "ACD")
                        fixed = closure(block, rules, dict(dates, A=years[a]), "ACD")
                        dual.append(
                            dict(
                                **base,
                                other=anchor,
                                other_model=second,
                                other_degree=extra,
                                all_dates=int(fixed is not None),
                                **fields(loose),
                            )
                        )
    write(out, "limits", limits)
    write(out, "calendar", focused)
    write(out, "three_people", dual)
    write(out, "control_dates", known)


def conditional(out):
    """Post-design age scenarios from Khudaverdyan 2018 Table 3. No assignment to a DNA sample."""
    possible = {"I18467": [("19/2", 6, 8)], "I18470": [("1/3", 30, 40), ("1/3", 40, 50)]}
    rows = []
    for a, c in sorted(TESTS):
        for label, low, high in possible[a]:
            for source, dates in calendars().items():
                for name, (d, edges) in MODELS.items():
                    if d not in (2, 3):
                        continue
                    kwargs = dict(ages={"A": (low, high)})
                    m = closure(edges, SCENARIOS["broad"], {"A": dates[a], "C": dates[c]}, **kwargs)
                    free = closure(edges, SCENARIOS["broad"], {"C": dates[c]}, **kwargs)
                    displacement = (
                        ".."
                        if free is None
                        else max(
                            0, -free["dA"]["zero"] - dates[a][1], dates[a][0] - free["zero"]["dA"]
                        )
                    )
                    rows.append(
                        dict(
                            a=a,
                            b=c,
                            source=source,
                            hypothetical_code=label,
                            low=low,
                            high=high,
                            model=name,
                            degree=d,
                            minimum_shift=displacement,
                            **fields(m),
                        )
                    )
    write(out, "hypothetical_ages", rows)


def overlap_dates(out):
    """Secondary calendar check for the six related first-cousin-parent templates."""
    from families import COMPLEX, stress

    a, c = COMPLEX
    rows = []
    for name, edges in stress():
        if name == "loop_unrelated":
            continue
        for scenario, rules in SCENARIOS.items():
            free = closure(edges, rules, {})
            for source, years in calendars().items():
                fixed = closure(edges, rules, {"A": years[a], "C": years[c]})
                rows.append(
                    dict(
                        a=a,
                        b=c,
                        model=name,
                        scenario=scenario,
                        source=source,
                        maximum_later_c=free["dA"]["dC"],
                        **fields(fixed),
                    )
                )
    write(out, "shared_ancestor_dates", rows)


def tissue_dates(out):
    """Exploratory test. Keep both calendar ranges, change the dated event at Beniamin."""
    rows = []
    for source, dates in calendars().items():
        for a, c in sorted(TESTS):
            for scenario, rules in SCENARIOS.items():
                for event, age in (("during_life", rules[3]), ("early", 5)):
                    for name, (degree, edges) in MODELS.items():
                        if degree not in (2, 3):
                            continue
                        sample = (dates[c], age)
                        m = closure(edges, rules, {"A": dates[a]}, sample=sample)
                        free = closure(edges, rules, {}, sample=sample)
                        lo, hi = -free["dA"]["zero"], free["zero"]["dA"]
                        rows.append(
                            dict(
                                a=a,
                                b=c,
                                source=source,
                                scenario=scenario,
                                event=event,
                                model=name,
                                degree=degree,
                                **fields(m),
                                carbon_age_min=".." if m is None else f"{-m['tissue']['C']:g}",
                                carbon_age_max=".." if m is None else f"{m['C']['tissue']:g}",
                                years_to_death_max=".." if m is None else f"{m['tissue']['dC']:g}",
                                noratus_earliest=f"{lo:g}",
                                noratus_latest=f"{hi:g}",
                                minimum_shift=f"{max(0, lo - dates[a][1], dates[a][0] - hi):g}",
                            )
                        )
    write(out, "petrous_dates", rows)
