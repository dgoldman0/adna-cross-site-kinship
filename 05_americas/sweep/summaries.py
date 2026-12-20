"""Reconstruct geographic and chronological denominators from the compact sweep tables."""
import csv
import math
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
PANELS = ("all", "argentina", "mexico", "andes", "california", "colombia", "santiago", "colonial")
STATUS = dict(low_overlap="l", few_peers="p", iteration_limit="i", unstable_prediction="u", damage="d")
SCORED = "swt"


def read(name, source=OUT):
    with (source / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def key(a, b):
    return (a, b) if a < b else (b, a)


@lru_cache(maxsize=50000)
def distance(lat1, lon1, lat2, lon2):
    x, y, u, v = map(math.radians, map(float, (lat1, lon1, lat2, lon2)))
    h = math.sin((x-u)/2)**2 + math.cos(x)*math.cos(u)*math.sin((y-v)/2)**2
    return 12742 * math.asin(math.sqrt(h))


def context(p, q):
    valid = (p.get("location_check", "in_bounds") == q.get("location_check", "in_bounds") == "in_bounds")
    km = distance(p["lat"], p["lon"], q["lat"], q["lon"]) if valid else None
    same = p["area"] == q["area"] and p["locality"] == q["locality"]
    space = "same" if same else "unresolved" if not valid else "near" if km < 10 else "apart"
    if p.get("date_check", "ok") != "ok" or q.get("date_check", "ok") != "ok":
        return space, "unresolved", None, km
    left = max(int(p["lo"]), int(q["lo"]))
    right = min(int(p["hi"]), int(q["hi"]))
    gap = max(0, left - right - int(right < 0 < left))
    direct = p["basis"] == q["basis"] == "direct"
    when = ("gap_over_100" if gap > 100 else "gap_1_100" if gap else
            "direct_overlap" if direct else "other_overlap")
    return space, when, gap, km


def details(p, q):
    space, when, gap, km = context(p, q)
    return dict(area_a=p["area"], area_b=q["area"], location=space,
                km=f"{km:.2f}" if km is not None else "NA", dates=when,
                gap_years=gap if gap is not None else "NA",
                central_gap=abs(float(p["year"])-float(q["year"])) if gap is not None else "NA",
                relative_date=int("relative" in (p["basis"], q["basis"])))


def denominators(people, links, status, evidence, panels=PANELS, *, extra_groups=None):
    """Enumerate the complete upper triangles, counting each pair once within a panel."""
    groups = defaultdict(Counter)
    for panel in panels:
        ids = [m for m, p in people.items() if panel in p["panels"].split(",")]
        for i, a in enumerate(ids[:-1]):
            line = status[panel, a]
            for b, code in zip(ids[i+1:], line, strict=True):
                p, q = people[a], people[b]
                loc, when, gap, _ = context(p, q)
                recorded = key(a, b) in links
                r = evidence.get((panel, a, b))
                if (recorded or code == "t") and r is None:
                    raise ValueError(f"Missing annotated or triggered pair {panel} {a} {b}")
                parts = [("panel", "all"),
                         ("region", " / ".join(key(p["area"], q["area"]))),
                         ("location", loc), ("dates", when),
                         ("record", "annotated" if recorded else "unlisted")]
                if recorded:
                    parts.append(("control_label", links[key(a, b)].split()[0]))
                    parts.append(("control_area", p["area"]))
                    parts.append(("control_dates", when))
                    parts.append(("control_location", loc))
                if p["area"] != q["area"]:
                    parts.append(("geography", "between_areas"))
                else:
                    parts.append(("geography", "within_area"))
                if loc == "apart":
                    parts.append(("apart", "unresolved" if gap is None else
                                  "gap_over_100" if gap > 100 else "overlap_or_close"))
                if gap is not None and p["basis"] == q["basis"] == "direct":
                    parts.append(("dated", "both_direct"))
                if extra_groups is not None:
                    parts.extend(extra_groups(p, q, recorded))
                metrics = ["possible"]
                if code in SCORED:
                    metrics.append("scored")
                    if code in "wt":
                        metrics.append("wider")
                    if code == "t":
                        metrics.append("triggered")
                else:
                    metrics.append(next(k for k, v in STATUS.items() if v == code))
                if recorded:
                    metrics.append("annotated")
                if r is not None:
                    if r["original"] == "check_identity":
                        metrics.append("identity")
                    if int(r["joint"]):
                        metrics.append("joint")
                    if r["votes"] != "NA" and int(r["votes"]) >= 11:
                        metrics.append("stable")
                        metrics.append("screen_stable" if code == "t" else "missed_stable")
                        if extra_groups is not None:
                            metrics.append("wider_stable" if code in "tw" else "direct_only")
                            if recorded:
                                metrics.append("control_stable")
                            if not recorded and int(r["automatic"]):
                                metrics.append("unlisted_automatic")
                        if int(r["density_votes"]) >= 11:
                            metrics.append("both_selections")
                        if int(r["peers"]) >= 19:
                            metrics.append("resolved")
                        if int(r["exceptional"]):
                            metrics.append("exceptional")
                        if int(r["automatic"]):
                            metrics.append("automatic")
                        if not recorded:
                            metrics.append("unlisted_stable")
                            if loc == "apart" and gap is not None and gap <= 100:
                                metrics.append("review")
                for field, value in parts:
                    groups[panel, field, value].update(metrics)
    columns = ("possible scored low_overlap damage few_peers iteration_limit unstable_prediction "
               "annotated triggered wider identity joint stable screen_stable missed_stable "
               "both_selections resolved exceptional automatic unlisted_stable review").split()
    if extra_groups is not None:
        columns.extend(("wider_stable", "direct_only", "control_stable", "unlisted_automatic"))
    return [dict(panel=panel, group=k, value=v, **{c: t[c] for c in columns})
            for (panel, k, v), t in sorted(groups.items())]


def report(folder, panels=PANELS, *, extra_groups=None):
    people = {p["master_id"]: p for p in read("people", folder)}
    links = {(r["a"], r["b"]): r["labels"] for r in read("controls", folder)}
    status = {(r["panel"], r["a"]): r["later"] for r in read("status", folder)}
    records = {(r["panel"], r["a"], r["b"]): r for r in read("evidence", folder)}
    return denominators(people, links, status, records, panels, extra_groups=extra_groups)


def ranges(text):
    if text != "none":
        for part in text.split(","):
            c, x, y = part.split(":")
            yield int(c), round(float(x)*100), round(float(y)*100)


def common(*groups):
    """First complete 12 cM window shared by every set of half-open start ranges."""
    spans = list(ranges(groups[0]))
    for group in groups[1:]:
        spans = [(c, max(x, a), min(y, b)) for c, x, y in spans for d, a, b in ranges(group)
                 if c == d and max(x, a) < min(y, b)]
    if not spans:
        return "none"
    c, x, _ = min(spans)
    return f"{c}:{x/100:.2f}:{(x+1200)/100:.2f}"


def compare(folder, panels=PANELS):
    """Compare each pair with a recurrent window against all its eligible refits."""
    people = {p["master_id"]: p for p in read("people", folder)}
    status = {(r["panel"], r["a"]): r["later"] for r in read("status", folder)}
    records = {(r["panel"], r["a"], r["b"]): r for r in read("evidence", folder)}
    starts = {(r["panel"], r["a"], r["b"]): r for r in read("starts", folder)}
    positions = {}
    for panel in panels:
        ids = [m for m, p in people.items() if panel in p["panels"].split(",")]
        positions[panel] = {m: i for i, m in enumerate(ids)}

    def comparison(panel, a, b, prefix):
        if panel == "none":
            fields = ("result", "trigger", "wider", "votes", "density", "window", "peers", "automatic")
            return {prefix + name: "NA" for name in fields}
        offset = positions[panel][b] - positions[panel][a]
        code = status[panel, a][offset-1]
        row = records.get((panel, a, b), {})
        missing = next((name for name, letter in STATUS.items() if letter == code), None)
        result = missing or ("no_joint" if row.get("joint", "0") == "0" else
                             "stable" if int(row["votes"]) >= 11 else "unstable")
        values = dict(result=result, trigger=int(code == "t"), wider=int(code in "tw"),
                      votes=row.get("votes", "NA") if result != "no_joint" else "0",
                      density=row.get("density_votes", "NA"), window=row.get("window", "NA"),
                      peers=row.get("peers", "NA"), automatic=row.get("automatic", "0"))
        return {prefix + k: v for k, v in values.items()}

    pairs = {(a, b): r["control"] for (_, a, b), r in records.items()
             if r["votes"] != "NA" and int(r["votes"]) >= 11}
    rows = []
    for (a, b), control in sorted(pairs.items()):
        p, q = people[a], people[b]
        local = [panel for panel in panels[1:] if a in positions[panel] and b in positions[panel]]
        for panel in local or ["none"]:
            pool, refit = (starts.get((n, a, b), dict(priority="none", density="none"))
                           for n in ("all", panel))
            shared = common(pool["priority"], refit["priority"]) if local else "NA"
            both = common(pool["priority"], pool["density"], refit["priority"], refit["density"])
            rows.append(dict(a=a, b=b, control=control, **details(p, q), locality_a=p["locality"],
                             locality_b=q["locality"], date_a=p["full_date"], date_b=q["full_date"],
                             **comparison("all", a, b, "all_"), refit=panel,
                             **comparison(panel, a, b, "local_"), shared_window=shared,
                             shared_with_density=both if local else "NA"))
    return rows
