"""Generate the continental comparison ledger using only deposited tables."""
from collections import Counter, defaultdict
from itertools import combinations

from cohorts import OUT, PANELS, PREVIOUS, read
from summaries import SCORED, STATUS, common, details, key, report


def origin(p, q):
    return p["origin"] if p["origin"] == q["origin"] else "mixed"


def groups(p, q, listed):
    """Extra denominator strata for the continental sweep."""
    cohort = origin(p, q)
    yield "origin", cohort
    if listed:
        yield "control_origin", cohort
    yield "zone", " / ".join(key(p["region"], q["region"]))
    yield "border", ("same_country_field" if p["country"] == q["country"] else "different_country_field")
    yield "division", ("same_region" if p["region"] == q["region"] else "different_region")
    if p["country"] != q["country"]:
        yield "border_origin", cohort


def results(folder=OUT, panels=PANELS):
    return report(folder, panels, extra_groups=groups)


def published(folder=OUT):
    return {(r["a"], r["b"]): r["source"] + "_" + r["report"]
            for r in read("published", folder) if r["both_in_roster"] == "1"}


def retain(folder=OUT):
    """Keep full records even for failed source comparisons and previous positives."""
    pairs = set(published(folder))
    for r in read("recurrence", PREVIOUS):
        pairs.add(key(r["a"], r["b"]))
    return pairs


class Fits:
    """Look up any tested pair, including those below both score thresholds."""
    def __init__(self, folder, panels):
        people = read("people", folder)
        self.index = {}
        for panel in panels:
            ids = [r["master_id"] for r in people if panel in r["panels"].split(",")]
            self.index[panel] = {m: i for i, m in enumerate(ids)}
        self.status = {(r["panel"], r["a"]): r["later"] for r in read("status", folder)}
        self.evidence = {(r["panel"], r["a"], r["b"]): r for r in read("evidence", folder)}
        self.starts = {(r["panel"], r["a"], r["b"]): r for r in read("starts", folder)}

    def pairs(self):
        return {(a, b) for (panel, a, b), r in self.starts.items()
                if panel in self.index and r["priority"] != "none"}

    def lookup(self, name, a, b):
        if name == "none":
            return dict(result="absent", votes="NA", density="NA", peers="NA",
                        automatic="NA", trigger="NA", wider="NA")
        ids = self.index[name]
        offset = ids[b] - ids[a]
        if offset <= 0:
            raise ValueError("Unexpected roster order")
        code = self.status[name, a][offset-1]
        r = self.evidence.get((name, a, b), {})
        if code in STATUS.values():
            result = next(s for s, c in STATUS.items() if c == code)
        elif r.get("original") == "check_identity":
            result = "identity"
        elif r.get("joint") != "1":
            result = "no_joint"
        else:
            result = "stable" if int(r["votes"]) >= 11 else "unstable"
        return dict(result=result, votes=r.get("votes", "0" if result == "no_joint" else "NA"),
                    density=r.get("density_votes", "NA"), peers=r.get("peers", "NA"),
                    automatic=r.get("automatic", "0"), trigger=str(int(code == "t")),
                    wider=str(int(code in "tw")))

    def intervals(self, name, a, b):
        r = self.starts.get((name, a, b))
        return (r["priority"], r["density"]) if r else ("none", "none")


def pairs(folder=OUT, panels=PANELS):
    """One row per distinct recurring pair, recorded control or published comparison."""
    people = {r["master_id"]: r for r in read("people", folder)}
    controls = {(r["a"], r["b"]): r["labels"] for r in read("controls", folder)}
    sources = published(folder)
    previous, now = Fits(PREVIOUS, ("all",)), Fits(folder, panels)
    to_show = now.pairs() | previous.pairs()
    for a, b in set(controls) | set(sources):
        to_show.add(tuple(sorted((a, b), key=now.index["all"].get)))
    output = []
    for a, b in sorted(to_show):
        p, q = people[a], people[b]
        cohort = origin(p, q)
        label = controls.get(key(a, b), "none")
        paper = sources.get(key(a, b), "none")
        region = p["region"] if p["region"] == q["region"] and p["region"] in panels else "none"
        period = p["panel"] if p["panel"] == q["panel"] and p["panel"] in panels else "none"
        prior = "all" if cohort == "previous" else "none"
        row = dict(a=a, b=b, control=label, published=paper, origin=cohort,
                   country_a=p["country"], country_b=q["country"], **details(p, q),
                   locality_a=p["locality"], locality_b=q["locality"],
                   date_a=p["full_date"], date_b=q["full_date"],
                   regional_fit=region, period_fit=period)
        focus = now.intervals("all", a, b)
        row["pooled_with_density"] = common(*focus)
        for tag, fit, panel in (("pooled", now, "all"), ("regional", now, region),
                                ("period", now, period), ("previous", previous, prior)):
            scores = fit.lookup(panel, a, b)
            row.update({tag+"_"+k: v for k, v in scores.items()})
            if tag != "pooled":
                other = fit.intervals(panel, a, b)
                row[tag+"_shared"] = common(focus[0], other[0]) if panel != "none" else "NA"
                row[tag+"_with_density"] = common(*focus, *other) if panel != "none" else "NA"
        row["all_caribbean_fits"] = (common(*focus, *now.intervals(region, a, b),
                                             *now.intervals(period, a, b))
                                     if period != "none" and region != "none" else "NA")
        output.append(row)
    return output


def recovery(rows):
    """Measure controls and source checks separately, allowing explicit overlaps."""
    bins = defaultdict(list)
    for r in rows:
        if r["control"] != "none":
            bins["registered"].append(r)
            bins["registered_" + r["origin"]].append(r)
        label = r["published"]
        if label != "none":
            bins[label].append(r)
            if label.startswith("S5"):
                bins["S5"].append(r)
                bins["S5_in_controls" if r["control"] != "none" else "S5_outside_controls"].append(r)
    output = []
    for category, group in sorted(bins.items()):
        for test in ("pooled", "regional", "period", "previous"):
            tested = [r for r in group if r[test+"_result"] != "absent"]
            if not tested:
                continue
            stable = [r for r in tested if r[test+"_result"] == "stable"]
            output.append(dict(group=category, fit=test, present=len(tested),
                               scored=sum(r[test+"_result"] not in STATUS for r in tested),
                               triggered=sum(int(r[test+"_trigger"]) for r in tested),
                               wider=sum(int(r[test+"_wider"]) for r in tested),
                               recurring=len(stable),
                               ordinary_recurring=sum(int(r[test+"_trigger"]) for r in stable),
                               wider_recurring=sum(int(r[test+"_wider"]) for r in stable),
                               automatic=sum(int(r[test+"_automatic"]) for r in stable)))
    return output


def sites(rows, folder=OUT):
    """Describe concentrations of within-locality calls and the available background."""
    groups = defaultdict(list)
    for pos, p in enumerate(read("people", folder)):
        groups[p["country"], p["locality"]].append((pos, p["master_id"]))
    ledger = {r["a"]: r["later"] for r in read("status", folder) if r["panel"] == "all"}
    refs = {(r["a"], r["b"]): r["comparisons"] for r in read("references", folder)
            if r["panel"] == "all"}
    pairs = {(r["a"], r["b"]): r for r in rows if r["location"] == "same"}
    output = []
    for (country, name), members in sorted(groups.items()):
        local = {m for _, m in members}
        count = Counter()
        for (i, a), (j, b) in combinations(members, 2):
            count["possible"] += 1
            count["scored"] += ledger[a][j-i-1] in SCORED
            r = pairs.get((a, b))
            if r is None:
                continue
            stable = r["pooled_result"] == "stable"
            if r["control"] != "none":
                count["registered"] += 1
                count["recovered"] += stable
                continue
            if not stable:
                continue
            count["unlisted_stable"] += 1
            if r["pooled_automatic"] != "1":
                continue
            count["unlisted_automatic"] += 1
            count["also_published"] += r["published"] != "none"
            count["long_gap"] += r["dates"] == "gap_over_100"
            count["regional_same_window"] += r["regional_shared"] not in ("NA", "none")
            count["regional_automatic"] += r["regional_automatic"] == "1"
            count["both_automatic_same_window"] += (r["regional_automatic"] == "1" and
                                                    r["regional_with_density"] not in ("NA", "none"))
            matches = [s.split(",")[:2] for s in refs[a, b].split("|")]
            count["any_local_member"] += any(x in local or y in local for x, y in matches)
            count["any_local_pair"] += any(x in local and y in local for x, y in matches)
        fields = ("possible scored registered recovered unlisted_stable unlisted_automatic "
                  "also_published long_gap regional_same_window regional_automatic "
                  "both_automatic_same_window any_local_member any_local_pair").split()
        output.append(dict(country=country, locality=name, people=len(local), **{k: count[k] for k in fields}))
    return output
