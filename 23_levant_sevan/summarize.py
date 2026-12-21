"""Summarize direct comparisons, timing, same-site alternatives and repeated intervals."""

from collections import defaultdict
from statistics import mean, median
from design import DEST, FITS, SEVAN, gap, pair, read, require, roster, write
from followup import decode, encode
from report import decision
from roster import dates

NAMES = ("west_or_first", "lake_or_second")
CROSS = {"focus", "other"}
SCORES = ("z", "z_tv")
NA = "NA"


def groups(r):
    yield r["group"]
    if r["group"] == "control":
        if r["first"] == "1":
            yield "first_degree"
        if r["local"] == "1":
            yield "original_controls"
        return
    if r["group"] == "later":
        return
    yield "all_cross"
    if r["E_comparison"] == "1":
        yield "E_comparison"
    if r["group"] == "focus":
        yield "focus_" + r["system"]
        yield "focus_" + r["method"]
        if "ASH033" not in pair(r):
            yield "focus_without_ASH033"
    for group in ["focus", "all"] if r["group"] == "focus" else ["all"]:
        years = int(r["burial_gap"])
        label = next(
            s
            for n, s in (
                (0, "overlap"),
                (50, "1_50"),
                (100, "51_100"),
                (280, "101_280"),
                (100000, "over_280"),
            )
            if years <= n
        )
        yield group + "_gap_" + label
        if r["direct_both"] == "1":
            yield group + "_both_direct"
            if not years:
                yield group + "_overlap_both_direct"


def summarize_group(name, g, rows):
    scored = [r for r in rows if r["status"] == "scored"]
    result = dict(
        fit=name,
        group=g,
        pairs=len(rows),
        scored=len(scored),
        clear=sum(r["original"] != "asymmetric" for r in scored),
        thresholds=sum(int(r["trigger"]) for r in scored),
        joint=sum(int(r["joint"]) for r in scored),
        **{k: sum(r[k] for r in rows) for k in ("lead", "stable_lead", "recurrent", "wider")},
    )
    for key in SCORES:
        values = [float(r[key]) for r in scored]
        result["median_" + key] = median(values) if values else NA
        result["max_" + key] = max(values, default=NA)
    return result


def timing(p, people, dates_by_id):
    x, y = [p[n] for n in NAMES]
    a, b = people[x], people[y]

    def earlier(k):
        if k not in dates_by_id:
            return people[k]["date"]
        return dates_by_id[k]["original_date"]

    first, second = earlier(x), earlier(y)
    intervals = [dict(zip(("early", "late"), dates(t))) for t in (first, second)]
    return dict(
        person_1=x,
        person_2=y,
        site_1=p["site_1"],
        site_2=p["site_2"],
        group=p["group"],
        system=p["system"],
        shared=p["shared"],
        method=p["method"],
        Y_1=a["y"],
        Y_2=b["y"],
        mt_1=a["mt"],
        mt_2=b["mt"],
        date_1=a["date"],
        date_2=b["date"],
        basis_1=a["basis"],
        basis_2=b["basis"],
        burial_gap=p["burial_gap"],
        birth_gap=p["birth_gap"],
        source_date_1=first,
        source_date_2=second,
        source_gap=gap(*intervals),
        location_review=p["location_review"],
        km=p["km"],
    )


def alternatives(name, people, grid, focus):
    # A replacement must belong to a different family from the person it replaces.
    by_endpoint = defaultdict(list)
    for r in grid:
        for k in NAMES:
            by_endpoint[r[k]].append(r)
    matches = []
    for r in focus:
        system = r["system"]
        mapped = "mapped_" + system
        entry = dict(fit=name, a=r["west_or_first"], b=r["lake_or_second"], system=system)
        differences = defaultdict(list)
        for fixed, other, tag in [(NAMES[0], NAMES[1], "lake"), (NAMES[1], NAMES[0], "levant")]:
            peers = []
            v = people[r[other]]
            if r[mapped] == "1" and r["location_review"] == "0":
                for t in by_endpoint[r[fixed]]:
                    w = people[t[other]]
                    if (
                        t["location_review"] == "0"
                        and v["site"] == w["site"]
                        and v["family"] != w["family"]
                        and t[mapped] == "1"
                        and t["system"] != system
                        and int(t["birth_gap"]) <= 180
                        and (t["birth_gap"] == "0") == (r["birth_gap"] == "0")
                        and all(
                            int(t[f]) <= 2 * int(r[f]) and int(r[f]) <= 2 * int(t[f])
                            for f in ("overlap", "tv")
                        )
                    ):
                        peers.append(t)
            entry[tag + "_count"] = len(peers)
            entry[tag + "_replacements"] = ",".join(sorted(t[other] for t in peers)) or ".."
            for score in SCORES:
                value = median(float(t[score]) for t in peers) if peers else NA
                entry[tag + "_median_" + score] = value
                if peers:
                    differences[score].append(float(r[score]) - value)
        entry["directions"] = len(differences["z"])
        for score in SCORES:
            entry["delta_" + score] = mean(differences[score]) if differences[score] else NA
        matches.append(entry)
    return matches


def contrast(name, matches):
    for group in ("focus", "without_ASH033", "Y", "mt"):
        rows = [
            r
            for r in matches
            if group == "focus"
            or (group == "without_ASH033" and r["a"] != "ASH033")
            or r["system"] == group
        ]
        selected = [r for r in rows if r["directions"]]
        out = dict(
            fit=name,
            group=group,
            pairs=len(rows),
            available=len(selected),
            two_directions=sum(r["directions"] == 2 for r in rows),
            missing=len(rows) - len(selected),
        )
        for s in SCORES:
            values = [r["delta_" + s] for r in selected]
            out["positive_" + s] = sum(v > 0 for v in values)
            out["mean_delta_" + s] = mean(values) if values else NA
            out["median_delta_" + s] = median(values) if values else NA
        yield out


def intersection(tables, draws, k):
    # Scan baseline and draw breakpoints in hundredths of a centimorgan.
    anchor = {f: decode(tables[f][k]["baseline"]) for f in FITS}
    if not all(anchor.values()):
        return

    def spans(track, chrom, start):
        return any(ch == chrom and a <= start and b >= start + 1200 for ch, a, b in track)

    starts = {(c, x) for track in anchor.values() for c, x, _ in track}
    starts.update((c, x) for f in FITS for track in draws[f, k] for c, x, _ in track)
    best = {}
    for c, x in sorted(starts):
        if all(spans(t, c, x) for t in anchor.values()):
            votes = [sum(spans(t, c, x) for t in draws[f, k]) for f in FITS]
            if min(votes) >= 11 and (c not in best or min(votes) > min(best[c][1])):
                best[c] = (x, votes)
    for c, (x, votes) in best.items():
        yield dict(
            a=k[0], b=k[1], window=encode([(c, x, x + 1200)]), **dict(zip(FITS, votes, strict=True))
        )


def summarize(src, out):
    people = roster()
    ids = {p["genetic_id"]: k for k, p in people.items()}
    plan = {pair(p): p for p in read(DEST / "plan.tsv")}
    dates_by_id = {r["master_id"]: r for r in read(SEVAN / "source_review.tsv")}
    tables, draws = {}, defaultdict(list)
    summaries, details, matches, deltas = [], [], [], []
    for name in FITS:
        tbl = {pair(r): {**plan[pair(r)], **r, **decision(r)} for r in read(src / (name + ".tsv"))}
        tables[name] = tbl
        groups_by_name = defaultdict(list)
        for r in tbl.values():
            for g in groups(r):
                groups_by_name[g].append(r)
        summaries.extend(
            summarize_group(name, g, rows) for g, rows in sorted(groups_by_name.items())
        )
        grid = [r for r in tbl.values() if r["group"] in CROSS and r["status"] == "scored"]
        focus = groups_by_name["focus"]
        require(all(r["status"] == "scored" for r in focus), "Focus coverage")
        same_site = alternatives(name, people, grid, focus)
        matches.extend(same_site)
        deltas.extend(contrast(name, same_site))
        for r in focus:
            rank = {"rank_" + s: 1 + sum(float(t[s]) > float(r[s]) for t in grid) for s in SCORES}
            details.append(
                dict(
                    fit=name,
                    **timing(r, people, dates_by_id),
                    **rank,
                    **{
                        s: r[s]
                        for s in (
                            "overlap",
                            "tv",
                            "z",
                            "z_tv",
                            "ratio",
                            "ratio_tv",
                            "original",
                            "lead",
                            "recurrent",
                        )
                    },
                )
            )
        for r in read(src / (name + "_draws.tsv")):
            if r["arm"] == "priority":
                draws[name, (ids[r["id1"]], ids[r["id2"]])].append(decode(r["intervals"]))
    windows, review = [], []
    for k, p in plan.items():
        selected = p["group"] == "control" or p["E_comparison"] == "1"
        selected |= any(
            tables[f].get(k, {}).get(s) for f in FITS for s in ("wider", "lead", "recurrent")
        )
        if not selected:
            continue
        common = list(intersection(tables, draws, k)) if p["local"] == "1" else []
        windows.extend(common)
        item = dict(
            **timing(p, people, dates_by_id),
            E_comparison=p["E_comparison"],
            first=p["first"],
            common_chromosomes=len(common) if p["local"] == "1" else NA,
        )
        for f in FITS:
            for s in (
                "overlap",
                "tv",
                "z",
                "z_tv",
                "ratio",
                "ratio_tv",
                "original",
                "lead",
                "recurrent",
                "stable_lead",
                "wider",
            ):
                item[f + "_" + s] = tables[f].get(k, {}).get(s, NA)
        review.append(item)
    for name, rows in (
        ("summary", summaries),
        ("focus", details),
        ("replacements", matches),
        ("contrasts", deltas),
        ("common_windows", windows),
        ("review", review),
    ):
        write(out, name, rows)


if __name__ == "__main__":
    summarize(DEST, DEST)
