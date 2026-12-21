"""Compare the three screens and the two calendars. Keep the regional measurements separate."""

import argparse
from collections import Counter, defaultdict
from itertools import chain
from pathlib import Path
import sys

from armenia import (
    OUT,
    ROOT,
    FITS,
    NER,
    SEVAN,
    OLD,
    ADDITIONAL,
    digest,
    pair,
    read,
    require,
    write,
)
from report import decision
from y_reads import targets

sys.path.append(str(ROOT / "03_adaptive_kinship"))
from verify_stability import decode  # noqa: E402

TOMB4 = ("I18483", "I19326")
UNRESOLVED = {"I11855", "I18478"}
TABLES = {
    "autosomes": {"identity", "centers", "map", "segments", "measures"}
    | {name + suffix for name in FITS for suffix in ("", "_fit", "_windows", "_draws")},
    "Y": {"y_inputs", "y_profiles", "y_fragments", "y_calls"},
}


def collect(primary, replay, y1, y2, out):
    folder = out / "measurements"
    log = []
    for kind, a, b, first, second in [
        ("autosomes", primary, replay, "forward_10", "reverse_7"),
        ("Y", y1, y2, "forward", "reverse"),
    ]:
        files = {f + ".tsv" for f in TABLES[kind]}
        for d in (a, b):
            require({p.name for p in d.iterdir()} == files, "Incomplete run")
        require(not a.samefile(b), "Two runs required")
        for f in sorted(files):
            require((a / f).read_bytes() == (b / f).read_bytes(), "Replay failed " + f)
            log.append(
                dict(
                    series=kind,
                    table=f,
                    first=first,
                    second=second,
                    bytes=(a / f).stat().st_size,
                    sha256=digest(a / f),
                )
            )
    folder.mkdir(parents=True, exist_ok=False)
    for rec in log:
        name = rec["table"]
        src = primary if rec["series"] == "autosomes" else y1
        (folder / name).write_bytes((src / name).read_bytes())
    write(out, "replay", log)


def counts(view, group, rows):
    def n(flag):
        return sum(r[flag] for r in rows)

    known = [r for r in rows if r["recorded"] != ".."]
    return dict(
        fit=view,
        group=group,
        attempted=len(rows),
        scored=sum(r["status"] == "scored" for r in rows),
        recorded=len(known),
        recorded_leads=sum(r["lead"] for r in known),
        leads=n("lead"),
        stable_leads=n("stable_lead"),
        window_only=n("recurrent") - n("stable_lead"),
        threshold_only=sum(r["trigger"] == "1" and not r["lead"] for r in rows),
    )


def strata(name, rows):
    yield counts(name, "all", rows)
    for site, same in [("same_site", "1"), ("cross_site", "0")]:
        yield counts(name, site, [r for r in rows if r["same_site"] == same])
    if name != "main":
        return
    for group in ("sevan", "outside", "between"):
        yield counts(name, group, [r for r in rows if r["group"] == group])
    for key in ("gap", "source_gap"):
        overlap = [r for r in rows if r["group"] == "between" and not float(r[key])]
        yield counts(name, "between_overlap_" + key, overlap)
        yield counts(name, "between_direct_" + key, [r for r in overlap if r["direct_both"] == "1"])
        yield counts(
            name,
            "between_over100_" + key,
            [r for r in rows if r["group"] == "between" and float(r[key]) > 100],
        )
    yield counts(
        name,
        "between_unlisted",
        [r for r in rows if r["group"] == "between" and r["recorded"] == ".."],
    )
    yield counts(
        name,
        "overlap_both_calendars",
        [
            r
            for r in rows
            if r["group"] == "between" and float(r["gap"]) == float(r["source_gap"]) == 0
        ],
    )


def disposition(name, ab, r, spans):
    if name != "main":
        return "sensitivity"
    if r["recorded"] == "..":
        if ab == OLD:
            return "previous_unlisted"
        if ab == TOMB4:
            return "previous_endpoints"
        return "unlisted_lead" if r["lead"] else "window_only" if r["recurrent"] else "no_lead"
    if r["group"] == "sevan":
        return "original"
    if set(ab) & UNRESOLVED:
        return "specimen_review"
    if max(float(r["gap"]), float(r["source_gap"])) > 100:
        return "date_review"
    if r["stable_lead"] and spans and float(spans["total8"]) >= 8:
        return "add"
    return "insufficient"


def old_window(m, people, out):
    original = next(r for r in read(SEVAN / "screen.tsv") if pair(r) == OLD)
    current = next(r for r in read(m / "main.tsv") if pair(r) == OLD)
    assays = tuple(people[k]["genetic_id"] for k in OLD)

    def votes(row, draws):
        c, lo, hi = decode(row["priority_window"])[0]

        def covers(v):
            return any(q == c and x <= lo and hi <= y for q, x, y in decode(v))

        d = [r for r in draws if (r["id1"], r["id2"]) == assays]
        require(len(d) == 40, "Missing Tomb 1 comparisons")
        return {
            arm: sum(covers(r["intervals"]) for r in d if r["arm"] == arm)
            for arm in ("priority", "density")
        }

    evidence = read(m / "main_draws.tsv")
    write(
        out,
        "tomb1",
        [
            dict(
                a=OLD[0],
                b=OLD[1],
                selected_in=key,
                window=r["priority_window"],
                original_votes=r["priority_votes"],
                **votes(r, evidence),
            )
            for key, r in [("sevan", original), ("armenia", current)]
        ],
    )


def y_matrix(m, people):
    t = targets()
    new = read(m / "y_calls.tsv")
    old = [
        r
        for r in read(ADDITIONAL / "comparison_markers.tsv")
        if r["person"] in NER and int(r["pos"]) in t
    ]
    for r in sorted(chain(old, new), key=lambda r: (r["person"], r["marker"])):
        p = people[r["person"]]
        rec = t[int(r["pos"])]
        require(r["marker"] == rec["target"], "Substitution")
        yield dict(
            person=r["person"],
            site=p["site"],
            published_y=p["y"],
            source="Study_23" if r["person"] in NER else "Beniamin",
            **{
                k: r[k]
                for k in (
                    "marker",
                    "pos",
                    "allele",
                    "fragments",
                    "distinct",
                    "interior",
                    "state",
                    "replicated",
                )
            },
            **{k: rec[k] for k in ("ancestral", "derived", "repeat", "dup")},
        )


def summarize(src, out):
    m = src / "measurements"
    people = {r["master_id"]: r for r in read(src / "people.tsv")}
    plan = {pair(r): r for r in read(src / "plan.tsv")}
    measures = {(pair(r), r["mode"]): r for r in read(m / "measures.tsv")}
    summary, review, sites = [], [], defaultdict(list)
    for name in FITS:
        windows = {pair(r): r for r in read(m / (name + "_windows.tsv"))}
        rows = []
        for r in read(m / (name + ".tsv")):
            ab = pair(r)
            a, b = (people[k] for k in ab)
            data = dict(fit=name, **plan[ab], site_a=a["site"], site_b=b["site"])
            data.update(r)
            data.update(decision(r))
            rows.append(data)
            if name == "main" and data["group"] == "between":
                site = (a["site"], b["site"]) if a["group"] == "sevan" else (b["site"], a["site"])
                sites[site].append(data)
            if not (
                data["recorded"] != ".."
                or data["lead"]
                or data["recurrent"]
                or (name == "main" and (ab, "all") in measures)
            ):
                continue
            case = {k: v for k, v in data.items() if k not in ("baseline", "wider")}
            w = windows.get(ab)
            for mode in ("all", "tv"):
                case["omit_chr_ratio_" + mode] = (
                    (float(w[mode + "_observed"]) / float(w[mode + "_expected"])) if w else ".."
                )
            for mode in ("all", "ts", "tv"):
                rec = measures.get((ab, mode)) if name == "main" else None
                case["cm8_" + mode] = rec["total8"] if rec else ".."
            case["action"] = disposition(name, ab, data, measures.get((ab, "all")))
            review.append(case)
        summary.extend(strata(name, rows))
    write(out, "summary", summary)
    write(out, "review", review)
    write(
        out,
        "sites",
        [
            dict(
                sevan=s,
                new_site=t,
                pairs=len(g),
                scored=sum(r["status"] == "scored" for r in g),
                overlap=sum(r["gap"] == "0" for r in g),
                overlap_direct=sum(r["gap"] == "0" and r["direct_both"] == "1" for r in g),
                overlap_source=sum(float(r["source_gap"]) == 0 for r in g),
                recorded=sum(r["recorded"] != ".." for r in g),
                leads=sum(r["lead"] for r in g),
                stable_leads=sum(r["stable_lead"] for r in g),
                window_only=sum(r["recurrent"] - r["stable_lead"] for r in g),
            )
            for (s, t), g in sorted(sites.items())
        ],
    )
    old_window(m, people, out)
    write(out, "y_matrix", y_matrix(m, people))
    print("Main review", Counter(r["action"] for r in review if r["fit"] == "main"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUT)
    for name in ("primary", "replay", "y1", "y2"):
        cli.add_argument("--" + name, type=Path, required=True)
    args = cli.parse_args()
    collect(**vars(args))
    summarize(args.out, args.out)
