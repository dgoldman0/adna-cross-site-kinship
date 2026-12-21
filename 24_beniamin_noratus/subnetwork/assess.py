"""Profile joint transmission scores, then intersect the same trees with calendar constraints."""

import argparse
from collections import defaultdict
from itertools import product
from math import inf
from pathlib import Path
from shutil import copyfile

from cases import BASE, PRIOR, PRIMARY, TRIOS, TOL, digest, edges, read, write, require
from families import ROOT
from armenia import pins
from limits import calendars, closure, SCENARIOS
import links
import sensitivity

RAW = ("trees", "maps", "counts", "scores", "parts")
EXTRA = ("aunt_trees", "aunt_scores")
KEY = ("case", "reference", "markers", "view")
MODES = ("all", "tv")
EVENTS = {"death": "dC", "childhood": "tissue"}
SOURCES = (
    [
        BASE / f
        for f in (
            "people.tsv",
            "relationships.tsv",
            "review.tsv",
            "excluded.tsv",
            "dates.tsv",
            "panel.jsonl",
            "dependencies.tsv",
            "measurements/identity.tsv",
            "measurements/centers.tsv",
            "measurements/segments.tsv",
            "measurements/main.tsv",
        )
    ]
    + [PRIOR / f for f in ("date_assignments.tsv", "kinship_code.tsv", "inputs.tsv")]
    + [PRIOR.parent / f for f in ("score_dates.py", "families.py", "limits.py")]
)


def inputs(out):
    rows = pins()
    require(rows == read(PRIOR / "inputs.tsv")[:4], "Archive pins")
    for path in SOURCES:
        rows.append(
            dict(
                input_id=path.relative_to(ROOT).as_posix(),
                public_source_accession="Study 14 or 24 at 11caec8",
                size_bytes=path.stat().st_size,
                sha256=digest(path),
            )
        )
    write(out, "inputs", rows)


def data(src):
    trees = {r["model"]: r for r in read(src / "trees.tsv")}
    scores = defaultdict(dict)
    for r in read(src / "scores.tsv"):
        d = scores[tuple(r[k] for k in KEY)]
        require(r["model"] not in d, "Repeated score")
        d[r["model"]] = float(r["score"])
    expanded = {}
    for k, d in scores.items():
        rep = "joint" if k[-1] == "joint" else "hidden"
        require(set(d) == {r[rep] for r in trees.values()}, "Score coverage")
        expanded[k] = {i: d[r[rep]] for i, r in trees.items()}
    return trees, expanded


def shortlist(scores, delta=2):
    peak = max(scores.values())
    return sorted(
        (i for i, v in scores.items() if peak - v <= delta + TOL), key=lambda i: (-scores[i], i)
    )


def members(trees, ids, field):
    return ",".join(sorted({trees[i][field] for i in ids}, key=int)) or ".."


def profile(trees, scores):
    near = shortlist(scores)
    top = shortlist(scores, 0)
    best = scores[top[0]]

    def loss(key, value):
        return round(best - max(v for i, v in scores.items() if trees[i][key] == value), 7)

    return dict(
        best=round(best, 7),
        top=",".join(top),
        top_degrees=",".join(
            sorted({"-".join(trees[i][p] for p in ("ab", "bc", "ac")) for i in top})
        ),
        near=len(near),
        near_ab=members(trees, near, "ab"),
        near_bc=members(trees, near, "bc"),
        near_ac=members(trees, near, "ac"),
        loss_ac0=loss("ac", "0"),
        loss_ac2=loss("ac", "2"),
        loss_ac3=loss("ac", "3"),
        loss_no_common=loss("common", "0"),
    )


def summarize(src, out, trees, scores):
    summaries, details, omissions = [], [], []
    for k, s in scores.items():
        head = dict(zip(KEY, k, strict=True))
        summaries.append(dict(**head, **profile(trees, s)))
        best = max(s.values())
        for i in shortlist(s):
            t = trees[i]
            details.append(
                dict(
                    **head,
                    model=i,
                    loss=round(best - s[i], 7),
                    ab=t["ab"],
                    bc=t["bc"],
                    ac=t["ac"],
                    common=t["common"],
                    edges=t["edges"],
                )
            )
    write(out, "summary", summaries)
    write(out, "near", details)
    parts = defaultdict(dict)
    for r in read(src / "parts.tsv"):
        parts[r["case"], r["markers"]][r["model"]] = [float(r[f"chr{i}"]) for i in range(1, 23)]
    require(set(parts) == set(product(PRIMARY, MODES)), "Chromosome coverage")
    for (case, mode), d in parts.items():
        s = scores[case, "primary", mode, "joint"]
        require(
            set(d) == {t["joint"] for t in trees.values()}
            and all(abs(sum(part) - s[i]) < TOL for i, part in d.items()),
            "Chromosome totals",
        )
        for x in range(22):
            retained = {i: v - d[trees[i]["joint"]][x] for i, v in s.items()}
            omissions.append(
                dict(case=case, markers=mode, omitted=x + 1, **profile(trees, retained))
            )
    write(out, "omissions", omissions)


def bounds(trees, rules, ab_dates):
    """Project jointly feasible calendars onto the two possible dated events for C.

    Adding a free childhood variable leaves the death range unchanged because
    choosing birth for that variable always satisfies the extra constraints.
    """
    result = {event: {} for event in EVENTS}
    for i, t in trees.items():
        m = closure(edges(t), rules, ab_dates, observed="ABC", sample=((-inf, inf), 5))
        if m is None:
            continue
        for event, name in EVENTS.items():
            result[event][i] = (-m[name]["zero"], m["zero"][name])
    return result


def fit_dates(out, trees, scores):
    assignments = read(PRIOR / "date_assignments.tsv")
    ids = sorted({r["interval_for_burial17"] for r in assignments})
    dates = calendars()
    rows, pairs, leaders, anchors = [], [], [], []
    fits = {}
    for case in PRIMARY:
        a, b, c = TRIOS[case]
        support = {mode: scores[case, "primary", mode, "joint"] for mode in MODES}
        for (source, y), (scenario, rules) in product(dates.items(), SCENARIOS.items()):
            windows = bounds(trees, rules, {"A": y[a], "B": y[b]})
            for event, code in product(EVENTS, ids if source == "publication" else [c]):
                lo, hi = y[code]
                span = windows[event]
                possible = [i for i, (x, z) in span.items() if x <= hi and z >= lo]
                label = dict(
                    case=case,
                    source=source,
                    scenario=scenario,
                    event=event,
                    interval=code,
                    recorded=int(code == c),
                    early=lo,
                    late=hi,
                )
                if code == c:
                    for ac in ("2", "3"):
                        subset = [
                            i for i, t in trees.items() if t["ab"] in {"2", "3"} and t["ac"] == ac
                        ]
                        viable = set(possible).intersection(subset)
                        rec = dict(**label, ac=ac, trees=len(subset), feasible=len(viable))
                        for mode, s in support.items():
                            rec["loss_" + mode] = (
                                round(max(s.values()) - max(s[i] for i in viable), 7)
                                if viable
                                else ".."
                            )
                        anchors.append(rec)
                near = {}
                for mode, s in support.items():
                    best = max(s.values())
                    score = {i: s[i] for i in possible}
                    top = shortlist(score, 0)
                    loss = best - score[top[0]]
                    near[mode] = set(shortlist(s)) & score.keys()
                    fits[case, source, scenario, event, code, mode] = round(loss, 7)
                    for i in top:
                        left, right = span[i]
                        leaders.append(
                            dict(
                                **label,
                                markers=mode,
                                model=i,
                                loss=round(best - s[i], 7),
                                event_min=f"{max(lo, left):g}",
                                event_max=f"{min(hi, right):g}",
                                edges=trees[i]["edges"],
                            )
                        )
                    rows.append(
                        dict(
                            **label,
                            markers=mode,
                            possible=len(possible),
                            loss=round(loss, 7),
                            top=",".join(top),
                            top_ab=members(trees, top, "ab"),
                            top_bc=members(trees, top, "bc"),
                            top_ac=members(trees, top, "ac"),
                            near=len(near[mode]),
                            near_ac=members(trees, near[mode], "ac"),
                        )
                    )
                both = near["all"] & near["tv"]
                for row in rows[-2:]:
                    row.update(near_same_tree=len(both), same_tree_ac=members(trees, both, "ac"))
                fits[case, source, scenario, event, code, "same"] = len(both)
    for scenario, event, r in product(SCENARIOS, EVENTS, assignments):
        record = dict(scenario=scenario, event=event, assignment=r["assignment"])
        passes = {m: True for m in (*MODES, "same")}
        for case, n in zip(PRIMARY, ("17", "7"), strict=True):
            code = r["interval_for_burial" + n]
            record["burial" + n] = code
            for mode in passes:
                v = fits[case, "publication", scenario, event, code, mode]
                record[case + "_" + mode] = v
                passes[mode] &= (v > 0) if mode == "same" else (v <= 2 + TOL)
        pairs.append(
            dict(
                **record,
                near_all=int(passes["all"]),
                near_tv=int(passes["tv"]),
                near_both=int(passes["all"] and passes["tv"]),
                same_trees=int(passes["same"]),
            )
        )
    write(out, "date_fits", rows)
    write(out, "date_leaders", leaders)
    write(out, "date_pairs", pairs)
    write(out, "anchor_dates", anchors)


def derive(src, out):
    inputs(out)
    links.projection(out)
    links.intersections(out)
    trees, scores = data(src)
    summarize(src, out, trees, scores)
    fit_dates(out, trees, scores)
    sensitivity.compare(src, out, scores)


def assemble(main, replay, extra, extra_replay, builder, out):
    out.mkdir(parents=True, exist_ok=False)
    records = []
    for name in RAW + EXTRA:
        first, second = (main, replay) if name in RAW else (extra, extra_replay)
        file = name + ".tsv"
        before, after = digest(first / file), digest(second / file)
        require(before == after, "Replay mismatch: " + file)
        records.append(dict(file=file, forward_sha256=before, reverse_sha256=after))
        copyfile(first / file, out / file)
    write(out, "replays", records)
    derive(out, out)
    links.search(out, builder)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("main", "replay", "extra", "extra_replay", "builder", "out"):
        cli.add_argument("--" + k, type=Path, required=True)
    assemble(**vars(cli.parse_args()))
