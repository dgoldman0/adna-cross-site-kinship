"""Keep the genetic ranks separate from all calendar constraints."""

import argparse
from collections import defaultdict, Counter
from pathlib import Path
from families import (
    BASE,
    OUT,
    TESTS,
    OLD,
    COMPLEX,
    controls,
    model_table,
    templates,
    read,
    pair,
    write,
    require,
    digest,
    contrasts,
)
from limits import project, SCENARIOS, conditional, overlap_dates, tissue_dates
from evidence import review

FILES = ("maps", "likelihoods", "chromosomes", "kinship_code")
DEG = {n: d for n, d, _ in templates()}
EPS = 1e-5


def collect(primary, reverse, out):
    require(not primary.samefile(reverse), "Repeat run required")
    records = []
    for name in FILES:
        f = name + ".tsv"
        one, two = primary / f, reverse / f
        require(one.read_bytes() == two.read_bytes(), name)
        records.append(dict(file=f, forward_sha256=digest(one), reverse_sha256=digest(two)))
    for f in records:
        with (out / f["file"]).open("xb") as stream:
            stream.write((primary / f["file"]).read_bytes())
    write(out, "replays", records)


def degree_stats(scores):
    best = {d: max(scores[k] for k in DEG if DEG[k] == d) for d in range(5)}
    ranks = sorted(best, key=best.get, reverse=True)
    first, second = ranks[:2]
    require(best[first] - best[second] > EPS, "Report unresolved degree tie")
    return dict(
        degree=first,
        runner_up=second,
        margin=round(best[first] - best[second], 7),
        gain=best[first],
        models=",".join(k for k in DEG if abs(scores[k] - best[first]) <= EPS),
        **{f"degree_{d}": best[d] for d in range(5)},
    )


def ranks(src, out):
    known = controls()
    screen = {pair(r): r for r in read(BASE / "measurements/main.tsv")}
    full = defaultdict(dict)
    for r in read(src / "likelihoods.tsv"):
        group = full[pair(r), r["reference"], r["markers"]]
        require(r["model"] not in group, "Duplicate score")
        group[r["model"]] = float(r["score"])
    pieces = defaultdict(dict)
    for r in read(src / "chromosomes.tsv"):
        pieces[pair(r), r["markers"]][int(r["chrom"])] = {k: float(r[k]) for k in DEG}
    rows, omissions, extra = [], [], []
    for q, role, setting in contrasts():
        a, b = q
        for mode in ("all", "tv"):
            scores = full.pop((q, setting, mode))
            result = degree_stats(scores)
            counts = Counter()
            if setting == "primary" and (q in TESTS | {OLD} or q in known):
                parts = pieces.pop((q, mode))
                require(set(parts) == set(range(1, 23)), "Chromosome set")
                for k in DEG:
                    require(
                        abs(sum(p[k] for p in parts.values()) - scores[k]) < 0.000002,
                        "Chromosome replay",
                    )
                for c, values in sorted(parts.items()):
                    fit = degree_stats({key: scores[key] - values[key] for key in DEG})
                    counts[fit["degree"]] += 1
                    omissions.append(dict(a=a, b=b, markers=mode, omit=c, **fit))
            if q == COMPLEX and setting == "primary":
                for k, v in scores.items():
                    if k not in DEG:
                        extra.append(
                            dict(
                                a=a,
                                b=b,
                                markers=mode,
                                model=k,
                                score=v,
                                change_vs_best_simple=round(v - result["gain"], 7),
                            )
                        )
            recorded = known.get(q, {}).get("recorded", "..")
            ok = ".."
            if recorded != "..":
                ok = int(result["degree"] in ([1] if recorded.startswith("1.") else [2, 3]))
            rows.append(
                dict(
                    a=a,
                    b=b,
                    role=role,
                    reference=setting,
                    markers=mode,
                    original=screen[q]["original"],
                    trigger=screen[q]["trigger"],
                    reported=recorded if q not in TESTS else ("2.0d" if q == COMPLEX else "2.5d"),
                    control_agrees=ok,
                    **result,
                    **{f"omit_degree_{d}": counts[d] if counts else ".." for d in range(5)},
                )
            )
    require(not full and not pieces, "Unprocessed observations")
    write(out, "ranks", rows)
    write(out, "omissions", omissions)
    write(out, "shared_ancestors", extra)
    others = []
    for mode in ("all", "tv"):
        data = sorted(
            [
                r
                for r in rows
                if r["role"] in ("target", "cross_site")
                and r["reference"] == "primary"
                and r["markers"] == mode
            ],
            key=lambda r: (-r["gain"], pair(r)),
        )
        others.extend(
            dict(
                markers=mode,
                rank=1 + sum(v["gain"] > r["gain"] + EPS for v in data),
                a=r["a"],
                b=r["b"],
                role=r["role"],
                gain=r["gain"],
                degree=r["degree"],
                original=r["original"],
                trigger=r["trigger"],
            )
            for r in data
        )
    write(out, "cross_site", others)


def summary(out):
    rows = read(out / "calendar.tsv")
    dual = read(out / "three_people.tsv")
    results = []
    for a, b in sorted(TESTS):
        for source in ("publication", "archive"):
            for scenario in SCENARIOS:

                def take(r):
                    return (r["a"], r["source"], r["scenario"]) == (a, source, scenario)

                for degree in (2, 3):
                    opts = [r for r in rows if take(r) and int(r["degree"]) == degree]
                    terms = [
                        r
                        for r in dual
                        if take(r) and int(r["degree"]) == degree and r["feasible"] == "1"
                    ]
                    valid = [r["model"] for r in opts if r["feasible"] == "1"]
                    results.append(
                        dict(
                            a=a,
                            b=b,
                            source=source,
                            scenario=scenario,
                            degree=degree,
                            models=",".join(valid) or "..",
                            minimum_shift=min(float(r["minimum_shift"]) for r in opts),
                            with_other_relative=int(any(r["all_dates"] == "1" for r in terms)),
                            free_noratus_feasible=int(bool(terms)),
                            earliest_if_free=min(
                                (float(r["death_a_min"]) for r in terms), default=".."
                            ),
                            latest_if_free=max(
                                (float(r["death_a_max"]) for r in terms), default=".."
                            ),
                        )
                    )
    write(out, "calendar_summary", results)


def derive(src, out):
    write(out, "models", model_table())
    ranks(src, out)
    project(out)
    conditional(out)
    overlap_dates(out)
    tissue_dates(out)
    summary(out)
    review(src, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--primary", type=Path, required=True)
    cli.add_argument("--reverse", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=OUT)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    collect(**vars(args))
    derive(args.out, args.out)
