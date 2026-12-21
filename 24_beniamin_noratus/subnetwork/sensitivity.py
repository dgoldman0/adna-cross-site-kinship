"""Profile the three extra branches separately and bound each person's age and date."""

from itertools import product
from math import inf

from cases import TRIOS, TOL, edges, read, require, write
from limits import SCENARIOS, calendars, closure
import aunt


def compare(src, out, scores):
    trees = {r["model"]: r for r in read(src / "aunt_trees.tsv")}
    rows = []
    for r in read(src / "aunt_scores.tsv"):
        t = trees[r["model"]]
        s = scores[tuple(r[k] for k in ("case", "reference", "markers", "view"))]
        score = float(r["score"])
        if t["original"] != "..":
            require(
                abs(score - s[t["original"]]) < TOL, "Primary and extended likelihoods disagree"
            )
        rows.append(dict(**r, original=t["original"], loss=round(max(s.values()) - score, 7)))
    write(out, "aunt_comparison", rows)
    dates = []
    for (source, y), (scenario, rules), event in product(
        calendars().items(), SCENARIOS.items(), ("death", "childhood")
    ):
        intervals = {k: y[id_] for k, id_ in zip("ABC", TRIOS[aunt.CASE], strict=True)}
        for name, t in trees.items():

            def project(free):
                d = {k: v for k, v in intervals.items() if k != free}
                sample = None
                if event == "childhood":
                    sample = (d.pop("C", (-inf, inf)), 5)
                return closure(edges(t), rules, d, "ABC", sample=sample)

            m = project(None)
            record = dict(
                source=source,
                scenario=scenario,
                event=event,
                model=name,
                ab=t["ab"],
                bc=t["bc"],
                ac=t["ac"],
                feasible=int(m is not None),
            )
            for k, (start, end) in intervals.items():
                offset = project(k)
                node = "tissue" if event == "childhood" and k == "C" else "d" + k
                if offset is not None:
                    left, right = -offset[node]["zero"], offset["zero"][node]
                    shift = max(0, left - end, start - right)
                    require((shift == 0) == (m is not None), "Date projections disagree")
                record.update(
                    {
                        k + "_min_age": ".." if m is None else f"{-m['d' + k][k]:g}",
                        k + "_max_age": ".." if m is None else f"{m[k]['d' + k]:g}",
                        k + "_free_min": ".." if offset is None else f"{left:g}",
                        k + "_free_max": ".." if offset is None else f"{right:g}",
                        k + "_shift": ".." if offset is None else f"{shift:g}",
                    }
                )
            dates.append(record)
    write(out, "aunt_dates", dates)
