"""Collapse repeated paths for each directed comparison, keeping a witness."""
from collections import Counter, defaultdict
from decimal import Decimal as D

from tables import WORK, read, save


def collapse():
    by = defaultdict(list)
    for r in read(WORK/"continuations.tsv"):
        path = r["path"].split(">")
        by[r["seed"], path[0], path[-1]].append(r)
    output = []
    for (s, source, dest), choices in sorted(by.items()):
        joint = [r for r in choices if int(r["feasible"])]
        r = min(joint or choices, key=lambda x: (int(x["steps"]), D(x["start_cm"])-D(x["end_cm"]),
                                                 x["path"], x["refs"]))
        output.append(dict(seed=s, origin=source, target=dest, ordered=sum(int(x["ordered"]) for x in choices),
                           feasible=len(joint), multi=int(any(int(x["steps"]) >= 2 for x in joint)),
                           **{k:r[k] for k in ("a","b","window","older","retained","destination",
                                               "destination_retained", "path","start_bp","end_bp",
                                               "start_cm","end_cm","refs")}))
    save("continuations", output)
    groups = defaultdict(Counter)
    for r in read(WORK/"marker_trials.tsv"):
        key = r["window"], r["panel"], r["linked"]
        groups[key].update(dict(total=1, adequate=int(r["adequate"]), passed=int(r["passed"]),
                                retained=int(bool(int(r["retained"]))),
                                retained_pass=int(bool(int(r["retained"])))*int(r["passed"])))
    save("marker_windows", [dict(window=w,panel=p,linked=l,**v)
                            for (w,p,l),v in sorted(groups.items())])
    save("marker_retained", [r for r in read(WORK/"marker_pass.tsv") if int(r["retained"])])
    print(len(output), "directed seed comparisons", len(groups), "marker sets")


if __name__ == "__main__":
    collapse()
