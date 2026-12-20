"""Match background pairs and export compact results from a completed sweep."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from scan import WORK
from background import classify
from background_peers import compile_peers, select
from panels import read, digest, write
from stability_rules import encode
from summaries import OUT, PANELS, STATUS, key, details, report, compare, ranges


def collapse(text):
    """Merge adjacent ranges that meet the 11-vote threshold."""
    runs = []
    for c, x, y in ranges(text):
        if runs and runs[-1][0] == c and runs[-1][2] == x:
            runs[-1] = (c, runs[-1][1], y)
        else:
            runs.append((c, x, y))
    return encode(runs)


def analyze(name, people, controls, compiled, tables, *, work=WORK, retain=()):
    root = work / name
    with np.load(root / "measurements.npz", allow_pickle=False) as data:
        d = {k: data[k] for k in data.files}
    ids = d["names"].tolist()
    if ids != [m for m, p in people.items() if name in p["panels"].split(",")]:
        raise ValueError(f"Roster mismatch {name}")
    setup, = read(root / "setup.tsv")
    for r in read(root / "quality.tsv"):
        tables["validation"].append(dict(panel=name, **r))
    for r in read(root / "sources.tsv"):
        tables["panels"].append(dict(panel=name, **r))
    reasons = d["reasons"]
    n = len(d.get("i", []))
    if n != np.triu(d["reason"] == 0, 1).sum():
        raise ValueError("Wrong number of scored pairs")
    records, additions, profiles, matched = {}, {}, {}, {}
    if n:
        records = {int(r["index"]): r for r in read(root / "measures.tsv")}
        additions = {int(r["index"]): r for r in read(root / "density.tsv")}
        profiles = {int(r["index"]): r for r in read(root / "profiles.tsv")}
        if list(records) != list(range(n)):
            raise ValueError("Non-exhaustive segment calculation")
        positives = [k for k, r in records.items() if r["joint"] == "1"]
        if set(additions) != set(positives):
            raise ValueError(f"Density test coverage {name}")
        members = [dict(held=int(r["held"]), idx=int(r["idx"]), component=int(r["component"]),
                        path=r["path"], weight=float(r["weight"])) for r in read(root / "members.tsv")]
        result = SimpleNamespace(overlap=d["overlap"], members=members)
        targets = np.array(positives, dtype=np.int64)
        (_, _, peers), family, usable = select(compiled, targets, d["sample"], np.zeros(n, bool),
                                                records, result, d)
        for m, label in zip(ids, family, strict=True):
            tables["families"].append(dict(panel=name, master_id=m, inferred=int(label)))
        for k, references in zip(positives, peers, strict=True):
            donors = references[references >= 0]
            score = int(records[k]["retained"])
            ge = sum(int(records[o]["retained"]) >= score for o in donors)
            rating = classify(len(donors), ge, int(records[k]["votes"]))
            matched[k] = rating
            # Keep the pair identifiers and exact retained tick counts for offline rank checks.
            tuples = [f"{ids[d['i'][o]]},{ids[d['j'][o]]},{records[o]['retained']}" for o in donors]
            tables["references"].append(dict(panel=name, a=ids[d["i"][k]], b=ids[d["j"][k]],
                                             comparisons="|".join(tuples) or "none"))
        tables["setup"].append(dict(**setup, scored=n, measured=len(records),
                                    sampled=int(d["sample"].sum()), available=int(usable.sum()),
                                    inferred_families=len(set(family)), sha256=digest(root / "measures.tsv")))
    else:
        tables["setup"].append(dict(**setup, scored=0, measured=0, sampled=0, available=0,
                                    inferred_families="NA", sha256="NA"))
    k = 0
    for i, a in enumerate(ids[:-1]):
        codes = []
        for j in range(i + 1, len(ids)):
            b = ids[j]
            reason = reasons[d["reason"][i, j]]
            family = controls.get(key(a, b), "none")
            overlap, tv = d["overlap"][:, i, j]
            details_row = dict(panel=name, a=a, b=b, control=family, reason=reason,
                               overlap=int(overlap), tv=int(tv))
            if reason != "scored":
                codes.append(STATUS[reason])
                if family == "none" and key(a, b) not in retain:
                    continue
                values = dict(trigger=0, wider=0, original="NA", ratio="NA", z="NA", z_tv="NA",
                              total_cm="NA", longest_cm="NA", joint=0, intervals="NA", votes="NA",
                              window="NA", density_votes="NA", density_window="NA", retained_ticks="NA")
                rating = dict(peers="NA", ge="NA", rank="NA", exceptional=0)
            else:
                idx = k
                k += 1
                if d["i"][idx] != i or d["j"][idx] != j:
                    raise ValueError("Scored order changed")
                r = records[idx]
                trigger, wider = int(d["trigger"][idx]), int(d["route"][idx])
                codes.append("t" if trigger else "w" if wider else "s")
                if not (family != "none" or trigger or int(r["joint"]) or
                        r["original"] == "check_identity" or key(a, b) in retain):
                    continue
                extra = additions.get(idx, {})
                if extra:
                    tables["starts"].append(dict(panel=name, a=a, b=b,
                                                 priority=collapse(extra["priority_starts"]),
                                                 density=collapse(extra["density_starts"])))
                if idx in profiles:
                    tables["profiles"].append(dict(panel=name, a=a, b=b, ratios=profiles[idx]["ratios"]))
                values = dict(trigger=trigger, wider=wider, original=r["original"],
                              ratio=round(float(d["ratio"][0, idx]), 7), z=round(float(d["z"][0, idx]), 6),
                              z_tv=round(float(d["z"][1, idx]), 6), total_cm=int(r["total"])/100,
                              longest_cm=int(r["longest"])/100, joint=r["joint"], intervals=r["intervals"],
                              votes=r["votes"] if extra else 0, window=extra.get("priority_window", "NA"),
                              density_votes=extra.get("density_votes", "NA"),
                              density_window=extra.get("density_window", "NA"), retained_ticks=r["retained"])
                rating = matched.get(idx, dict(peers="NA", ge="NA", rank="NA", exceptional=0))
            tables["evidence"].append(dict(**details_row, **details(people[a], people[b]), **values,
                                           **rating, automatic=int(values["wider"] and rating["exceptional"])))
        tables["status"].append(dict(panel=name, a=a, later="".join(codes)))
    if k != n:
        raise ValueError("Incomplete comparison ledger")
    print(name, n, "measured,", len(additions), "joint", flush=True)


def export(out, panels, *, source=OUT, work=WORK, retain=()):
    out.mkdir(exist_ok=True, parents=True)
    people = {r["master_id"]: r for r in read(source / "people.tsv")}
    controls = {(r["a"], r["b"]): r["labels"] for r in read(source / "controls.tsv")}
    compiled = compile_peers()
    tables = {k: [] for k in ("setup", "panels", "validation", "families", "status", "evidence",
                              "profiles", "references", "starts")}
    for name in panels:
        analyze(name, people, controls, compiled, tables, work=work, retain=retain)
    for name, rows in tables.items():
        if rows:
            write(out / (name + ".tsv"), rows)
    if out.resolve() != source.resolve():
        for name in ("people", "controls"):
            (out / (name + ".tsv")).write_bytes((source / (name + ".tsv")).read_bytes())


def main(out, panels):
    export(out, panels)
    if tuple(panels) == PANELS:
        write(out / "summary.tsv", report(out))
        write(out / "recurrence.tsv", compare(out))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--panels", nargs="+", choices=PANELS, default=PANELS)
    args = cli.parse_args()
    if tuple(args.panels) != PANELS and args.out.resolve() == OUT.resolve():
        cli.error("Use a separate directory for partial tabulations")
    main(args.out, args.panels)
