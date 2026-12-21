"""Build a separate Mediterranean panel and replay the four starting profiles."""
import argparse
import json
from pathlib import Path
import sys

from report import key, decision
from roster import OUT, PANEL, QED, PIN, TRIO, digest, read, require, write


def build(src, out, builder):
    sys.path.insert(0, str(builder.resolve()))
    from genetic_network import model
    from genetic_network.engine import routes
    from genetic_network.pedigrees.search import Layer, FIELDS
    require(Path(model.__file__).resolve().is_relative_to(builder.resolve()), "Unexpected toolkit")
    old = [json.loads(line) for line in (PANEL/"panel.jsonl").read_text(encoding="utf-8").splitlines()]
    original = model.Panel(old)
    people = {r["master_id"]: r for r in read(src/"people.tsv") if r["panel"] == "1" or r["region"] == "Bronze"}
    ids = {k: r["genetic_id"] for k, r in people.items()}
    controls = {key(r): r for r in read(src/"controls.tsv")}
    local = {key(r): r for r in read(src/"local.tsv")}
    windows = {key(r): r for r in read(src/"local_windows.tsv")}
    records = [dict(kind="panel", name="Mediterranean comparisons with the Bronze Age Levant",
                    schema=1, min_cm=old[0]["min_cm"], build=old[0]["build"],
                    original=original.digest, toolkit=PIN, inputs=digest(src/"inputs.tsv"),
                    protocol="registered-local-recorded-priority-no18-v1"), *old[1:]]
    for k, p in people.items():
        if p["region"] == "Bronze":
            review = p["assessment"] + (" with warning" if p["warnings"] not in ("", "..") else "")
            records.append(dict(kind="person", id=ids[k], master_id=k, assay=p["assay"],
                                date=p["date"], mean_ce=p["mean_ce"], site=p["locality"],
                                review=review, root=False, reserved=False))
    for pair in controls:
        if not decision(local[pair])["stable_lead"]:
            continue
        w = windows[pair]
        c, x, y = w["window"].split(":")
        if float(x) < 0 or any(float(w[m+"_observed"]) >= float(w[m+"_expected"]) for m in ("all", "tv")):
            continue
        a, b = pair
        records.append(dict(kind="link", a=ids[a], b=ids[b],
                       span=[int(c), int(w["start_bp"]), int(w["end_bp"]), x, y],
                       ref="local_windows.tsv/"+a+"/"+b))
    panel = model.Panel(records)
    require(panel.roots == original.roots and set(panel.people) == set(ids.values()), "Panel membership")
    evidence = [dict(kind="birth", release=panel.digest, person=ids[k], early=int(p["early"])-100,
                     late=int(p["late"]), sex=p["sex"], source="AADR v66.p1 burial range, age 0 to 100")
                for k, p in people.items()]
    historical = {key(r): r for r in read(src/"historical.tsv")}
    for a, b in [*controls, QED]:
        if (a, b) == QED:
            row = historical[a, b]
            source = "Qornet ed-Deir, Study 4 historical panel and AADR v66.p1"
        else:
            row, pair = local[a, b], controls[a, b]
            source = f"AADR v66.p1 {pair['archive']}, doi:10.1016/j.cell.2020.04.024 S1 rows {pair['row_a']}, {pair['row_b']}"
        evidence.append(dict(kind="arm", release=panel.digest, a=ids[a], b=ids[b], evidence="recorded",
                             parent="unknown", markers=int(row["overlap"]), detection=None, copy="unknown",
                             source=source))
    for name, rows in [("panel", records), ("evidence", evidence)]:
        with (out/(name+".jsonl")).open("x", encoding="utf-8") as f:
            f.writelines(model.encode(r)+"\n" for r in rows)
    layer = Layer(panel, evidence)
    nominations = list(layer.rank(via="*"))
    expected = tuple(ids[k] for k in TRIO)
    require(any((r["a"], r["b"], r["c"]) in (expected, expected[::-1]) for r in nominations),
            "Missing trio")
    write(out, "suggestions", nominations, FIELDS)
    summary = []
    for name, p in (("original", original), ("expanded", panel)):
        for start in sorted(p.roots):
            reached = {r.last for r in routes(p, {}, root=start)} - {start}
            summary.append(dict(panel=name, release=p.digest, people=len(p.people), intervals=len(p.links),
                                linked_pairs=len({tuple(sorted((r.a, r.b))) for r in p.links}),
                                start=start, reached=len(reached), destinations=",".join(sorted(reached)) or "-"))
    write(out, "reach", summary)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--builder", type=Path, required=True)
    args = cli.parse_args()
    build(OUT, OUT, args.builder)
