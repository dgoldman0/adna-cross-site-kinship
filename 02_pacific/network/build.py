"""Build a new Pacific network release from the three compact measurement tables."""
import argparse
from pathlib import Path
import shutil

import calibration
from explorer import render
from network import Study
from public import builder, relationships
from study import members, sources, write
from summary import prior_screens, summary


def build(scan, engine, liu, out):
    model, search = builder(engine)
    people = members()
    recorded = list(relationships(liu, people))
    study = Study(scan, model, search)
    out.mkdir(parents=True, exist_ok=False)
    for name in ("pairs", "segments", "identity"):
        shutil.copyfile(scan/(name+".tsv"), out/(name+".tsv"))
    write(out/"people.tsv", people.values())
    write(out/"relationships.tsv", recorded)
    write(out/"inputs.tsv", sources())
    contacts = study.graph(out)
    calibration.run(study, out, contacts)
    write(out/"summary.tsv", summary(out))
    write(out/"comparison.tsv", prior_screens(out))
    (out/"explorer.html").write_text(render(out), encoding="utf-8")
    print("Completed network tables for", len(people), "people and", len(recorded), "recorded pairs")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("scan", "builder", "liu", "out"):
        cli.add_argument("--"+name, required=True, type=Path)
    args = cli.parse_args()
    build(args.scan, args.builder, args.liu, args.out)
