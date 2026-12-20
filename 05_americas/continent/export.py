"""Export the full or provisional continental tables from compute-host checkpoints."""
import argparse
from pathlib import Path

from cohorts import OUT, CLEAN, PANELS, check_roster
from comparison import pairs, recovery, results, retain, sites
from publications import extract
from tabulate import export, write


def main(out, panels):
    check_roster()
    out.mkdir(exist_ok=True, parents=True)
    extract(out)
    export(out, panels, source=OUT, work=CLEAN, retain=retain(out))
    selected = pairs(out, panels)
    write(out / "pairs.tsv", selected)
    write(out / "recovery.tsv", recovery(selected))
    write(out / "sites.tsv", sites(selected, out))
    write(out / "summary.tsv", results(out, panels))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--panels", nargs="+", choices=PANELS, default=PANELS)
    args = cli.parse_args()
    if args.panels[0] != "all" or len(set(args.panels)) != len(args.panels):
        cli.error("Start with the pooled panel and list each panel once")
    if tuple(args.panels) != PANELS and args.out.resolve() == OUT.resolve():
        cli.error("Use a separate directory for a partial export")
    main(args.out, args.panels)
