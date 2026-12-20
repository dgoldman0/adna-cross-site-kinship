"""Assemble or scan the full inventory without modifying the six-area results."""
import argparse
import gc
from pathlib import Path

from cohorts import WORK, OUT, INVENTORY, PREVIOUS, PANELS, REGIONS, AUDIT, CLEAN, check_roster, read
from assemble import assemble, prepare
from identity import audit, select
from scan import PILOT_FILE, PILOT_HASH, digest, run


def build(folder, *, initial=False):
    inventory = {p["master_id"]: p for p in read("people", INVENTORY)}
    original = {p["master_id"] for p in read("people", PREVIOUS)}

    def roster(p):
        m = p["master_id"]
        item = inventory[m] if p["source"] == "AADR" else dict(country="Colombia",
            region="South America", location_check="in_bounds", date_check="ok")
        p.update(country=item["country"], region=REGIONS[item["region"]],
                 origin="previous" if m in original else "added",
                 location_check=item["location_check"], date_check=item["date_check"])
        if m == "I9054" and not initial:
            p.update(method="Direct. Ferraz Data S1A. Archive combined date " + p["full_date"],
                     full_date="365-177 calBCE (2314-2126 cal BP, MAMS-28365)")
        yield "all"
        yield p["region"]
        if p["panel"].startswith("caribbean_"):
            yield p["panel"]

    output = AUDIT if initial else OUT
    assemble(folder, out=output, work=WORK if initial else CLEAN, roster=roster,
             expected=1226 if initial else 1223, entire=True, select=None if initial else select)
    check_roster(output, initial=initial)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, help="Public v66.p1 genotype directory")
    inputs = cli.add_mutually_exclusive_group()
    inputs.add_argument("--assemble", action="store_true", help="Build and check inputs before scanning")
    inputs.add_argument("--refit", action="store_true", help="Start from the initial audit matrix")
    cli.add_argument("--prepare-only", action="store_true", help="Stop after preparing the corrected cohort")
    cli.add_argument("--panels", nargs="+", choices=PANELS, default=PANELS)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--workers", type=int, choices=range(1, 17), default=15)
    args = cli.parse_args()
    if digest(args.pilot) != PILOT_HASH:
        raise ValueError("Unexpected segment engine")
    if args.assemble:
        WORK.mkdir(exist_ok=True)
        build(args.folder, initial=True)
    if args.assemble or args.refit:
        audit(args.folder / prepare.SNP)
        gc.collect()
        build(args.folder)
    check_roster()
    if args.prepare_only:
        return
    for panel in args.panels:
        run(panel, args.folder / prepare.SNP, args.workers, args.pilot, work=CLEAN)
        gc.collect()


if __name__ == "__main__":
    main()
