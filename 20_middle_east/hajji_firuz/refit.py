"""Re-evaluate the low-coverage profile in two more restricted backgrounds."""
import argparse
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cohort_east import OUT, SNP, read, pair, require, digest

FIVE = ("I2323", "I2328", "I4241", "I4349", "I4351")
FOCUS = "I2328"
LIMITS = {"iran_iraq": (1850,112), "early": (-2000,69)}


def selection(people, name):
    limit, n = LIMITS[name]
    chosen = {k:r for k,r in people.items() if r["country"] in ("Iran","Iraq") and
              k != "BOE002" and r["group"] in ("core","lower") and float(r["mean_ce"]) <= limit}
    tests = [(a,b) for a,b in combinations(chosen,2) if FOCUS in (a,b) or {a,b} <= set(FIVE)]
    require(len(chosen) == n and len(tests) == n+5, "Unexpected target set")
    return chosen, tests


def run(archive, out, workers, reverse):
    from score import log, extract, screen, PILOT_FILE, PILOT_HASH
    require(__debug__ and digest(PILOT_FILE) == PILOT_HASH, "Check pilot")
    people = {r["master_id"]:r for r in read(OUT/"people.tsv")}
    require(digest(OUT/"identity.tsv") == "9d302280e01d8aa02409e8cbe9f15fe90c394adb34edd41b8a237c41bdd189a0",
            "Review changed identities")
    held = {pair(r) for r in read(OUT/"identity.tsv") if r["status"] != "usable"}
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=out.parent) as folder:
        raw = extract(archive, people)
        log("Rechecked the public archive and assay identities")
        for name in LIMITS:
            chosen, targets = selection(people, name)
            screen(name, chosen, targets, held, raw, archive/SNP, Path(folder), out, workers, reverse)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("archive", "out"):
        cli.add_argument("--"+flag, type=Path, required=True)
    cli.add_argument("--workers", type=int, choices=range(1,9), default=8)
    cli.add_argument("--reverse", action="store_true")
    run(**vars(cli.parse_args()))
