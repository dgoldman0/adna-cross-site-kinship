"""Score the three panels, then unblind their control, date and site labels."""
import argparse
from pathlib import Path
import tempfile

from adaptive import PILOT_FILE, run
from benchmark import OUT, STUDIES, evaluate, roster_path
from study_paths import panel_dir
from panels import ROOT, digest, load_panel, read, write


def replay(study, archive, snp, pilot, work):
    """Regenerate from scratch with only alignment and quality columns retained."""
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        tmp = Path(tmp)
        roster = tmp / "minimal.tsv"
        cols = ("genetic_id", "master_id", "role", "damage")
        write(roster, [{c: row.get(c, "0") for c in cols} for row in read(roster_path(study))])
        panel = load_panel(roster, archive, snp)
        pairs = tmp / "pairs.tsv"
        run(panel, tmp / "out", None, pilot, pairs)
        checked = []
        for path in sorted((panel_dir(study)).glob("*.tsv")):
            if path.name != "sources.tsv":
                if digest(path) != digest(tmp / "out" / path.name):
                    raise ValueError(f"{study} changed after redaction in {path.name}")
                checked.append(path.name)
        if digest(pairs) != digest(work / f"{study}.tsv"):
            raise ValueError(f"{study} changed after redaction in pair metrics")
        return dict(study=study, columns=",".join(cols), tables=len(checked),
                    same_tables="yes", same_pairs="yes", pairs_sha256=digest(pairs))


def main(snp, pilot, check):
    archive = {study: ROOT / "work" / f"{study}.npz" for study in STUDIES}
    reference, = (r for r in read(OUT / "inputs.tsv") if r["input_id"].endswith(".snp"))
    if digest(snp) != reference["sha256"]:
        raise ValueError("Wrong public marker map")
    work = ROOT / "work"
    checks = []
    for study in STUDIES:
        print(study, flush=True)
        if check:
            checks.append(replay(study, archive[study], snp, pilot, work))
            continue
        panel = load_panel(roster_path(study), archive[study], snp)
        run(panel, panel_dir(study), work / f"{study}.moments.npz", pilot, work / f"{study}.tsv")
        del panel
    if check:
        write(OUT / "replay.tsv", checks)
    else:
        evaluate(work)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--snp", type=Path, required=True)
    cli.add_argument("--pilot", type=Path, default=PILOT_FILE)
    cli.add_argument("--replay", action="store_true", help="After scoring, test a label-free rebuild without caches")
    args = cli.parse_args()
    main(args.snp, args.pilot, args.replay)
