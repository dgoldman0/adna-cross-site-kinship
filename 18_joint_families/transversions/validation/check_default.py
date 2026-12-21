"""Replay only the two adopted marker sets against the registered measurement tables."""
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import verify
import score
from diagnostic import fit_view
from joint.markers import from_archive, select


def check_default(args):
    verify.inventory()
    verify.audit(verify.cohort_check())
    verify.check(score.calibration.matches(score.inventory(args), verify.rows("inputs")), "Inputs")
    cases = score.cases()
    archive = score.rebuild(args, cases)
    saved = score.previous.groups(verify.rows("chromosomes"), "trio", "mode", "n", "left")
    fits = histories = 0
    maximum = 0.
    with TemporaryDirectory() as tmp:
        fn = score.model.pilot.engine(Path(tmp))
        for case in cases:
            ids = case["path"].split("-")
            data = from_archive(archive, ids)
            maps = select(data, exclude=score.model.SCREEN)
            original, pos, refs = score.sources.observations(archive, ids)
            union, old, _ = score.paired.combine(archive, ids, original, pos, refs)
            starts = list(map(int, case["starts"].split(",")))
            for mode, legacy in (("all", "all"), ("tv", "first")):
                idx = maps[mode]
                for field in union:
                    verify.check(np.array_equal(data[field][idx], union[field][old[legacy]]),
                                 f"{case['trio']} {mode} {field}")
                for n, left in enumerate(starts, 3):
                    key = case["trio"], legacy, str(n), str(left)
                    _, details = fit_view(fn, data, idx, starts[0], n, left)
                    for row, expected in zip(details, saved[key], strict=True):
                        verify.check(row["model"] == expected["model"], "History")
                        delta = max(abs(float(row[c]) - float(expected[c])) for c in verify.CHROM)
                        verify.check(delta < 1e-6, f"Chromosome scores {key} {row['model']}")
                        maximum = max(maximum, delta)
                        histories += 1
                    fits += 1
    verify.check(fits == 336, "Incomplete replay")
    print(f"Matched both marker maps for {len(cases)} targets and {fits} fits "
          f"({histories} histories on 17 chromosomes, maximum absolute difference {maximum:g}).")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for key in ("archive", "recovery"):
        parser.add_argument("--"+key, type=Path, required=True)
    check_default(parser.parse_args())
