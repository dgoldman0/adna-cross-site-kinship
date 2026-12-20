"""Load the archived panels used by the multi-study comparisons."""
from benchmark import roster_path
from panels import ROOT, digest, load_panel, read
from study_paths import PACIFIC_STUDY, PACIFIC_OUT, PERIODS, panel_dir

WORK = PACIFIC_STUDY / "work" / "periods"
REPORT = PACIFIC_OUT / "periods"


def original(study, snp):
    roster, archive = roster_path(study), ROOT / "work" / f"{study}.npz"
    if [x["sha256"] for x in read(panel_dir(study) / "sources.tsv")] != [
            digest(f) for f in (roster, archive, snp)]:
        raise ValueError(f"Rebuild the {study} reference before comparing fits")
    return load_panel(roster, archive, snp)


def separate(period, snp):
    return load_panel(WORK/f"{period}.tsv", WORK/f"{period}.npz", snp)


def cache(name):
    return WORK / f"{name}.moments.npz"
