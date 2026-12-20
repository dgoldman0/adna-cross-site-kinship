"""Locations shared by the benchmark producers and standard-library verifiers."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VIKING = ROOT.parent / "01_viking_age_pilot"
PACIFIC = ROOT.parent / "02_pacific"
PACIFIC_STUDY = PACIFIC / "adaptive"
PACIFIC_OUT = PACIFIC_STUDY / "outputs"
OUT = ROOT / "outputs"
PERIODS = ("early", "late")


def panel_dir(study):
    return (PACIFIC_OUT if study == "pacific" else OUT) / study


def regional_dir(study):
    base = PACIFIC_OUT if study in ("pooled", *PERIODS) else OUT
    return base / "regional" / study


def result_path(relative):
    """Resolve a table identifier in saved manifests without changing its recorded name."""
    path = Path(relative)
    group = path.parts[0]
    if group == "regional" and len(path.parts) >= 3:
        return regional_dir(path.parts[1]).joinpath(*path.parts[2:])
    if group in ("pacific", "periods", "epi", "epi_reads", "saipan", "pedigree", "marianas"):
        return PACIFIC_OUT / path
    if path == Path("location/epi.tsv"):
        return PACIFIC_OUT / path
    return OUT / path
