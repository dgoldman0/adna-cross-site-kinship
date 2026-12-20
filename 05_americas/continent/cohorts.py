"""Fixed cohort definitions for the continental sensitivity analysis."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
AUDIT = WORK / "original"
CLEAN = WORK / "unique"
OUT = HERE / "outputs"
SWEEP = HERE.parent / "sweep"
PREVIOUS = SWEEP / "outputs"
INVENTORY = HERE.parent / "outputs"
sys.path.insert(0, str(SWEEP))
from summaries import read

REGIONS = {"North incl Greenland": "north", "Mexico and Central America": "central",
           "Caribbean islands": "islands", "South America": "south"}
RAW_SIZES = dict(all=1226, islands=226, caribbean_400_999=35, caribbean_1000_1491=102,
                 north=204, central=142, south=654)
SIZES = dict(RAW_SIZES, all=1223, islands=225, south=652)
PANELS = tuple(SIZES)
REPEATS = {"I9056": "JBT019", "I9057": "JBT013", "PI-51": "PDI010"}


def check_roster(folder=OUT, *, initial=False):
    sizes = RAW_SIZES if initial else SIZES
    rows = read("people", folder)
    previous = {r["master_id"]: r for r in read("people", PREVIOUS)}
    original = {r["master_id"]: r for r in read("people", INVENTORY)}
    if (len(rows) != len({r["master_id"] for r in rows}) or
            len({r["genetic_id"] for r in rows}) != sizes["all"]):
        raise ValueError("Duplicate or missing individuals")
    expected = set(original) | set(previous)
    if not initial:
        expected.difference_update(REPEATS)
        original["I9054"]["genetic_id"] = "I9054_alt.AG"
    if expected != {r["master_id"] for r in rows} or len(previous) != 803:
        raise ValueError("Inventory union")
    for p in rows:
        m = p["master_id"]
        if m in previous and any(p[k] != v for k, v in previous[m].items() if k != "panels"):
            raise ValueError(f"Changed six-area record {m}")
        if m in original and p["genetic_id"] != original[m]["genetic_id"]:
            raise ValueError(m)
    for name, size in sizes.items():
        ids = {p["master_id"] for p in rows if name in p["panels"].split(",")}
        if len(ids) != size:
            raise ValueError((name, size, len(ids)))
        if name.startswith("caribbean_") and ids != {r["master_id"] for r in read(name, INVENTORY)}:
            raise ValueError(f"Changed date window {name}")
    links = {(r["a"], r["b"]): r["labels"] for r in read("controls", folder)}
    expected = {(r["master_a"], r["master_b"]): r["labels"] for r in read("relations", INVENTORY)
                if r["both_in_roster"] == "1"}
    expected.update({(r["a"], r["b"]): r["labels"] for r in read("controls", PREVIOUS)})
    if len(links) != 196 or links != expected:
        raise ValueError("Control coverage")
