"""Build a self-contained viewer of the phased census trajectories."""
from csv import DictReader
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
FIELDS = ("excess", "between", "within", "two_plus", "complete", "assembled_fraction", "loss_fraction")
data = {}
with (ROOT / "outputs/trajectory.tsv").open() as f:
    for row in DictReader(f, delimiter="\t"):
        key = "|".join(row[k] for k in ("contrast", "group", "arm"))
        series = data.setdefault(key, [])
        if len(series)+1 != int(row["generation"]):
            raise ValueError(key)
        series.append([float(row[k]) for k in FIELDS])
html = (ROOT / "explore.template.html").read_text()
(ROOT / "figures").mkdir(exist_ok=True)
(ROOT / "figures/communities.html").write_text(
    html.replace("/*DATA*/", json.dumps(data, separators=(",", ":"), allow_nan=False)))
