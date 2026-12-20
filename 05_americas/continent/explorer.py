"""Embed the continental comparison table and the marker checks in an offline reader."""
import json
from pathlib import Path

from cohorts import OUT, read

TEMPLATE = Path(__file__).with_name("viewer.html.in")
FIELDS = ("a b control published origin location km dates gap_years central_gap regional_fit period_fit "
          "pooled_with_density regional_shared regional_with_density period_shared period_with_density "
          "previous_shared previous_with_density all_caribbean_fits").split()
FITS = ("pooled", "regional", "period", "previous")
METRICS = "result votes density peers automatic trigger wider".split()


def render(folder=OUT):
    records = read("pairs", folder)
    ids = {r[k] for r in records for k in ("a", "b")}
    people = {p["master_id"]: [p[k] for k in ("area", "country", "locality", "full_date", "basis", "doi")]
              for p in read("people", folder) if p["master_id"] in ids}
    # Coordinates and the assay records stay in the research tables.
    keys = FIELDS + [name+"_"+k for name in FITS for k in METRICS]
    values = [[r[k] for k in keys] for r in records]
    counts = next(r for r in read("summary", folder)
                  if (r["panel"], r["group"], r["value"]) == ("all", "panel", "all"))
    evidence = {r["a"]+" "+r["b"]: [r[k] for k in ("overlap", "tv", "window", "rank")]
                for r in read("evidence", folder) if r["panel"] == "all" and r["joint"] == "1"}
    payload = json.dumps(dict(keys=keys, people=people, values=values, counts=counts, evidence=evidence),
                         ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
    return TEMPLATE.read_text(encoding="utf-8").replace("__DATA__", payload)


if __name__ == "__main__":
    (OUT / "explorer.html").write_text(render(), encoding="utf-8")
