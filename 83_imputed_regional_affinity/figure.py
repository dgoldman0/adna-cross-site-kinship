"""Render the comparison grid with embedded regional predictions and no external assets."""

import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
ORDER = ["france", "germany", "hungary", "italy", "poland", "ukraine", "united_kingdom"]
TITLES = {
    "available": "Recorded alleles at shared sites",
    "matched": "Imputed frequencies at shared sites",
    "freq": "Common marker frequencies",
    "weighted": "Separate weights for rare frequencies",
    "hybrid": "Imputed common and observed rare alleles",
    "rare": "Rare marker frequencies alone",
    "linked": "Frequencies plus short linked pairs",
    "unphased": "Pairs with phase information removed",
    "corrected": "Pairs after subtracting shuffled covariance",
    "shuffle": "Frequencies plus pairs after shuffling",
    "only": "Short linked pairs alone",
    "long": "Frequencies plus longer pairs",
    "separate": "Common and rare pairs fitted separately",
    "expanded": "Imputed frequencies plus nearby observations",
}


def load(name):
    with (OUT / f"{name}.tsv").open() as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["areas"] == "7"]


def key(label, arm):
    return {
        "shuffle": "shuffle_linked" if arm == "include" else "omit_shuffle_linked",
        "long": f"long_{arm}_linked",
        "separate": f"joint_{arm}_separate",
        "available": "available",
    }.get(label, arm + "_" + label)


def matrix(rows):
    a = {r["early"]: list(map(float, r["later_scores"].split(","))) for r in rows}
    assert set(a) == set(ORDER) and all(len(m) == 7 for m in a.values())
    return [a[k] for k in ORDER]


def build():
    preds = load("predictions")
    scores = {
        r["prediction"]: float(r["agree"])
        for r in load("metrics")
        if r["omitted"] == "none"
    }
    data = {
        "truth": matrix([r for r in load("raw") if r["set"] == "all"]),
        "methods": {},
    }
    for k, title in TITLES.items():
        keys = [key(k, arm) for arm in ("include", "omit")]
        if k in ("weighted", "rare", "hybrid"):
            weights = load("weights")
            preds.extend(r for r in weights if r["prediction"] in keys)
            for v in keys:
                scores[v] = sum(
                    float(r["agree"]) for r in weights if r["prediction"] == v
                )
        data["methods"][k] = {
            "title": title,
            "n": [scores[v] for v in keys],
            "ranks": [matrix([r for r in preds if r["prediction"] == v]) for v in keys],
        }
    html = (HERE / "template.html").read_text()
    assert html.count("/*DATA*/") == 1
    return html.replace("/*DATA*/", json.dumps(data, separators=(",", ":")))


if __name__ == "__main__":
    dest = HERE / "figures/regions.html"
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(build())
