"""Regenerate the four figures from the published numerical tables."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ink = "#162e42"
teal = "#116f71"
red = "#ad4626"
pale = "#e6eff0"
gray = "#486377"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "font.family": "DejaVu Sans",
        "xtick.color": gray,
        "ytick.color": ink,
        "font.size": 11,
    }
)


def data(n, name, **filters):
    f = next(ROOT.glob(f"{n}_*")) / "outputs" / (name + ".tsv")
    with f.open() as h:
        return [
            r for r in csv.DictReader(h, delimiter="\t") if all(r[k] == str(v) for k, v in filters.items())
        ]


def panel(n, title, note, left=0.24):
    fig = plt.figure(figsize=(10, 4.7), facecolor="white")
    fig.text(0.045, 0.90, f"{n}    /    {title}", size=16, weight="bold")
    fig.text(0.045, 0.824, note, color=gray, size=11.5)
    ax = fig.add_axes([left, 0.205, 0.93 - left, 0.538])
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=7)
    return fig, ax


def done(fig, n, note):
    fig.text(0.045, 0.041, note, color=gray, size=10)
    folder = next(ROOT.glob(f"{n}_*")) / "figures"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / "results.png", dpi=165)
    plt.close(fig)


def bars(ax, names, values, colors, maximum, step):
    pos = np.arange(len(names))
    ax.barh(pos, values, height=0.55, color=colors)
    ax.set_yticks(pos, labels=names)
    ax.set_xticks(np.arange(0, maximum + 0.01, step))
    ax.set_xlim(0, maximum * 1.035)
    ax.grid(axis="x", c=pale)
    ax.invert_yaxis()
    for x, y in zip(values, pos):
        ax.text(x + 0.014 * maximum, y, str(x), va="center", weight="bold")


if __name__ == "__main__":
    q = data(77, "quartets")
    err = 100 * (
        np.array([float(r["mse"]) for r in q])
        / float(data(77, "tuning", model="adjusted", terms="additive")[0]["mse"])
        - 1
    )
    fig, ax = panel(
        77,
        "How distinctive was the quartet on 5, 6, 7 and 12?",
        "Extra prediction error relative to individual markers and coverage, in percent. Lower is better.",
        0.10,
    )
    ax.hist(err, bins=38, color=teal, edgecolor="white")
    ax.set_ylabel("Quartets", labelpad=8)
    ax.axvline(err[0], lw=2.4, color=red)
    ax.text(err[0] + 0.018, ax.get_ylim()[1] * 0.86, "5, 6, 7, 12", weight="bold", color=red)
    ax.grid(axis="y", c=pale)
    rank = 1 + (err < err[0]).sum()
    done(
        fig,
        77,
        f"Rank {rank:,} of {len(q):,} in discovery data. The comparison used 115 people in 59 site groups and omitted each group in turn.",
    )
    fig, ax = panel(
        78,
        "Two contacts can look like one line of descent",
        "How often the grouped model chose the intermediate community in 512 histories of each kind.",
        0.30,
    )
    f = data(78, "forced", contrast="europe", gap=20, view="sparse8", method="grouped")[0]
    t = data(78, "operating", contrast="europe", gap=20, view="sparse8", method="grouped")[0]
    bars(
        ax,
        [
            "Connected, forced choice",
            "Interrupted, forced choice",
            "Connected, can abstain",
            "Interrupted, can abstain",
        ],
        [int(f["through"]), int(f["broken"]), int(t["correct"]), int(t["broken"])],
        [teal, red] * 2,
        512,
        128,
    )
    done(
        fig,
        78,
        "Eight people per population, 20 generations per step. Separate families account for the two interrupted contacts.",
    )
    fig, ax = panel(
        79,
        "Which parent connects a grandparent to a child?",
        "Correct choices in 512 simulated families. A missed or uncertain choice counts against recovery.",
        0.295,
    )
    tab = {r["method"]: int(r["correct"]) for r in data(79, "benchmark", mask="measured", trial="local")}
    bars(
        ax,
        [
            "Genome-wide sharing",
            "Outside focal regions",
            "Combined predictors",
            "With grouped score",
            "Grouped score alone",
        ],
        [tab[k] for k in ["genome", "outside", "ordinary", "augmented", "two_sides"]],
        [ink, gray, gray, teal, teal],
        512,
        128,
    )
    done(
        fig,
        79,
        "Ancient coverage masks, with founders from the same European donor pool. No historical pedigree contributed a test answer.",
    )
    fig, ax = panel(
        80,
        "Historical candidates depend on the calendar boundaries",
        "Endpoint pairs with two possible intermediate communities after sample and site checks.",
        0.35,
    )
    rows = data(80, "layouts")
    bars(
        ax,
        [
            "Original boundaries",
            "Shifted by 250 years",
            "Original, all family links",
            "Shifted, all family links",
        ],
        [int(rows[j]["rivals"]) for j in [0, 1, 4, 5]],
        [ink, teal, ink, teal],
        225,
        50,
    )
    done(
        fig,
        80,
        "These counts are upper bounds. Several pairs reuse sites. The analysis never ranked the historical communities.",
    )
