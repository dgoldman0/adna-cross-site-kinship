"""Draw the historical exchange comparison and exposure to repeated matches."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

from records_io import read

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
INK = "#193447"
ACTIVE = "#006C67"
PEER = "#AD4B23"
MUTE = "#526576"
RULE = "#DBE4E9"


def main():
    plt.rcParams.update(
        {
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": MUTE,
            "ytick.color": MUTE,
            "font.size": 11,
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
        }
    )
    fig = plt.figure(figsize=(12, 5.4), facecolor="white")
    left = fig.add_axes((0.215, 0.158, 0.295, 0.63))
    right = fig.add_axes((0.637, 0.158, 0.335, 0.63))
    fig.text(0.027, 0.91, "Pass rate for the historical comparison", fontsize=15, weight="bold")
    fig.text(0.579, 0.91, "Repeated leads by intermediate", fontsize=15, weight="bold")
    fig.text(0.579, 0.841, "Each point represents an Akbari individual.", color=MUTE)
    fig.legend(
        [
            Line2D([], [], marker=m, c=c, linestyle="", ms=8)
            for m, c in [("o", ACTIVE), ("D", PEER)]
        ],
        ["Original match", "Mean of 39 reassignments"],
        fontsize=10.5,
        loc="center left",
        bbox_to_anchor=(0.018, 0.852),
        frameon=False,
        ncol=2,
        handletextpad=0.4,
        columnspacing=1.4,
    )
    fig.add_artist(Line2D([0.545, 0.545], [0.07, 0.941], lw=1, c=RULE, transform=fig.transFigure))
    data = {
        r["subset"]: r
        for r in read(OUT / "controls.tsv")
        if r["control"] == "neighbors" and r["filter"] == "passed"
    }
    labels = [
        ("all", "All comparisons"),
        ("original", "Original panels"),
        ("restored", "Restored Behar"),
        ("additional", "Gladstein–Hammer"),
        ("same", "Same region"),
        ("different", "Different regions"),
    ]
    left.set(xlim=(0, 2.07), ylim=(-0.57, 5.83), yticks=[], xticks=[0, 0.5, 1, 1.5, 2])
    left.grid(axis="x", color=RULE, lw=0.8)
    left.set_axisbelow(True)
    left.set_xlabel("Percent passing", labelpad=8)
    for y, (key, label) in zip([5.3, 4, 3, 2, 0.9, 0], labels):
        row = data[key]
        a, b = 100 * float(row["average"]), 100 * float(row["observed"])
        left.text(
            -0.085, y, label, va="center", ha="right", weight="bold" if key == "all" else "normal"
        )
        left.plot([a, b], [y, y], lw=2.6, c="#B9CCD5", zorder=1)
        for x, c, m, off, align in [
            (a, PEER, "D", -0.078, "right"),
            (b, ACTIVE, "o", 0.078, "left"),
        ]:
            left.scatter(x, y, c=c, marker=m, s=62, zorder=3)
            left.text(
                x + off,
                y,
                f"{x:.2f}",
                color=c,
                ha=align,
                va="center",
                fontsize=10,
                bbox={"pad": 0.3, "facecolor": "white", "edgecolor": "none"},
            )
    for y in [4.65, 1.45]:
        left.axhline(y, xmin=-0.6, xmax=1.02, color=RULE, lw=0.9, clip_on=False)
    rows = [r for r in read(OUT / "intermediates.tsv") if int(r["opportunities"])]
    right.set(xscale="log", xlim=(0.8, 2700), ylim=(-1.8, 40), yticks=[0, 10, 20, 30, 40])
    right.set_xticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
    right.set_xlabel("Opportunities for a repeat (log scale)", labelpad=8)
    right.set_ylabel("Repeated leads", labelpad=6)
    right.xaxis.set_minor_locator(NullLocator())
    right.grid(color=RULE, lw=0.8)
    right.set_axisbelow(True)
    right.scatter(
        [int(r["opportunities"]) for r in rows],
        [int(r["observed"]) for r in rows],
        color=INK,
        s=16,
        alpha=0.32,
        linewidths=0,
    )
    for r, (dx, dy) in zip(rows, [(-11, -3), (-10, 11), (-10, -13)]):
        x, y = int(r["opportunities"]), int(r["observed"])
        right.scatter(x, y, c=ACTIVE, s=60, edgecolors="white", linewidths=0.8)
        right.annotate(
            r["intermediate"].split(".")[0],
            (x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            ha="right",
            va="center",
            color=ACTIVE,
            fontsize=10.5,
            weight="bold",
        )
    for ax in [left, right]:
        ax.tick_params(length=0, pad=6)
    fig.savefig(HERE / "comparison.png", dpi=150)


if __name__ == "__main__":
    main()
