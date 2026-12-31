"""Render the accuracy comparison and a public burial example from the compact tables."""
from collections import Counter
from pathlib import Path
import csv

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import numpy as np

BASE = Path(__file__).resolve().parent
OUT = BASE/"figures"
INK, GRAY, TEAL, ORANGE = "#172f42", "#496277", "#006e67", "#ac441e"
GRID, LIGHT = "#d7e1e7", "#eef4f6"
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
                     "axes.labelcolor": GRAY, "xtick.color": GRAY, "ytick.color": GRAY,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": GRID, "pdf.fonttype": 42})


def read(name, folder=BASE/"outputs"):
    with (folder/(name+".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def title(fig, text, subtitle):
    fig.text(.04, .932, text, size=19, weight="bold")
    fig.text(.04, .88, subtitle, size=11.6, color=GRAY)


def export(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT/(name+".png"), dpi=140)
    fig.savefig(OUT/(name+".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def performance():
    scores = {r["comparison"]: r for r in read("rankings") if r["predictors"] == "average"}
    main = scores["main"]
    main["peak_accuracy"], = [r["peak_accuracy"] for r in read("labels", BASE)
                              if r["comparison"] == "main" and r["predictors"] == "average"]
    decision, = read("decision")
    fig = plt.figure(figsize=(12, 6.7))
    title(fig, "What did mini-Y histories add to the ranking?",
          f"For {float(main['queries']):.0f} later people, which of two earlier people was genetically closer on a separate set of markers?")
    fig.text(.04, .78, "A    Correct orderings", weight="bold", size=13)
    fig.text(.56, .78, "B    Gain over the full baseline", weight="bold", size=13)
    ax = fig.add_axes([.242, .235, .244, .49])
    ax.set_xlim(45, 101)
    ax.set_ylim(-.55, 5.8)
    ax.axvline(50, color=GRAY, ls=(0, (2, 3)), lw=1)
    series = [("peak_accuracy", "Peak labels alone"), ("raw_profile", "Mini-Y histories alone"),
              ("ancestry", "Genome-wide ancestry"),
              ("variants", "+ individual variants"), ("baseline", "+ peak regions (baseline)"),
              ("history", "+ mini-Y histories")]
    for y, (key, label) in zip((5.25, 4.25, 3, 2, 1, 0), series):
        c = TEAL if key in ("peak_accuracy", "raw_profile") else ORANGE if key == "history" else INK
        value = float(main[key])*100
        ax.text(-.055, y, label, ha="right", va="center", color=c, transform=ax.get_yaxis_transform(), size=10.6)
        ax.hlines(y, 50, value, lw=3, color=c)
        ax.plot(value, y, "o", color=c, ms=8)
        ax.text(value+2.4, y, f"{value:.2f}%", color=c, weight="bold", va="center", size=10.5)
    ax.set_xticks([50, 60, 70, 80, 90])
    ax.set_yticks([])
    ax.set_xlabel("Weighted accuracy (%)", labelpad=8)
    right = fig.add_axes([.60, .235, .354, .49])
    null = np.array([float(r["gain"])*100 for r in read("permutations")])
    right.hist(null, bins=24, color="#87aaa9", edgecolor="white", linewidth=.6)
    right.set_axisbelow(True)
    right.grid(axis="y", color=GRID, linewidth=.7)
    observed = float(main["gain"])*100
    right.axvline(observed, color=ORANGE, lw=2)
    right.set_ylim(0, right.get_ylim()[1]*1.19)
    right.text(observed+.009, .93, f"Observed\n{observed:+.3f} points", color=ORANGE, weight="bold",
               transform=right.get_xaxis_transform(), va="top", size=10)
    right.text(.02, .93, f"{len(null)} shuffles\np = {float(decision['upper_tail']):.3f}",
               transform=right.transAxes, va="top", color=GRAY, size=10, bbox=dict(fc="white", ec="none", pad=2))
    right.set_ylabel("Shuffles", labelpad=4)
    right.set_xlabel("Change in accuracy (percentage points)", labelpad=8)
    right.tick_params(axis="y", length=0)
    fig.text(.04, .092, "All pairs had at least 500 years between birth intervals and no common mini-Y call. Chance ordering gives 50%.", size=10.6)
    fig.text(.04, .049, "Each shuffle reassigned histories within peak regions. The prespecified minimum gain of 1 percentage point lies beyond the plot.",
             color=GRAY, size=10.2)
    export(fig, "ranking")


def example():
    case, = [r for r in read("roster") if r["role"] == "evaluation" and r["calls"] == "10"]
    states = {r["state"]: r for r in read("states")}
    labels = {"East_SE_Asia": "East or Southeast Asia", "Americas": "Americas",
              "Oceania_Pacific_ISEA": "Oceania and island SE Asia"}
    periods = ["before_-3000", "-3000_-1001", "-1000_-1", "0_999", "1000_onwards"]
    titles = ["Before\n−3000", "−3000 to\n−1001", "−1000 to\n−1", "0 to 999", "1000\nonward"]
    keys = sorted(case["observed_states"].split(","),
                  key=lambda k: (list(labels).index(states[k]["peak"]), int(states[k]["chrom"])))
    contents = {(r["state"], r["period"]): r for r in read("histories")
                if r["scale"] == "country_time" and r["place"] == "China"}
    mass = np.array([[float(contents[k, t]["mass"])*100 for t in periods] for k in keys])
    count = Counter(states[k]["chrom"] for k in keys)
    wide = [1/(len(count)*count[states[k]["chrom"]]) for k in keys]
    combined = np.array(wide) @ mass
    fig = plt.figure(figsize=(11.7, 7.7))
    title(fig, "Ten mini-Ys from one burial in Liaoning, China",
          f"Sample {case['master']}   /   Eight chromosomes   /   Profile weights for five of the 96 country and period combinations")
    ax = fig.add_axes([.045, .169, .91, .594])
    ax.set_xlim(-3.8, 5)
    ax.set_ylim(11.5, -.15)
    ax.set_axis_off()
    cm = LinearSegmentedColormap.from_list("mass", ["#f4f6f7", "#a6d6cd", "#147c78", "#074745"])
    def tag(x, y, text, **kwargs):
        ax.text(x, y, text, va="center", clip_on=False, **kwargs)
    tag(-3.75, -.65, "Peak region in the catalog", size=10.5, weight="bold")
    tag(-.66, -.65, "Chr.", ha="center", size=10.5, weight="bold")
    for c, (t, label) in enumerate(zip(periods, titles)):
        tag(c+.5, -.76, label, ha="center", size=10.7, weight="bold")
        tag(c+.5, -.06, "n = "+contents[keys[0], t]["sample"], ha="center", size=9.5, color=GRAY)
    last = None
    for r, k in enumerate(keys+[None]):
        y = r+.61 if k else 10.96
        if k:
            peak = states[k]["peak"]
            if peak != last:
                tag(-3.75, y, labels[peak], weight="bold", size=10.7)
                if last:
                    ax.hlines(y-.5, -3.75, 0, color=GRID, lw=1)
            last = peak
            tag(-.66, y, states[k]["chrom"], ha="center", color=GRAY)
            values = mass[r]
        else:
            tag(-3.75, y, "Combined personal profile", weight="bold", size=11)
            values = combined
        for c, v in enumerate(values):
            ax.add_patch(Rectangle((c+.01, y-.48), .98, .96, color=cm(min(1.0, v/17)), ec="none"))
            tag(c+.5, y, f"{v:.1f}%", color="white" if v > 9.3 else INK,
                weight="bold" if not k else "normal", ha="center", size=10.6)
    fig.text(.045, .096, "Columns show China by astronomical year, including year zero. Each sample size counts people in the history group.",
             size=10.7)
    fig.text(.045, .057, "The combined profile gives equal weight to each chromosome. These weights describe the archive and do not estimate ancestry fractions.",
             size=10.1, color=GRAY)
    export(fig, "liaoning")


if __name__ == "__main__":
    performance()
    example()
