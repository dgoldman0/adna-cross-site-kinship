"""Draw Study 76 from the compact trajectory and decision tables."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
INK, MUTED, GREEN, RUST, BLUE = "#172f3b", "#516672", "#00786d", "#bd5526", "#395da3"
LIGHT = "#dce5e7"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.2, "text.color": INK,
                     "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                     "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.spines.bottom": False})


def read(name):
    with (ROOT / "outputs" / (name+".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


curves = {(r["arm"], int(r["generation"])): r for r in read("trajectory")
          if r["group"] == "all" and r["contrast"] == "wide"}
rates = {(r["arm"], r["view"], r["method"]): r for r in read("detection")
         if r["contrast"] == "wide"}
fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.55))
fig.subplots_adjust(left=.084, right=.965, bottom=.171, top=.778, hspace=.85, wspace=.26)
fig.text(.037, .95, "STUDY 76     /     SIMULATED COMMUNITIES", fontsize=10.5, weight="bold", color=GREEN)
fig.text(.037, .898, "What changes when four communities begin to intermarry?",
         fontsize=21, family="DejaVu Serif", weight="bold")
fig.text(.037, .86, "Founders drawn from European and East Asian sources   ·   80 births per generation   ·   256 paired trials",
         fontsize=11, color=MUTED)


def title(ax, label, sub):
    ax.text(0, 1.177, label, transform=ax.transAxes, fontsize=12.8, weight="bold")
    ax.text(0, 1.06, sub, transform=ax.transAxes, fontsize=10, color=MUTED)
    ax.tick_params(length=0, pad=5)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=LIGHT, lw=.8)


def draw_trajectories(ax, key, low, high, factor):
    x = np.arange(1, 21)
    ax.axvspan(10.5, 20.3, color="#f1f6f5", zorder=-2)
    ax.axvline(10.5, color="#8da3a0", lw=1, ls=":")
    ax.set_xlim(.8, 20.3)
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_ylim(low, high)
    ax.set_xlabel("Generation", labelpad=7)
    for arm, color, style in [("isolated_to_open", GREEN, "-"), ("isolated", RUST, "--")]:
        def column(k):
            return np.array([float(curves[arm, j][k]) for j in x])*factor
        if key == "excess":
            ax.fill_between(x, column("excess_lo"), column("excess_hi"), color=color, alpha=.13, lw=0)
        y = column(key)
        ax.plot(x, y, color=color, lw=2.2, ls=style)
        ax.scatter(20, y[-1], s=27, color=color, zorder=5)
    ax.text(10.8, high-.10*(high-low), "Sites open", color=MUTED, fontsize=9)
    ax.legend([Line2D([], [], lw=2, color=GREEN), Line2D([], [], lw=2, color=RUST, ls="--")],
              ["Open after generation 10", "Remain isolated"], ncol=2, loc="lower center",
              bbox_to_anchor=(.5, -.43), frameon=False, fontsize=9.6)


a,b,c,d = axes.ravel()
title(a, "A   Joint carriage above chance", "Mean pair covariance × 100, in percentage points")
draw_trajectories(a, "excess", -.21, 2.2, 100)
a.axhline(0, c=MUTED, lw=.7)
title(b, "B   Children carrying all four parts", "Mean count per pattern among 80 births")
draw_trajectories(b, "complete", 16, 30, 1)
title(c, "C   Detecting the opening", "Cumulative share of trials with an alert in the sparse sample")
x = [1, 2, 4, 6, 8, 10]
c.axhline(80, ls=":", color=MUTED)
c.text(1.05, 83.5, "80% threshold", color=MUTED, fontsize=9)
for method, label, color, marker in [("ancestry_pc", "Genome-wide ancestry", BLUE, "o"),
                                      ("pattern", "Three patterns", GREEN, "s")]:
    r = rates["isolated_to_open", "sparse", method]
    y = [100*int(r[f"by{j}"])/256 for j in x]
    c.plot(x, y, label=label, color=color, lw=2.3, marker=marker, ms=5)
    c.text(10.24, y[-1], f"{y[-1]:.1f}%", va="center", color=color, weight="bold", fontsize=10)
c.set(xlim=(.8,11.5), ylim=(-4,106), xticks=x, yticks=np.arange(0,101,20))
c.yaxis.set_major_formatter(PercentFormatter(100))
c.set_xlabel("Generations since opening", labelpad=7)
c.legend(loc="lower center", bbox_to_anchor=(.5,-.43), ncol=2, frameon=False, fontsize=9.6)
title(d, "D   Four sites after 20 generations", "Mean pair covariance × 100, split by where children were born")
names = ["Open", "Isolated", "Exchange in\nsite pairs", "Ancestry\nmatching"]
arms = ["open","isolated","exogamy","assortative"]
for offset, col, color, label in [(-.18,"within",GREEN,"Within sites"),(.18,"between",RUST,"Between sites")]:
    ys = [float(curves[arm,20][col])*100 for arm in arms]
    d.bar(np.arange(4)+offset, ys, width=.34, color=color, label=label)
d.set(xticks=range(4), xticklabels=names, ylim=(-.08,1.35), yticks=[0,.3,.6,.9,1.2])
d.axhline(0,c=MUTED,lw=.8)
d.legend(loc="lower center", bbox_to_anchor=(.5,-.43), ncol=2, frameon=False, fontsize=9.6)
fig.text(.037,.048,"Panels A, B and D use all simulated births. Shading around the lines in A gives 95% intervals for the means.",color=MUTED, fontsize=9.8)
fig.text(.037,.025,"Panel C uses cemetery coverage, date uncertainty and one sampled child per sibship. The time of the rule change was supplied.",color=MUTED, fontsize=9.8)
out = ROOT / "figures"
out.mkdir(exist_ok=True)
fig.savefig(out/"community_change.png", dpi=150)
fig.savefig(out/"community_change.pdf", metadata={"CreationDate": None})
