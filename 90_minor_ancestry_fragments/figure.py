"""Compare the opportunity to pool weak observations and the gain when doing so."""
import csv
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
INK, SECOND, PALE, DARK = "#122f43", "#476476", "#e4edf1", "#36536b"
TEAL, AMBER = "#007369", "#a4441d"
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "pdf.fonttype": 42,
                     "text.color": INK, "xtick.color": SECOND, "axes.labelcolor": SECOND,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": PALE})


def records(path):
    with (ROOT/path).open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def plot():
    coverage = {(r["panel"], r["fraction"]): r for r in records("outputs/coverage.tsv") if r["pair"] == "all"}
    intervals = {(r["panel"], r["fraction"]): r for r in records("checks/uncertainty.tsv")}
    f = plt.figure(figsize=(13.2, 7.1))
    f.text(.041, .919, "When can several weak fragments identify a source?", weight="bold", size=20)
    f.text(.041, .858, "For each of 403 donors, the scorer knew the fragment locations and chose between two source groups.",
           size=12.2, color=SECOND)
    f.text(.041, .745, "A   Placements with weak clues on 3+ chromosomes", size=12.4, weight="bold")
    f.text(.553, .745, "B   Gain over the strongest single weak clue", size=12.4, weight="bold")
    f.text(.041, .696, "51,584 placements per ancestry share", color=SECOND, size=10.7)
    f.text(.553, .696, "Difference in accuracy, with 95% site bootstrap intervals", color=SECOND, size=10.7)
    a = f.add_axes([.04, .29, .469, .34], frameon=False)
    a.set_axis_off()
    a.set_xlim(0, 1)
    a.set_ylim(-.5, 3.85)
    parts = [("regional", "93 regional mini-Ys", INK), ("all_clusters", "3,131 rare clusters", AMBER),
             ("common", "Common variants", TEAL)]
    cols = [("0.02", "2%"), ("0.05", "5%"), ("0.1", "10%")]
    for x, label in zip((.005, .57, .774, .982), ("Donor signal", "2%", "5%", "10%")):
        a.text(x, 3.32, label, ha="right" if x > .5 else "left", va="center", weight="bold", color=SECOND)
    for i, (key, name, color) in enumerate(parts):
        y = 2.25-1.06*i
        if not i:
            a.add_patch(Rectangle((0, y-.49), 1, .98, color="#eaf0f4", ec="none"))
        a.text(.005, y, name, color=color, weight="bold", size=10.8, va="center")
        for x, (frac, _) in zip((.57, .774, .982), cols):
            count = int(coverage[key, frac]["weak_three_plus"])
            a.text(x, y, f"{count:,}", ha="right", va="center", size=12, color=color, weight="bold")
    f.text(.041, .235, "The regional mini-Ys were too sparse to estimate a reliable gain.",
           size=10.5, color=DARK)
    b = f.add_axes([.659, .30, .24, .333])
    b.set_xlim(-7.1, 5.5)
    b.set_ylim(-.54, 5.85)
    b.set_xticks([-6, -4, -2, 0, 2, 4])
    b.set_yticks([])
    b.set_axisbelow(True)
    b.grid(axis="x", color=PALE, lw=.9)
    b.axvline(0, color=SECOND, lw=1.2)
    for j, (key, name, color) in enumerate(parts[1:]):
        for i, (frac, label) in enumerate(cols):
            y = 5.38-3.34*j-i
            r = intervals[key, frac]
            est, lo, hi = [100*float(r[k]) for k in ("gain", "low", "high")]
            b.plot([lo, hi], [y, y], color=color, lw=2.2)
            b.scatter([est], [y], s=59, color=color, ec="white", zorder=4)
            b.text(-.057, y, label, ha="right", va="center", transform=b.get_yaxis_transform(), color=SECOND, size=10.3)
            if i == 1:
                b.text(-.222, y, ("Rare\nclusters" if not j else "Common\nvariants"), color=color,
                       size=10.2, weight="bold", ha="right", va="center", transform=b.get_yaxis_transform())
            b.text(1.04, y, f"{est:+.2f}", va="center", color=color, size=10.6,
                   weight="bold", transform=b.get_yaxis_transform())
    b.set_xlabel("Percentage points", size=10.5)
    f.text(.041, .114, "Each placement used the donor’s recorded observations. Strong clues were set aside. Only chromosomes with weak evidence contributed.",
           size=10.4, color=INK)
    f.text(.041, .061, "Each donor contributed 128 placements per share. The intervals keep repeats together and condition on the sampled source groups.",
           size=10.4, color=SECOND)
    dest = ROOT/"figures"
    dest.mkdir(exist_ok=True)
    f.savefig(dest/"fragments.pdf", metadata={"CreationDate": None, "ModDate": None})
    f.savefig(dest/"fragments.png", dpi=145)
    plt.close(f)


if __name__ == "__main__":
    plot()
