"""Draw the two questions separately. All estimates come from the verified tables."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
INK, BODY, PALE = "#172f45", "#41576b", "#e2e8eb"
TEAL, ORANGE = "#006d6c", "#a04219"
BANDS = ["500-1999", "2000-4999", "5000+"]
LABELS = ["500–1,999", "2,000–4,999", "5,000 or more"]


def read(table):
    with (ROOT / "outputs" / f"{table}.tsv").open(encoding="utf8") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def main():
    mpl.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": BODY,
                         "xtick.color": BODY, "ytick.color": INK, "font.family": "DejaVu Sans",
                         "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.left": False,
                         "axes.spines.bottom": False, "axes.spines.right": False})
    data = {(r["band"],r["question"],r["method"]): r for r in read("summary")}
    tests = [r for r in read("markers") if r["method"] == "pattern" and r["p"] != "NA"]
    count = len(read("patterns"))
    fig = plt.figure(figsize=(12, 6.1), facecolor="white")
    fig.text(.036,.916, "How long does a mini-Y predict agreement in nearby DNA?",
             fontsize=20, weight="bold")
    fig.text(.037,.848, "Minimum separation between carriers’ birth intervals, in years",
             fontsize=12, color=BODY)
    ax = fig.add_axes([.193,.286,.414,.407])
    right = fig.add_axes([.698,.286,.267,.407])
    fig.text(.037,.748, "Extra agreement near the pattern", fontsize=13, weight="bold")
    fig.text(.698,.748, "Individual patterns tested", fontsize=13, weight="bold")
    for a in (ax,right):
        a.set_ylim(-.55,2.55)
        a.tick_params(length=0,pad=7)
        a.set_yticks([2,1,0])
    ax.set_yticklabels(LABELS)
    right.set_yticklabels([])
    ax.set_xlim(-1.05,1.32)
    ax.set_xticks([-1,-.5,0,.5,1])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:+g}" if x else "0"))
    ax.grid(axis="x", color=PALE)
    ax.axvline(0, color=BODY, lw=1.15)
    ax.set_xlabel("Difference in percentage points",labelpad=12)
    right.set_xlim(0,count)
    right.set_xticks([])
    for b,y in zip(BANDS,[2,1,0]):
        r = data[b,"excess","pattern"]
        x, limit = 100*float(r["estimate"]), 100*float(r["lower"])
        ax.plot([limit,x],[y,y],color=TEAL,lw=2.7)
        ax.plot(limit,y,"|",color=TEAL,markersize=14,mew=2)
        ax.scatter(x,y,color=TEAL,s=83,zorder=3)
        ax.text(x+.08,y,f"{x:+.2f}",color=TEAL,va="center",weight="bold")
        n = sum(r["band"]==b for r in tests)
        passed = sum(r["band"]==b and r["status"]=="supported" for r in tests)
        right.barh(y,count,height=.22,color=PALE)
        right.barh(y,n,height=.22,color=ORANGE)
        right.text(0,y+.21,f"{n} of {count} testable",fontsize=10.7,color=BODY,va="bottom")
        right.text(count,y+.21,f"{passed} passed",ha="right",fontsize=10.7,va="bottom",weight="bold")
    fig.add_artist(Line2D([.037,.966],[.144,.144],transform=fig.transFigure,lw=1,color=PALE))
    fig.text(.037,.09, "Dots show nearby agreement adjusted for matched people and distant positions. Lines reach the adjusted one-sided lower bound.",fontsize=10.2,color=BODY)
    fig.text(.037,.046, "Individual tests required 18 carriers and 20 usable comparisons. The averages include patterns with fewer observations.",fontsize=10.2,color=BODY)
    dest = ROOT / "figures"
    dest.mkdir(exist_ok=True)
    fig.savefig(dest/"time_depth.png",dpi=160)
    fig.savefig(dest/"time_depth.pdf",metadata={"CreationDate":None, "ModDate":None})
    plt.close(fig)


if __name__ == "__main__":
    main()
