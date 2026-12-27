"""Plot the raw, fixed-orientation copy profiles and transversion counts."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT, FIG = ROOT / "outputs", ROOT / "figures"
INK = "#152b42"
MUTED = "#4a6175"
BLUE, RED = "#006890", "#ad4717"
GREEN = "#17634c"
LINE = "#ccd7df"


def table(name):
    with (OUT / ("p2_" + name + ".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
                         "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                         "pdf.fonttype": 42})
    fig = plt.figure(figsize=(13, 9.7))
    fig.text(.062, .955, "Does one modern chromosome copy fit the ancient reads?",
             weight="bold", size=20, va="top")
    fig.text(.062, .905, "Each curve follows one copy across the entire interval. A lower mismatch rate means a closer fit.",
             size=12, color=MUTED)
    legend = [Line2D([], [], color=color, marker=marker, lw=2, markersize=6, label=name)
              for name, color, marker in [("Phased with the 1000 Genomes reference", BLUE, "o"),
                                           ("Phased with 3,121 modern genomes alone", RED, "s")]]
    legend.append(Line2D([], [], color=GREEN, lw=3, label="Segment called by ancIBD"))
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(.056, .886), ncol=3,
               frameon=False, handlelength=2.3, handletextpad=.75, columnspacing=2.0, fontsize=10)
    fig.text(.062, .813, "Mismatch at sites where the modern copies differ", size=11, weight="bold")
    fig.text(.735, .813, "Transversion differences", size=11, weight="bold")
    fig.text(.062, .790, "Variants with reads and both phase estimates, by position in megabases", color=MUTED, size=9)
    fig.text(.735, .790, "Whole interval, excluding flanks", color=MUTED, size=9)
    overlaps = {r["modern"]: r for r in table("overlaps")}
    for row, hit in enumerate(table("loci")):
        bottom = .594 - .221*row
        target = hit["target"]
        bits = [b for b in table("bins") if b["target"] == target]
        lo, hi = float(hit["lo_bp"])/1e6, float(hit["hi_bp"])/1e6
        region = "Huaqiao NL26 and Miao" if hit["chrom"] == "20" else "Sambaqui do Limão EPS001 and Maya"
        label = f"{region} {target.split('.')[0]}    ·    Chromosome {hit['chrom']}    ·    {lo:.2f}–{hi:.2f} Mb"
        fig.text(.062, bottom+.148, label, weight="bold", size=10.3)
        ax = fig.add_axes([.091, bottom, .59, .128])
        for a, b in ((lo-3, lo), (hi, hi+3)):
            ax.axvspan(a, b, color="#edf1f5", lw=0, zorder=0)
        for x in (lo, hi):
            ax.axvline(x, color="#92a3af", lw=.85, zorder=1)
        ax.axhline(.5, color="#92a3af", lw=.8, ls="--", zorder=1)
        for name, color, marker, shift in (("ref", BLUE, "o", -.05), ("core", RED, "s", .05)):
            mid = [(int(b["start"])+int(b["end"]))/2e6 + shift for b in bits]
            y = [int(b[name+"_mismatch"])/int(b["het"]) if int(b["het"]) else np.nan for b in bits]
            ax.plot(mid, y, marker=marker, lw=1.85, markersize=5, color=color, mec="white", mew=.65)
            few = np.array([0 < int(b["het"]) < 10 for b in bits])
            ax.plot(np.array(mid)[few], np.array(y)[few], ls="none", marker=marker, markersize=5,
                    markerfacecolor="white", markeredgecolor=color, markeredgewidth=1.1)
        ax.set_xlim(lo-3, hi+3)
        ax.set_ylim(-.04, 1.15)
        call = overlaps[target]
        if int(call["overlap_bp"]):
            span = [int(call[k])/1e6 for k in ("call_lo", "call_hi")]
            ax.plot(span, [1.109, 1.109], lw=3, color=GREEN, solid_capstyle="butt")
            msg = f'{float(call["call_cm"]):.2f} cM'
        else:
            msg = "No overlap"
        ax.text(hi+1.5, 1.105, msg, va="center", ha="center", fontsize=8, color=GREEN, weight="bold")
        ax.set_yticks([0, .5, 1])
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(LINE)
        ax.tick_params(axis="both", length=0, pad=5, labelsize=9)
        trans = [("Copies agree", INK, "tv_opp", "tv_hom"),
                 ("Differ · reference", BLUE, "ref_tv_best", "tv_het"),
                 ("Differ · study only", RED, "core_tv_best", "tv_het")]
        for j, (name, color, num, den) in enumerate(trans):
            y0 = bottom+.109-.044*j
            fig.text(.735, y0, name, color=color, size=10)
            fig.text(.945, y0, f"{hit[num]} / {hit[den]}", color=color, size=11, ha="right", weight="bold")
        fig.add_artist(Line2D([.062, .945], [bottom-.039]*2, color=LINE, linewidth=.85, transform=fig.transFigure))
    fig.text(.062, .083, "Gray areas mark the 3 Mb flanks. Each point covers up to 1 Mb. Open markers show fewer than ten sites. A gap means no sites.",
             color=MUTED, size=9.5)
    fig.text(.062, .059, "Where the copies differ, each method selects the better copy using transversions across the full candidate interval.",
             color=MUTED, size=9.5)
    fig.text(.062, .035, "Phase errors can change which copy appears closer. The curves cannot identify a crossover in a particular generation.",
             color=MUTED, size=9.5)
    FIG.mkdir(exist_ok=True)
    for fmt in ("png", "pdf"):
        fig.savefig(FIG / f"study70_reads_and_phase.{fmt}", dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    main()
