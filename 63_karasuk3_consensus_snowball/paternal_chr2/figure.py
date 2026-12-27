"""Render the registered region and the coverage of the additional check."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle

from cohort import HERE, TARGETS, read

INK = "#142f42"
NOTE = "#445e6d"
BAR = "#bdcdd4"
HIT = "#076961"
AREA = "#edf6f2"
NAMES = ("Krivyansky-9", "Vliněves", "Afanasieva Gora")


def draw():
    tables = HERE / "outputs"
    family = {r["window"]: r for r in read(tables / "marker_availability.tsv") if r["kind"] == "all"}
    contrasts = {(r["window"], r["markers"], r["target"]): r
                 for r in read(tables / "contrasts.tsv") if r["pool"] == "same_assay"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(13, 9.4), facecolor="white")

    def text(x, y, s, size=11, color=INK, bold=False, ha="left"):
        fig.text(x, y, s, size=size, color=color, ha=ha, weight="bold" if bold else "normal",
                 va="center")

    text(.048, .957, "KARASUK-3     /     CHROMOSOME 2", 10, HIT, True)
    text(.954, .957, "FAMILY TRANSMISSION", 10, HIT, True, ha="right")
    text(.046, .91, "Where can the two paternal copies be distinguished?", 21, bold=True)
    text(.048, .867, "The original search covered 96–104 centimorgans (cM). The mother resolved additional sites only in the second half.", 12, NOTE)
    text(.048, .802, "A   Markers in each 2 cM interval", 13, bold=True)
    for loc, color, label in [(.435, BAR, "Father has two different alleles"), (.726, HIT, "New prediction for both sons")]:
        fig.add_artist(Rectangle((loc, .794), .013, .016, color=color, transform=fig.transFigure))
        text(loc + .02, .802, label, 10)
    left, width = .207, .748
    ax = fig.add_axes([left, .595, width, .18])
    ax.axvspan(96, 104, color=AREA, lw=0)
    ax.text(100, 305, "Original interval", ha="center", va="center", fontsize=10.5, color=HIT, weight="bold")
    for x in range(92, 108, 2):
        r = family[f"{x}-{x+2}"]
        for off, field, col in ((.66, "father_het", BAR), (1.34, "both_het", HIT)):
            height = int(r[field])
            ax.bar(x + off, height, .6, color=col, zorder=3)
            ax.text(x + off, height + 6, str(height), ha="center", va="bottom", fontsize=10.5,
                    color=HIT if col == HIT else NOTE, weight="bold" if col == HIT else "normal")
    ax.set(xlim=(92, 108), ylim=(0, 352), xticks=range(92, 109, 2), yticks=[0, 100, 200, 300])
    ax.tick_params(length=0, colors=NOTE, labelsize=10, pad=6)
    ax.grid(axis="y", lw=.65, color="#d8e1e3")
    ax.spines[:].set_visible(False)
    ax.spines["bottom"].set_visible(True)
    ax.spines["bottom"].set_color(BAR)
    text(.048, .679, "Marker count", 11, NOTE)
    text(.048, .536, "B   Agreement at all sites with the same inferred paternal allele in both sons", 13, bold=True)
    text(.048, .501, "Values show each person's advantage over matched peers in percentage points. These sites reuse the original search data.", 11, NOTE)
    ax = fig.add_axes([left, .343, width, .13])
    scale = TwoSlopeNorm(vmin=-14, vcenter=0, vmax=14)
    colors = LinearSegmentedColormap.from_list("contrast", ["#a34229", "#f3f3f2", "#075969"])
    for i, t in enumerate(TARGETS):
        for x in range(92, 108, 2):
            val = float(contrasts[(f"{x}-{x+2}", "shared", t)]["difference"]) * 100
            ax.add_patch(Rectangle((x, 2 - i), 2, 1, color=colors(scale(val)), linewidth=0))
            ax.text(x + 1, 2.5 - i, f"{val:+.1f}".replace("-", "−"), ha="center", va="center",
                    color="white" if abs(val) > 8 else INK, weight="bold", size=11)
    for x in range(94, 108, 2):
        ax.axvline(x, lw=2, color="white")
    for y in [1, 2]:
        ax.axhline(y, lw=2, color="white")
    ax.add_patch(Rectangle((96, 0), 8, 3, fill=False, edgecolor=INK, linewidth=1.6,
                           zorder=4, clip_on=False))
    ax.set(xlim=(92, 108), ylim=(0, 3), xticks=range(92, 109, 2), yticks=[2.5, 1.5, .5],
           yticklabels=NAMES, xlabel="Chromosome 2 position (cM)")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=INK, pad=7)
    ax.tick_params(axis="x", labelsize=10, colors=NOTE)
    ax.xaxis.label.set_color(NOTE)
    text(.048, .234, "C   New predictions within 96–104 cM", 13, bold=True)
    text(.048, .197, "Of 58 sites, 14 fell in 100–102 cM and 44 in 102–104 cM. Counts below use each person's observed sites.", 11, NOTE)
    for i, (t, name) in enumerate(zip(TARGETS, NAMES)):
        r = contrasts[("96-104", "primary", t)]
        x = .048 + .317 * i
        text(x, .149, name, 11.5, INK, True)
        text(x, .116, f'{r["matches"]} of {r["calls"]} agree', 14, HIT, True)
        text(x + .15, .116, "Sparse" if r["criterion"] == "sparse" else "Below criterion", 10, NOTE)
    fig.add_artist(plt.Line2D([.048, .954], [.079, .079], lw=1, color=BAR))
    text(.048, .046, "Diagnostic results only. Both sons fell below the hidden-father control threshold. A single observed allele cannot establish phase.", 10.5, NOTE)
    folder = HERE / "figures"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / "paternal_chr2.png", dpi=155)
    fig.savefig(folder / "paternal_chr2.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    draw()
