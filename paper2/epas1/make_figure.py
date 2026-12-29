"""Show the nine sites in directly dated burials with a match across both regions."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
matplotlib.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})


def data(name):
    with (HERE / "analysis" / "outputs" / (name + ".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    pairs = [r for r in data("pairs") if r["shared"] == "1"]
    variant = {r["position"]: r for r in data("markers")}
    loci = sorted({p[c] for p in pairs for c in ("left", "right")})
    pool = [r for r in data("series") if r["subset"] == "test" and r["copies"] != "?"]
    cross = [i for i, p in enumerate(pairs) if p["across"] == "1"]
    best = max(cross, key=lambda j: sum(r["all_in_pair_order"][j] == "+" for r in pool))
    focal = [pairs[best][k] for k in ("left", "right")]
    assert focal == ["46589323", "46693993"]
    people = sorted([r for r in pool + [x for x in data("series") if x["subset"] == "index"]
                     if r["date_source"] == "direct" and any(r["all_in_pair_order"][i] == "+" for i in cross)],
                    key=lambda r: float(r["date_ce"]))
    assert len(people) == 8 and len(loci) == 9 and len(cross) == 7
    assert [r["person"] for r in people if r["all_in_pair_order"][best] != "+"] == ["C403"]
    # Coordinates below are typographic points at the final article width.
    row_height = 17.6
    bottom = 150 - row_height * len(people)
    fig = plt.figure(figsize=(485/72, (232-bottom)/72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 485), ylim=(bottom-4, 228))
    ax.axis("off")
    ink, slate, light = "#132D40", "#485F6A", "#D7E0E3"
    teal, rust = "#026862", "#A4411B"
    xs = [303 + 18.5*i + (9 if i >= 6 else 0) for i in range(9)]

    def label(x, y, txt, size=8.5, color=ink, align="left", bold=False, **kwargs):
        ax.text(x, y, txt, fontsize=size, color=color, va="center", ha=align,
                weight="semibold" if bold else "normal", **kwargs)

    def rule(x1, x2, y, color=light, width=0.5):
        ax.plot([x1, x2], [y, y], color=color, lw=width, solid_capstyle="butt")

    for first, last, title in [(0, 5, "Core"), (6, 8, "Downstream")]:
        label((xs[first]+xs[last])/2, 219, title, 9, teal, "center", True)
        rule(xs[first]-9, xs[last]+9, 210, teal, 1)
    for x, bp in zip(xs, loci):
        if bp in focal:
            ax.add_patch(Rectangle((x-7.5, bottom), 15, 150-bottom, color="#FBEADC", ec="none"))
        marker = variant[bp]
        t = f"{int(bp):,} {marker['minor']}" + ("*" if marker["wang_column"] != "." else "")
        label(x-8, 154, t, 8, rust if bp in focal else ink,
              bold=bp in focal, rotation=60, rotation_mode="anchor")
    for x, text, ha in [(2, "Site", "left"), (81, "Individual", "left"),
                        (187, "cal BP", "right"), (241, "Elevation", "right"),
                        (268, "Copies", "center")]:
        label(x, 160, text, 8.4, slate, ha, True)

    rule(1, 481, 150, slate, .75)
    for i, person in enumerate(people):
        y = 150 - (i+0.5)*row_height
        label(2, y, person["site"], 8.4, bold=person["subset"] == "index")
        label(81, y, person["person"], 8.0)
        label(187, y, person["cal_bp"].replace("-", "–"), 8.1, align="right")
        label(241, y, f'{int(person["altitude_m"]):,} m', 8.1, align="right")
        label(268, y, person["copies"], 8.6, align="center", bold=True)
        for x, bp in zip(xs, loci):
            codes = [code for pr, code in zip(pairs, person["all_in_pair_order"], strict=True)
                     if bp in (pr["left"], pr["right"])]
            if "+" in codes:
                ax.scatter(x, y, s=26, c=rust if bp in focal else teal,
                           marker="D" if bp in focal else "o", lw=0, zorder=5)
            elif "-" in codes:
                ax.scatter(x, y, s=21, facecolors="none", edgecolors=slate, lw=.8)
            else:
                rule(x-2.8, x+2.8, y, slate, 1)
        if i < len(people) - 1:
            rule(1, 481, y-row_height/2)
    rule(1, 481, bottom, slate, .75)
    ax.scatter(6, 211, s=26, c=rust, marker="D", lw=0)
    label(15, 211, "A at focal site", 8.1)
    ax.scatter(6, 197, s=26, c=teal, lw=0)
    label(15, 197, "Other match", 8.1)
    ax.scatter(105, 211, s=21, edgecolors=slate, facecolors="none", lw=.8)
    label(114, 211, "Assessed, unmatched", 8.1)
    rule(102, 108, 197, slate, 1)
    label(114, 197, "Unassessed", 8.1)
    label(2, 182, "* Site used by Wang et al. to infer haplotype copies", 8.1)
    folder = HERE / "figures"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / "recurrence.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
