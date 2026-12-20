"""Genetic map of the Anaguan pair and simulated distributions on the same read scale."""
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT/"figures/pedigree.svg"


def load(name):
    with (ROOT/"outputs"/(name+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw():
    lengths = load("pedigree/maps")
    spans = load("pedigree/segments")
    original = load("saipan/intervals")
    obs = {r["arm"]: r for r in load("pedigree/scans")}["reads"]
    models = {r["model"]: r for r in load("pedigree/fits") if r["arm"] == "reads"}
    ink, slate, teal, pale = "#143049", "#435d70", "#006960", "#61d6bb"
    orange, blue, grid = "#b65113", "#315698", "#e8eef1"
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1290" height="924" '
             'viewBox="0 0 1290 924" role="img" aria-labelledby="title description">',
             '<title id="title">Shared inheritance in two Anaguan burials on Saipan</title>',
             '<desc id="description">Across 18 autosomes, 34 stretches total 866 centimorgans. '
             'First cousins and two separate fourth-degree paths can give similar totals.</desc>',
             '<rect width="1290" height="924" fill="white"/><g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, value, size=16, color=ink, bold=False, align="start"):
        parts.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                     f'font-weight="{700 if bold else 400}" text-anchor="{align}">{escape(str(value))}</text>')

    def box(x, y, w, h, fill, rad=2):
        parts.append(f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" rx="{rad}" fill="{fill}"/>')

    def ticks(ticklist, scale, x, y, stop):
        for tick in ticklist:
            px = x+scale*tick
            text(px, y, f"{tick:,}", 13, slate, align="middle")
            box(px, y+8, 1, stop-y-8, grid)

    text(36, 41, "ANAGUAN, SAIPAN   /   I24591 AND I24592", 16, teal, True)
    text(36, 88, "Shared stretches appear on 18 chromosomes", 33, ink, True)
    text(37, 122, "The genome-wide read scan found 34 stretches of at least 8 centimorgans (cM). The longest spans 79 cM.", 18, slate)
    box(36, 146, 1218, 1, "#cbd8df")
    text(36, 187, "Where sharing appears", 23, ink, True)
    text(37, 216, "Genetic position on each chromosome (cM)", 16, slate)
    start, scale = 84, 2.1
    ticks(range(0, 251, 50), scale, start, 256, 823)
    for i, row in enumerate(lengths):
        c, y = row["chrom"], 276+25*i
        text(59, y+12, c, 14, slate, True, "end")
        a, b = float(row["start"]), float(row["end"])
        box(start+a*scale, y, (b-a)*scale, 12, grid)
        for track, shift, h, color in (("reads", 0, 12, teal), ("tv", 4, 4, pale),
                                        ("original", 15, 4, orange)):
            for r in original if track == "original" else spans:
                if r["chrom"] != c or r.get("region") == "core" or r.get("arm", "original") != track:
                    continue
                suffix = "_cm" if track == "original" else ""
                x, z = float(r["start"+suffix]), float(r["end"+suffix])
                box(start+x*scale, y+shift, (z-x)*scale, h, color, 1)
    for x, label, color in ((37, "All markers", teal), (202, "Transversions", pale), (403, "Original screen", orange)):
        box(x, 852, 29, 11, color)
        text(x+39, 863, label, 15)
    text(37, 893, "The three scans use the same two specimens.", 15, slate)
    box(705, 177, 1, 707, grid)
    text(744, 187, "Which relationships fit?", 23, ink, True)
    text(744, 216, "Total length recovered in simulations (cM)", 16, slate)
    left, factor = 760, .24
    ticks(range(0, 2001, 500), factor, left, 256, 707)
    plotted = (("background", "Local background alone"), ("full_2", "Aunt or uncle and niece or nephew"),
               ("full_3", "First cousins"), ("double_4_4", "Two fourth-degree connections"),
               ("double_4_5", "Fourth- and fifth-degree connections"),
               ("full_4", "First cousins once removed"))
    for i, (name, label) in enumerate(plotted):
        row = models[name]
        lo, med, hi = [float(row["total8_"+k]) for k in ("05", "50", "95")]
        y = 302+73*i
        text(758, y, label, 16, ink, True)
        text(1240, y, f"{med:,.2f}".rstrip("0").rstrip("."), 16, blue, True, "end")
        box(left+lo*factor, y+17, (hi-lo)*factor, 9, "#b7cdea", 4)
        box(left+med*factor-2.5, y+11, 5, 21, blue)
        box(left+float(obs["total8"])*factor-1.5, y+8, 3, 28, orange)
    box(754, 714, 40, 8, "#b7cdea")
    box(772, 709, 4, 18, blue)
    text(806, 724, "Middle 90% and median", 15, slate)
    box(1056, 709, 3, 18, orange)
    text(1069, 724, f'Observed {float(obs["total8"]):.0f} cM', 15, slate)
    box(738, 757, 517, 135, "#edf6f4", 8)
    text(757, 789, "Several family histories fit the same total.", 17, teal, True)
    text(757, 818, "The test also uses the longest stretch and the", 16)
    text(757, 842, "number and combined length of stretches at least", 16)
    text(757, 866, "12 cM long. The chart shows six of 31 models.", 16)
    return "\n".join(parts+["</g>", "</svg>", ""])


if __name__ == "__main__":
    OUTPUT.write_text(draw(), encoding="utf-8")
