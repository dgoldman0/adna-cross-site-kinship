"""Show available reference pairs for known relatives with recurring segment support."""
from collections import Counter
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT/"figures/background.svg"
PANELS = [("pooled", "Pacific, pooled"), ("early", "Pacific, early"), ("late", "Pacific, later"),
          ("medieval", "Medieval"), ("viking", "Viking Age")]


def draw():
    counts = {name: Counter() for name, _ in PANELS}
    with (ROOT/"outputs/background/pairs.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["route"] == "1" and int(r["votes"]) >= 11 and "known" in r["groups"].split(","):
                counts[r["study"]][r["support"]] += 1
    ink, grey = "#142f41", "#435c6c"
    bins = [("insufficient", "0–5 comparisons", "#f0bb80", ink),
            ("limited", "6–18 comparisons", "#b8d3e3", ink),
            ("resolved", "19 or more comparisons", "#106461", "white")]
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="524" viewBox="0 0 1160 524" '
           'role="img" aria-labelledby="title description">',
           '<title id="title">Availability of comparable pairs for known relatives</title>',
           '<desc id="description">A rank in the top five percent requires at least nineteen '
           'reference pairs. Each bar represents all known relatives with stable segments in one fit. '
           'The numbers count pairs of relatives.</desc>',
           '<rect width="1160" height="524" fill="white"/>',
           '<g font-family="DejaVu Sans,sans-serif">']

    def text(x, y, label, size=17, color=ink, weight=400, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                   f'font-weight="{weight}" fill="{color}">{escape(str(label))}</text>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x:.3f}" y="{y}" width="{w:.3f}" height="{h}" fill="{color}"/>')

    text(32, 42, "How many stable pairs have enough comparisons for a 5% rank?", 28, ink, 700)
    text(32, 77, "Each bar shows the known relatives with stable segment evidence in one fit. Numbers count pairs of relatives.", 18, grey)
    for x, (_, label, fill, _) in zip((226, 456, 693), bins):
        rect(x, 106, 20, 20, fill)
        text(x+29, 122, label)
    text(32, 162, "Study panel", 16, grey, 700)
    text(226, 162, "Available reference pairs per comparison", 16, grey, 700)
    text(1042, 162, "Enough / stable", 16, grey, 700, "middle")
    for j, (name, label) in enumerate(PANELS):
        y, x = 179+j*54, 226
        c = counts[name]
        n = sum(c.values())
        text(32, y+25, label, 19)
        for status, _, color, foreground in bins:
            if c[status]:
                width = 708*c[status]/n
                rect(x, y, width, 38, color)
                text(round(x+width/2, 2), y+25, c[status], 18, foreground, 700, "middle")
                x += width
        text(1042, y+25, f'{c["resolved"]} / {n}', 20, ink, 700, "middle")
    rect(32, 453, 1096, 1, "#cad9de")
    text(32, 481, "Each reference pair uses two distinct inferred families. Neither family can appear again for that comparison.", 17, grey)
    text(32, 507, "The pooled Pacific fit reuses people from the two period fits. A small reference group leaves the rank unresolved.", 17, grey)
    svg.append("</g></svg>")
    return "\n".join(svg)+"\n"


if __name__ == "__main__":
    OUTPUT.write_text(draw(), encoding="utf-8")
