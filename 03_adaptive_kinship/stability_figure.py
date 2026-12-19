"""Plot the recorded counts of full-window votes in benchmark control groups."""
from collections import Counter
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT/"figures/stability.svg"
ROWS = (
    ("pooled", "known_2.5d", "Pacific, more distant relatives"),
    ("pooled", "other_known", "Pacific, other known relatives"),
    ("medieval", "known", "Medieval relatives"),
    ("viking", "known", "Viking Age relatives"),
    ("viking", "prior_segment", "Viking cross-site controls"),
    ("pooled", "prior_across", "Pacific, across periods"),
    ("pooled", "guam_saipan", "Guam–Saipan"),
    ("pooled", "fiji_unrelated", "Fiji, classified as unrelated"),
)


def rows(name):
    with (ROOT/"outputs"/(name+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw():
    votes = {(s["study"], s["id1"], s["id2"]): int(s["priority_votes"]) for s in rows("stability/pairs")}
    counts = {(study, tag): Counter() for study, tag, _ in ROWS}
    for panel in sorted({s for s, _ in counts}):
        for r in rows(f"regional/{panel}/checks"):
            k = panel, r["id1"], r["id2"]
            if k not in votes:
                continue
            groups = r["groups"].split(",")
            if "known" in groups and "known_2.5d" not in groups:
                groups.append("other_known")
            for group in groups:
                if (panel, group) in counts:
                    counts[panel, group][votes[k]] += 1
    ink, muted = "#132F40", "#415A69"
    amber, teal = "#9F4512", "#116662"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1220" height="662" viewBox="0 0 1220 662" '
           'role="img" aria-labelledby="title desc">',
           '<title id="title">Repeated support for an original twelve-centimorgan interval</title>',
           '<desc id="desc">Each cell counts pairs by how many of twenty new marker selections '
           'supported the same stretch. A majority requires eleven votes.</desc>',
           '<rect width="1220" height="662" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, label, size=16, color=ink, weight=400, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" '
                   f'text-anchor="{anchor}">{escape(str(label))}</text>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="4" fill="{color}"/>')

    text(32, 39, "Marker selection  /  20 repetitions", 17, teal, 700)
    text(32, 81, "How often did the same stretch recur?", 32, ink, 700)
    text(32, 117, "Each pair gets one score, the largest number of selections supporting the same 12 centimorgans of an original stretch.", 16, muted)
    x0, step = 325, 36
    for x, w, fill, color, label in ((x0, 11*step, "#FFF3EB", amber, "0–10 selections"),
                                     (x0+11*step, 10*step, "#E5F4F1", teal, "11–20 selections")):
        rect(x, 147, w-3, 414, fill)
        text(x+w/2, 173, label, 16, color, 700, "middle")
    text(32, 205, "Control group", 16, muted, 700)
    text(1143, 205, "Stable", 16, muted, 700, "middle")
    for j in range(21):
        text(x0+step*j+16, 205, j, 15, muted, 400, "middle")
    for i, (study, tag, label) in enumerate(ROWS):
        y = 219+i*43
        hist = counts[study, tag]
        text(32, y+21, label)
        for j, n in sorted(hist.items()):
            x = x0+step*j
            rect(x+1, y, 31, 30, teal if j >= 11 else amber)
            text(x+16.5, y+21, n, 15, "white", 700, "middle")
        passed = sum(n for v, n in hist.items() if v >= 11)
        text(1143, y+21, f"{passed} / {sum(hist.values())}", 17, ink, 700, "middle")
    text(32, 602, "Numbers in colored cells count pairs. Empty cells indicate zero. The right column counts pairs with at least 11 votes.", 15, muted)
    text(32, 630, "Groups include diagnostic comparisons that bypassed the initial screen. Pacific rows use the pooled fit.", 15, muted)
    return "\n".join(svg+["</g>", "</svg>", ""])


if __name__ == "__main__":
    OUTPUT.write_text(draw(), encoding="utf-8")
