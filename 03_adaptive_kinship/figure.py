"""Draw the Pacific consensus and geographic composition from compact tables."""
from collections import defaultdict
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "figures/pacific.svg"


def read(name):
    with (ROOT / "outputs" / f"{name}.tsv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw():
    nodes = {r["path"]: r for r in read("pacific/consensus")}
    leaves = sorted(p for p, r in nodes.items() if r["decision"] != "split")
    regions = defaultdict(dict)
    for r in read("composition"):
        if r["study"] == "pacific":
            regions[r["region"]][r["path"]] = float(r["mass"])
    width = 1170
    height = 400 + 39*len(regions)
    left, col = 409, (width-459)/len(leaves)
    base = "#123444"
    lower = "#435e6c"
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
             f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
             '<title id="title">Shared branches across Pacific chromosome sets</title>',
             '<desc id="desc">The hierarchy was fitted without site labels. The rows show the mean '
             'fractional membership weight for each region of sampling.</desc>',
             '<rect width="100%" height="100%" fill="#fbfcfa"/>',
             '<g font-family="DejaVu Sans, sans-serif">']

    def label(x, y, value, size=17, color=base, weight=400, anchor="start"):
        parts.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" font-weight="{weight}" '
                     f'fill="{color}" text-anchor="{anchor}">{escape(str(value))}</text>')

    def edge(x1, y1, x2, y2, color="#719297", stroke=2):
        parts.append(f'<path d="M{x1:g},{y1:g} H{x2:g} V{y2:g}" stroke="{color}" '
                     f'stroke-width="{stroke}" fill="none"/>')

    label(45, 52, "Pacific groups shared across three chromosome rotations", 32, weight=700)
    label(46, 88, "Each row shows the average weight given to each branch for people sampled in that region.", 19, lower)
    label(46, 138, "How to read the tree", 19, weight=700)
    label(46, 168, "Numbers on the branches show the", 16, lower)
    label(46, 192, "lowest overlap across rotations.", 16, lower)
    label(46, 216, "A split needs at least 75% on both", 16, lower)
    label(46, 240, "sides to appear here.", 16, lower)
    step = 125 / max(1, max(map(len, leaves))-1)

    def tree(path):
        if path in leaves:
            return left+col*(leaves.index(path)+.5), 262
        x0, y0 = tree(path+"0")
        x1, y1 = tree(path+"1")
        x, y = (x0+x1)/2, 133 + (len(path)-1)*step
        edge(x, y, x0, y0)
        edge(x, y, x1, y1)
        parts.append(f'<rect x="{x-35:g}" y="{y-13:g}" width="70" height="26" rx="7" fill="#dceee8"/>')
        label(x, y+5, f'{float(nodes[path]["min_overlap"]):.1%}', 15, "#0b5c56", 700, "middle")
        return x, y

    tree("R")
    label(46, 284, "Sampling region", 17, weight=700)
    label(382, 284, "People", 17, weight=700, anchor="end")
    for j, path in enumerate(leaves):
        label(left+(j+.5)*col, 284, path, 17, weight=700, anchor="middle")
    edge(45, 296, width-51, 296, base, 1.5)

    def order(region):
        row = regions[region]
        path = max(row, key=row.get)
        return path, -row[path]/sum(row.values()), region

    for i, place in enumerate(sorted(regions, key=order)):
        y = 300 + i*39
        row = regions[place]
        total = sum(row.values())
        label(46, y+24, place, 16)
        label(381, y+24, round(total), 16, lower, 400, "end")
        for j, path in enumerate(leaves):
            x = left+j*col
            s = row.get(path, 0.) / total
            color = "#" + "".join(f"{round(a*(1-s)+b*s):02x}" for a, b in zip((239,245,241), (0,84,84)))
            parts.append(f'<rect x="{x+2:g}" y="{y}" width="{col-4:g}" height="36" rx="3" fill="{color}"/>')
            value = "<1%" if 0 < s < .005 else f"{s:.0%}"
            label(x+col/2, y+24, value, 16, "white" if s > .58 else base, 700 if s > .5 else 400, "middle")
    edge(45, height-93, width-51, height-93, lower, 1)
    label(46, height-60, "The model used genotypes alone. Locations were added afterward. The weights describe expected DNA", 17, lower)
    label(46, height-34, "sharing in this sample. They do not estimate ancestry percentages. Rounding can affect row totals.", 17, lower)
    parts.append("</g></svg>")
    return "\n".join(parts) + "\n"


if __name__ == "__main__":
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_text(draw(), encoding="utf-8")
