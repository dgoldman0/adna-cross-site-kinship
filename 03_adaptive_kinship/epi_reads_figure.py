"""Show the positions of conflicts with a continuously shared chromosome copy."""
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT/"figures/epi_reads.svg"


def read(name):
    with (ROOT/"outputs/epi_reads"/(name+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw():
    intervals = read("intervals")
    bins = read("bins")
    coverage = {(r["region"], r["markers"]): r for r in read("coverage")}
    ink, slate, petrol, peach, gray = "#122D3B", "#415D6D", "#116461", "#F7CE9B", "#E8EEF1"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1176" height="600" '
           'viewBox="0 0 1176 600" role="img" aria-labelledby="title desc">',
           '<title id="title">Epi Island. High-depth genetic conflicts in the four selected stretches</title>',
           '<desc id="desc">Counts of positions with opposite unanimous alleles in each successive '
           'five centimorgans. Chromosomes 9 and 13 were selected in the original direction, '
           'chromosomes 4 and 11 in the reverse direction. The final bin on each row is shorter.</desc>',
           '<rect width="1176" height="600" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif" font-size="16">']

    def text(x, y, value, size=16, color=ink, weight=400, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" '
                   f'text-anchor="{anchor}">{escape(str(value))}</text>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="{color}"/>')

    text(36, 39, "Epi Island  /  I4096 and I4106", 17, petrol, 700)
    text(36, 83, "Where the two men carry opposite alleles", 31, ink, 700)
    text(36, 118, "Each box counts conflicts in the next 5 centimorgans of the selected stretch. The final box covers the remainder.", 16, slate)
    for x, color, legend in ((36, petrol, "Includes a transversion"),
                             (325, peach, "Transitions only"), (554, gray, "No conflict")):
        rect(x, 143, 20, 20, color)
        text(x+30, 159, legend, 15)
    text(36, 209, "Selection", 15, slate)
    text(168, 209, "Chromosome", 15, slate)
    text(314, 209, "Successive intervals from the start of the stretch", 15, slate)
    text(962, 209, "Conflicts / tested", 15, slate, anchor="middle")
    text(1094, 209, "Of which", 14, slate, anchor="middle")
    text(1094, 227, "transversions", 14, slate, anchor="middle")
    for i, span in enumerate(intervals):
        y = 238 + 67*i
        name = span["region"]
        totals = coverage[name, "all"]
        first = float(span["start_cm"])
        last = float(span["end_cm"])
        if i == 2:
            svg.append(f'<path d="M36 {y-10} H1140" stroke="#C7D3DB"/>')
        text(36, y+29, span["direction"].capitalize(), 16, slate)
        text(216, y+19, span["chrom"], 19, ink, 700, "middle")
        text(216, y+41, f"{first:.2f}–{last:.2f} cM", 13, slate, anchor="middle")
        tracks = [[r for r in bins if r["region"] == name and r["markers"] == mode] for mode in ("all", "tv")]
        for k, (a, b) in enumerate(zip(*tracks, strict=True)):
            n, ntv = int(a["strict"]), int(b["strict"])
            x = 314+54*k
            color = petrol if ntv else peach if n else gray
            rect(x, y, 49, 46, color)
            text(x+24.5, y+30, n, 19, "white" if ntv else ink, 700, "middle")
        text(962, y+30, f'{totals["strict"]} / {int(totals["high_depth"]):,}', 19, ink, 700, "middle")
        text(1094, y+30, coverage[name, "tv"]["strict"], 19, petrol, 700, "middle")
    rect(30, 511, 1116, 70, "#F3F6F8")
    text(48, 539, "Each man had at least 10 reads, with at least 2 reads from each of at least 2 libraries, and a confident genotype.", 15)
    text(48, 563, "At a conflict, all reads for one man supported one allele and all reads for the other man supported the other allele.", 15)
    return "\n".join(svg+["</g>", "</svg>", ""])


if __name__ == "__main__":
    OUTPUT.write_text(draw(), encoding="utf-8")
