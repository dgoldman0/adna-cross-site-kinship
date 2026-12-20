"""Draw local and matched conflict counts from the compact Saipan tables."""
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT/"figures/saipan.svg"


def read(name):
    with (ROOT/"outputs/saipan"/(name+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw():
    spans = read("intervals")
    bins = read("bins")
    tests = {(r["region"], r["metric"]): r for r in read("contrasts")
             if r["markers"] == r["subset"] == "all"}
    ink, slate, teal = "#112f41", "#455e6b", "#06685f"
    pale, warm, light = "#d8efea", "#f8d7b6", "#e9eef2"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1230" height="710" '
           'viewBox="0 0 1230 710" role="img" aria-labelledby="title desc">',
           '<title id="title">Anaguan on Saipan. Opposite homozygotes at comparable positions</title>',
           '<desc id="desc">The first row is the recurrent portion of the chromosome 2 stretch. '
           'Cells count high-depth conflicts in successive five-centimorgan bins. '
           'The right side compares conflicts to expectations for this pair elsewhere on each chromosome.</desc>',
           '<rect width="1230" height="710" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, value, size=16, color=ink, weight=400, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" '
                   f'text-anchor="{anchor}">{escape(str(value))}</text>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="4" fill="{color}"/>')

    def center(x, y, value, size=16, color=ink, weight=400):
        text(x, y, value, size, color, weight, "middle")

    text(36, 40, "ANAGUAN, SAIPAN    /    I24591 AND I24592", 16, teal, 700)
    text(36, 84, "Where the two people carry opposite alleles", 31, ink, 700)
    text(36, 119, "Each cell counts high-depth conflicts at matched sites in the next 5 centimorgans (cM). The final cell covers the remainder.", 16, slate)
    for x, color, legend in ((36, teal, "Includes a transversion"),
                             (307, warm, "Transitions only"), (516, light, "No conflicts")):
        rect(x, 143, 19, 19, color)
        text(x+29, 158, legend, 15)
    text(36, 203, "Chromosome", 15, slate)
    text(210, 203, "High-depth conflicts along the selected stretch", 15, slate)
    center(1029, 182, "Observed / expected conflicts", 15, slate, 700)
    center(943, 205, "Standard", 15, slate)
    center(1111, 205, "High depth", 15, slate)
    for i, span in enumerate(spans):
        y = 229+54*i+(11 if i else 0)
        name = span["region"]
        if not i:
            rect(24, y-11, 1182, 62, "#f1f8f7")
        text(36, y+14, "2  ·  Recurrent" if not i else span["chrom"], 17, teal if not i else ink, 700)
        text(36, y+35, f'{float(span["start_cm"]):.2f}–{float(span["end_cm"]):.2f} cM', 14, slate)
        series = [[r for r in bins if r["region"] == name and r["markers"] == m] for m in ("all", "tv")]
        for k, (total, tv) in enumerate(zip(*series, strict=True)):
            n, t = int(float(total["strict_seen"])), int(float(tv["strict_seen"]))
            x = 210+33*k
            rect(x, y, 30, 39, teal if t else warm if n else light)
            center(x+15, y+26, n if int(total["strict_matched"]) else "–", 16, "white" if t else ink, 700)
        for x, metric in ((943, "opposite"), (1111, "strict")):
            row = tests[name, metric]
            center(x, y+17, f'{float(row["seen"]):.0f} / {float(row["expected"]):.1f}', 18, ink, 700)
            center(x, y+37, f'{int(row["matched"]):,} sites', 13, slate)
    rect(27, 621, 1176, 71, pale)
    text(42, 649, "The first row is part of the chromosome 2 interval below. Each person contributed one library and at least 6 reads per site.", 15)
    text(42, 674, "High-depth conflicts require at least 10 reads per person, all supporting one allele in one person and the other allele in the other.", 15)
    return "\n".join(svg+["</g>", "</svg>", ""])


if __name__ == "__main__":
    OUTPUT.write_text(draw(), encoding="utf-8")
