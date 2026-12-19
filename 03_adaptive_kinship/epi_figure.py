"""Draw the two marker selections from the archived Epi segment coordinates."""
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FOLDER = ROOT / "outputs/epi"
OUTPUT = ROOT / "figures/epi.svg"


def records(table):
    with (FOLDER/(table+".tsv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def draw():
    tracts = records("tracts")
    results = {r["test"]: r for r in records("tests")}
    tests = ("plain_regional", "reverse")
    ink, muted = "#152F40", "#405B6C"
    teal, purple, gold = "#126A6C", "#6A599E", "#F4BD56"
    elems = ['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="642" viewBox="0 0 1200 642" '
             'role="img" aria-labelledby="title desc">',
             '<title id="title">Epi Island, I4096 and I4106</title>',
             '<desc id="desc">Selecting markers from low to high map positions yielded shared intervals on '
             'chromosomes 9 and 13. Selecting from high to low moved them to chromosomes 4 and 11. '
             'The larger marker panel still reported segments on chromosomes 9 and 13.</desc>',
             '<rect width="100%" height="100%" fill="#FCFCF9"/>',
             '<g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, value, size=16, color=ink, weight=400, anchor="start"):
        elems.append(f'<text x="{x:.2f}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" '
                     f'text-anchor="{anchor}">{escape(str(value))}</text>')

    def rect(x, y, w, h, fill, r=0):
        elems.append(f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" rx="{r}" fill="{fill}"/>')

    text(40, 45, "Epi Island  /  I4096 and I4106", 17, teal, 700)
    text(40, 89, "Changing marker selection moved the shared intervals", 32, weight=700)
    for x, color, label in ((42, teal, "All markers"), (235, purple, "Transversions"), (448, gold, "Overlap")):
        rect(x, 116, 24, 13, color, 2)
        text(x+34, 129, label)
    text(1159, 129, "Map position in centimorgans (cM)", color=muted, anchor="end")
    text(40, 184, "Chromosome", 16, muted, 700)
    for row, chrom in enumerate((9, 13, 4, 11)):
        y = 229+79*row
        if row % 2 == 0:
            rect(27, y, 1146, 78, "#EDF2F1", 4)
        text(96, y+47, chrom, 23, weight=700, anchor="middle")
    scale = 375/165
    for col, test in enumerate(tests):
        x = 194+505*col
        text(x, 184, ("Lower positions first", "Higher positions first")[col], 19, weight=700)
        text(x+454, 184, results[test]["overlap_cm"]+" cM", 19, teal, 700, "end")
        for tick in range(0, 151, 30):
            text(x+scale*tick, 215, tick, 14, muted, anchor="middle")
            rect(x+scale*tick, 229, 1, 314, "#CFDAD9")
        for row, c in enumerate((9, 13, 4, 11)):
            y = 229+79*row
            by_mode = {}
            for idx, (mode, color) in enumerate([("all", teal), ("tv", purple)]):
                by_mode[mode] = [(float(t["start_cm"]), float(t["end_cm"])) for t in tracts
                                 if int(t["chrom"]) == c and t["test"] == test and t["mode"] == mode]
                for a, b in by_mode[mode]:
                    assert 0 <= a < b <= 165
                    rect(x+a*scale, y+20+idx*22, (b-a)*scale, 16, color, 2)
            shared = 0
            for a, b in by_mode["all"]:
                for u, v in by_mode["tv"]:
                    lo, hi = max(a, u), min(b, v)
                    if lo < hi:
                        rect(x+lo*scale, y+20, (hi-lo)*scale, 38, gold, 1)
                        shared += hi-lo
            text(x+454, y+45, f"{shared:.2f}" if shared else "0", 17, ink if shared else muted, 700, "end")
    rect(40, 557, 1120, 1, "#ADBFBD")
    text(40, 588, "Each row shows the two marker panels on the same genetic map. The numbers at right give their overlap in cM.", 16)
    text(40, 616, "Only chromosomes with overlap in either run appear here. Both runs met the segment criteria and failed the full screen.", 16, muted)
    elems.append("</g></svg>")
    return "\n".join(elems)+"\n"


if __name__ == "__main__":
    OUTPUT.parent.mkdir(exist_ok=True, parents=True)
    OUTPUT.write_text(draw(), encoding="utf-8")
