"""Place the original inter-island selections on the genome-wide read map."""
from html import escape
from pedigree_figure import ROOT, load

OUTPUT = ROOT/"figures/marianas.svg"


def draw():
    lengths = load("marianas/maps")
    spans = load("marianas/segments")
    original = [r for r in load("marianas/intervals") if r["region"] in ("chr15", "chr22")]
    scans = {r["arm"]: r for r in load("marianas/scans")}
    models = {r["model"]: r for r in load("marianas/fits") if r["arm"] == "reads"}
    main = [r for r in spans if r["arm"] == "reads"]
    total = float(scans["reads"]["total8"])
    selected = sum(float(r["original_cm"]) for r in main)
    ink, slate, teal, pale = "#143049", "#435d70", "#006960", "#61d6bb"
    orange, blue, grid = "#b65113", "#315698", "#e8eef1"
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1290" height="924" '
             'viewBox="0 0 1290 924" role="img" aria-labelledby="title description">',
             '<title id="title">Exploratory read analysis between Guam and Saipan</title>',
             '<desc id="description">The left panel compares the genome scan with the original regions. '
             'The right panel compares the total with simulated pedigrees.</desc>',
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

    text(36, 41, "NATON BEACH, GUAM   /   ANAGUAN, SAIPAN     •     EXPLORATORY READ ANALYSIS", 16, teal, True)
    text(36, 88, "The read scan found shared stretches on ten chromosomes", 33, ink, True)
    text(37, 122, f"Of {total:g} centimorgans (cM) in the scan, {selected:.2f} cM fall inside the original regions and {total-selected:.2f} cM fall elsewhere.", 18, slate)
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
                if r["chrom"] != c or r.get("arm", "original") != track:
                    continue
                suffix = "_cm" if track == "original" else ""
                x, z = float(r["start"+suffix]), float(r["end"+suffix])
                box(start+x*scale, y+shift, (z-x)*scale, h, color, 1)
    for x, label, color in ((37, "All markers", teal), (202, "Transversions", pale), (403, "Original overlap", orange)):
        box(x, 852, 29, 11, color)
        text(x+39, 863, label, 15)
    text(37, 893, "Both scans use the same burials, I24575 and I24607.", 15, slate)
    box(705, 177, 1, 707, grid)
    text(744, 187, "How much sharing do we expect?", 23, ink, True)
    text(744, 216, "Total length in 8,192 simulations per model (cM)", 16, slate)
    left, factor = 758, .42
    ticks(range(0, 1001, 250), factor, left, 256, 620)
    plotted = (("background", "Guam–Saipan background alone"),
               ("full_3", "First cousins"),
               ("full_4", "First cousins once removed"),
               ("full_5", "Second cousins"),
               ("double_5_5", "Two second-cousin connections"))
    for i, (name, label) in enumerate(plotted):
        row = models[name]
        lo, med, hi = [float(row["total8_"+k]) for k in ("05", "50", "95")]
        y = 297+69*i
        text(750, y, label, 16, ink, True)
        text(1238, y, f"{med:g}", 16, blue, True, "end")
        box(left+lo*factor, y+17, (hi-lo)*factor, 9, "#b7cdea", 4)
        box(left+med*factor-2.5, y+11, 5, 21, blue)
        box(left+total*factor-1.5, y+8, 3, 28, orange)
    box(754, 646, 40, 8, "#b7cdea")
    box(772, 641, 4, 18, blue)
    text(806, 656, "Middle 90% and median", 15, slate)
    box(1056, 641, 3, 18, orange)
    text(1069, 656, f"Observed {total:g} cM", 15, slate)
    box(744, 688, 510, 1, "#cbd8df")
    text(744, 725, "What the lengths can tell us", 20, ink, True)
    note = [
        "The longest stretch spans 60 cM. Ten reach 12 cM.",
        "Several family histories fit all seven test settings.",
        "",
        "The Guam sample provided 94,563 of the 100,000 sites",
        "required for the original identity check. Both libraries",
        "matched their own sample best on all 22 chromosomes."
    ]
    for i, line in enumerate(note):
        if line:
            text(745, 757+26*i, line, 16, slate)
    return "\n".join(parts+["</g>", "</svg>", ""])


if __name__ == "__main__":
    OUTPUT.write_text(draw(), encoding="utf-8")
