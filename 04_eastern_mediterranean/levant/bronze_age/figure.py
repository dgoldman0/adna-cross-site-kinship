"""Render the five registered comparisons and the exploratory mean on one scale."""
from html import escape

from roster import HERE, OUT, read

FIGURE = HERE / "figures/contrasts.svg"


def draw(src=OUT):
    effects = {(r.get("contrast") or r["group"], r["markers"]): r
               for f in ("effects", "combined") for r in read(src/(f+".tsv"))}
    rows = [("I26709", "Dobrić", "Croatia"), ("VEN015", "Venosa", "Italy"),
            ("I14844", "İznik", "Türkiye"), ("I14820", "Zeytinliada", "Türkiye"),
            ("Qornet", "Qornet ed-Deir", "One Lebanese family"),
            ("Qornet_first", "First three starts", "Exploratory average")]
    ink, muted, teal, rust = "#162e44", "#496173", "#006d73", "#aa4d24"
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="695" viewBox="0 0 1040 695">',
             '<title>Allele sharing with the Bronze Age Levant relative to matched peers</title>',
             '<desc>The first three starting burials have positive contrasts. All individual ranges include zero.</desc>',
             '<rect width="1040" height="695" fill="white"/>',
             '<g font-family="DejaVu Sans, sans-serif">']
    def text(x, y, value, size=16, color=ink, weight=400, align="start"):
        parts.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" '
                     f'text-anchor="{align}">{escape(value)}</text>')
    def line(x, y, u, v, color, width=1):
        parts.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{color}" stroke-width="{width}"/>')
    def point(x, y, mode):
        if mode == "all":
            parts.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{teal}"/>')
        else:
            parts.append(f'<rect x="{x-5}" y="{y-5}" width="10" height="10" fill="{rust}"/>')
    def axis(v):
        return round(618 + 89*v, 2)
    text(32, 46, "Who shares more alleles with the Bronze Age Levant?", 28, ink, 700)
    text(33, 80, "The first three starts ranked Qornet relatives highest in the earlier search.", 18, muted)
    for x, name, label in [(40, "all", "All markers"), (204, "tv", "Transversions")]:
        point(x, 116, name)
        text(x+14, 122, label)
    text(996, 122, "Bars extend two chromosome jackknife standard errors.", 16, muted, align="end")
    parts.append('<rect x="20" y="482" width="1000" height="74" rx="6" fill="#eef4f5"/>')
    for x in range(-4, 5):
        line(axis(x), 147, axis(x), 553, "#708997" if x == 0 else "#d8e1e5", 2 if x == 0 else 1)
        text(axis(x), 581, str(x).replace("-", "−"), 16, muted, align="middle")
    for idx, (k, label, sub) in enumerate(rows):
        y = 174+idx*69
        if idx == 4:
            line(32, y-36, 996, y-36, "#cbd6da")
        text(33, y-1, label, 18, ink, 700)
        text(33, y+21, sub, 15, muted)
        for name, dy, color in [("all", -9, teal), ("tv", 11, rust)]:
            result = effects[k, name]
            m, se = (10000*float(result[f]) for f in ("estimate", "se"))
            lo, hi = axis(m-2*se), axis(m+2*se)
            line(lo, y+dy, hi, y+dy, color, 2.6)
            for x in (lo, hi):
                line(x, y+dy-4, x, y+dy+4, color, 1.8)
            point(axis(m), y+dy, name)
    text(262, 614, "Less than peers", 16, muted)
    text(618, 614, "Allele contrast (×10⁻⁴)", 17, ink, 700, "middle")
    text(974, 614, "More than peers", 16, muted, align="end")
    text(33, 654, "Each of eight earlier sites has equal weight. The Balkan comparison is fixed across rows.", 16, muted)
    text(33, 678, "Both marker sets use the same people. The contrast does not estimate an ancestry percentage.", 16, muted)
    return "\n".join(parts+["</g>", "</svg>", ""])


if __name__ == "__main__":
    FIGURE.parent.mkdir(exist_ok=True)
    FIGURE.write_text(draw(), encoding="utf-8")
