"""Render the ordinary single-switch counts from classification.tsv as SVG."""
from ledger import OUT, read

ROWS = [
    ("switch", "Direct switch"),
    ("gap1", "Gap of 1 cM"),
    ("gap4", "Gap of 4 cM"),
    ("common1", "Same-copy overlap of 1 cM"),
    ("common4", "Same-copy overlap of 4 cM"),
    ("opposite4", "Opposite copies over 4 cM"),
    ("continuous", "One partner throughout"),
    ("masked", "Switch hidden by missing data"),
]


def figure():
    data = {r["case"]: r for r in read(OUT / "classification.tsv") if r["stress"] == "0"}
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="555" '
           'viewBox="0 0 1000 555" role="img" aria-labelledby="title desc">',
           '<title id="title">How often did the model select a direct switch?</title>',
           '<desc id="desc">After checks, the model selected a direct switch in 56% of '
           'true switches and 44% of gaps one centimorgan wide. Each row has 2,880 trials.</desc>',
           '<rect width="1000" height="555" fill="#ffffff"/>',
           '<g font-family="DejaVu Sans, sans-serif" fill="#132e42">']

    def label(x, y, text, size=17, weight=400, anchor="start"):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'text-anchor="{anchor}">{text}</text>')

    label(25, 39, "How often did the model select a direct switch?", 28, 700)
    label(25, 70, "Each row shows 2,880 simulations with ordinary marker coverage. Distances are in centimorgans (cM).", 16)
    label(25, 114, "Simulated pattern", 17, 700)
    label(320, 114, "Before checks", 17, 700)
    label(658, 114, "After checks", 17, 700)
    for i, (case, name) in enumerate(ROWS):
        r = data[case]
        y = 146+44*i
        if i in (0, 7):
            out.append(f'<rect x="13" y="{y-21}" width="974" height="42" fill="#eef5f8"/>')
        label(25, y+6, name)
        for x, stage, color in ((320, "best", "#637f97"), (658, "call", "#006e63")):
            p = (int(r[stage+"_switch"])+int(r[stage+"_reverse"]))/int(r["trials"])
            out.append(f'<rect x="{x}" y="{y-9}" width="236" height="18" fill="#e0e7eb"/>')
            out.append(f'<rect x="{x}" y="{y-9}" width="{236*p:.3f}" height="18" fill="{color}"/>')
            label(x+308, y+6, f"{100*p:.1f}%", 17, 700, "end")
    label(25, 506, "Each bar spans 0–100%. Checks require coverage, a clear lead, stability across penalties and", 16)
    label(25, 531, "support from a second marker class. A selected switch can still have the wrong position.", 16)
    return "\n".join(out+["</g>", "</svg>"])


if __name__ == "__main__":
    print(figure())
