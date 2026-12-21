"""Maximum death separations for second-degree relationships, with published gaps."""

from html import escape
from families import HERE, OUT, read
from limits import calendars

FIGURE = HERE / "figures" / "separation.svg"


def draw(src=OUT):
    years = calendars()["publication"]
    limits = {
        r["model"]: float(r["c_later_max"])
        for r in read(src / "limits.tsv")
        if r["scenario"] == "broad"
    }

    def gap(a, b):
        return years[b][0] - years[a][1]

    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1150" height="615" viewBox="0 0 1150 615" role="img" aria-labelledby="title description">',
        '<title id="title">How far apart could second-degree relatives die?</title>',
        '<desc id="description">With parental ages of 12 to 60 years and lifespans up to 100, only a full aunt or uncle relationship can fit either published gap. The Tomb 19 gap is 3.5 years short of the maximum.</desc>',
        '<rect width="1150" height="615" fill="#fff"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]
    ink = "#162c44"
    dim = "#455e70"
    teal = "#166c70"
    rust = "#99472c"

    def label(x, y, s, size=17, color=ink, weight=400, anchor="start"):
        lines.append(
            f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(s)}</text>'
        )

    def bar(y, n, color):
        lines.append(
            f'<rect x="324" y="{y - 11}" width="{3.18 * n:.2f}" height="22" fill="{color}" rx="3"/>'
        )
        label(324 + 3.18 * n + 11, y + 6, f"{n:g}", 18, color, 700)

    label(30, 44, "How far apart could second-degree relatives die?", 30, ink, 700)
    label(
        30,
        80,
        "Assume parents aged 12–60 at childbirth and lifespans up to 100 years. All bars use the same time scale.",
        18,
        dim,
    )
    label(30, 129, "Separation in years", 17, dim, 700)
    for i in range(0, 226, 25):
        x = 324 + 3.18 * i
        lines.append(f'<path d="M{x} 142V469" stroke="#d8e2e6"/>')
        label(x, 129, str(i), 16, dim, 400, "middle")
    label(30, 170, "Most years possible", 18, teal, 700)
    for i, (key, title) in enumerate(
        [
            ("half1_1", "Half-siblings"),
            ("line2", "Grandparent and grandchild"),
            ("full1_2", "Aunt or uncle with nephew¹"),
        ]
    ):
        y = 206 + 47 * i
        label(30, y + 6, title)
        bar(y, limits[key], teal)
    label(30, 360, "Fewest years required", 18, rust, 700)
    for y, a, b, title in [
        (397, "R11675", "I18470", "Beniamin to Noratus Tomb 1"),
        (444, "I18467", "R11536", "Noratus Tomb 19 to Beniamin"),
    ]:
        label(30, y + 6, title)
        bar(y, gap(a, b), rust)
    lines.append('<path d="M30 486H1120" stroke="#c5d2db"/>')
    label(
        30,
        519,
        "The original burial ranges leave at least 204.5 years between I18467 and R11536. A separation that large",
        17,
        ink,
    )
    label(
        30,
        545,
        "requires an aunt who died by age 3½ and a nephew who lived to at least 96½ under these assumptions.",
        17,
        ink,
    )
    label(
        30,
        590,
        "¹ The aunt or uncle and the nephew’s parent can be full siblings born up to 48 years apart.",
        16,
        dim,
    )
    return "\n".join(lines + ["</g>", "</svg>", ""])


if __name__ == "__main__":
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    FIGURE.write_text(draw(), encoding="utf-8")
