"""Draw the two Beniamin comparisons and the earlier Noratus lead on the same scale."""

from html import escape
from pathlib import Path
from armenia import OUT, OLD, TESTS, read, pair, require

FIGURE = Path(__file__).resolve().parent / "figures" / "dates.svg"
INK = "#172e45"
SECOND = "#496075"
A = "#166769"
B = "#8f4832"


def draw(src=OUT):
    p = {r["master_id"]: r for r in read(src / "people.tsv")}
    d = {r["master_id"]: r for r in read(src / "dates.tsv")}
    cases = {pair(r): r for r in read(src / "review.tsv") if r["fit"] == "main"}
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="786" viewBox="0 0 1200 786" role="img" aria-labelledby="title detail">',
        '<title id="title">How the Noratus dates change three family comparisons</title>',
        '<desc id="detail">The relatives-based date for I18470 overlaps the Beniamin burial while the archaeological date agrees with the other man in Tomb 1. The Tomb 19 comparison has a gap in both records.</desc>',
        '<rect width="1200" height="786" fill="#ffffff"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def label(x, y, s, size=17, color=INK, weight=400, anchor="start"):
        lines.append(
            f'<text x="{x}" y="{y}" fill="{color}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}">{escape(s)}</text>'
        )

    def x(t):
        return 310 + (1600 + t) * 0.92

    label(32, 43, "Which burials overlap in time?", 30, INK, 700)
    label(
        32,
        76,
        "Three genetic leads at Noratus compared using the archive and the original publications.",
        19,
        SECOND,
    )
    label(32, 116, "Burial dates in BCE", 16, SECOND, 700)
    for tick in range(1600, 899, -100):
        label(x(-tick), 116, str(tick), 16, SECOND, 400, "middle")
    label(1083, 116, "Gap in years", 16, SECOND, 700, "middle")
    for i, ab in enumerate([*sorted(TESTS, reverse=True), OLD]):
        y = 136 + i * 183
        a, b = ab
        title = (
            f"Noratus Tomb {1 if a == 'I18470' else 19} and Beniamin"
            if ab in TESTS
            else "Within Noratus Tomb 1"
        )
        lines.append(f'<rect x="24" y="{y}" width="1152" height="37" rx="4" fill="#edf2f5"/>')
        label(37, y + 25, title, 18, INK, 700)
        label(
            1158,
            y + 25,
            "Archive relationship" if ab in TESTS else "Unlisted lead",
            16,
            SECOND,
            400,
            "end",
        )
        for tick in range(1600, 899, -100):
            v = x(-tick)
            lines.append(f'<path d="M{v} {y + 39}v126" stroke="#d8e1e6"/>')
        for j, (side, group, prefix, field) in enumerate(
            [("Archive", p, "", "gap"), ("Published", d, "source_", "source_gap")]
        ):
            mid = y + 70 + 65 * j
            label(37, mid + 6, side, 17, SECOND)
            intervals = []
            for n, (key, color) in enumerate([(a, A), (b, B)]):
                center = mid - 13 + 26 * n
                label(173, center + 6, key, 17, color, 700)
                lo, hi = (float(group[key][prefix + k]) for k in ("early", "late"))
                intervals.append((lo, hi))
                left, right = x(lo), x(hi)
                lines.append(
                    f'<rect x="{left:.2f}" y="{center - 8}" width="{right - left:.2f}" height="16" rx="3" fill="{color}"/>'
                )
            gap = max(t[0] for t in intervals) - min(t[1] for t in intervals)
            require(max(0, gap) == float(cases[ab][field]), "Calendar gap")
            label(
                1083,
                mid + 6,
                f"{gap:g}" if gap > 0 else "Overlap",
                18,
                INK if gap > 0 else A,
                700,
                "middle",
            )
    lines.append('<path d="M32 693H1168" stroke="#bdcbd5"/>')
    label(
        32,
        725,
        "The archive dates I18470 through relatives. That revision creates overlap with R11675 and a 150-year",
        17,
        INK,
    )
    label(
        32,
        750,
        "gap to I18481. Only the two Beniamin individuals in these comparisons have direct radiocarbon dates.",
        17,
        INK,
    )
    return "\n".join(lines + ["</g>", "</svg>", ""])


if __name__ == "__main__":
    FIGURE.parent.mkdir(exist_ok=True)
    FIGURE.write_text(draw(), encoding="utf-8")
