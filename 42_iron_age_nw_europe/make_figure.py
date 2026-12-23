#!/usr/bin/env python3
"""Build publication summary figure for Study 42 (42_iron_age_nw_europe):
  Panel A: Map of 1,255 Iron Age & Roman NW/Central European burials (950 BCE-450 CE),
           highlighting cross-site Scandinavian discoveries (Sweden-Bornholm 127.9 km, Zealand),
           six cross-publication pedigree stitches (Medvyn, Bucy-le-Long, Radovesice, Lovosice,
           Melton Quarry, Kolomak), Hallstatt/Baltic controls, and duplicate holds.
  Panel B: Deep 4-way pHMM vs adaptive Z across all 100 audited unannotated leads, separating
           localized 4-way kinship (Medvyn, Bucy-le-Long, Radovesice, Zealand, Melton Quarry)
           from diffuse joint=0 Stolarek 2023 batch artifacts (Gąski-Kowalewko) and steppe leads.
  Panel C: Multi-method validation (GK all/TV LLR, 4-way/EU-ref tracts, 6-class sub balance,
           LOCO) across the flagship cross-site, cross-publication, and forensic contrast pairs.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    people = rd("people.tsv")
    distant = rd("distant_leads.tsv")
    subs = rd("distant_substitutions.tsv")
    id_rows = rd("identity.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 9.9,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.6, 5.7), dpi=220, gridspec_kw={"width_ratios": [1.22, 1.0, 1.18]})
    fig.subplots_adjust(left=0.042, right=0.985, bottom=0.14, top=0.86, wspace=0.28)

    # --- Panel A: European Map ---
    ax = axes[0]
    hold_sites = {r["site_a"] for r in id_rows} | {r["site_b"] for r in id_rows}
    xpub_sites = {"Medvyn", "Medvyn-1", "Kolomak", "Kolomak-hillfort", "Bucy_le_Long",
                  'Bucy-le-Long "la Heronnière"', "Lovosice", "Lovosice-2", "Melton Quarry",
                  "Radovesice-1", "Radovesice_II"}
    scand_sites = {"Rosenaeen", "Mosede Fort", "Simonsborg", "Skafterup Mark",
                   "Albäcksbacken Maglarp", "Slusegård"}

    site_pts = defaultdict(list)
    for r in people:
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        site_pts[r["site"]].append((float(r["lon"]), float(r["lat"])))

    for site, pts in sorted(site_pts.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 12 + 3.6 * min(n, 30)
        if site in scand_sites:
            ax.scatter(lon, lat, s=size + 36, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.85, zorder=6)
        elif site in xpub_sites:
            ax.scatter(lon, lat, s=size + 24, marker="D", c="#c0392b", edgecolors="#641e16", linewidths=0.8, zorder=5)
        elif site in hold_sites:
            ax.scatter(lon, lat, s=size + 20, marker="X", c="#7c3aed", edgecolors="#4c1d95", linewidths=0.8, zorder=5)
        else:
            ax.scatter(lon, lat, s=size, c="#2b6cb0", alpha=0.52, edgecolors="#1a365d", linewidths=0.35, zorder=3)

    # Draw cross-site arcs: Sweden-Bornholm (127.9 km), Hochdorf-Magdalenenberg (102.4 km)
    ax.plot([13.10, 15.00], [55.38, 55.00], color="#d97706", lw=1.8, linestyle="-", zorder=6)
    ax.plot([9.00, 8.44], [48.89, 48.04], color="#1e8449", lw=1.4, linestyle="--", zorder=5)

    ann_a = [
        ("Melton Quarry\n(UK x-pub)", (-0.52, 53.73), (-6.8, 57.5)),
        ("Valkenburg\n(3 dup holds)", (4.44, 52.17), (-6.8, 51.8)),
        ("Bucy-le-Long\n(FR x-pub 3-kin)", (3.39, 49.39), (-6.6, 46.5)),
        ("Les Moidons–Parançot\n(12 inter-tumulus)", (5.84, 46.89), (-3.8, 43.2)),
        ("Hallstatt ctrls\n(Hochdorf–Magd.)", (8.72, 48.46), (8.2, 43.2)),
        ("Alken Enge\n(x-pub hold)", (9.89, 56.05), (0.8, 60.2)),
        ("Zealand (12–22 km)\n& Sweden–Bornholm\n(128 km Baltic)", (13.4, 55.35), (14.2, 59.3)),
        ("Radovesice (4 holds\n+ 3 x-pub) & Lovosice", (14.0, 50.47), (16.5, 47.2)),
        ("Medvyn (x-pub trio)\n& Bilsk/Kolomak", (32.7, 49.75), (25.5, 53.8)),
    ]
    for txt, xy, xytext in ann_a:
        if "Baltic" in txt or "x-pub trio" in txt:
            col, ec = "#92400e", "#d97706"
        elif "hold" in txt and "x-pub)" not in txt:
            col, ec = "#4c1d95", "#7c3aed"
        elif "x-pub" in txt:
            col, ec = "#7b241c", "#c0392b"
        else:
            col, ec = "#1e3a5f", "#2b6cb0"
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.3,
            fontweight="bold" if ("Baltic" in txt or "x-pub trio" in txt) else "normal", color=col,
            bbox=dict(boxstyle="round,pad=0.17", fc="white", ec=ec, alpha=0.92, lw=0.7),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.62, shrinkA=0, shrinkB=3),
            zorder=7,
        )

    ax.scatter([], [], s=65, marker="*", c="#d97706", edgecolors="#78350f", label="Cross-site / cross-sea (Scandinavia)")
    ax.scatter([], [], s=42, marker="D", c="#c0392b", edgecolors="#641e16", label="Cross-publication stitches (6 sites)")
    ax.scatter([], [], s=44, marker="X", c="#7c3aed", edgecolors="#4c1d95", label="Duplicate-skeleton holds (9 pairs)")
    ax.scatter([], [], s=32, c="#2b6cb0", alpha=0.65, edgecolors="#1a365d", label="Other sampled sites")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.0)

    ax.set_xlim(-8.5, 39.5)
    ax.set_ylim(42.2, 63.0)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Iron Age & Roman NW/Central Europe (1,255 Genomes)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: 4-way pHMM vs Adaptive Z across 100 Audited Unannotated Leads ---
    ax = axes[1]
    ax.axvline(4.43, color="#718096", linestyle="--", lw=0.85, zorder=1)
    ax.axhline(12.0, color="#718096", linestyle="--", lw=0.85, zorder=1)

    for r in distant:
        z = float(r["z"])
        w4 = float(r["common_4way_longest_cm"])
        yplot = max(w4, 0.4)
        is_rad = ("Radovesice" in r["site_a"] and "Radovesice" in r["site_b"])
        is_pca = (r["a"].startswith("PCA00") and r["b"].startswith("PCA00") and r["geography"] == "cross_site")
        if r["geography"] == "cross_site" and not is_rad and w4 >= 12.0:
            ax.scatter(z, yplot, s=78, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.85, zorder=7)
        elif r["a"] == "CGG_2_105934" and r["b"] == "CGG_2_106749":
            ax.scatter(z, 2.2, s=78, marker="P", c="#0d9488", edgecolors="#115e59", linewidths=0.85, zorder=7)
        elif is_pca:
            ax.scatter(z, yplot, s=54, marker="v", c="#7c3aed", edgecolors="#4c1d95", linewidths=0.75, zorder=6)
        elif r["cross_pub"] == "1" and w4 >= 12.0:
            ax.scatter(z, yplot, s=48, marker="D", c="#c0392b", edgecolors="#641e16", linewidths=0.7, zorder=6)
        elif w4 >= 12.0:
            ax.scatter(z, yplot, s=36, c="#1e8449", alpha=0.82, edgecolors="#145a32", linewidths=0.55, zorder=5)
        else:
            ax.scatter(z, yplot, s=26, c="#94a3b8", alpha=0.7, edgecolors="#475569", linewidths=0.45, zorder=4)

    ax.set_yscale("log")
    ax.set_ylim(0.28, 360)
    ax.set_xlim(2.5, 49.0)
    ax.set_xlabel("All-marker adaptive Z (main fit)")
    ax.set_ylabel("Longest 4-way pHMM interval (cM, log scale)")
    ax.set_title("B. Localized 4-Way Tracts vs. Diffuse Triggers")
    ax.grid(alpha=0.2, linestyle="--")

    ann_b = [
        ("Zealand cross-site\n(100.7 & 41.7 cM)", (4.57, 100.7), (12.5, 165.0)),
        ("Medvyn x-pub trio\n& Radovesice stitch", (36.23, 186.8), (24.5, 210.0)),
        ("Sweden–Bornholm\n(128 km, 80.5 cM TV\nEU-ref; 0 cM 4w)", (3.81, 2.2), (10.5, 5.2)),
        ("Gąski–Kowalewko\n(Stolarek joint=0,\n0 cM 4-way)", (8.15, 0.4), (24.0, 2.5)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.4,
            bbox=dict(boxstyle="round,pad=0.17", fc="white", ec="#cbd5e0", lw=0.7, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.62),
            zorder=8,
        )

    ax.scatter([], [], s=62, marker="*", c="#d97706", edgecolors="#78350f", label="True cross-site 4-way >=12 cM (2)")
    ax.scatter([], [], s=56, marker="P", c="#0d9488", edgecolors="#115e59", label="Sweden–Bornholm 128 km EU-ref lead")
    ax.scatter([], [], s=42, marker="D", c="#c0392b", edgecolors="#641e16", label="Cross-pub stitches (Medvyn/BLH/Rad/Lov/Mel)")
    ax.scatter([], [], s=44, marker="v", c="#7c3aed", edgecolors="#4c1d95", label="Gąski–Kowalewko joint=0 batch leads (5)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=5.8)

    # --- Panel C: Multi-Method Validation of Key Discoveries vs Null/Artifact Contrasts ---
    ax = axes[2]
    featured = [
        ("MJ-14", "UKR035AB", "Medvyn [x-pub father]"),
        ("MJ-14", "UKR044", "Medvyn [x-pub mother]"),
        ("BLH447", "CGG_2_022424", "Bucy-le-Long [x-pub]"),
        ("I0525", "M1489", "Melton Quarry [x-pub]"),
        ("CGG_2_011889", "CGG_2_107494", "Zealand 12.2 km [x-site]"),
        ("CGG_2_021890", "DA111", "Lovosice [3-pub]"),
        ("MJ-34", "UKR095", "Kolomak [x-pub]"),
        ("CGG_2_105934", "CGG_2_106749", "SE–DK 128 km [EU-ref]"),
        ("CGG_2_106718", "CGG_2_107501", "Zealand 22.1 km [x-site]"),
        ("PCA0012", "PCA0028", "PL 114 km [joint=0]"),
    ]
    dmap = {(r["a"], r["b"]): r for r in distant}
    sub_bal = defaultdict(int)
    for r in subs:
        if r["region"] == "common_4way" and r["both_alleles"] == "1":
            sub_bal[(r["a"], r["b"])] += 1

    rows_c = []
    for a, b, tag in reversed(featured):
        if (a, b) in dmap:
            rows_c.append((a, b, tag, dmap[(a, b)]))

    y_pos = np.arange(len(rows_c))
    h = 0.36
    # Use log1p scale or capped linear? Linear up to 800 makes smaller leads readable with log x-axis!
    all_llr = [max(float(r["gk_all_llr"]), 0.5) for _, _, _, r in rows_c]
    tv_llr = [max(float(r["gk_tv_llr"]), 0.5) for _, _, _, r in rows_c]
    short = lambda s: s.replace("CGG_2_", "CGG_")
    ylabels = [f"{short(a)}×{short(b)}\n{tag}" for a, b, tag, _ in rows_c]

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2b6cb0", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.88, label="GK LLR (transversions)")
    ax.set_xscale("log")
    ax.set_xlim(1.0, 22000)

    for i, (a, b, tag, r) in enumerate(rows_c):
        w4 = float(r["common_4way_longest_cm"])
        if w4 >= 12.0:
            sb = sub_bal[(a, b)]
            note = f"4w:{float(r['common_4way_total_cm']):.0f}cM | {sb}/6 sub | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        elif a == "CGG_2_105934":
            note = "EU-TV:80.5cM (3/4 bal) | LOCO 22/22"
        else:
            note = "4w:0cM | joint=0 (batch/low-ov)"
        ax.text(max(all_llr[i], tv_llr[i]) * 1.18, y_pos[i], note, va="center", fontsize=6.4, color="#1a202c")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=6.5)
    ax.set_xlabel("Genetic Kinship LLR vs. unrelated (log scale)")
    ax.set_title("C. Cross-Pub, Cross-Site & Forensic Contrasts")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.5)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    fig.suptitle(
        "Study 42 — Iron Age & Roman Northwestern/Central Europe (1,188 focal + 67 anchors, 950 BCE–450 CE)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.02,
        "22-autosome guard flags 9 unannotated duplicate holds (4 Radovesice cross-pub copies across a 23 km GPS error, Alken Enge X2244, 3 Valkenburg, Bilsk kurgans). "
        "Six cross-pub stitches (incl. Medvyn parent-parent-child trio) and Scandinavian cross-site/cross-sea links separate from joint=0 Polish batch leads.",
        ha="center", fontsize=6.9, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"iron_age_nw_europe_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'iron_age_nw_europe_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
