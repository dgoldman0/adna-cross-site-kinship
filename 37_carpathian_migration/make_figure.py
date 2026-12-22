#!/usr/bin/env python3
"""Build publication summary figure for Study 37 (37_carpathian_migration):
  Panel A: Carpathian Basin & Danube map showing the 94.7 km Slovakia-Austria cross-lab bridge
           (CGG_2_018927 x MGS231), 118.8 km Szegvár-Tiszafüred and 179.7 km Homokmégy-Sárrétudvari
           Hungarian Great Plain links, the Vienna Basin cross-site web, and the Kunpeszér cross-lab
           duplicate hold + pedigree bridge.
  Panel B: Multi-method validation (Genetic Kinship all/TV LLR, 4-way pHMM cM, 6-class substitution
           balance, 22-chr LOCO) across headline cross-site and cross-publication pairs vs a 321 km null.
  Panel C: Genome-wide autosomal karyogram of European-reference all-marker (c=10) and transversion
           (c=6) IBD tracts across chromosomes 1-22 for the three long-range (>=25 km) discoveries.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Standard HapMap GRCh37 approximate autosomal genetic lengths (cM) for karyogram layout
CHR_CM = {
    1: 286.3, 2: 268.8, 3: 223.3, 4: 214.5, 5: 204.1, 6: 192.0,
    7: 187.2, 8: 168.0, 9: 166.3, 10: 181.0, 11: 158.2, 12: 174.6,
    13: 125.7, 14: 120.2, 15: 141.3, 16: 134.0, 17: 128.5, 18: 117.7,
    19: 107.7, 20: 108.3, 21: 62.8, 22: 74.1,
}


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    people = rd("people.tsv")
    distant = rd("distant_leads.tsv")
    subs = rd("distant_substitutions.tsv")
    tracts = rd("headline_tracts.tsv")
    summary = rd("summary.tsv")[0]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.2,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.6, 5.7), dpi=220, gridspec_kw={"width_ratios": [1.18, 1.05, 1.18]})
    fig.subplots_adjust(left=0.042, right=0.985, bottom=0.145, top=0.855, wspace=0.28)

    # --- Panel A: Carpathian Basin & Danube Discovery Map ---
    ax = axes[0]
    site_pts = defaultdict(list)
    for r in people:
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        lon, lat = float(r["lon"]), float(r["lat"])
        if 11.2 <= lon <= 25.5 and 43.8 <= lat <= 51.3:
            site_pts[r["site"]].append((lon, lat))

    highlight_sites = {
        "Cifer-Pac", "Mödling-An der Goldenen Stiege", "Csokorgasse", "Leobersdorf",
        "Szegvár-Oromdűlő", "Tiszafüred-Majoros-halom",
        "Homokmégy-Székes", "Sárrétudvari-Poroshalom",
        "Kunpeszér-Felsőpeszéri-út", "Kunpeszér-Felsőpeszériút-Homokbánya",
    }

    site_xy = {}
    for site, pts in sorted(site_pts.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        site_xy[site] = (lon, lat)
        n = len(pts)
        size = 16 + 2.8 * min(n, 40)
        if site not in highlight_sites:
            ax.scatter(lon, lat, s=size, c="#94a3b8", alpha=0.52, edgecolors="#475569", linewidths=0.4, zorder=2)

    # Draw cross-site arcs
    arcs = [
        ("Cifer-Pac", "Mödling-An der Goldenen Stiege", "#dc2626", 2.4, "-"),
        ("Szegvár-Oromdűlő", "Tiszafüred-Majoros-halom", "#d97706", 2.3, "-"),
        ("Homokmégy-Székes", "Sárrétudvari-Poroshalom", "#0d9488", 2.2, "-"),
        ("Csokorgasse", "Mödling-An der Goldenen Stiege", "#4f46e5", 1.5, "--"),
        ("Leobersdorf", "Mödling-An der Goldenen Stiege", "#4f46e5", 1.5, "--"),
    ]
    for s1, s2, col, lw, ls in arcs:
        if s1 in site_xy and s2 in site_xy:
            x1, y1 = site_xy[s1]
            x2, y2 = site_xy[s2]
            ax.plot([x1, x2], [y1, y2], color=col, lw=lw, linestyle=ls, zorder=5)

    # Highlighted endpoints
    for s, col, mk, sz in [
        ("Cifer-Pac", "#dc2626", "*", 125),
        ("Mödling-An der Goldenen Stiege", "#dc2626", "*", 125),
        ("Szegvár-Oromdűlő", "#d97706", "o", 68),
        ("Tiszafüred-Majoros-halom", "#d97706", "o", 68),
        ("Homokmégy-Székes", "#0d9488", "D", 56),
        ("Sárrétudvari-Poroshalom", "#0d9488", "D", 56),
        ("Csokorgasse", "#4f46e5", "s", 46),
        ("Leobersdorf", "#4f46e5", "s", 46),
        ("Kunpeszér-Felsőpeszéri-út", "#7c3aed", "X", 78),
        ("Kunpeszér-Felsőpeszériút-Homokbánya", "#7c3aed", "X", 78),
    ]:
        if s in site_xy:
            ax.scatter(*site_xy[s], s=sz, marker=mk, c=col, edgecolors="#111827", linewidths=0.7, zorder=6)

    ann_a = [
        ("Cífer-Pác ↔ Mödling (94.7 km)\nSlovakia–Austria cross-lab\nCGG_2_018927 × MGS231",
         (16.90, 48.22), (16.4, 49.55), "#991b1b", "#dc2626", True),
        ("Vienna Basin (15.8–19.0 km)\nCsokorgasse ↔ Mödling\n↔ Leobersdorf (Wang 2025)",
         (16.25, 47.98), (11.55, 45.85), "#3730a3", "#4f46e5", False),
        ("Szegvár ↔ Tiszafüred\n118.8 km (E-V13)\nSZOD1-829 × TMH-199",
         (20.54, 47.25), (20.75, 48.55), "#92400e", "#d97706", True),
        ("Homokmégy ↔ Sárrétudvari\n179.7 km Great Plain\nHMSZ-231 × SP-2",
         (20.15, 46.92), (19.65, 44.35), "#115e59", "#0d9488", True),
        ("Kunpeszér (cross-lab)\nKFP-7×KUP004 dup. hold\n+ KFP-6 bridge (18.8 km GPS)",
         (19.30, 47.14), (12.45, 44.15), "#4c1d95", "#7c3aed", False),
    ]
    for txt, xy, xytext, col, ec, bold in ann_a:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.6,
            fontweight="bold" if bold else "normal", color=col,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=ec, alpha=0.94, lw=0.8),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, shrinkA=0, shrinkB=3),
            zorder=7,
        )

    ax.scatter([], [], s=65, marker="*", c="#dc2626", edgecolors="#111827", label="Cross-border cross-lab link (94.7 km)")
    ax.scatter([], [], s=44, c="#d97706", edgecolors="#111827", label="Great Plain links (118.8 & 179.7 km)")
    ax.scatter([], [], s=48, marker="X", c="#7c3aed", edgecolors="#111827", label="Cross-lab duplicate hold (Kunpeszér)")
    ax.scatter([], [], s=32, c="#94a3b8", edgecolors="#475569", label="Other sampled cemeteries")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.1)

    ax.set_xlim(11.3, 25.3)
    ax.set_ylim(43.8, 51.2)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Carpathian & Danube Cross-Site Discoveries")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: Multi-Method Validation of Headline Cross-Site & Cross-Pub Pairs ---
    ax = axes[1]
    dmap = {(r["a"], r["b"]): r for r in distant}
    sub_bal = defaultdict(int)
    for r in subs:
        if r["region"] == "common_4way" and r["both_alleles"] == "1":
            sub_bal[(r["a"], r["b"])] += 1

    featured_b = [
        ("A1821", "KFP-6", "Kunpeszér [x-lab*]"),
        ("A1822", "KFP-6", "Kunpeszér [x-lab*]"),
        ("SZOD1-829", "TMH-199", "118.8 km Tisza"),
        ("CSK076", "MGS123", "15.8 km Vienna"),
        ("CSK035", "MGS473", "15.8 km Vienna"),
        ("CSK032", "MGS317", "15.8 km Vienna"),
        ("HMSZ-231", "SP-2", "179.7 km Great Plain"),
        ("LEO105", "MGS457", "19.0 km Vienna"),
        ("CGG_2_018927", "MGS231", "94.7 km SK–AT [x-lab]"),
        ("BIM37b", "MGS155", "321 km DE–AT [null]"),
    ]
    rows_b = [(a, b, tag, dmap[(a, b)]) for a, b, tag in reversed(featured_b) if (a, b) in dmap]
    y_pos = np.arange(len(rows_b))
    h = 0.36
    all_llr = [float(r["gk_all_llr"]) for _, _, _, r in rows_b]
    tv_llr = [float(r["gk_tv_llr"]) for _, _, _, r in rows_b]
    ylabels = [f"{a}×{b}\n{tag}" for a, b, tag, _ in rows_b]

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2563eb", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.90, label="GK LLR (transversions)")

    for i, (a, b, tag, r) in enumerate(rows_b):
        w4 = float(r["common_4way_total_cm"])
        if w4 >= 12.0:
            sb = sub_bal[(a, b)]
            note = f"4w:{w4:.0f}cM | {sb}/6 sub | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        else:
            note = "4w:0cM | unconfirmed (8k SNPs)"
        fontw = "bold" if (a == "CGG_2_018927" or a in ("SZOD1-829", "HMSZ-231")) else "normal"
        col = "#991b1b" if a == "CGG_2_018927" else "#1f2937"
        ax.text(max(all_llr[i], tv_llr[i]) + 3.0, y_pos[i], note, va="center", fontsize=6.4, fontweight=fontw, color=col)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=6.6)
    ax.set_xlim(0, 325)
    ax.set_xlabel("Genetic Kinship log-likelihood ratio (vs. unrelated)")
    ax.set_title("B. Cross-Site & Cross-Lab Evidence")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.6)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    # --- Panel C: Genome-Wide Multi-Chromosome IBD Karyogram (80 Central EUR Refs) ---
    ax = axes[2]
    # Compute cumulative genetic map offsets
    chr_off = {}
    cur = 0.0
    for c in range(1, 23):
        chr_off[c] = cur
        cur += CHR_CM[c] + 18.0
    total_x = cur - 18.0

    # Alternating chromosome background bands
    for c in range(1, 23):
        x0 = chr_off[c]
        w = CHR_CM[c]
        bg = "#f1f5f9" if c % 2 == 1 else "#ffffff"
        ax.add_patch(Rectangle((x0, -0.05), w, 3.02, facecolor=bg, edgecolor="#e2e8f0", lw=0.45, zorder=0))
        if c <= 13 or c in (15, 17, 19, 21):
            ax.text(x0 + w / 2, 3.01, str(c), ha="center", va="bottom", fontsize=5.8, color="#475569")

    pair_order = [
        ("SZOD1-829", "TMH-199", "SZOD1-829 × TMH-199 (118.8 km, Tisza Avar)", "#d97706", "#fed7aa"),
        ("HMSZ-231", "SP-2", "HMSZ-231 × SP-2 (179.7 km, Conquest Plain)", "#0d9488", "#99f6e4"),
        ("CGG_2_018927", "MGS231", "CGG_2_018927 × MGS231 (94.7 km, SK–AT x-lab)", "#dc2626", "#fecaca"),
    ]
    by_pair_mode = defaultdict(list)
    for r in tracts:
        by_pair_mode[(r["a"], r["b"], r["mode"])].append(r)

    for idx, (a, b, title_lbl, col_tv, col_all) in enumerate(reversed(pair_order)):
        y_base = 0.14 + idx * 0.94
        all_rows = by_pair_mode[(a, b, "all_c10")]
        tv_rows = by_pair_mode[(a, b, "tv_c6")]
        all_chrs = len({int(r["chrom"]) for r in all_rows})
        tv_chrs = len({int(r["chrom"]) for r in tv_rows})
        all_tot = float(all_rows[0]["total12_cm"]) if all_rows else 0.0
        tv_tot = float(tv_rows[0]["total12_cm"]) if tv_rows else 0.0

        # Baseline genome rail
        ax.plot([0, total_x], [y_base + 0.14, y_base + 0.14], color="#cbd5e1", lw=1.0, zorder=1)
        ax.plot([0, total_x], [y_base + 0.36, y_base + 0.36], color="#cbd5e1", lw=1.0, zorder=1)

        # Draw all_c10 tracts (upper track) and tv_c6 tracts (lower bold track)
        for r in all_rows:
            c = int(r["chrom"])
            x0 = chr_off[c] + float(r["start_cm"])
            w = max(12.0, float(r["length_cm"]))
            ax.add_patch(Rectangle((x0, y_base + 0.25), w, 0.21, facecolor=col_all, edgecolor=col_tv, lw=0.6, zorder=3))
        for r in tv_rows:
            c = int(r["chrom"])
            x0 = chr_off[c] + float(r["start_cm"])
            w = max(12.0, float(r["length_cm"]))
            hatch = None if r["both_alleles"] == "1" else "///"
            ax.add_patch(Rectangle((x0, y_base + 0.03), w, 0.21, facecolor=col_tv, edgecolor="#111827", lw=0.45, hatch=hatch, zorder=4))

        ax.text(
            0.0, y_base + 0.53,
            f"{title_lbl}\nEUR-ref all: {all_tot:.1f} cM ({all_chrs} chr) | TV: {tv_tot:.1f} cM ({tv_chrs} chr)",
            fontsize=6.4, fontweight="bold" if a == "CGG_2_018927" else "normal", color="#111827", va="bottom",
        )

    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="#fecaca", edgecolor="#dc2626", lw=0.7, label="All-marker IBD (c=10)"))
    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="#dc2626", edgecolor="#111827", lw=0.5, label="Transversion IBD (c=6)"))
    ax.legend(loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95, fontsize=6.4, bbox_to_anchor=(0.5, 0.0))

    ax.set_xlim(-35, total_x + 35)
    ax.set_ylim(-0.42, 3.22)
    ax.set_yticks([])
    ax.set_xlabel("Autosomal genetic map across chromosomes 1–22 (cM)")
    ax.set_title("C. Multi-Chromosome Tracts (80 Central EUR Refs)")

    n_pubs = len({r["publication"] for r in people})
    fig.suptitle(
        f"Study 37 — Carpathian Basin, Danube & Volga–Ural Migration Horizon ({int(summary['people']):,} Genomes, 400–1200 CE)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.022,
        f"Full screen spans 10.0–65.0°E ({int(summary['scored_pairs']):,} scored pairs across {n_pubs} publications). *Kunpeszér 18.8 km distance reflects discordant AADR GPS coordinates for the same village "
        "(KFP-7×KUP004 caught on 22-chr duplicate hold). Panel C shows unconfounded multi-autosome sharing (EUR-ref ratio ≈ 1.00) across all three >=25 km discoveries.",
        ha="center", fontsize=7.0, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"carpathian_migration_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'carpathian_migration_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
