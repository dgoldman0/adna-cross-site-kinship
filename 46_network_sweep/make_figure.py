#!/usr/bin/env python3
"""Build the 3-panel summary figure for Study 46 (46_network_sweep):
  Panel A: Out-of-fold rank-25 SVD cross-panel autosomal screen (z_all vs. z_tv) across
           5,898 AADR genomes (17.39M pairs), contrasting unrelated lineage matches, rejected
           ancestry-structure cross-site leads, the Vienna Basin Avar seam pair, and both
           Iron Age Steppe cross-border kinship bridges.
  Panel B: Geographic arc of the two Iron Age Steppe cross-panel, cross-publication kinship
           discoveries across Kazakhstan, northern Xinjiang, and western Mongolia.
  Panel C: Per-tract mismatch ratios (all SNPs and transversions) against the 135-interval
           nearest-ancestry empirical null (30 endpoint x peer + 105 peer x peer) for both
           Steppe bridges and the Karashoky-1 KSH003 chr10 Mendelian negative control.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.6,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 7.9,
        "legend.fontsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
    })

    lin = load_tsv(OUT / "lineage_exact_180yr.tsv")
    rel = load_tsv(OUT / "relaxed_cross_site_leads.tsv")
    tracts = load_tsv(OUT / "nearest_ancestry_tracts.tsv")

    fig = plt.figure(figsize=(14.0, 11.0), dpi=300, facecolor="white")

    # Separate GridSpecs so Panel C has generous left margin for full tract labels without squeezing A & B
    gs_top = gridspec.GridSpec(
        1, 2,
        width_ratios=[1.08, 1.0],
        wspace=0.19,
        left=0.06, right=0.975, top=0.875, bottom=0.545,
    )
    gs_bot = gridspec.GridSpec(
        1, 1,
        left=0.33, right=0.975, top=0.430, bottom=0.060,
    )

    fig.suptitle(
        "Study 46: Full 19-Panel Cross-Panel Network Scan (6,088 Profiles; 17.39M AADR Pairs)",
        fontsize=12.4, fontweight="bold", y=0.974, color="#1a1a1a",
    )
    fig.text(
        0.5, 0.942,
        "Zero cross-panel duplicate holds   |   2,003/2,085 within-panel controls recovered   |   "
        "179 split-cemetery seam bridges   |   2 cross-border Iron Age Steppe kinship bridges",
        ha="center", va="center", fontsize=8.8, color="#444444",
    )

    # =========================================================================
    # PANEL A: OOF rank-25 SVD screen (z_all vs z_tv) on cross-site frontier
    # =========================================================================
    axA = fig.add_subplot(gs_top[0, 0])

    bg_x, bg_y, dual_x, dual_y = [], [], [], []
    seen_dual = set()
    elev_keys = {
        ("AKB001.AG", "C4255.AG.SG"), ("C4255.AG.SG", "NUR002.AG"),
        ("C2042.AG", "I6263.AG"), ("I14790.AG", "I14791.AG"),
        ("C4255.AG.SG", "KSH003.AG"),
    }
    for r in lin:
        if r["oof_z_all"] in ("not_in_aadr2m", "low_overlap"):
            continue
        k = (r["a"], r["b"])
        za, zt = float(r["oof_z_all"]), float(r["oof_z_tv"])
        if r["dual_exact_y_mt"] == "1":
            if k not in seen_dual:
                seen_dual.add(k)
                dual_x.append(za); dual_y.append(zt)
        elif k not in elev_keys:
            bg_x.append(za); bg_y.append(zt)

    y_lo, y_hi = -2.6, 8.6
    axA.axvspan(5.0, 14.5, ymin=(2.5 - y_lo) / (y_hi - y_lo), ymax=1.0,
                color="#f3f6fb", zorder=0)
    axA.axvline(5.0, color="#8fa3bf", ls="--", lw=0.9, zorder=1)
    axA.axhline(2.5, color="#8fa3bf", ls="--", lw=0.9, zorder=1)
    axA.text(5.2, 8.32, "Relaxed cross-site screen\n(r ≤ 0.980, z ≥ 5.0, z_tv ≥ 2.5)",
             fontsize=7.2, color="#3b5370", va="top", ha="left")

    axA.scatter(bg_x, bg_y, s=8, c="#c8cdd4", alpha=0.50, edgecolors="none",
                label="Unrelated exact ≤180 yr Y/mt matches (n = 4,095)", zorder=2)
    axA.scatter(dual_x, dual_y, s=30, marker="D", facecolors="none", edgecolors="#2f3e4e",
                lw=1.0, label="Dual-exact Y+mt matches (6/6 unrelated)", zorder=3)

    rej_x, rej_y = [], []
    for r in rel:
        a, b = r["a"], r["b"]
        za, zt = float(r["oof_z_all"]), float(r["oof_z_tv"])
        if (a, b) in {
            ("AKB001.AG", "C4255.AG.SG"), ("C4255.AG.SG", "NUR002.AG"),
            ("C4255.AG.SG", "KSH001.AG"), ("C4255.AG.SG", "KSH003.AG"),
            ("C2042.AG", "I6263.AG"), ("CSK032.AG", "MGS292.AG"),
        }:
            continue
        rej_x.append(za); rej_y.append(zt)

    axA.scatter(rej_x, rej_y, s=36, marker="x", c="#c95b42", lw=1.35,
                label="Rejected cross-site ancestry leads (16/20; 0 cM)", zorder=4)

    pts = {(r["a"], r["b"]): (float(r["oof_z_all"]), float(r["oof_z_tv"])) for r in rel}

    vx, vy = pts[("CSK032.AG", "MGS292.AG")]
    axA.scatter([vx], [vy], s=54, marker="s", c="#2c7bb6", edgecolors="#103654", lw=0.8,
                label="Avar split-panel seam (CSK032×MGS292, 16 km)", zorder=5)

    axA.scatter(
        [pts[("AKB001.AG", "C4255.AG.SG")][0], pts[("C4255.AG.SG", "NUR002.AG")][0], pts[("C4255.AG.SG", "KSH001.AG")][0]],
        [pts[("AKB001.AG", "C4255.AG.SG")][1], pts[("C4255.AG.SG", "NUR002.AG")][1], pts[("C4255.AG.SG", "KSH001.AG")][1]],
        s=[98, 72, 52], marker="*", c="#d95f02", edgecolors="#5c2400", lw=0.7,
        label="Tasmola × Eminhuojierte (713–735 km, Y=R-YP1548)", zorder=6,
    )
    axA.scatter(
        [pts[("C4255.AG.SG", "KSH003.AG")][0]], [pts[("C4255.AG.SG", "KSH003.AG")][1]],
        s=42, marker="o", facecolors="white", edgecolors="#d95f02", lw=1.25,
        label="KSH003 × C4255 (clan brother; 0/135 tracts = 0)", zorder=5,
    )

    cx, cy = pts[("C2042.AG", "I6263.AG")]
    axA.scatter([cx], [cy], s=108, marker="*", c="#1b9e77", edgecolors="#084030", lw=0.7,
                label="Chaganguole × Tsagaan-Uul (302 km, mt=H5a1)", zorder=6)

    ann_kw = dict(fontsize=7.2, fontweight="bold", va="center",
                  arrowprops=dict(arrowstyle="-", color="#555555", lw=0.7, shrinkA=1, shrinkB=4))
    axA.annotate("AKB001×C4255\n(735 km, 25 cM 4-way)",
                 xy=pts[("AKB001.AG", "C4255.AG.SG")], xytext=(7.2, 6.7), color="#9e4300", **ann_kw)
    axA.annotate("NUR002×C4255",
                 xy=pts[("C4255.AG.SG", "NUR002.AG")], xytext=(5.15, 5.45), color="#9e4300", **ann_kw)
    axA.annotate("C2042×I6263\n(302 km, 7 tracts)",
                 xy=(cx, cy), xytext=(10.95, 3.70), color="#0d6b4f", **ann_kw)
    axA.annotate("CSK032×MGS292",
                 xy=(vx, vy), xytext=(8.6, 1.35), color="#1a5582", **ann_kw)
    axA.annotate("KSH001 / KSH003",
                 xy=(6.18, 1.98), xytext=(5.45, 0.35), color="#8c4400",
                 fontsize=7.0, va="center",
                 arrowprops=dict(arrowstyle="-", color="#777777", lw=0.65, shrinkA=1, shrinkB=4))
    axA.annotate("LP115_5×gun011 &\nEAS003×LP115_5\n(ancestry null)",
                 xy=(11.65, 5.65), xytext=(10.75, 7.6), color="#9c3823",
                 fontsize=6.9, va="center",
                 arrowprops=dict(arrowstyle="-", color="#b85d48", lw=0.65, shrinkA=1, shrinkB=4))

    axA.text(
        0.02, 0.97,
        "Above frame:\n• 2,003/2,085 controls (med z=28.3)\n• 179 split-cemetery seams (z=13.5–85.2)",
        transform=axA.transAxes, fontsize=6.9, va="top", ha="left", color="#333333",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fafafa", edgecolor="#cccccc", lw=0.7),
    )

    axA.set_xlim(-2.8, 14.5)
    axA.set_ylim(y_lo, y_hi)
    axA.set_xlabel("Out-of-fold rank-25 SVD z-score (all autosomal SNPs)")
    axA.set_ylabel("Out-of-fold rank-25 SVD z-score (transversions)")
    axA.set_title("A. Cross-panel autosomal screen (cross-site frontier)", loc="left", pad=9)
    axA.grid(True, ls=":", lw=0.45, color="#dddddd", zorder=0)
    axA.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#dddddd",
               fontsize=6.55, handletextpad=0.3, borderpad=0.32, labelspacing=0.24)

    # =========================================================================
    # PANEL B: Central Asian Steppe & Altai Cross-Border Kinship Map
    # =========================================================================
    axB = fig.add_subplot(gs_top[0, 1])
    axB.set_facecolor("#f7f9fc")

    # Schematic topographic cues (well separated from text boxes)
    altai_lon = np.array([84.6, 86.8, 88.8, 91.2, 93.8])
    altai_lat = np.array([49.6, 48.9, 47.9, 46.8, 45.5])
    axB.plot(altai_lon, altai_lat, color="#c9c2b2", lw=11, alpha=0.42, solid_capstyle="round", zorder=1)
    axB.text(86.4, 48.35, "Altai Mts.", fontsize=7.2, style="italic", color="#6d6452",
             rotation=-23, ha="center", va="center", zorder=2)

    tarb_lon = np.array([79.2, 81.6, 83.8])
    tarb_lat = np.array([47.6, 47.2, 46.9])
    axB.plot(tarb_lon, tarb_lat, color="#d6cfc0", lw=7, alpha=0.40, solid_capstyle="round", zorder=1)
    axB.text(79.3, 46.55, "Tarbagatai /\nDzungarian corridor", fontsize=6.8,
             style="italic", color="#756c5b", ha="center", va="top", zorder=2)

    # Schematic international borders
    kz_cn_lon = [79.5, 81.2, 82.6, 83.2, 85.4, 86.7, 87.6]
    kz_cn_lat = [44.2, 45.2, 46.6, 47.1, 47.4, 48.6, 49.2]
    axB.plot(kz_cn_lon, kz_cn_lat, ls="--", lw=0.95, color="#9aa5b1", zorder=2)
    cn_mn_lon = [87.6, 88.2, 89.2, 90.4, 91.6, 93.4]
    cn_mn_lat = [49.2, 48.4, 47.7, 46.7, 45.9, 45.0]
    axB.plot(cn_mn_lon, cn_mn_lat, ls="--", lw=0.95, color="#9aa5b1", zorder=2)

    axB.text(72.0, 51.85, "KAZAKHSTAN", fontsize=8.1, fontweight="bold", color="#6c7a89", alpha=0.88)
    axB.text(85.3, 44.15, "XINJIANG (CHINA)", fontsize=8.1, fontweight="bold", color="#6c7a89", alpha=0.88)
    axB.text(92.4, 51.45, "WESTERN\nMONGOLIA", fontsize=7.8, fontweight="bold", color="#6c7a89", alpha=0.88, ha="center")

    karaganda = (74.98, 49.05)
    emin = (83.83, 46.39)
    chag = (90.75, 46.48)
    tsag = (88.38, 48.68)

    axB.add_patch(FancyArrowPatch(
        karaganda, emin, connectionstyle="arc3,rad=-0.20",
        arrowstyle="<->", mutation_scale=11, lw=2.3, color="#d95f02", zorder=4,
    ))
    axB.add_patch(FancyArrowPatch(
        chag, tsag, connectionstyle="arc3,rad=-0.22",
        arrowstyle="<->", mutation_scale=11, lw=2.3, color="#1b9e77", zorder=4,
    ))

    axB.scatter([74.76, 75.16, 75.19], [48.94, 49.11, 49.12], s=[72, 55, 55],
                c="#d95f02", edgecolors="#4d1e00", lw=0.9, zorder=6,
                label="iron_age_kazakhstan (Gnecchi-Ruscone 2021)")
    axB.scatter([emin[0], chag[0]], [emin[1], chag[1]], s=78, marker="D",
                c="#7570b3", edgecolors="#2b2654", lw=0.9, zorder=6,
                label="xinjiang (Kumar 2022)")
    axB.scatter([tsag[0]], [tsag[1]], s=84, marker="^",
                c="#1b9e77", edgecolors="#073d2d", lw=0.9, zorder=6,
                label="xiongnu_mongolia (Wang 2021)")

    # Zero-overlap label boxes
    axB.text(74.4, 48.42, "Karaganda Tasmola clan\nAkbeit-1 (AKB001) • Nurken-2 (NUR002)\nKarashoky-1 (KSH001, KSH003)\n826–541 calBCE",
             fontsize=6.9, ha="center", va="top", color="#3a1900",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#fff5eb", edgecolor="#d95f02", lw=0.8), zorder=7)

    axB.text(79.1, 49.65, "Bridge A: 713–735 km\nY = R-YP1548  |  ~4th–5th deg\nAKB001, NUR002 & KSH001 × C4255\nShared chr10, chr8, chr11, chr6",
             fontsize=6.85, ha="center", va="bottom", color="#8c3b00", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#d95f02", lw=0.85, alpha=0.96), zorder=7)

    axB.text(83.8, 45.75, "Eminhuojierte (C4255)\n728–406 calBCE",
             fontsize=7.0, ha="center", va="top", color="#2c265c", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f5f3fb", edgecolor="#7570b3", lw=0.75), zorder=7)

    axB.text(91.4, 45.82, "Chaganguole (C2042)\n360–103 calBCE",
             fontsize=7.0, ha="center", va="top", color="#2c265c", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f5f3fb", edgecolor="#7570b3", lw=0.75), zorder=7)

    axB.annotate(
        "Tsagaan-Uul (I6263)\n358–170 calBCE (Pazyryk)",
        xy=tsag, xytext=(89.4, 49.95), ha="center", va="bottom",
        fontsize=7.0, color="#094a36", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#eefaf5", edgecolor="#1b9e77", lw=0.75),
        arrowprops=dict(arrowstyle="-", color="#1b9e77", lw=0.8, shrinkA=2, shrinkB=5),
        zorder=7,
    )

    axB.text(92.65, 48.05, "Bridge B: 302 km\nmt = H5a1 | ~4th deg\n7 tracts (20–56 cM)\nGK +55.5/+25.5 LL",
             fontsize=6.9, ha="center", va="center", color="#09523c", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#1b9e77", lw=0.85, alpha=0.96), zorder=7)

    axB.set_xlim(69.4, 96.2)
    axB.set_ylim(43.3, 52.6)
    axB.set_xlabel("Longitude (°E)")
    axB.set_ylabel("Latitude (°N)")
    axB.set_title("B. Cross-border Iron Age Steppe kinship bridges", loc="left", pad=9)
    axB.grid(True, ls=":", lw=0.45, color="#d2dbe6", zorder=0)
    axB.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#cccccc",
               fontsize=6.7, borderpad=0.32, labelspacing=0.24)

    # =========================================================================
    # PANEL C: Localized tract mismatch ratios vs 135 nearest-ancestry nulls
    # =========================================================================
    axC = fig.add_subplot(gs_bot[0, 0])

    want = [
        ("AKB001.AG", "C4255.AG.SG", "common_4way", "10", "40.0", "AKB001 × C4255  |  chr10:40.0–65.1 cM (4-way, 25.1 cM)", "#d95f02", False),
        ("AKB001.AG", "C4255.AG.SG", "pm_tv_c6",    "8",  "51.0", "AKB001 × C4255  |  chr8:51.0–70.0 cM (19.0 cM)", "#d95f02", False),
        ("AKB001.AG", "C4255.AG.SG", "pm_all_c10",  "11", "10.0", "AKB001 × C4255  |  chr11:10.0–48.5 cM (38.5 cM)", "#d95f02", False),
        ("C4255.AG.SG", "NUR002.AG", "pm_all_c10",  "10", "45.5", "NUR002 × C4255  |  chr10:45.5–65.5 cM (same locus, 20.0 cM)", "#e68a2e", False),
        ("C4255.AG.SG", "NUR002.AG", "pm_tv_c6",    "8",  "53.5", "NUR002 × C4255  |  chr8:53.5–69.0 cM (same locus, 15.5 cM)", "#e68a2e", False),
        ("C4255.AG.SG", "NUR002.AG", "pm_all_c10",  "11", "15.5", "NUR002 × C4255  |  chr11:15.5–51.5 cM (same locus, 36.0 cM)", "#e68a2e", False),
        ("C4255.AG.SG", "NUR002.AG", "pm_all_c10",  "6",  "139.0","NUR002 × C4255  |  chr6:139.0–162.0 cM (23.0 cM)", "#e68a2e", False),
        ("C4255.AG.SG", "KSH001.AG", "pm_all_c10",  "6",  "71.0", "KSH001 × C4255  |  chr6:71.0–99.5 cM (28.5 cM)", "#b35806", False),
        ("C4255.AG.SG", "KSH001.AG", "pm_all_c10",  "1",  "189.0","KSH001 × C4255  |  chr1:189.0–246.5 cM (57.5 cM)", "#b35806", False),
        ("C4255.AG.SG", "KSH003.AG", "neg_ctrl_chr10_window", "10", "40.0", "KSH003 × C4255  |  chr10:40.0–72.2 cM [Mendelian neg. ctrl]", "#777777", True),
        ("C2042.AG", "I6263.AG", "pm_all_c10", "1",  "153.5", "C2042 × I6263   |  chr1:153.5–209.5 cM (56.0 cM)", "#1b9e77", False),
        ("C2042.AG", "I6263.AG", "pm_all_c10", "4",  "102.5", "C2042 × I6263   |  chr4:102.5–127.0 cM (24.5 cM)", "#1b9e77", False),
        ("C2042.AG", "I6263.AG", "pm_all_c10", "8",  "30.5",  "C2042 × I6263   |  chr8:30.5–72.5 cM (42.0 cM)", "#1b9e77", False),
        ("C2042.AG", "I6263.AG", "pm_all_c10", "9",  "26.5",  "C2042 × I6263   |  chr9:26.5–57.5 cM (31.0 cM)", "#1b9e77", False),
        ("C2042.AG", "I6263.AG", "pm_all_c10", "17", "58.5",  "C2042 × I6263   |  chr17:58.5–79.0 cM (20.5 cM)", "#1b9e77", False),
        ("C2042.AG", "I6263.AG", "pm_all_c10", "19", "41.0",  "C2042 × I6263   |  chr19:41.0–85.0 cM (44.0 cM)", "#1b9e77", False),
    ]

    lookup = {
        (r["a"], r["b"], r["tract_source"], r["chrom"], r["start_cm"]): r
        for r in tracts
    }
    rows_plot = [(key[5], key[6], key[7], lookup[key[:5]]) for key in want]
    n_rows = len(rows_plot)
    ys = np.arange(n_rows)[::-1]

    axC.axvline(0.75, color="#3b7a57", ls="--", lw=1.05, alpha=0.85, zorder=1)
    axC.axvline(1.00, color="#666666", ls=":", lw=1.0, alpha=0.85, zorder=1)
    axC.text(0.754, n_rows - 0.15, "IBD1 expectation (0.75)", fontsize=7.5, color="#2c5e42",
             fontweight="bold", va="bottom", ha="left")
    axC.text(1.004, n_rows - 0.15, "Unrelated baseline (1.00)", fontsize=7.5, color="#555555",
             va="bottom", ha="left")

    for sep_idx in (3, 7, 10):
        axC.axhline(ys[sep_idx - 1] - 0.5, color="#e0e4e8", lw=0.9, ls="-", zorder=0)
    axC.axhspan(ys[9] - 0.44, ys[9] + 0.44, color="#f4f4f4", zorder=0)

    for idx, (lbl, col, is_neg, r) in enumerate(rows_plot):
        y = ys[idx]
        ra, rt = float(r["all_ratio"]), float(r["tv_ratio"])
        null_lo = min(float(r["ep_all_min"]), float(r["pp_all_min"]))
        pp_med = float(r["pp_all_med"])
        ep_med = float(r["ep_all_med"])

        axC.plot([null_lo, pp_med + 0.03], [y, y], color="#cfd6de", lw=6.0, solid_capstyle="butt", zorder=2)
        axC.scatter([ep_med, pp_med], [y, y], s=20, marker="|", color=["#6b7888", "#333f4d"], lw=1.5, zorder=3)

        axC.scatter([ra], [y], s=56 if not is_neg else 46, marker="o",
                    facecolors="white" if is_neg else col, edgecolors="#222222" if not is_neg else "#555555",
                    lw=0.9 if not is_neg else 1.3, zorder=5)
        axC.scatter([rt], [y], s=40, marker="D", facecolors="none",
                    edgecolors=col if not is_neg else "#777777", lw=1.25, zorder=6)

        na, nt = r["null_le_pair_all"], r["null_le_pair_tv"]
        txt = f"all={ra:.2f} ({na}/135) | TV={rt:.2f} ({nt}/135)"
        axC.text(1.098, y, txt, va="center", ha="left", fontsize=7.3,
                 fontfamily="DejaVu Sans Mono",
                 color="#666666" if is_neg else "#222222",
                 fontweight="normal" if is_neg else "bold")

    axC.set_yticks(ys)
    axC.set_yticklabels([x[0] for x in rows_plot], fontsize=7.6)
    for tick, (_, _, is_neg, _) in zip(axC.get_yticklabels(), rows_plot):
        tick.set_color("#555555" if is_neg else "#1d1d1d")

    axC.set_xlim(0.46, 1.48)
    axC.set_ylim(-0.7, n_rows + 0.55)
    axC.set_xticks([0.50, 0.60, 0.70, 0.75, 0.80, 0.90, 1.00, 1.08])
    axC.set_xlabel("Observed pairwise mismatch ratio inside tract (normalized to 30 nearest-ancestry peers)")
    axC.grid(True, axis="x", ls=":", lw=0.45, color="#e3e7ec", zorder=0)

    # Panel C title and single-row legend cleanly ABOVE the axes box (zero overlap with data rows!)
    fig.text(
        0.06, 0.478,
        "C. Localized IBD1 tract validation vs. 135 nearest-ancestry null intervals (30 endpoint × peer + 105 peer × peer)",
        fontsize=10.0, fontweight="bold", color="#1a1a1a", ha="left", va="bottom",
    )
    handles_c = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#d95f02", markeredgecolor="#222222", ms=6.5, label="All-SNP ratio (Tasmola × Eminhuojierte)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#1b9e77", markeredgecolor="#222222", ms=6.5, label="All-SNP ratio (Chaganguole × Tsagaan-Uul)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="none", markeredgecolor="#333333", ms=5.6, lw=1.2, label="Transversion (TV) ratio"),
        Line2D([0], [0], color="#cfd6de", lw=5.8, label="135-pair empirical null (min → peer med)"),
    ]
    axC.legend(handles=handles_c, loc="lower left", bbox_to_anchor=(-0.415, 1.022),
               ncol=4, frameon=True, framealpha=0.96, edgecolor="#d4d8de", fontsize=7.2,
               columnspacing=1.2, handletextpad=0.4, borderpad=0.32)

    out_png = FIG / "study46_network_sweep.png"
    out_pdf = FIG / "study46_network_sweep.pdf"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Wrote {out_png} ({out_png.stat().st_size} B) and {out_pdf} ({out_pdf.stat().st_size} B)")


if __name__ == "__main__":
    main()
