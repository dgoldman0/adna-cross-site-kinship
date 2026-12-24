#!/usr/bin/env python3
"""Build 3-panel summary figure for Study 48 (48_steppe_altai/):
  Panel A: Pan-Steppe, Altai & Tian Shan geographic map (596 genomes: 280 focal + 316
           Steppe seam anchors) highlighting cross-border kinship bridges, the 5-person
           Boz-Barmak Saka kindred, Berel date-conflict links, and the 1,190 km AADR
           homonymous-village GPS correction for Sargat Bogdanovka -> Bogdanovo-2 (Omsk).
  Panel B: Unified 596-genome adaptive kinship screen (z_all vs. z_tv, 173,092 pairs)
           showing 36/38 archive controls, 18 exported focal panel links, upgraded Study 46
           cross-border bridges, and archival corrections.
  Panel C: Multi-chromosome 4-way pHMM total cM and 0/135 nearest-ancestry null tracts
           across headline Study 48 cross-border, cross-publication, and seam discoveries.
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
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
    })

    people = load_tsv(OUT / "people.tsv")
    leads = load_tsv(OUT / "main_leads.tsv")
    dist = load_tsv(OUT / "distant_leads.tsv")

    fig = plt.figure(figsize=(14.4, 10.6), dpi=300, facecolor="white")
    gs_top = gridspec.GridSpec(1, 1, left=0.058, right=0.975, top=0.885, bottom=0.535)
    gs_bot = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.05], wspace=0.38, left=0.058, right=0.975, top=0.435, bottom=0.068)

    fig.suptitle(
        "Study 48: Joint Iron Age & Early Migration Eurasian Steppe, Altai & Tian Shan (596 Genomes; 173,092 Pairs)",
        fontsize=11.8, fontweight="bold", y=0.974, color="#1a1a1a",
    )
    fig.text(
        0.5, 0.941,
        "280 new focal burials + 316 Steppe seam anchors  |  36/38 controls (6/6 cross-site)  |  "
        "18 focal 12 cM links  |  Upgraded Study 46 bridges + 1,190 km GPS & 400 yr Berel archival fixes",
        ha="center", va="center", fontsize=8.5, color="#444444",
    )

    # =========================================================================
    # PANEL A: Pan-Steppe Geographic Map
    # =========================================================================
    axA = fig.add_subplot(gs_top[0, 0])
    axA.set_facecolor("#f7f9fc")

    # Background scatter of all 596 geolocated sites
    f_lon, f_lat, s_lon, s_lat = [], [], [], []
    for r in people:
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        lt, ln = float(r["lat"]), float(r["lon"])
        if 34 <= lt <= 62 and 48 <= ln <= 116:
            if r["group"] == "focal":
                f_lon.append(ln); f_lat.append(lt)
            else:
                s_lon.append(ln); s_lat.append(lt)

    axA.scatter(s_lon, s_lat, s=16, c="#b8c4d0", alpha=0.65, edgecolors="none", zorder=2, label="Steppe seam anchors (n = 316: KZ, MN, XJ)")
    axA.scatter(f_lon, f_lat, s=22, c="#4e79a7", alpha=0.72, edgecolors="#1f3a57", lw=0.35, zorder=3, label="Study 48 focal burials (n = 280)")

    # Key bridges (exact coordinates)
    # 1. BSB002 (50.62, 57.62) x MJ-56 (51.99, 58.31) -> 160.5 km KZ-RU
    axA.add_patch(FancyArrowPatch((57.62, 50.62), (58.31, 51.99), connectionstyle="arc3,rad=0.25",
                                  arrowstyle="<->", mutation_scale=9, lw=2.0, color="#e15759", zorder=5))
    # 2. Bogdanovka AADR GPS error (56.77, 52.13) --dashed--> Bogdanovo-2 Omsk (73.96, 55.70)
    axA.add_patch(FancyArrowPatch((56.77, 52.13), (73.96, 55.70), connectionstyle="arc3,rad=-0.16",
                                  arrowstyle="->", mutation_scale=11, lw=1.9, ls="--", color="#b07aa1", zorder=5))
    # 3. AKB001/NUR002 (75.0, 49.0) x C4255 (83.83, 46.39) -> 715-735 km
    axA.add_patch(FancyArrowPatch((75.0, 49.0), (83.83, 46.39), connectionstyle="arc3,rad=-0.18",
                                  arrowstyle="<->", mutation_scale=10, lw=2.2, color="#d95f02", zorder=5))
    # 4. C2042 (90.75, 46.48) x I6263 (88.38, 48.68) -> 302 km
    axA.add_patch(FancyArrowPatch((90.75, 46.48), (88.38, 48.68), connectionstyle="arc3,rad=-0.22",
                                  arrowstyle="<->", mutation_scale=10, lw=2.2, color="#1b9e77", zorder=5))
    # 5. RISE497 (90.19, 52.95) x RISE554 (92.87, 56.05) -> 385 km
    axA.add_patch(FancyArrowPatch((90.19, 52.95), (92.87, 56.05), connectionstyle="arc3,rad=0.18",
                                  arrowstyle="<->", mutation_scale=9, lw=1.8, color="#59a14f", zorder=5))
    # 6. ATS001 (104.3, 47.9) x DA39 (101.2, 47.6) -> 348 km
    axA.add_patch(FancyArrowPatch((101.2, 47.6), (104.3, 47.9), connectionstyle="arc3,rad=0.22",
                                  arrowstyle="<->", mutation_scale=9, lw=1.7, color="#76b7b2", zorder=5))

    # Highlight key discovery hubs (only plot dot for site hubs, not mid-arrow bridges)
    hubs = [
        (58.0, 51.3, "BSB002×MJ-56 (160 km)\nKZ × RU (88 cM 4-way)", 55.2, 45.2, "center", "#c43c3e", False),
        (73.96, 55.70, "Bogdanovka → Bogdanovo-2\n1,190 km AADR GPS fix!\nBGD001×I30387 (239 cM + IBD2)", 67.2, 57.6, "center", "#7d4b71", True),
        (77.2, 42.4, "Boz-Barmak (Issyk-Kul)\n5-person unannot. Saka kindred", 73.5, 38.8, "center", "#2c5f8a", True),
        (86.35, 49.34, "Berel (East KZ)\nBRE024/025/026 × I0562/0563\n(247–316 cM; 400 yr date fix)", 83.2, 53.6, "center", "#8c510a", True),
        (79.6, 48.2, "AKB001/NUR002×C4255\n715–735 km (42.5 cM 4-way)", 79.4, 44.3, "center", "#9e4300", False),
        (89.6, 47.6, "C2042×I6263 (302 km)\n98.9 cM 4-way (3 chrs)", 94.0, 44.3, "left", "#0d6b4f", False),
        (91.5, 54.5, "RISE497×RISE554 (385 km)\n12.5 cM (Cisbaikal_LNBA)", 97.5, 56.2, "left", "#2f6b27", False),
        (94.27, 51.53, "Aymyrlyg (Tuva)\nUnannot. 12 cM link", 101.4, 52.0, "left", "#345b82", True),
        (102.8, 47.5, "ATS001×DA39\n(348 km, 67 cM)", 104.0, 43.2, "center", "#3f7d78", False),
    ]
    for lon, lat, lbl, tx, ty, ha, col, draw_dot in hubs:
        if draw_dot:
            axA.scatter([lon], [lat], s=58, c=col, edgecolors="white", lw=0.9, zorder=6)
        axA.annotate(
            lbl, xy=(lon, lat), xytext=(tx, ty), ha=ha, va="center",
            fontsize=6.65, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=col, lw=0.75, alpha=0.95),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, shrinkA=2, shrinkB=4),
            zorder=7,
        )

    axA.set_xlim(49.5, 113.5)
    axA.set_ylim(36.2, 60.5)
    axA.set_xlabel("Longitude (°E)")
    axA.set_ylabel("Latitude (°N)")
    axA.set_title("A. Eurasian Steppe, Altai & Tian Shan kinship geography (1200 BCE – 600 CE)", loc="left", pad=8)
    axA.grid(True, ls=":", lw=0.45, color="#d2dbe6", zorder=0)
    axA.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.0)

    # =========================================================================
    # PANEL B: Adaptive Screen (z_all vs z_tv)
    # =========================================================================
    axB = fig.add_subplot(gs_bot[0, 0])
    axB.axvline(4.43, color="#8fa3bf", ls="--", lw=0.9, zorder=1)
    axB.axhline(2.0, color="#8fa3bf", ls="--", lw=0.9, zorder=1)

    s46_set = {("AKB001", "C4255"), ("C4255", "NUR002"), ("C2042", "I6263")}
    bgd_set = {("BGD001", "I30387"), ("BGD001", "I30386")}
    berel_set = {("BRE024", "I0562"), ("BRE025", "I0563"), ("BRE026", "I0562"), ("BRE013", "BRE018")}

    for r in leads:
        za, zt = float(r["z"]), float(r["z_tv"])
        k = (r["a"], r["b"])
        if za > 46:
            continue
        if k in s46_set:
            axB.scatter([za], [zt], s=105, marker="*", c="#1b9e77" if k[0] == "C2042" else "#d95f02", edgecolors="#222222", lw=0.75, zorder=7)
        elif k in bgd_set:
            axB.scatter([za], [zt], s=78, marker="D", c="#b07aa1", edgecolors="#3b1f33", lw=0.8, zorder=6)
        elif k in berel_set:
            axB.scatter([za], [zt], s=72, marker="^", c="#a6611a", edgecolors="#3d2105", lw=0.8, zorder=6)
        elif k == ("BSB002", "MJ-56"):
            axB.scatter([za], [zt], s=84, marker="P", c="#e15759", edgecolors="#4d1112", lw=0.8, zorder=6)
        elif k == ("RISE497", "RISE554"):
            axB.scatter([za], [zt], s=68, marker="o", c="#59a14f", edgecolors="#1c4017", lw=0.8, zorder=6)
        elif r["recorded"] != "-":
            axB.scatter([za], [zt], s=32, marker="s", c="#95a5a6", edgecolors="#444444", lw=0.5, alpha=0.8, zorder=3)
        elif r["trigger"] == "1":
            axB.scatter([za], [zt], s=34, marker="o", c="#4e79a7", edgecolors="#1b344d", lw=0.5, alpha=0.85, zorder=4)
        else:
            axB.scatter([za], [zt], s=22, marker="x", c="#c95b42", alpha=0.65, lw=1.0, zorder=2)

    ak = dict(fontsize=6.8, fontweight="bold", va="center",
              arrowprops=dict(arrowstyle="-", color="#555555", lw=0.65, shrinkA=1, shrinkB=4))
    axB.annotate("BRE024×I0562 &\nBRE025×I0563\n(400 yr date fix)", xy=(16.68, 11.09), xytext=(27.2, 12.2), color="#75410c", **ak)
    axB.annotate("BGD001×I30387\n(1,190 km GPS fix)", xy=(14.86, 9.34), xytext=(25.5, 7.2), color="#6e3b62", **ak)
    axB.annotate("BSB002×MJ-56\n(160 km KZ×RU)", xy=(14.93, 9.55), xytext=(24.0, 3.8), color="#ad2e30", **ak)
    axB.annotate("C2042×I6263\n(98.9 cM 4-way)", xy=(5.23, 2.83), xytext=(10.2, 3.0), color="#0d6b4f", **ak)
    axB.annotate("AKB001/NUR002×C4255\n& RISE497×RISE554", xy=(4.0, 3.3), xytext=(6.2, 16.5), color="#8c3b00", **ak)

    hB = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor="#95a5a6", markeredgecolor="#444444", ms=5.5, label="Archive controls (36/38 triggered)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#4e79a7", markeredgecolor="#1b344d", ms=5.5, label="Unannotated triggers (Boz-Barmak, Aymyrlyg)"),
        Line2D([0], [0], marker="*", color="none", markerfacecolor="#1b9e77", markeredgecolor="#222222", ms=8.0, label="Study 46 cross-border bridges (upgraded)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#b07aa1", markeredgecolor="#3b1f33", ms=5.8, label="Bogdanovka × Bogdanovo-2 (Omsk Sargat)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="#a6611a", markeredgecolor="#3d2105", ms=6.2, label="Berel cross-publication (PNAS25 × NatComm17)"),
        Line2D([0], [0], marker="P", color="none", markerfacecolor="#e15759", markeredgecolor="#4d1112", ms=6.2, label="BSB002 × MJ-56 (160 km Sarmatian)"),
    ]
    axB.set_xlim(1.8, 42.0)
    axB.set_ylim(0.8, 28.5)
    axB.set_xlabel("Adaptive kinship z-score (all SNPs)")
    axB.set_ylabel("Adaptive kinship z-score (transversions)")
    axB.set_title("B. Unified 596-genome adaptive screen", loc="left", pad=8)
    axB.grid(True, ls=":", lw=0.45, color="#dddddd", zorder=0)
    axB.legend(handles=hB, loc="upper left", frameon=True, framealpha=0.94, edgecolor="#dddddd", fontsize=6.4, borderpad=0.3)

    # =========================================================================
    # PANEL C: 4-way pHMM total cM & 0/135-null tracts across headline pairs
    # =========================================================================
    axC = fig.add_subplot(gs_bot[0, 1])
    dmap = {(r["a"], r["b"]): r for r in dist}
    bars = [
        ("BRE025 × I0563 (Berel, 400 yr fix)",        ("BRE025", "I0563"),   "#a6611a"),
        ("BRE013 × BRE018 (Berel, cross-pub)",        ("BRE013", "BRE018"),  "#c47f35"),
        ("BB.K.10.1 × BB.K.15 (Boz-Barmak)",          ("BB.K.10.1", "BB.K.15"), "#4e79a7"),
        ("BRE024 × I0562 (Berel, 400 yr fix)",        ("BRE024", "I0562"),   "#a6611a"),
        ("BGD001 × I30387 (Bogdanovka GPS fix)",      ("BGD001", "I30387"),  "#b07aa1"),
        ("C2042 × I6263 (302 km XJ × MN)",            ("C2042", "I6263"),    "#1b9e77"),
        ("BSB002 × MJ-56 (160 km KZ × RU)",           ("BSB002", "MJ-56"),   "#e15759"),
        ("AKB001 × C4255 (735 km KZ × XJ)",           ("AKB001", "C4255"),   "#d95f02"),
        ("BGD001 × I30386 (Bogdanovka GPS fix)",      ("BGD001", "I30386"),  "#b07aa1"),
        ("C4255 × NUR002 (715 km KZ × XJ)",           ("C4255", "NUR002"),   "#d95f02"),
        ("BRE026 × I0562 (Berel trio)",               ("BRE026", "I0562"),   "#a6611a"),
        ("RISE497 × RISE554 (385 km, Cisbaikal)",     ("RISE497", "RISE554"),"#59a14f"),
    ]
    ys = np.arange(len(bars))[::-1]
    vals = [float(dmap[k]["common_4way_total_cm"]) for _, k, _ in bars]
    cols = [c for _, _, c in bars]
    axC.barh(ys, vals, height=0.66, color=cols, edgecolor="#222222", lw=0.6, alpha=0.90, zorder=3)
    for y, (_, k, _) in zip(ys, bars):
        r = dmap[k]
        v = float(r["common_4way_total_cm"])
        zn = int(r["zero_null_tracts"])
        sub = r["sub_4way_both"]
        zstr = f" | {zn}× 0/135" if zn > 0 else ""
        axC.text(v + 4.5, y, f"{v:.1f} cM ({sub}/6 sub{zstr})", va="center", ha="left", fontsize=6.7, color="#222222")

    axC.set_yticks(ys)
    axC.set_yticklabels([b[0] for b in bars], fontsize=7.3)
    axC.set_xlim(0, 445)
    axC.set_xlabel("Total 4-way pHMM IBD length ≥ 12 cM (cM)")
    axC.set_title("C. Headline 4-way IBD & 0/135-null validation", loc="left", pad=8)
    axC.grid(True, axis="x", ls=":", lw=0.45, color="#dddddd", zorder=0)

    out_png = FIG / "study48_steppe_altai.png"
    out_pdf = FIG / "study48_steppe_altai.pdf"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Wrote {out_png} ({out_png.stat().st_size} B)")


if __name__ == "__main__":
    main()
