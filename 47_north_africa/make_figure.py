#!/usr/bin/env python3
"""Build 3-panel summary figure for Study 47 (47_north_africa/):
  Panel A: Geographic overview of North Africa, Canary Islands & Nile Corridor showing
           Substudy 47A (Maghreb prehistory & Canary Amazigh), Substudy 47B (Kulubnarti
           Christian Nubia), and owned Punic/Roman/Egyptian seam anchors.
  Panel B: Substudy 47A (Maghreb & Canary Islands) adaptive screen (z_all vs. z_tv),
           contrasting Kerkouene seam controls, Gran Canaria gun005 x gun008, Punta Azul
           El Hierro CAN.001/003/004, Paleolithic Taforalt TAF012 x TAF014, and rejected
           diachronic/cross-site ancestry leads.
  Panel C: Substudy 47B (Kulubnarti Christian Nubia, Sudan) adaptive screen & kindred
           expansion (13/15 archive controls incl. cross-cemetery I17450 x I19015 plus
           unannotated 21-S-46 distant-kinship additions).
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

HERE = Path(__file__).resolve().parent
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
        "legend.fontsize": 7.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
    })

    p47a = load_tsv(HERE / "maghreb_canaries/outputs/people.tsv")
    l47a = load_tsv(HERE / "maghreb_canaries/outputs/main_leads.tsv")
    l47b = load_tsv(HERE / "nubia_kulubnarti/outputs/main_leads.tsv")

    fig = plt.figure(figsize=(14.2, 9.6), dpi=300, facecolor="white")
    gs_top = gridspec.GridSpec(1, 1, left=0.06, right=0.975, top=0.885, bottom=0.535)
    gs_bot = gridspec.GridSpec(1, 2, wspace=0.22, left=0.06, right=0.975, top=0.435, bottom=0.075)

    fig.suptitle(
        "Study 47: North Africa, Canary Islands Amazigh & Medieval Christian Nubia (112 New Focal Profiles)",
        fontsize=12.0, fontweight="bold", y=0.972, color="#1a1a1a",
    )
    fig.text(
        0.5, 0.938,
        "47A Maghreb & Canary Islands (47 focal + 75 anchors/refs)   |   "
        "47B Kulubnarti Christian Nubia, Sudan (65 focal + 42 anchors/refs; 13/15 controls)",
        ha="center", va="center", fontsize=8.7, color="#444444",
    )

    # =========================================================================
    # PANEL A: Geographic Map of North Africa, Canary Islands & Nile Corridor
    # =========================================================================
    axA = fig.add_subplot(gs_top[0, 0])
    axA.set_facecolor("#f4f8fb")

    # Simple clean schematic coastline / geographic cues (Mediterranean, Sahara, Nile)
    # Approximate North African Mediterranean + Atlantic coast trace
    coast_lon = [-17.5, -13.2, -9.8, -6.8, -5.6, -2.0, 3.0, 8.5, 10.6, 11.2, 15.2, 20.0, 25.0, 30.0, 32.5, 34.8, 37.2, 39.0]
    coast_lat = [21.0,  27.8, 30.4, 34.0, 35.8, 35.2, 36.8, 37.0, 36.9, 33.8, 32.2, 32.9, 31.6, 31.2, 31.3, 29.5, 22.0, 18.0]
    axA.plot(coast_lon, coast_lat, color="#8ea4b8", lw=1.2, zorder=1)
    # Nile corridor trace
    nile_lon = [31.2, 31.2, 30.8, 32.7, 32.9, 31.3, 30.6, 30.8, 32.5]
    nile_lat = [31.2, 30.0, 28.0, 25.7, 24.0, 22.0, 21.1, 19.0, 15.6]
    axA.plot(nile_lon, nile_lat, color="#6fa3d4", lw=1.6, alpha=0.75, zorder=1)
    axA.text(10.0, 24.2, "S A H A R A", fontsize=11.0, fontweight="bold", color="#b8b09c", alpha=0.65, ha="center")
    axA.text(15.5, 35.0, "Mediterranean Sea", fontsize=8.0, style="italic", color="#6a89a7", ha="center")
    axA.text(-16.2, 31.8, "Atlantic\nOcean", fontsize=7.6, style="italic", color="#6a89a7", ha="center")

    # Plot 47A & 47B sites by category (exact coordinates + known island coords for Canary Islands)
    sites_plot = [
        # (lon, lat, label, dx, dy, ha, color, marker, size, cat)
        (-17.95, 27.74, "El Hierro: Punta Azul (4)\nCAN.001/003/004", -17.6, 24.2, "left", "#d95f02", "D", 75, "47A Canary"),
        (-16.55, 28.27, "Tenerife & La Gomera (9)\ngun011, CAN.042/048", -12.0, 26.1, "left", "#d95f02", "D", 68, "47A Canary"),
        (-15.58, 27.95, "Gran Canaria (7)\ngun005 × gun008 (56 cM)", -13.2, 30.8, "left", "#d95f02", "D", 78, "47A Canary"),
        (-2.40,  34.81, "Taforalt Cave (5, 12.5 ka BCE)\nTAF012 × TAF014", -1.5, 31.8, "center", "#7570b3", "o", 74, "47A Morocco"),
        (-6.20,  34.05, "Moroccan Neolithic (12)\nIAM, KTG, KEB, SKH", -7.8, 36.2, "right", "#7570b3", "o", 72, "47A Morocco"),
        (9.55,   36.15, "Tunisia/Algeria Prehistory (9)\nLipson 2025 (6.2–3.9 ka BCE)", 7.2, 31.0, "center", "#54278f", "s", 66, "47A East Maghreb"),
        (10.80,  36.85, "Owned Punic/Roman seam (45)\nKerkouene, Carthage, Sitifis", 14.5, 37.3, "left", "#7f8c8d", "^", 55, "Owned anchor"),
        (30.95,  28.25, "Owned Egypt anchors (2)\nNuwayrat (2700 BCE) & Abusir", 26.5, 28.5, "right", "#7f8c8d", "^", 55, "Owned anchor"),
        (30.65,  21.06, "47B Kulubnarti, Sudan (65 focal)\n711–960 CE  |  21-S-46 & 21-R-2\n13/15 controls + 3 unannot. leads", 24.5, 23.0, "right", "#1b9e77", "*", 150, "47B Nubia"),
    ]
    seen_cats = set()
    for lon, lat, lbl, tx, ty, ha, col, mk, sz, cat in sites_plot:
        lab = cat if cat not in seen_cats else None
        seen_cats.add(cat)
        axA.scatter([lon], [lat], s=sz, marker=mk, c=col, edgecolors="#222222", lw=0.75, zorder=6, label=lab)
        axA.annotate(
            lbl, xy=(lon, lat), xytext=(tx, ty), ha=ha, va="center",
            fontsize=6.9, fontweight="bold" if col != "#7f8c8d" else "normal",
            color="#222222" if col != "#7f8c8d" else "#555555",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=col, lw=0.75, alpha=0.94),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, shrinkA=2, shrinkB=4),
            zorder=7,
        )

    axA.set_xlim(-20.2, 38.5)
    axA.set_ylim(18.2, 39.2)
    axA.set_xlabel("Longitude (°E)")
    axA.set_ylabel("Latitude (°N)")
    axA.set_title("A. Study 47 geographic coverage across North Africa, Canary Islands & the Nile Corridor", loc="left", pad=8)
    axA.grid(True, ls=":", lw=0.45, color="#d0dbe6", zorder=0)
    axA.legend(loc="lower right", ncol=3, frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=6.9)

    # =========================================================================
    # PANEL B: 47A Maghreb & Canary Islands screen (z_all vs z_tv)
    # =========================================================================
    axB = fig.add_subplot(gs_bot[0, 0])
    axB.axvline(4.43, color="#8fa3bf", ls="--", lw=0.9, zorder=1)
    axB.axhline(2.0, color="#8fa3bf", ls="--", lw=0.9, zorder=1)

    for r in l47a:
        za, zt = float(r["z"]), float(r["z_tv"])
        a, b = r["a"], r["b"]
        if r["recorded"] != "-":
            axB.scatter([za], [zt], s=42, marker="s", c="#7f8c8d", edgecolors="#2c3e50", lw=0.7, zorder=4)
        elif (a, b) == ("gun005", "gun008"):
            axB.scatter([za], [zt], s=110, marker="*", c="#d95f02", edgecolors="#4d1e00", lw=0.8, zorder=6)
        elif a.startswith("CAN.00") and b.startswith("CAN.00"):
            axB.scatter([za], [zt], s=65, marker="D", c="#e68a2e", edgecolors="#5c2800", lw=0.8, zorder=5)
        elif (a, b) == ("TAF012", "TAF014"):
            axB.scatter([za], [zt], s=78, marker="^", c="#7570b3", edgecolors="#282357", lw=0.8, zorder=6)
        else:
            axB.scatter([za], [zt], s=36, marker="x", c="#c95b42", lw=1.3, zorder=4)

    # Legend proxies
    from matplotlib.lines import Line2D
    hB = [
        Line2D([0], [0], marker="*", color="none", markerfacecolor="#d95f02", markeredgecolor="#4d1e00", ms=8.5, label="Gran Canaria gun005×gun008 (56 cM 4-way)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#e68a2e", markeredgecolor="#5c2800", ms=6.0, label="El Hierro Punta Azul (CAN.001/003/004)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="#7570b3", markeredgecolor="#282357", ms=6.8, label="Taforalt Cave TAF012×TAF014 (70 cM 4-way)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="#7f8c8d", markeredgecolor="#2c3e50", ms=5.8, label="Kerkouene seam controls (6/7 triggered)"),
        Line2D([0], [0], marker="x", color="none", markeredgecolor="#c95b42", ms=6.0, lw=1.3, label="Rejected ancestry/diachronic leads (0 cM)"),
    ]
    ak = dict(fontsize=7.0, fontweight="bold", va="center",
              arrowprops=dict(arrowstyle="-", color="#555555", lw=0.7, shrinkA=1, shrinkB=4))
    axB.annotate("gun005×gun008\n(Gran Canaria, 20/20 votes)", xy=(16.17, 11.02), xytext=(18.5, 13.8), color="#9e4300", **ak)
    axB.annotate("CAN.001×CAN.004\n(Punta Azul, 1st deg/bottleneck)", xy=(12.81, 7.45), xytext=(16.5, 6.2), color="#9e4300", **ak)
    axB.annotate("CAN.001/004×CAN.003", xy=(8.2, 4.5), xytext=(12.2, 3.0), color="#8c4400", fontsize=6.9, va="center",
                 arrowprops=dict(arrowstyle="-", color="#777777", lw=0.65, shrinkA=1, shrinkB=4))
    axB.annotate("TAF012×TAF014\n(20/20, 70 cM 4-way;\nPleistocene drift adj.)", xy=(3.61, 3.47), xytext=(5.5, 16.5), color="#4a3f8c", **ak)
    axB.annotate("Kerkouene controls\n(I24494×R11780 etc.)", xy=(29.1, 22.2), xytext=(19.5, 24.5), color="#444444", fontsize=7.0, va="center",
                 arrowprops=dict(arrowstyle="-", color="#666666", lw=0.65, shrinkA=1, shrinkB=4))

    axB.set_xlim(1.5, 39.5)
    axB.set_ylim(0.5, 30.8)
    axB.set_xlabel("Adaptive kinship z-score (all SNPs)")
    axB.set_ylabel("Adaptive kinship z-score (transversions)")
    axB.set_title("B. Substudy 47A: Maghreb & Canary Islands screen", loc="left", pad=8)
    axB.grid(True, ls=":", lw=0.45, color="#dddddd", zorder=0)
    axB.legend(handles=hB, loc="upper left", frameon=True, framealpha=0.94, edgecolor="#dddddd", fontsize=6.6, borderpad=0.3)

    # =========================================================================
    # PANEL C: 47B Kulubnarti Christian Nubia screen (z_all vs z_tv)
    # =========================================================================
    axC = fig.add_subplot(gs_bot[0, 1])
    axC.axvline(4.43, color="#8fa3bf", ls="--", lw=0.9, zorder=1)
    axC.axhline(2.0, color="#8fa3bf", ls="--", lw=0.9, zorder=1)

    for r in l47b:
        if r["group_a"] != "focal" or r["group_b"] != "focal":
            continue
        za, zt = float(r["z"]), float(r["z_tv"])
        a, b = r["a"], r["b"]
        if r["recorded"] != "-":
            is_xc = r["site_a"] != r["site_b"]
            axC.scatter([za], [zt], s=72 if is_xc else 46, marker="D" if is_xc else "o",
                        c="#2c7bb6" if is_xc else "#5ab4ac", edgecolors="#0b3d39", lw=0.8, zorder=5)
        elif (a, b) in {("I18521", "I18522"), ("I18518", "I6336"), ("I6324", "I6336")}:
            axC.scatter([za], [zt], s=105, marker="*", c="#1b9e77", edgecolors="#063b2b", lw=0.8, zorder=6)
        else:
            axC.scatter([za], [zt], s=34, marker="x", c="#c95b42", lw=1.2, zorder=4)

    hC = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#5ab4ac", markeredgecolor="#0b3d39", ms=6.2, label="Archive focal controls (13/15 triggered)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#2c7bb6", markeredgecolor="#0b3d39", ms=6.2, label="Cross-cemetery control (I17450×I19015)"),
        Line2D([0], [0], marker="*", color="none", markerfacecolor="#1b9e77", markeredgecolor="#063b2b", ms=8.5, label="Unannotated 21-S-46 4-way leads (n = 3)"),
        Line2D([0], [0], marker="x", color="none", markeredgecolor="#c95b42", ms=5.8, lw=1.2, label="Other unannotated leads (0 cM 4-way)"),
    ]
    axC.annotate("I18521×I18522\n(17 cM 4-way; TV trio\nuniquely pins I18522)", xy=(6.99, 4.22), xytext=(12.4, 2.75), color="#0a5941", **ak)
    axC.annotate("I18518×I6336\n(31 cM 4-way, 5/6 sub)", xy=(5.45, 4.55), xytext=(5.6, 11.4), color="#0a5941", **ak)
    axC.annotate("I6324×I6336\n(20/20, 28 cM all)", xy=(5.78, 2.97), xytext=(5.8, 8.2), color="#0a5941", **ak)
    axC.annotate("Cross-cemetery\nI17450 (21-S-46) ×\nI19015 (21-R-2)", xy=(8.17, 4.65), xytext=(13.2, 12.2), color="#1a5582", **ak)
    axC.annotate("4 exported 12 cM\npanel links (20/20)", xy=(27.8, 16.0), xytext=(17.5, 16.0), color="#17615a", fontsize=7.0, va="center",
                 arrowprops=dict(arrowstyle="-", color="#3b7a73", lw=0.7, shrinkA=1, shrinkB=5))

    axC.set_xlim(2.5, 30.2)
    axC.set_ylim(0.5, 18.6)
    axC.set_xlabel("Adaptive kinship z-score (all SNPs)")
    axC.set_ylabel("Adaptive kinship z-score (transversions)")
    axC.set_title("C. Substudy 47B: Kulubnarti Christian Nubia screen", loc="left", pad=8)
    axC.grid(True, ls=":", lw=0.45, color="#dddddd", zorder=0)
    axC.legend(handles=hC, loc="upper left", frameon=True, framealpha=0.94, edgecolor="#dddddd", fontsize=6.6, borderpad=0.3)

    out_png = FIG / "study47_north_africa.png"
    out_pdf = FIG / "study47_north_africa.pdf"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Wrote {out_png} ({out_png.stat().st_size} B)")


if __name__ == "__main__":
    main()
